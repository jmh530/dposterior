/++
Markov chain Monte Carlo diagnostics for one scalar quantity.

$(H2 Choosing a diagnostic)
For estimates of one quantity, supply sampling chains in iteration order.
Monte Carlo standard error (MCSE) is in the units of the estimate.
Effective sample size (ESS) measures sampling efficiency.

$(TABLE
    $(TR $(TH Quantity) $(TH Diagnostics))
    $(TR $(TD Agreement between chains)
        $(TD $(LINK2 #rhat,`rhat`), $(LINK2 #splitRhat,`splitRhat`)))
    $(TR $(TD Center and tails)
        $(TD $(LINK2 #essBulk,`essBulk`), $(LINK2 #essTail,`essTail`)))
    $(TR $(TD Mean)
        $(TD $(LINK2 #mcseMean,`mcseMean`), $(LINK2 #essMean,`essMean`)))
    $(TR $(TD Standard deviation)
        $(TD $(LINK2 #mcseSd,`mcseSd`), $(LINK2 #essSd,`essSd`)))
    $(TR $(TD Quantile at an interior probability)
        $(TD $(LINK2 #mcseQuantile,`mcseQuantile`), $(LINK2 #essQuantile,`essQuantile`)))
    $(TR $(TD Visits between two probability bounds)
        $(TD $(LINK2 #essLocal,`essLocal`)))
)

$(H2 Sampler diagnostics)
Pass one trace from one chain at a time. The two event counters require
a development checkout.

$(TABLE
    $(TR $(TH Input) $(TH Estimator))
    $(TR $(TD Binary divergence flags) $(TD $(LINK2 #countDivergences,`countDivergences`)))
    $(TR $(TD Tree depths and configured limit) $(TD $(LINK2 #countMaxDepthHits,`countMaxDepthHits`)))
    $(TR $(TD Floating-point energies) $(TD $(LINK2 #eBfmi,`eBfmi`)))
)

$(H2 Input order and storage)
Reuse $(LINK2 #McmcWorkspace,`McmcWorkspace`) across successive estimates.
Use $(LINK2 #relativeEss,`relativeEss`) to divide an ESS estimate by the
number of draws retained after splitting. Odd lengths exclude the middle
draw of each chain.

For R-hat, ESS and MCSE, pass equal-length chains indexed by chain,
then iteration.
Exclude warmup first. The chains can use separate buffers or a strided
matrix. Each estimator reads the values as doubles without reordering them.

The event counts and E-BFMI need no workspace. They read borrowed storage
only during the call and count or difference only the draws saved after thinning.

Split diagnostics divide each chain into two equal halves, dropping the middle observation
when the length is odd. The folding median, tail cutoffs and pooled standard
deviation use all draws. A single chain is allowed. Empty, ragged, nonfinite
or too short inputs return double.nan, including a nonfinite middle draw.
A constant pooled series (including a constant required transformation)
gives NaN. Distinct constant halves with zero within-chain variance give
infinite R-hat. Individual constant halves are allowed.

The R-hat, ESS and MCSE estimators follow R posterior 1.8.1. Direct lag sums take quadratic worst-case time
per chain. Optional workspace FFT buffers accelerate persistent chains. See $(LINK2 https://doi.org/10.1214/20-BA1221, Vehtari et al.).

License: $(LINK2 https://opensource.org/license/bsd-3-clause, BSD-3-Clause)
Copyright: 2026 dposterior Authors, to the extent they hold copyright in their original contributions.
+/
module posterior.diagnostics;

import posterior.draws : isChains;
import posterior.internal.spectrum : Spectrum;
import posterior.internal.quantile : QuantilePosition;
import std.math : abs, isFinite, isNaN, sqrt, log10, frexp;
import std.algorithm : min, max, sort;
import std.typecons : Nullable, nullable;
import std.traits : isFloatingPoint, Unqual;
import std.mathspecial : normalDistributionInverse;

// On Windows LDC 1.43, ldexp(0.0, 997) can produce a nonzero result.
// Preserve exact cancellation and signed zeros when changing units.
package T binaryScale(T)(T x, int exponent) @safe pure nothrow @nogc
    if (isFloatingPoint!T)
{
    import std.math : ldexp;
    if (x == 0 || !exponent)
        return x;
    const result = ldexp(x, exponent);
    // LDC 1.43 can truncate subnormal results. Keep values down to half
    // the smallest subnormal in the normal range until the final multiply.
    if (exponent < 0 && abs(result) < T.min_normal)
        return ldexp(x, exponent + T.mant_dig) * (T.epsilon / 2);
    return result;
}

@safe pure nothrow @nogc unittest
{
    import std.math : signbit;
    import std.meta : AliasSeq;

    foreach (T; AliasSeq!(float, double, real))
    {
        enum T u = T.min_normal * T.epsilon;
        assert(binaryScale(3 * u, -1) == 2 * u);
        assert(binaryScale(5 * u, -1) == 2 * u);
        assert(binaryScale(2 * T.min_normal - u, -1) == T.min_normal);
        const z = binaryScale(-u, -1);
        assert(z == 0 && signbit(z));
    }
}

package struct Observation
{
    double value;
    size_t index;
}

/++ Reusable storage for one parameter. Copies share storage, so use one
workspace per concurrent call. The payload is 24 bytes per draw on 64-bit
targets. No references to the caller's chains are retained. +/
struct McmcWorkspace
{
    private enum minFftHalf = 512;
    package Spectrum spectrum;
    package double[] values;
    package Observation[] ordered;

    /++
    Allocate scratch space for one scalar quantity across all chains.

    Params:
        draws = Capacity in observations across all chains, including odd middle draws.
        fftIterations = Optional maximum iterations per chain for FFT acceleration,
            at most draws. Values below 1024, including zero (default), keep
            direct summation. Sizing excludes an odd middle draw. Both the
            built-in FFT and the optional dfft configuration process two
            split traces per forward transform. Short lag sequences and
            traces that do not fit the FFT buffers use direct sums.
    Returns: A workspace with room for all observations and optional FFT buffers.
    +/
    this(size_t draws, size_t fftIterations = 0) @safe pure nothrow
    {
        values = new double[draws];
        ordered = new Observation[draws];
        const half = fftIterations / 2;
        if (half >= minFftHalf && fftIterations <= draws)
            spectrum = Spectrum(2 * half);
    }
}

/++
Count divergent transitions for one chain.

Params:
    Series = Indexable one-dimensional numeric array or view with a length.
    divergent = Retained post-warmup divergence flags in iteration order.
        Storage is borrowed for the call.
Returns: A Nullable!size_t counting ones, including zero for an all-zero
    trace. An empty trace or any value other than zero or one gives null.
+/
Nullable!size_t countDivergences(Series)(Series divergent)
    if (__traits(compiles, double(divergent[0])) && __traits(compiles, divergent.length))
{
    if (!divergent.length)
        return typeof(return).init;
    size_t count;
    foreach (i; 0 .. divergent.length)
    {
        const x = divergent[i];
        if (x == 1)
            ++count;
        else if (x != 0)
            return typeof(return).init;
    }
    return nullable(count);
}

///
@safe pure nothrow @nogc unittest
{
    immutable int[4] flags = [0, 0, 1, 1];
    assert(countDivergences(flags[]).get == 2);
    assert(countDivergences(flags[0 .. 2]).get == 0);
    assert(countDivergences(flags[0 .. 0]).isNull);
}

/++
Count NUTS transitions reaching the configured tree depth limit for one chain.

Params:
    Series = Indexable one-dimensional numeric array or view with a length.
    depths = Retained post-warmup tree depths in iteration order.
        Storage is borrowed for the call.
    maxDepth = Positive limit configured for this chain. Skip the call
        if the limit is unknown or the sampler does not use tree depth.
Returns: A Nullable!size_t counting depths at or above maxDepth, including
    zero if all are below it. An empty trace, a nonpositive limit or any
    nonfinite, negative or fractional depth gives null.
+/
Nullable!size_t countMaxDepthHits(Series)(Series depths, long maxDepth)
    if (__traits(compiles, double(depths[0])) && __traits(compiles, depths.length))
{
    import std.math : trunc;

    if (!depths.length || maxDepth <= 0)
        return typeof(return).init;
    size_t count;
    foreach (i; 0 .. depths.length)
    {
        const x = depths[i];
        if (x < 0)
            return typeof(return).init;
        static if (isFloatingPoint!(typeof(x)))
        {
            if (!isFinite(x) || x != trunc(x))
                return typeof(return).init;
            // Guard the cast without rounding the integer limit.
            if (x >= 0x1p63 || cast(long) x >= maxDepth)
                ++count;
        }
        else if (cast(ulong) x >= cast(ulong) maxDepth)
            ++count;
    }
    return nullable(count);
}

///
@safe pure nothrow @nogc unittest
{
    immutable double[3] depths = [0, 4, 5];
    assert(countMaxDepthHits(depths[], 4).get == 2);
    assert(countMaxDepthHits(depths[], 6).get == 0);
    assert(countMaxDepthHits(depths[], 0).isNull);
    assert(countMaxDepthHits(depths[0 .. 0], 4).isNull);
}

@safe pure nothrow @nogc unittest
{
    double[2] values = [1, 2];
    assert(countDivergences(values[]).isNull);
    foreach (bad; [-1.0, 0.5, double.nan, double.infinity, -double.infinity])
    {
        values[1] = bad;
        assert(countDivergences(values[]).isNull);
        assert(countMaxDepthHits(values[], 1).isNull);
    }
    immutable double[2] extreme = [0x1p53, double.max];
    assert(countMaxDepthHits(extreme[], (1L << 53) + 1).get == 1);
    immutable long[2] signedDepths = [long.max - 1, long.max];
    immutable ulong[3] unsignedDepths = [long.max - 1, long.max, ulong.max];
    assert(countMaxDepthHits(signedDepths[], long.max).get == 1);
    assert(countMaxDepthHits(unsignedDepths[], long.max).get == 2);
    immutable ulong[2] large = [1UL << 53, ulong.max];
    assert(countMaxDepthHits(large[], (1L << 53) + 1).get == 1);
}

/++
Compute the energy Bayesian fraction of missing information for one chain.
Params:
    Series = Indexable one-dimensional array or view with a length and
        float, double or real elements. Convert integer values before calling.
    energy = Retained post-warmup energies in iteration order, borrowed for
        the call. After thinning, successive values may be several transitions apart.
Returns: Mean squared successive difference divided by sample variance,
    or NaN for fewer than two values, constant or nonfinite energy.
    Computation and result use the element type of the trace.
    No scratch storage is needed.
+/
auto eBfmi(Series)(Series energy)
    if (__traits(compiles, energy.length) && isFloatingPoint!(typeof(energy[0])))
{
    alias T = Unqual!(typeof(energy[0]));

    if (energy.length < 2)
        return T.nan;

    // A common binary scale cancels in the ratio and keeps squares in range.
    T largest = 0;
    foreach (i; 0 .. energy.length)
    {
        const T x = energy[i];
        if (!isFinite(x))
            return T.nan;
        largest = max(largest, abs(x));
    }
    if (!largest)
        return T.nan;
    int exponent;
    frexp(largest, exponent);
    const origin = binaryScale(energy[0], -exponent);

    // Kahan summation carries rounding errors forward, including mean shifts
    // too small to change the current floating-point value.
    static void add(ref T sum, ref T residual, T value)
    {
        const adjusted = value + residual;
        const next = sum + adjusted;
        residual = adjusted - (next - sum);
        sum = next;
    }

    T mean = 0, ss = 0, differences = 0, previous = 0;
    T meanResidual = 0, ssResidual = 0, diffResidual = 0;
    foreach (i; 1 .. energy.length)
    {
        const x = binaryScale(energy[i], -exponent) - origin;
        add(differences, diffResidual, (x - previous) ^^ 2);
        const delta = (x - mean) - meanResidual;
        add(mean, meanResidual, delta / (i + 1));
        add(ss, ssResidual, delta * ((x - mean) - meanResidual));
        previous = x;
    }
    return ss > 0 ? differences / ss : T.nan;
}

///
@safe pure nothrow @nogc unittest
{
    double[3] energy = [1, 2, 4];
    // Squared differences sum to 5, centered squares to 14/3.
    assert(abs(eBfmi(energy[]) - 15.0 / 14) < 1e-14);
    energy[] *= 1e200;
    assert(abs(eBfmi(energy[]) - 15.0 / 14) < 1e-14);
    energy = [1e-200, 2e-200, 4e-200];
    assert(abs(eBfmi(energy[]) - 15.0 / 14) < 1e-14);
}

///
@safe pure nothrow @nogc unittest
{
    immutable float[3] single = [1, 2, 4];
    static assert(is(typeof(eBfmi(single[])) == float));
    assert(abs(eBfmi(single[]) - 15.0f / 14) < float.epsilon);

    immutable real[3] extended = [1, 1 + real.epsilon, 1 + 2 * real.epsilon];
    static assert(is(typeof(eBfmi(extended[])) == real));
    assert(eBfmi(extended[]) == 1);
}

@safe pure nothrow @nogc unittest
{
    import posterior.draws : drawColumn;
    import std.meta : AliasSeq;

    immutable int[3] integers = [1, 2, 4];
    static assert(!__traits(compiles, eBfmi(integers[])));
    static assert(!__traits(compiles, eBfmi(drawColumn(integers[], [1, 3, 1], 0)[0])));

    foreach (T; AliasSeq!(float, double, real))
    {
        immutable T[6] rows = [0, -T.max, 0, 0, 0, T.max];
        auto energy = drawColumn(rows[], [1, 3, 2], 1)[0];
        static assert(is(typeof(eBfmi(energy)) == T));
        assert(eBfmi(energy) == 1);
        T[3] values = [T.min_normal, 2 * T.min_normal, 4 * T.min_normal];
        assert(abs(eBfmi(values[]) - 15.0L / 14) < 4 * T.epsilon);
        assert(isNaN(eBfmi(values[0 .. 1])));
        values[] = 1;
        assert(isNaN(eBfmi(values[])));
        values[1] = T.infinity;
        assert(isNaN(eBfmi(values[])));
    }
}

@safe pure nothrow @nogc unittest
{
    // After the initial jump, each squared difference is half an ulp at 1.
    static struct Trace
    {
        enum size_t length = 1_000_000;
        float opIndex(size_t i) const @safe pure nothrow @nogc
        {
            if (!i)
                return 0.0f;
            return i % 2 ? 1.0f + 0x1p-12f : 1.0f;
        }
    }

    // Scale by 4096 to compute the reference from integer pairwise distances.
    // n * sum((x - mean)^2) = sum over i < j of (x[i] - x[j])^2.
    enum long n = Trace.length;
    enum high = n / 2, low = high - 1;
    enum changes = 4097L ^^ 2 + n - 2;
    enum pairs = high * 4097L ^^ 2 + low * 4096L ^^ 2 + high * low;
    enum expected = double(n * changes) / pairs;
    assert(abs(eBfmi(Trace()) - expected) < 4 * float.epsilon);
}

@safe pure nothrow @nogc unittest
{
    import posterior.draws : drawColumn;

    // Each chain starts with one saved warmup row.
    double[24] rows = [
        1, 99, 1e200, 0, 2, 1, 1, 4, 2, 0, 5, 4,
        1, 99, -1e200, 0, 2, 10, 0, 4, 11, 0, 5, 12];
    const before = rows;
    const flags = drawColumn(rows[], [2, 4, 3], 0, 1);
    const depths = drawColumn(rows[], [2, 4, 3], 1, 1);
    const energy = drawColumn(rows[], [2, 4, 3], 2, 1);
    immutable double[3][2] separate = [[1., 2, 4], [10., 11, 12]];
    foreach (c; 0 .. 2)
    {
        assert(countDivergences(flags[c]).get == 1 - c);
        assert(countMaxDepthHits(depths[c], 4 + c).get == 2 - c);
        assert(eBfmi(energy[c]) == eBfmi(separate[c][]));
    }
    assert(abs(eBfmi(energy[0]) - 15.0 / 14) < 1e-14);
    assert(eBfmi(energy[1]) == 1);
    assert(rows == before);
}

private enum Estimate { split, modern, bulk, tail, mean, mcse, quantile, quantileError, local, sd, sdError }

/++
Compute classical split R-hat.
Params:
    Chains = An array or view indexed by chain, then by iteration.
    chains = One or more equal-length chains with at least 4 draws each.
    Work = McmcWorkspace or typeof(null) by default.
    work = Workspace for all draws across all chains. Pass `null` to
        allocate temporary storage.
        Insufficient capacity returns NaN.
Returns: The square root of the pooled variance estimate divided by within-chain
    variance as a double, or NaN for invalid input as described in the module.
+/
double splitRhat(Chains, Work = typeof(null))(Chains chains, Work work = Work.init)
    if (isChains!Chains && (is(Work == McmcWorkspace) || is(Work == typeof(null))))
{
    return estimate!(Estimate.split)(chains, work);
}

///
@safe pure unittest
{
    auto chains = [[1., 3, 2, 6, 4, 5], [2., 4, 1, 5, 3, 6]];
    assert(splitRhat(chains) > 1);
}

/++
Compute rank-normalized split R-hat with folding.
Params:
    Chains = An array or view indexed by chain, then by iteration.
    chains = One or more equal-length chains with at least 4 draws each.
    Work = McmcWorkspace or typeof(null) by default.
    work = Workspace for all draws across all chains. Pass `null` to
        allocate temporary storage.
        Insufficient capacity returns NaN.
Returns: The larger of split R-hat on normal scores and on normal scores of
    absolute deviations from the pooled median
    as a double, or NaN for invalid input as described in the module.
+/
double rhat(Chains, Work = typeof(null))(Chains chains, Work work = Work.init)
    if (isChains!Chains && (is(Work == McmcWorkspace) || is(Work == typeof(null))))
{
    return estimate!(Estimate.modern)(chains, work);
}

///
@safe pure unittest
{
    import std.range : evenChunks;
    auto draws = [1., 3, 2, 6, 4, 5, 2, 4, 1, 5, 3, 6];
    assert(rhat(draws.evenChunks(2), McmcWorkspace(12)) > 1);
}

/++
Express an existing split-chain ESS per retained draw. Only the chain
lengths are checked. The observations are not read and no scratch is needed.
Params:
    Chains = An array or view indexed by chain, then by iteration.
    chains = The same post-warmup chains used for the estimate, with
        at least six draws each and equal lengths.
    ess = Positive finite bulk, tail, mean, SD, quantile or local ESS for chains.
Returns: ESS divided by the number of draws across all split chains as a
    double. An odd length excludes one middle draw per chain. The ratio
    can exceed one for antithetic draws. An invalid shape or a nonpositive
    or nonfinite estimate gives NaN.
+/
double relativeEss(Chains)(Chains chains, double ess)
    if (isChains!Chains)
{
    import posterior.draws : drawCount;
    if (!(ess > 0) || !isFinite(ess))
        return double.nan;
    const total = drawCount(chains);
    if (!total)
        return double.nan;
    const n = total / chains.length;
    if (n < 6)
        return double.nan;
    const retained = total - (n % 2) * chains.length;
    return ess / retained;
}

///
@safe pure unittest
{
    auto x = [[1., 3, 2, 7, 6, 4, 5], [2., 4, 1, 7, 5, 3, 6]];
    const bulk = essBulk(x);
    assert(bulk == 6);
    assert(relativeEss(x, bulk) == .5); // Twelve of fourteen draws retained.
}

@safe pure nothrow @nogc unittest
{
    double[8][1] x;
    assert(relativeEss(x[], 4) == .5);
    assert(relativeEss(x[], 10) == 1.25);
    assert(isNaN(relativeEss(x[], double.nan)));
    assert(isNaN(relativeEss(x[], double.infinity)));
    assert(isNaN(relativeEss(x[], 0)));
    assert(isNaN(relativeEss(x[], -1)));
    assert(isNaN(relativeEss(x[0 .. 0], 1)));
}

@safe pure unittest
{
    assert(isNaN(relativeEss([[1., 2, 3, 4, 5]], 2)));
    assert(isNaN(relativeEss([[1., 2, 3, 4, 5, 6], [1.]], 2)));
    auto x = [[1., 3, 2, 7, 6, 4, 5]];
    auto work = McmcWorkspace(7);
    assert(relativeEss(x, essMean(x, work)) == .5);
    assert(relativeEss(x, essSd(x, work)) == .5);
    assert(relativeEss(x, essQuantile(x, .25, work)) == .5);
}

@safe pure unittest
{
    auto x = new double[][](2, 101);
    foreach (c, row; x)
        foreach (i, ref v; row)
            v = i + c;
    const ess = essMean(x);
    assert(ess > 0 && ess < 100);
    assert(relativeEss(x, ess) == ess / 200);
}

@safe pure nothrow @nogc unittest
{
    // Neither shape checks nor an undersized workspace should read a draw.
    static struct Row
    {
        uint length;
        double opIndex(uint i) const { assert(0); }
    }
    static struct Matrix
    {
        uint length, width;
        Row opIndex(uint c) const { return Row(width); }
    }

    auto x = Matrix(65_536, 65_536);
    assert(isNaN(essMean(x, McmcWorkspace.init)));
    static if (size_t.sizeof == 8)
    {
        assert(relativeEss(x, 2_147_483_648.0) == .5);
        x.width = 65_549;
        assert(relativeEss(x, 65_536.0 * 65_548 / 4) == .25);
    }
    else
        assert(isNaN(relativeEss(x, 1)));
}

/++
Estimate bulk effective sample size using pooled average ranks and normal scores.
Params:
    Chains = An array or view indexed by chain, then by iteration.
    chains = One or more equal-length chains with at least 6 draws each.
    Work = McmcWorkspace or typeof(null) by default.
    work = Workspace for all draws across all chains. Pass `null` to
        allocate temporary storage.
        Insufficient capacity returns NaN.
Returns: The split-chain effective sample size of normal scores
    as a double, or NaN for invalid input as described in the module.
+/
double essBulk(Chains, Work = typeof(null))(Chains chains, Work work = Work.init)
    if (isChains!Chains && (is(Work == McmcWorkspace) || is(Work == typeof(null))))
{
    return estimate!(Estimate.bulk)(chains, work);
}

///
@safe pure unittest
{
    auto chains = [[1., 3, 2, 6, 4, 5], [2., 4, 1, 5, 3, 6]];
    assert(essBulk(chains) == 6);
}

/++
Estimate tail effective sample size using pooled type 7 quantiles.
Params:
    Chains = An array or view indexed by chain, then by iteration.
    chains = One or more equal-length chains with at least 6 draws each.
    Work = McmcWorkspace or typeof(null) by default.
    work = Workspace for all draws across all chains. Pass `null` to
        allocate temporary storage.
        Insufficient capacity returns NaN.
Returns: The smaller split ESS for draws at or below the 5th percentile
    and at or above the 95th percentile as a double. Returns NaN for
    invalid input or if either indicator is constant.
+/
double essTail(Chains, Work = typeof(null))(Chains chains, Work work = Work.init)
    if (isChains!Chains && (is(Work == McmcWorkspace) || is(Work == typeof(null))))
{
    return estimate!(Estimate.tail)(chains, work);
}

///
@safe pure unittest
{
    auto chains = [[1., 3, 2, 6, 4, 5], [2., 4, 1, 5, 3, 7]];
    assert(essTail(chains) == 6);
}

/++
Estimate the effective sample size of the arithmetic mean on the original scale.
Params:
    Chains = An array or view indexed by chain, then by iteration.
    chains = One or more equal-length chains with at least 6 draws each.
    Work = McmcWorkspace or typeof(null) by default.
    work = Workspace for all draws across all chains. Pass `null` to
        allocate temporary storage.
        Insufficient capacity returns NaN.
Returns: The split-chain effective sample size of untransformed draws
    as a double, or NaN for invalid input as described in the module.
+/
double essMean(Chains, Work = typeof(null))(Chains chains, Work work = Work.init)
    if (isChains!Chains && (is(Work == McmcWorkspace) || is(Work == typeof(null))))
{
    return estimate!(Estimate.mean)(chains, work);
}

///
@safe pure unittest
{
    auto chains = [[1., 3, 2, 6, 4, 5], [2., 4, 1, 5, 3, 6]];
    assert(essMean(chains) == 6);
}

/++
Estimate the Monte Carlo standard error of the arithmetic mean.
Params:
    Chains = An array or view indexed by chain, then by iteration.
    chains = One or more equal-length chains with at least 6 draws each.
    Work = McmcWorkspace or typeof(null) by default.
    work = Workspace for all draws across all chains. Pass `null` to
        allocate temporary storage.
        Insufficient capacity returns NaN.
Returns: The pooled sample standard deviation divided by the square root of
    essMean as a double, or NaN for invalid input as described in the module.
+/
double mcseMean(Chains, Work = typeof(null))(Chains chains, Work work = Work.init)
    if (isChains!Chains && (is(Work == McmcWorkspace) || is(Work == typeof(null))))
{
    return estimate!(Estimate.mcse)(chains, work);
}

///
@safe pure unittest
{
    auto chains = [[1., 3, 2, 6, 4, 5], [2., 4, 1, 5, 3, 6]];
    assert(mcseMean(chains) > 0);
}

@safe pure unittest
{
    auto x = [[1., 2, 3, 1e300, 4, 5, 6]];
    auto work = McmcWorkspace(7);
    assert(essMean(x, work) == 3);
    // The middle draw dominates the sample variance but is absent from ESS.
    assert(abs(mcseMean(x, work) / 1e300 - 1 / sqrt(21.0)) < 1e-15);
    x[0][3] = 1;
    foreach (i, ref v; x[0])
        if (i != 3)
            v *= 1e-300;
    assert(abs(mcseMean(x) - 1 / sqrt(21.0)) < 1e-15);
}

/++
Estimate the effective sample size for a tail probability at a pooled quantile.
Count draws at or below the cutoff through the median and at or above
the cutoff for probabilities greater than 0.5.
Params:
    Chains = An array or view indexed by chain, then by iteration.
    chains = Borrowed equal-length post-warmup chains, at least six draws each.
    p = Probability strictly between zero and one.
    Work = McmcWorkspace or typeof(null) by default.
    work = Workspace for all draws across all chains. Pass `null` to
        allocate temporary storage.
Returns: Indicator ESS as a double,
    or NaN on invalid input, insufficient space or a constant transformation.
+/
double essQuantile(Chains, Work = typeof(null))(Chains chains, double p, Work work = Work.init)
    if (isChains!Chains && (is(Work == McmcWorkspace) || is(Work == typeof(null))))
{
    return estimate!(Estimate.quantile)(chains, work, p);
}

///
@safe pure unittest
{
    auto x = [[1., 2, 4, 5, 6, 9]];
    assert(essQuantile(x, 0.5) == 3);
}

/++
Estimate the Monte Carlo standard error of a quantile.
The beta order-statistic method uses the same inclusive tail counts as `essQuantile`.
Params:
    Chains = An array or view indexed by chain, then by iteration.
    chains = Borrowed equal-length post-warmup chains, at least six draws each.
    p = Probability strictly between zero and one.
    Work = McmcWorkspace or typeof(null) by default.
    work = Workspace for all draws across all chains. Pass `null` to
        allocate temporary storage.
Returns: Half the difference of the bounding order statistics as a double,
    or NaN on invalid input, insufficient space or a constant transformation.
    Equal endpoints give positive zero, including opposite signed zeros.
+/
double mcseQuantile(Chains, Work = typeof(null))(Chains chains, double p, Work work = Work.init)
    if (isChains!Chains && (is(Work == McmcWorkspace) || is(Work == typeof(null))))
{
    return estimate!(Estimate.quantileError)(chains, work, p);
}

///
@safe pure unittest
{
    auto x = [[1., 2, 4, 5, 6, 9]];
    assert(mcseQuantile(x, 0.5) >= 0);
}

@safe pure unittest
{
    auto binary = new double[][](1, 20);
    foreach (i, ref v; binary[0])
        v = i % 2;
    auto work = McmcWorkspace(20);
    assert(essQuantile(binary, .95, work) == 10);
    assert(mcseQuantile(binary, .95, work) == 0);
    assert(essTail(binary) == 10);

    auto x = [[0., 0, 1, 2, 2, 2, 2, 2]];
    auto reflected = [[0., 0, -1, -2, -2, -2, -2, -2]];
    assert(essQuantile(x, .75) == essQuantile(reflected, .25));
    assert(essTail(x) == essTail(reflected));
    assert(isNaN(essQuantile(x, .5))); // Inclusive lower indicator at the median.
    assert(isNaN(mcseQuantile(x, .5)));
}

@safe pure unittest
{
    auto row = new double[27];
    foreach (i, ref x; row)
        x = i % 7 == 0 ? 1 : i % 11 == 0 ? -1 : i % 2 ? -0.0 : 0.0;
    assert(mcseQuantile([row], .5) is 0.0);
}

@safe pure unittest
{
    // The 95th percentile is halfway between adjacent doubles. Rounding
    // it to the smaller value would include every draw in the upper tail.
    auto x = new double[][](1, 11);
    x[0][] = 1;
    x[0][$ - 1] = 1 + double.epsilon;
    auto indicator = new double[][](1, 11);
    indicator[0][] = 0;
    indicator[0][$ - 1] = 1;
    const expected = essMean(indicator);
    assert(essQuantile(x, .95) == expected);
    assert(essTail(x) == expected);
    assert(mcseQuantile(x, .95) == double.epsilon / 2);
    x[0][] *= -1;
    assert(essQuantile(x, .05) == expected);
    assert(essTail(x) == expected);
    assert(mcseQuantile(x, .05) == double.epsilon / 2);
}

/++
Estimate split ESS for the probability of visiting a quantile interval.
Use pooled type 7 quantiles of all draws, including odd middle draws.
Count values above the lower cutoff and at or below the upper cutoff.
Compare observed values directly to avoid rounding interpolated cutoffs.
When lower is zero, include the sample minimum as well.
Params:
    Chains = An array or view indexed by chain, then by iteration.
    chains = Borrowed equal-length post-warmup chains, at least six draws each.
    lower = Lower quantile probability, at least zero and strictly below upper.
    upper = Upper quantile probability, strictly above lower and at most one.
    Work = McmcWorkspace or typeof(null) by default.
    work = Workspace for all draws across all chains. Pass `null` to
        allocate temporary storage.
Returns: Effective sample size of the interval indicator as a double.
    Invalid inputs, insufficient workspace or a constant retained indicator
    give NaN. In particular, the full interval from zero to one gives NaN.
+/
double essLocal(Chains, Work = typeof(null))(Chains chains, double lower, double upper,
    Work work = Work.init)
    if (isChains!Chains && (is(Work == McmcWorkspace) || is(Work == typeof(null))))
{
    if (!(0 <= lower && lower < upper && upper <= 1))
        return double.nan;
    return estimate!(Estimate.local)(chains, work, lower, upper);
}

///
@safe pure unittest
{
    auto x = [[1., 3, 2, 6, 4, 5], [2., 4, 1, 5, 3, 7]];
    auto work = McmcWorkspace(12);
    const secondQuartile = essLocal(x, .25, .5, work);
    assert(secondQuartile == 6);
    assert(relativeEss(x, secondQuartile) == .5);
}

@safe pure unittest
{
    auto x = [[0., 0, 0, 1, 1, 1, 2, 2, 2, 3, 3, 3]];
    auto work = McmcWorkspace(12);
    // Ties at zero and one belong to the first and second bins respectively.
    assert(essLocal(x, 0, .2, work) == essMean([[1., 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0]]));
    assert(essLocal(x, .2, .4, work) == essMean([[0., 0, 0, 1, 1, 1, 0, 0, 0, 0, 0, 0]]));
    assert(essLocal(x, .4, 1) == essMean([[0., 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1]]));
    assert(isNaN(essLocal(x, .1, .15)));
    assert(isNaN(essLocal(x, 0, 1)));
    assert(isNaN(essLocal(x, .25, .5, McmcWorkspace(11))));
    foreach (p; [-.1, .5, 1.1, double.nan])
    {
        assert(isNaN(essLocal(x, p, .5)));
        assert(isNaN(essLocal(x, .5, p)));
    }
    assert(isNaN(essLocal([[1., 2, 3, 4, 5]], .25, .5)));
    assert(isNaN(essLocal([x[0], x[0][1 .. $]], .25, .5)));
    assert(isNaN(essLocal([[0., 1, 2, double.nan, 3, 4, 5]], .25, .5)));
    // Only the middle draw is above the pooled 90th percentile.
    assert(isNaN(essLocal([[0., 1, 2, 100, 3, 4, 5]], .9, 1)));
}

@safe pure unittest
{
    auto x = [[0., 1, 2, 3, 4, 5]];
    assert(essLocal(x, .25, .4) == 3);
    assert(isNaN(essLocal(x, .2, .35)));
    // The draws remain distinct, but both fractional cutoffs can round up.
    x[0][] += 0x1p52;
    assert(essLocal(x, .25, .4) == 3);
    assert(isNaN(essLocal(x, .2, .35)));

    // Interpolation between adjacent doubles can round below the minimum.
    auto y = [[1.5, 1.5 + double.epsilon, 2., 3., 4., 5.]];
    assert(essLocal(y, 0, .002) == 3);
}

@safe pure unittest
{
    // Compare the standalone paths with a full sort. Both odd middle
    // draws affect the ranks but neither appears in the split indicators.
    auto x = new double[][](2, 53);
    auto indicator = new double[][](2, 53);
    auto work = McmcWorkspace(106);
    foreach (c, row; x)
        foreach (i, ref value; row)
            value = 0x1p52 + ((i * 41 + c * 17) % 106);
    auto ordered = x[0] ~ x[1];
    sort(ordered);
    foreach (p; [.000001, .05, .5, .95, .999999])
    {
        const q = QuantilePosition(ordered.length, p);
        foreach (c, row; x)
            foreach (i, value; row)
                indicator[c][i] = p > .5 ? value >= ordered[q.upper] : value <= ordered[q.lower];
        assert(essQuantile(x, p, work) == essMean(indicator));
    }
    const lo = ordered[QuantilePosition(ordered.length, .25).lower];
    const hi = ordered[QuantilePosition(ordered.length, .75).lower];
    foreach (c, row; x)
        foreach (i, value; row)
            indicator[c][i] = lo < value && value <= hi;
    assert(essLocal(x, .25, .75, work) == essMean(indicator));
}

/++
Estimate ESS of squared deviations from the full pooled mean.
Params:
    Chains = An array or view indexed by chain, then by iteration.
    chains = Borrowed equal-length post-warmup chains, at least six draws each.
    Work = McmcWorkspace or typeof(null) by default.
    work = Workspace for all draws across all chains. Pass `null` to
        allocate temporary storage.
Returns: Split ESS for the standard deviation as a double,
    or NaN on invalid input, insufficient space or a constant transformation.
+/
double essSd(Chains, Work = typeof(null))(Chains chains, Work work = Work.init)
    if (isChains!Chains && (is(Work == McmcWorkspace) || is(Work == typeof(null))))
{
    return estimate!(Estimate.sd)(chains, work);
}

///
@safe pure unittest
{
    auto x = [[1., 2, 4, 5, 6, 9]];
    assert(essSd(x) == 3);
}

/++
Estimate the Monte Carlo standard error of the sample standard deviation.
Use the first-order delta method with the ESS of squared deviations.
Params:
    Chains = An array or view indexed by chain, then by iteration.
    chains = Borrowed equal-length post-warmup chains, at least six draws each.
    Work = McmcWorkspace or typeof(null) by default.
    work = Workspace for all draws across all chains. Pass `null` to
        allocate temporary storage.
Returns: Monte Carlo standard error of the standard deviation as a double,
    or NaN on invalid input, insufficient space or a constant transformation.
+/
double mcseSd(Chains, Work = typeof(null))(Chains chains, Work work = Work.init)
    if (isChains!Chains && (is(Work == McmcWorkspace) || is(Work == typeof(null))))
{
    return estimate!(Estimate.sdError)(chains, work);
}

///
@safe pure unittest
{
    auto x = [[1., 2, 4, 5, 6, 9]];
    assert(mcseSd(x) >= 0);
}

@safe pure unittest
{
    auto work = McmcWorkspace(200);
    void check(double[][] x)
    {
        assert(isNaN(essSd(x)) && isNaN(mcseSd(x)));
        assert(isNaN(essSd(x, work)) && isNaN(mcseSd(x, work)));
    }
    foreach (n; 3 .. 101)
    {
        auto row = new double[2 * n];
        row[0 .. n] = 0;
        row[n .. $] = 1;
        check([row]);
        foreach (i, ref v; row)
            v = i % 2;
        check([row]);
    }
    // Both odd middle draws contribute to the pooled mean.
    check([[0., 1, 0, 1, 0, 0, 0], [1., 0, 1, 1, 0, 1, 1]]);
    check([[0., 0, 0, 0, .5, 1, 1, 1, 1]]);
    foreach (factor; [1e-200, 1., 1e200])
        check([[factor, -factor, -factor, factor, factor, -factor]]);

    // Unequal counts, an off-center middle draw and a one-ulp difference.
    foreach (row; [[0., 0, 0, 1, 0, 1], [0., 0, 0, 0, 1, 1, 1],
                   [0., 0, 0, 1, 1, 1 + double.epsilon]])
    {
        assert(isFinite(essSd([row], work)));
        assert(mcseSd([row], work) > 0);
    }
}

@safe pure unittest
{
    // The middle affects the pooled moments but not the split lags. For
    // six small draws and one outlier M, the squared deviations approach
    // M^2/49 and 36 M^2/49. The retained ESS is 3, so MCSE/M -> 5/(14 sqrt(3)).
    auto work = McmcWorkspace(14);
    foreach (outlier; [0x1p60, -0x1p60, double.max, -double.max])
    {
        auto x = [[0.0, 1, 2, outlier, 0, 1, 2]];
        assert(essSd(x, work) == 3);
        assert(abs(mcseSd(x, work) / abs(outlier) - 5 / (14 * sqrt(3.0))) < 1e-14);
        assert(essSd(x) == essSd(x, work));
        assert(mcseSd(x) == mcseSd(x, work));
        assert(x[0][3] == outlier);
    }
    auto opposite = [[0., 1, 2, double.max, 0, 1, 2],
                     [0., 1, 2, -double.max, 0, 1, 2]];
    assert(essSd(opposite, work) == 6);
    assert(abs(mcseSd(opposite, work) / double.max - 1 / sqrt(28.0)) < 1e-14);
    // The third middle sets the pooled mean to s/2 after the other
    // middles cancel. Dropping it would give a spurious finite ESS.
    auto scratch = McmcWorkspace(21);
    foreach (s; [0x1p-100, 0x1p-200, 0x1p-1073])
    {
        auto x = [[0., s, 0, double.max, s, 0, s],
                  [0., s, 0, 1.5 * s, s, 0, s],
                  [0., s, 0, -double.max, s, 0, s]];
        assert(isNaN(essSd(x, scratch)) && isNaN(mcseSd(x, scratch)));
        x[1][3] = 0;
        assert(essSd(x, scratch) == 9 && isFinite(mcseSd(x, scratch)));
    }
    // Cancellation must not depend on the normalization threshold.
    foreach (m; [0x1p100, 0x1p151, double.max])
    {
        auto pair = [[1., -1, 1, m, -1, 1, -1],
                     [1., -1, 1, -m, -1, 1, -1]];
        assert(isNaN(essSd(pair, work)) && isNaN(mcseSd(pair, work)));
        pair[0][0] = -1;
        assert(essSd(pair, work) == 6 && isFinite(mcseSd(pair, work)));
    }

    // Both extreme and unit-scale middles cancel. The remaining 3 * s
    // puts the pooled mean exactly halfway between the retained values.
    auto mixedWork = McmcWorkspace(42);
    foreach (s; [0x1p-100, 0x1p-200, 0x1p-1073])
    {
        double[][] mixed;
        foreach (m; [double.max, -double.max, 2., -1., -1., 3 * s])
            mixed ~= [0., s, 0, m, s, 0, s];
        assert(isNaN(essSd(mixed, mixedWork)) && isNaN(mcseSd(mixed, mixedWork)));
        mixed[5][3] = 0;
        assert(essSd(mixed, mixedWork) == 18 && isFinite(mcseSd(mixed, mixedWork)));
    }

    // Rounding the sum of the two middles before subtracting the
    // common offset loses one unit at this scale.
    auto shifted = [[0., 1, 2, 4, 4, 5, 6], [0., 1, 2, 3, 4, 5, 6]];
    const unshiftedError = mcseSd(shifted, work);
    foreach (row; shifted)
        foreach (ref v; row)
            v += 0x1p52;
    assert(mcseSd(shifted, work) == unshiftedError);

    // With enough lags to advance truncation, the transformed trace
    // approaches an affine copy of the retained ramp as the middle grows.
    auto ramp = [[0., 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12]];
    assert(abs(essSd(ramp, work) - 7.6326846528084875) < 1e-12);
    assert(abs(mcseSd(ramp, work) - 0.60024380579421355) < 1e-12);
    const limit = essMean(ramp, work);
    ramp[0][6] = double.max;
    assert(abs(essSd(ramp, work) - limit) < 1e-12);
    assert(abs(mcseSd(ramp, work) / double.max - 11 / (26 * sqrt(limit))) < 1e-12);

    // Equal retained deviations even though the full sample has three values.
    assert(isNaN(essSd([[2., 2, 0, 0, 5, 0, 0, 0, 0]])));
    assert(isNaN(mcseSd([[2., 2, 0, 0, 5, 0, 0, 0, 0]])));
}

@safe pure unittest
{
    // The retained squares are 1 + mean^2 - 2 * mean * x. Even if
    // the mean underflows, a nonzero middle gives the same ESS as x.
    auto work = McmcWorkspace(12);
    foreach (middle; [0x1p-60, -0x1p-60, 0x1p-1074])
    {
        auto x = [[1., -1, 1, middle, -1, 1, -1]];
        assert(essSd(x, work) == 3 && essSd(x) == 3);
        assert(abs(mcseSd(x, work) - 1 / sqrt(84.0)) < 1e-15);
        assert(mcseSd(x) == mcseSd(x, work));
        x[0][3] = 0;
        assert(isNaN(essSd(x, work)) && isNaN(mcseSd(x, work)));
    }

    // With mean = delta / 12, subtract 1 + mean^2 from the squares
    // and multiply by 6 / delta to get an independently scaled trace.
    enum delta = 0x1p-50;
    auto x = [[-1. + delta, 1, 1, 1, -1, 1, -1, -1, 1, 1, -1, -1]];
    auto y = [[-11. + 5 * delta, -1, -1, -1, 1, -1, 1, 1, -1, -1, 1, 1]];
    assert(abs(essSd(x, work) - essMean(y)) < 1e-12);
    assert(abs(mcseSd(x, work) / 8.168604088680066e-17 - 1) < 1e-12);
}

// A constant squared deviation permits at most two distinct draws. Test
// multiplicities exactly because rounding the mean can break the symmetry.
private bool constantSquares(const(double)[] x) @safe pure nothrow @nogc
{
    const first = x[0];
    double other = first;
    size_t count = 0;
    foreach (v; x)
    {
        if (v == first)
            ++count;
        else if (other == first)
            other = v;
        else if (v != other)
            return false;
    }
    return count == x.length || count == x.length - count;
}

// Partition finite observations around a zero-based rank. Move each value
// with its original split-chain index, including the skipped middle sentinel.
private void selectRank(Observation[] items, size_t rank) @safe pure nothrow @nogc
{
    import std.algorithm : isSorted, reverse, swap;

    assert(rank < items.length);
    if (isSorted!"a.value < b.value"(items))
        return;
    if (isSorted!"a.value > b.value"(items))
    {
        reverse(items);
        return;
    }

    // Bound the work before falling back to sort on poor partitions.
    size_t budget = 5 * items.length;
    while (items.length > 20 && items.length <= budget)
    {
        budget -= items.length;
        // The first and middle draws can both be chain starts. Sample
        // across the interval and bias the pivot toward the requested rank.
        double[9] sample = void;
        const step = items.length / sample.length;
        const offset = (items.length - (sample.length - 1) * step) / 2;
        foreach (i; 0 .. sample.length)
        {
            const value = items[offset + i * step].value;
            size_t j = i;
            while (j && sample[j - 1] > value)
            {
                sample[j] = sample[j - 1];
                --j;
            }
            sample[j] = value;
        }
        const pivot = sample[1 + rank * 7 / items.length];
        size_t left = 0, right = items.length;
        while (left < right)
        {
            while (left < right && items[left].value < pivot)
                ++left;
            while (left < right && items[right - 1].value > pivot)
                --right;
            if (left == right)
                break;
            --right;
            if (left < right)
                swap(items[left], items[right]);
            ++left;
        }
        if (rank < right)
            items = items[0 .. right];
        else if (rank >= left)
        {
            items = items[left .. $];
            rank -= left;
        }
        else
            return; // The two scans met on the pivot.
    }
    sort!"a.value < b.value"(items);
}

@safe pure unittest
{
    // Exercise both sides of the small-range cutoff, repeated pivots,
    // ordered inputs, a center peak and a permutation of distinct values.
    foreach (n; [20, 21, 64, 129])
    foreach (pattern; 0 .. 7)
    {
        auto input = new Observation[n];
        foreach (i, ref item; input)
        {
            const v = [i, n - i, min(i, n - i), i % 3, i * 37 % n,
                i == n / 2 ? n : 0, i % 2][pattern];
            item = Observation(pattern == 6 ? 1 + v * double.epsilon : double(v), i);
        }
        auto reference = input.dup;
        sort!"a.value < b.value"(reference);
        foreach (k; 0 .. input.length)
        {
            auto items = input.dup;
            selectRank(items, k);
            assert(items[k].value == reference[k].value);
            auto seen = new bool[n];
            foreach (j, item; items)
            {
                assert(!seen[item.index] && item == input[item.index]);
                seen[item.index] = true;
                assert(j < k ? item.value <= items[k].value : item.value >= items[k].value);
            }
        }
    }
}

@safe pure unittest
{
    auto items = new Observation[1000];
    foreach (i, ref item; items)
        item = Observation(items.length - i, i);

    // Put small values at the nine sample positions for successive searches
    // for the maximum. Overlapping samples leave eight low draws per pass.
    foreach (pass; 0 .. 6)
    {
        auto remaining = items[8 * pass .. $];
        const step = remaining.length / 9;
        const offset = (remaining.length - 8 * step) / 2;
        foreach (i; 0 .. 9)
            remaining[offset + i * step].value = -100 + pass;
    }
    auto reference = items.dup;
    sort!"a.value < b.value"(reference);
    selectRank(items, items.length - 1);
    // Five passes exhaust the scan budget. The fallback must sort the
    // remaining suffix, even though only the maximum was requested.
    foreach (i; 5 * 8 .. items.length)
        assert(items[i].value == reference[i].value);
    assert(items[$ - 1].index == reference[$ - 1].index);
}

private void selectPair(Observation[] items, size_t i, size_t j) @safe pure nothrow @nogc
{
    assert(i <= j && j < items.length);
    selectRank(items, i);
    if (i < j)
        selectRank(items[i + 1 .. $], j - i - 1);
}

// MCSE endpoints become known only after computing the indicator ESS.
// Keep its established rank in place, even when both endpoints lie to one side.
private void selectAround(Observation[] items, size_t rank, size_t i, size_t j)
    @safe pure nothrow @nogc
{
    if (j < rank)
        selectPair(items[0 .. rank], i, j);
    else if (i > rank)
        selectPair(items[rank + 1 .. $], i - rank - 1, j - rank - 1);
    else
    {
        if (i < rank)
            selectRank(items[0 .. rank], i);
        if (j > rank)
            selectRank(items[rank + 1 .. $], j - rank - 1);
    }
}

@safe pure unittest
{
    auto input = new Observation[101];
    foreach (i, ref item; input)
        item = Observation((i * 31) % input.length, i);
    foreach (rank; [0, 50, 100])
    foreach (i; [0, 12, 50, 76, 100])
    foreach (j; [0, 25, 50, 93, 100])
    {
        if (i > j)
            continue;
        auto items = input.dup;
        selectRank(items, rank);
        selectAround(items, rank, i, j);
        assert(items[rank].value == rank && items[i].value == i && items[j].value == j);
    }
}

private double estimate(Estimate which, Chains, Work)(Chains chains, Work supplied,
    double p = 0, double upper = 1)
{
    enum ranked = which == Estimate.modern || which == Estimate.bulk;
    enum quant = which == Estimate.quantile || which == Estimate.quantileError;
    enum squared = which == Estimate.sd || which == Estimate.sdError;
    enum ordered = ranked || which == Estimate.tail || quant || which == Estimate.local;
    static if (quant)
        if (!(p > 0 && p < 1))
            return double.nan;
    enum effective = which != Estimate.split && which != Estimate.modern;
    const size_t m = chains.length;
    if (!m)
        return double.nan;
    const size_t n = chains[0].length;
    const half = n / 2;
    if (half < (effective ? 3 : 2) || n > size_t.max / m)
        return double.nan;
    const total = m * n;
    static if (is(Work == typeof(null)))
    {
        McmcWorkspace work;
        work.values = new double[total];
        static if (ordered)
            work.ordered = new Observation[total];
    }
    else
    {
        auto work = supplied;
        if (work.values.length < total)
            return double.nan;
    }
    auto values = work.values[0 .. 2 * half * m];
    static if (ordered)
        auto items = work.ordered[0 .. total];
    size_t next = 0;
    static if (squared)
        double retainedMax = 0;
    static if (!ordered)
        double largest = 0;
    // Keep the input's index types while computing flat offsets in size_t.
    foreach (c; 0 .. chains.length)
    {
        auto chain = chains[c];
        const length = chain.length;
        if (length != n)
            return double.nan;
        foreach (i; 0 .. length)
        {
            const double x = chain[i];
            if (!isFinite(x))
                return double.nan;
            const skip = n % 2 && i == half;
            static if (ordered)
                items[c * n + i] = Observation(x, skip ? size_t.max : next);
            else
            {
                static if (which == Estimate.mcse || squared)
                {
                    largest = max(largest, abs(x));
                    static if (squared)
                        if (!skip)
                            retainedMax = max(retainedMax, abs(x));
                    work.values[c * n + i] = x;
                }
                else if (!skip)
                {
                    largest = max(largest, abs(x));
                    values[next] = x;
                }
            }
            if (!skip)
                ++next;
        }
    }

    static if (ranked)
    {
        sort!"a.value < b.value"(items);
        normalScores(items, values);
        const bulk = measure!effective(values, half, work.spectrum);
        static if (which == Estimate.bulk)
            return bulk;
        else
        {
            foldedScores(items, values);
            const folded = measure!false(values, half, work.spectrum);
            return isNaN(bulk) || isNaN(folded) ? double.nan : max(bulk, folded);
        }
    }
    else static if (which == Estimate.tail)
    {
        selectPair(items, indicatorRank(total, .05), indicatorRank(total, .95));
        return tailEss(items, values, half, work.spectrum);
    }
    else static if (which == Estimate.local)
    {
        // No draw lies strictly between adjacent order statistics. The lower
        // neighbor gives the same inclusive comparison as the exact quantile.
        const i = QuantilePosition(total, p).lower;
        const j = QuantilePosition(total, upper).lower;
        if (p == 0)
            selectRank(items, j);
        else
            selectPair(items, i, j);
        const lo = p == 0 ? -double.infinity : items[i].value;
        const hi = items[j].value;
        foreach (item; items)
            if (item.index != size_t.max)
                values[item.index] = lo < item.value && item.value <= hi ? 1 : 0;
        return measure!true(values, half, work.spectrum);
    }
    else static if (quant)
    {
        const rank = indicatorRank(total, p);
        selectRank(items, rank);
        const ess = indicatorEss(items, values, half, p, work.spectrum);
        static if (which == Estimate.quantile)
            return ess;
        else
        {
            import std.math : ceil;
            import std.mathspecial : betaIncompleteInverse;
            if (!isFinite(ess))
                return double.nan;
            const a = 1 + p * ess;
            const b = 1 + (1 - p) * ess;
            const lo = betaIncompleteInverse(a, b, 0.1586553L);
            const hi = betaIncompleteInverse(a, b, 0.8413447L);
            if (!(0 <= lo && lo <= hi && hi <= 1))
                return double.nan;
            const i = max(size_t(1), cast(size_t)(lo * total)) - 1;
            const j = min(total, max(size_t(1), cast(size_t)ceil(hi * total))) - 1;
            selectAround(items, rank, i, j);
            // The order of tied signed zeros must not set the sign of the error.
            if (items[i].value == items[j].value)
                return 0;
            const width = items[j].value - items[i].value;
            return isFinite(width) ? width / 2 : items[j].value / 2 - items[i].value / 2;
        }
    }
    else static if (squared)
        return sdEstimate!(which == Estimate.sdError)(work.values[0 .. total], n,
            largest, retainedMax, work.spectrum);
    else
    {
        static if (which == Estimate.mcse)
        {
            auto full = work.values[0 .. total];
            // A discarded middle draw can dwarf the entire retained sample.
            // Scale the variance without overwriting the original ESS inputs.
            const exponent = scaleExponent(largest);
            const origin = binaryScale(full[0], -exponent);
            double mean = 0, ss = 0;
            foreach (i, v; full)
            {
                const centered = binaryScale(v, -exponent) - origin;
                const delta = centered - mean;
                mean += delta / (i + 1);
                ss += delta * (centered - mean);
            }
            if (n % 2)
            {
                next = 0;
                largest = 0;
                foreach (i, v; full)
                    if (i % n != half)
                    {
                        largest = max(largest, abs(v));
                        values[next++] = v;
                    }
            }
        }
        normalize(values, largest);
        const result = measure!effective(values, half, work.spectrum);
        static if (which == Estimate.mcse)
            return binaryScale(sqrt(ss / (total - 1) / result), exponent);
        else
            return result;
    }
}

private void addCompensated(ref double sum, ref double correction, double x)
    @safe pure nothrow @nogc
{
    const next = sum + x;
    correction += abs(sum) >= abs(x) ? (sum - next) + x : (x - next) + sum;
    sum = next;
}

// Opposite extremes can cancel at several scales, leaving a subnormal draw
// significant. Store signed base-2^32 digits in units of 2^-1074. The
// 2098 bits of the binary64 range plus 64 bits for the draw count
// fit in 68 digits.
package struct DrawSum
{
    private int[68] digits;

    void accumulate(double v, int shift = 0) @safe pure nothrow @nogc
    {
        if (!v)
            return;
        int e;
        const fraction = frexp(v, e);
        const bit = e + 1073 + shift;
        int i = bit / 32;
        double x = binaryScale(fraction, bit % 32 + 1);
        while (x != 0)
        {
            const part = cast(long)x;
            // Keep each digit signed so cancellation across adjacent
            // digits does not require subtracting two rounded totals.
            long carry = part;
            for (int j = i; carry; ++j)
            {
                const next = digits[j] + carry;
                digits[j] = cast(int)next;
                carry = (next - digits[j]) >> 32;
            }
            x = (x - part) * 0x1p32;
            --i;
        }
    }

    // Return the sum in units of 2^exponent.
    double scaled(ref int exponent) const @safe pure nothrow @nogc
    {
        foreach_reverse (i, digit; digits)
        {
            if (!digit)
                continue;
            const base = cast(int)i * 32 - 1074;
            exponent = max(exponent, base + 32);
            // The leading digit can have just one bit. Two more digits
            // cover the full significand even after cancellation.
            double total = 0;
            foreach (j; 0 .. 3)
                if (j <= i)
                    total += binaryScale(double(digits[i - j]), base - 32 * j - exponent);
            return total;
        }
        return 0;
    }
}

// Sum the discarded middles relative to the first draw, or compute the
// full residual sum of (x - first) + (x - other) before rounding.
private double offsetSum(bool residual)(const(double)[] full, size_t n,
    ref int exponent, double other = 0)
    @safe pure nothrow @nogc
{
    DrawSum sum;
    static if (residual)
    {
        // Sum 2*x - first - other. Skip both anchors and account for
        // their net multiplicities below. Shift in the accumulator so
        // neither doubling a draw nor multiplying an anchor can overflow.
        long firstWeight = -cast(long)full.length;
        long otherWeight = firstWeight;
        foreach (v; full)
        {
            if (v == full[0])
                firstWeight += 2;
            else if (v == other)
                otherWeight += 2;
            else
                sum.accumulate(v, 1);
        }
        void weighted(double v, long weight) @safe pure nothrow @nogc
        {
            for (int shift = 0; weight; ++shift, weight /= 2)
                if (weight & 1)
                    sum.accumulate(weight < 0 ? -v : v, shift);
        }
        weighted(full[0], firstWeight);
        weighted(other, otherWeight);
    }
    else
    {
        foreach (c; 0 .. full.length / n)
        {
            sum.accumulate(full[c * n + n / 2]);
            sum.accumulate(-full[0]);
        }
    }
    return sum.scaled(exponent);
}

// Squared deviations can nearly coincide only when retained draws lie
// near the first draw or its reflection about the pooled mean. Usually
// the first different observation rules this out. The tolerance selects
// arithmetic only; exact equality determines whether a trace is binary.
private double reflectionAnchor(const(double)[] full, size_t n, int exponent,
    double origin, double twiceMean, out bool binary) @safe pure nothrow @nogc
{
    double other = full[0];
    binary = true;
    // Switch when the subtraction risks losing ten or more bits.
    const tolerance = abs(twiceMean) * 0x1p-10;
    foreach (i, v; full)
    {
        if (v == full[0] || v == other || (n % 2 && i % n == n / 2))
            continue;
        const d = binaryScale(v, -exponent) - origin;
        if (abs(d - twiceMean) <= tolerance)
        {
            if (other == full[0])
                other = v;
            else
                binary = false;
        }
        else if (abs(d) <= tolerance)
            binary = false;
        else
            return full[0];
    }
    return other;
}

// The first draw is always retained. With d = x - first and m = mean(d),
// subtracting m^2 from every squared deviation leaves d * (d - 2*m).
// Scale the first factor using retained draws only. A discarded outlier
// can otherwise round every retained square to the same value.
private double sdEstimate(bool error)(double[] full, size_t n, double largest,
    double retainedMax, Spectrum fft)
    @safe pure nothrow @nogc
{
    if (constantSquares(full))
        return double.nan;
    const half = n / 2;
    const exponent = scaleExponent(largest);
    // Opposite discarded extremes can cancel. In that case even the
    // second factor needs the smaller scale of the retained draws.
    const retainedExponent = scaleExponent(retainedMax);
    int meanExponent = retainedExponent;
    double sum = n % 2 ? offsetSum!false(full, n, meanExponent) : 0;
    const origin = binaryScale(full[0], -meanExponent);
    double correction = 0;
    foreach (i, v; full)
    {
        if (n % 2 && i % n == half)
            continue;
        addCompensated(sum, correction, binaryScale(v, -meanExponent) - origin);
    }
    const mean = (sum + correction) / full.length;
    const first = binaryScale(full[0], -retainedExponent);
    bool binary;
    const other = reflectionAnchor(full, n, meanExponent, origin, 2 * mean, binary);
    double anchor = origin, residual = 2 * mean;
    static if (error)
    {
        const pooledOrigin = binaryScale(full[0], -exponent);
        const pooledMean = binaryScale(mean, meanExponent - exponent);
        double pooledAnchor = pooledOrigin, pooledResidual = 2 * pooledMean;
        double second = 0, offset = 0, scatter = 0;
    }
    if (other != full[0])
    {
        // (x - first) * (x - other - residual) is the same shifted
        // square, with residual = 2 * E[x] - first - other. Round only
        // after the large terms cancel, including discarded middles.
        int e = -1074;
        const residualSum = offsetSum!true(full, n, e, other);
        const scaled = residualSum / full.length;
        anchor = binaryScale(other, -meanExponent);
        residual = binaryScale(scaled, e - meanExponent);
        static if (error)
        {
            pooledAnchor = binaryScale(other, -exponent);
            pooledResidual = binaryScale(scaled, e - exponent);
        }
        // For two retained values, any nonzero gap gives the same ESS.
        // Its actual magnitude may be too small even for a subnormal.
        if (binary)
        {
            if (residualSum == 0)
                return double.nan;
            residual = 1;
        }
    }
    size_t kept;
    foreach (i, v; full)
    {
        static if (error)
        {
            // The population mean of the squares uses all draws. Compute
            // their scatter from the shifted squares without cancellation.
            const x = binaryScale(v, -exponent);
            const d = x - pooledOrigin;
            second += (d - pooledMean) ^^ 2;
            const shifted = d * (x - pooledAnchor - pooledResidual);
            const delta = shifted - offset;
            offset += delta / (i + 1);
            scatter += delta * (shifted - offset);
        }
        if (n % 2 && i % n == half)
            continue;
        const local = binaryScale(v, -retainedExponent) - first;
        const factor = binaryScale(v, -meanExponent) - anchor - residual;
        full[kept++] = local * factor;
    }
    const ess = measure!true(full[0 .. kept], half, fft);
    static if (error)
        return binaryScale(0.5 * sqrt(scatter / second / ess), exponent);
    else
        return ess;
}

// Leave ample headroom even for fourth moments and long traces.
private int scaleExponent(double largest) @safe pure nothrow @nogc
{
    if (largest == 0 || (largest >= 0x1p-150 && largest <= 0x1p150))
        return 0;
    int exponent;
    frexp(largest, exponent);
    return exponent;
}

package int normalize(double[] x, double largest) @safe pure nothrow @nogc
{
    const exponent = scaleExponent(largest);
    if (!exponent)
        return 0;
    foreach (ref v; x)
        v = binaryScale(v, -exponent);
    return exponent;
}

package double tailEss(const(Observation)[] items, double[] values, size_t half,
    Spectrum fft) @safe pure nothrow @nogc
{
    const lower = indicatorEss(items, values, half, .05, fft);
    if (isNaN(lower))
        return double.nan;
    const upper = indicatorEss(items, values, half, .95, fft);
    return isNaN(upper) ? double.nan : min(lower, upper);
}

private size_t indicatorRank(size_t count, double p) @safe pure nothrow @nogc
{
    // For an inclusive upper tail use the ceiling rank, for a lower tail
    // the floor. Comparing values preserves ties even at an integral rank.
    const q = QuantilePosition(count, p);
    return p > .5 ? q.upper : q.lower;
}

private double indicatorEss(const(Observation)[] items, double[] values, size_t half,
    double p, Spectrum fft) @safe pure nothrow @nogc
{
    const cutoff = items[indicatorRank(items.length, p)].value;
    foreach (item; items)
        if (item.index != size_t.max)
            values[item.index] = (p > 0.5 ? item.value >= cutoff : item.value <= cutoff) ? 1 : 0;
    return measure!true(values, half, fft);
}

private double score(size_t before, size_t count, size_t n) @safe pure nothrow @nogc
{
    // Reflect counts first to avoid subtracting a probability near one.
    const after = n - before - count;
    const p = (min(before, after) + count * 0.5L + 0.125L) / (n + 0.25L);
    const z = cast(double)normalDistributionInverse(p);
    return before > after ? -z : z;
}

@safe pure nothrow @nogc unittest
{
    // tests/normal.py, including probabilities well beyond practical draws.
    assert(normalDistributionInverse(0) == -real.infinity);
    assert(normalDistributionInverse(1) == real.infinity);
    assert(score(1, 2, 4) == 0);
    assert(score(0, 1, 4000) == -score(3999, 1, 4000));
    assert(abs(score(0, 1, 4000) + 3.6047276269633254) <= 4 * double.epsilon);
    static if (size_t.sizeof == 8)
        assert(abs(score(0, 1, 10UL ^^ 18) + 8.8101307273319) <= 16 * double.epsilon);
    real[4] p = [.125L, 1e-20L, 1e-300L, 0x1p-1074L];
    real[4] refZ = [-1.1503493803760081783L, -9.2623400897984075737L,
        -37.047096299361199237L, -38.467405617144346251L];
    foreach (i, prob; p)
        assert(abs(normalDistributionInverse(prob) / refZ[i] - 1) <= 4 * double.epsilon);
}

// Compare distances without rounding the midpoint of two adjacent doubles.
// For opposite sides, cancel half the central gap from both distances.
private int distanceOrder(double a, double b, double lo, double hi) @safe pure nothrow @nogc
{
    if (b <= lo)
        return a < b ? 1 : 0;
    if (a >= hi)
        return a < b ? -1 : 0;
    return compareWidths(a, lo, hi, b);
}

// Compare two intervals with finite, ordered endpoints.
package int compareWidths(double a, double b, double c, double d) @safe pure nothrow @nogc
{
    const left = b - a, right = d - c;
    if (left != right)
        return left < right ? -1 : 1;
    // If both widths overflow, all four endpoints are large enough to halve exactly.
    if (!isFinite(left))
        return compareWidths(a / 2, b / 2, c / 2, d / 2);
    // Equal rounded gaps can differ by the low part of the subtraction.
    const l = abs(b) >= abs(a) ? (b - left) - a : b - (left + a);
    const r = abs(d) >= abs(c) ? (d - right) - c : d - (right + c);
    return (l > r) - (l < r);
}

package void foldedScores(const(Observation)[] items, double[] values) @safe pure nothrow @nogc
{
    const lo = items[(items.length - 1) / 2].value;
    const hi = items[items.length / 2].value;
    size_t start = 0, end = items.length, remaining = values.length;
    while (start < end)
    {
        const a = items[start].value, b = items[end - 1].value;
        const order = distanceOrder(a, b, lo, hi);
        const oldStart = start, oldEnd = end;
        size_t count = 0;
        if (order >= 0)
            while (start < end && items[start].value == a)
                count += items[start++].index != size_t.max;
        if (order <= 0)
            while (end > start && items[end - 1].value == b)
                count += items[--end].index != size_t.max;
        if (!count)
            continue;
        remaining -= count;
        const z = score(remaining, count, values.length);
        foreach (item; items[oldStart .. start])
            if (item.index != size_t.max)
                values[item.index] = z;
        foreach (item; items[end .. oldEnd])
            if (item.index != size_t.max)
                values[item.index] = z;
    }
}

// Scatter scores back into split-chain order. Middle observations affect
// folding and thresholds but do not participate in average ranks.
package void normalScores(const(Observation)[] items, double[] values) @safe pure nothrow @nogc
{
    size_t before = 0;
    for (size_t i = 0; i < items.length;)
    {
        size_t end = i, count = 0;
        do
        {
            count += items[end].index != size_t.max;
            ++end;
        } while (end < items.length && items[end].value == items[i].value);
        if (count)
        {
            const z = score(before, count, values.length);
            foreach (item; items[i .. end])
                if (item.index != size_t.max)
                    values[item.index] = z;
            before += count;
        }
        i = end;
    }
}

// Average biased autocovariance over centered chains. Never cross a boundary.
private double autocovariance(const(double)[] x, size_t n, size_t lag) @safe pure nothrow @nogc
{
    double sum = 0;
    for (size_t start = 0; start < x.length; start += n)
        foreach (i; start .. start + n - lag)
            sum += x[i] * x[i + lag];
    return sum / x.length;
}

@safe pure nothrow @nogc unittest
{
    double[6] x = [-1, 0, 1, 1, -2, 1];
    assert(autocovariance(x[], 3, 0) == 8.0 / 6);
    assert(autocovariance(x[], 3, 1) == -4.0 / 6);
    assert(autocovariance(x[], 3, 2) == 0);
}

package double measure(bool effective)(double[] x, size_t n, Spectrum fft = Spectrum.init) @safe pure nothrow @nogc
{
    const m = x.length / n;
    const origin = x[0];
    double mean = 0, between = 0, squares = 0;
    foreach (c; 0 .. m)
    {
        auto chain = x[c * n .. (c + 1) * n];
        // Subtract a local origin so constant halves center to exact zero.
        const first = chain[0];
        double offset = 0;
        foreach (v; chain)
            offset += v - first;
        offset /= n;
        const center = (first - origin) + offset;
        const delta = center - mean;
        mean += delta / (c + 1);
        between += delta * (center - mean);
        foreach (ref v; chain)
        {
            const centered = (v - first) - offset;
            squares += centered * centered;
            static if (effective)
                v = centered;
        }
    }
    const ac0 = squares / x.length;
    const within = ac0 * n / (n - 1);
    const pooled = ac0 + between / (m - 1);
    if (!(pooled > 0))
        return double.nan;
    static if (!effective)
        return sqrt(pooled / within);
    else
    {
        // Stream Geyer's initial positive, monotone pairs. The final pair
        // contributes only its even lag, as in posterior's improved estimate.
        bool transformed;
        double rho(size_t lag)
        {
            const ac = transformed ? fft.lag(lag) : autocovariance(x, n, lag);
            return 1 - (within - ac) / pooled;
        }
        double even = 1, pair = 1 + rho(1);
        // For almost perfectly alternating traces the two correlations
        // cancel. Evaluate Q+C(1) as half the energy in adjacent sums
        // with zero endpoints. Only pay for this near the sign boundary.
        if (abs(pair) <= 16 * double.epsilon * x.length)
        {
            real energy = 0;
            for (size_t b = 0; b < x.length; b += n)
            {
                auto row = x[b .. b + n];
                energy += real(row[0]) ^^ 2 + real(row[$-1]) ^^ 2;
                foreach (i; 1 .. n)
                    energy += (real(row[i-1]) + row[i]) ^^ 2;
            }
            pair = double((energy / (2 * x.length) + 2 * between / (m - 1)
                - within / n) / pooled);
        }
        double sum = 0, previous = double.infinity;
        size_t t = 0;
        while (t + 5 < n && pair > 0)
        {
            previous = min(previous, pair);
            sum += previous;
            t += 2;
            if (t == 64 && n >= McmcWorkspace.minFftHalf && fft.fits(n))
            {
                fft.compute(x, n);
                transformed = true;
            }
            even = rho(t);
            pair = even + rho(t + 1);
            // A sign change alters truncation. Re-evaluate uncertain FFT
            // pairs with the same arithmetic as the direct path.
            if (transformed && abs(pair) <= 16 * double.epsilon * x.length)
            {
                even = 1 - (within - autocovariance(x, n, t)) / pooled;
                pair = even + (1 - (within - autocovariance(x, n, t + 1)) / pooled);
            }
        }
        // With no accepted pairs, posterior's 1:0 includes lag zero.
        const last = pair >= 0 || even > 0 ? even : 0;
        const tau = t == 0 ? 2.0 : -1 + 2 * sum + last;
        return x.length / max(tau, 1 / log10(double(x.length)));
    }
}

@safe unittest
{
    import std.range : evenChunks;
    import std.meta : AliasSeq;

    size_t finite;
    double worst = 0;

    // Reproduce with tests/reference.R. FFT rounding in R and
    // direct lag sums here can differ in their last few significant digits.
    void check(size_t n, int shift, int scale, double[6] expected, int mode = 0)
    {
        const(double)[][] series;
        auto raw = new double[4 * n];
        foreach (c; 0 .. 4)
        {
            auto chain = new double[n];
            foreach (i; 0 .. n)
            {
                double x = (i * i + 17 * i + 31 * c + i * c) % 101 - 50.0;
                if (c == 3)
                    x = scale * x + shift;
                if (mode == 1)
                    x = i % 2 + 1;
                if (mode == 2)
                    x = i + c + 1;
                if (mode == 3 && c == 0)
                    x = 1;
                if (mode == 4)
                    x = c + 1;
                raw[c * n + i] = chain[i] = x;
            }
            series ~= chain;
        }
        auto original = raw.dup;
        auto matrix = raw.evenChunks(4);
        auto work = McmcWorkspace(4 * n);
        static foreach (k, f; AliasSeq!(splitRhat, rhat, essBulk, essTail, essMean, mcseMean))
        {{
            const result = f(matrix, work);
            const contiguous = f(series);
            const target = expected[k];
            if (isFinite(target))
            {
                ++finite;
                worst = max(worst, abs(result - target) / max(1.0, abs(target)));
            }
            import std.conv : text;
            assert(result == contiguous || isNaN(result) && isNaN(contiguous),
                text(__traits(identifier, f), " layout mismatch, n=", n, " mode=", mode));
            assert(result == target || isNaN(result) && isNaN(target)
                || abs(result - target) <= 2e-12 * max(1.0, abs(target)) && isFinite(target),
                text(__traits(identifier, f), " n=", n, " shift=", shift, " scale=", scale,
                    " mode=", mode, " got ", result, " expected ", target));
        }}
        assert(raw == original);
        foreach (c, chain; series)
        {
            foreach (i, x; chain)
                assert(x == matrix[c][i]);
            assert(eBfmi(chain) == eBfmi(matrix[c]) || mode >= 3 && isNaN(eBfmi(chain)));
        }
    }

    check(101, 0, 1, [0.9934235185983353, 1.0002080571858742, 453.68452047026966,
        375.1652701573225, 478.3372324431282, 1.3190436309303275]);
    check(101, 80, 1, [1.640506111449429, 1.463350261278377, 8.579938672122557,
        61.08484282004648, 7.294453370150814, 16.90803057329474]);
    check(101, 0, 5, [0.9947233764266847, 1.344976027111911, 449.3088490940101,
        36.51532224037656, 421.7798295861014, 3.886506873485964]);
    check(100, 0, 1, [0.9950290439443105, 0.9997405571148219, 446.1502445231123,
        375.42606981891004, 471.8140681922791, 1.328568070254207]);
    check(7, 0, 1, [0.8754859433912712, 0.9291917480054962, 12, 12, 12, 8.49963039968309]);
    check(20, 0, 1, [0.9486832980505138, double.nan, 40, 40, 40, 0.079555728417573], 1);
    check(100, 0, 1, [2.085201963093924, 1.731041934511164, 6.51032572012619,
        61.95477352163358, 5.652796132631802, 12.16536256727608], 2);
    check(101, 0, 1, [0.9941631351571413, 1.495630551978109, 430.0578691145456,
        239.3061467672583, 455.6712656149743, 1.191220600337842], 3);
    check(20, 0, 1, [double.infinity, double.infinity, 6.666666666666667,
        6.666666666666667, 6.666666666666667, 0.4357446703305951], 4);
    assert(finite == 51 && worst <= 2e-12);
    version (PosteriorAudit)
    {
        import std.stdio : writefln;
        writefln("%s finite targets, worst scaled error %.17g", finite, worst);
    }
}

@safe pure unittest
{
    import std.meta : AliasSeq;

    double[][] empty;
    auto x = [1., 2, 4, 8, 2, 3, 1];
    auto constant = [2., 2, 2, 2, 2, 2];
    static foreach (f; AliasSeq!(splitRhat, rhat, essBulk, essTail, essMean, mcseMean))
    {{
        assert(isNaN(f(empty)));
        assert(isNaN(f([x, constant])));
        assert(isNaN(f([constant])));
        assert(isNaN(f([x[0 .. 3]])));
        foreach (bad; [double.nan, double.infinity, -double.infinity])
        {
            auto y = x.dup;
            y[3] = bad;
            assert(isNaN(f([y])));
            assert(isNaN(eBfmi(y)));
        }
    }}
    assert(isNaN(eBfmi(constant)) && isNaN(eBfmi(x[0 .. 1])));
    assert(isFinite(splitRhat([x[0 .. 4]])));
    assert(isNaN(essMean([x[0 .. 5]])));
    assert(isNaN(essMean([x], McmcWorkspace(1))));
}

@safe pure nothrow @nogc unittest
{
    import std.meta : AliasSeq;

    static foreach (f; AliasSeq!(splitRhat, rhat, essBulk, essTail, essMean, mcseMean))
    {{
        double[][] chains;
        McmcWorkspace work;
        assert(isNaN(f(chains, work)));
    }}
}

@safe pure unittest
{
    auto x = new double[][](4, 100);
    foreach (c, row; x)
        foreach (i, ref v; row)
            v = (i * i + 17 * i + 31 * c + i * c) % 101 - 50.0;
    auto w = McmcWorkspace(400);
    assert(abs(essSd(x, w) - 290.74000744990923) < 1e-10);
    assert(abs(mcseSd(x, w) - 0.745160622648769) < 1e-13);
    assert(abs(essQuantile(x, .25, w) - 519.4781904512382) < 1e-10);
    assert(abs(essQuantile(x, .95, w) - 375.42606981891) < 1e-10);
    assert(abs(essLocal(x, .25, .5, w) - 359.64559140578802) < 1e-10);
    foreach (p; [.05, .25, .5, .95])
        assert(mcseQuantile(x, p, w) == (p == .05 || p == .95 ? 1.5 : 2.5));
    // The odd-length R fixture centers before discarding middle draws.
    foreach (c, ref row; x)
        row ~= (100 * 100 + 17 * 100 + 31 * c + 100 * c) % 101 - 50.0;
    assert(abs(essSd(x) - 291.0462479003459) < 1e-10);
    assert(abs(essLocal(x, .05, .95) - 266.18712609770802) < 1e-10);
    assert(abs(mcseSd(x) - 0.7432653738990196) < 1e-13);
    assert(isNaN(essQuantile(x, 0)));
    assert(isNaN(mcseQuantile(x, double.nan)));
    auto y = new double[][](4, 2048);
    foreach (c, row; y)
        foreach (i, ref v; row)
            v = i + c + 2;
    auto fast = McmcWorkspace(8192, 2048);
    assert(abs(essBulk(y, fast) - 6.09200028039402) < 1e-11);
    assert(abs(essMean(y, fast) - essMean(y)) < 1e-11);
    assert(abs(essSd(y, fast) - essSd(y)) < 1e-10);
    assert(abs(mcseSd(y, fast) - mcseSd(y)) < 1e-10);
    foreach (factor; [1e200, 1e-200])
    {
        auto scaled = [[1., 2, 4, 5, 3, 7, 6]];
        auto base = mcseMean(scaled);
        const sdEss = essSd(scaled);
        const sdError = mcseSd(scaled);
        scaled[0][] *= factor;
        assert(abs(mcseMean(scaled) / factor - base) < 1e-13);
        assert(abs(essSd(scaled) - sdEss) < 1e-12);
        assert(abs(mcseSd(scaled) / factor - sdError) < 1e-13);
    }
}

@safe pure unittest
{
    // A direct-only implementation would also pass the numerical comparisons
    // below. Check that a persistent chain actually populates the FFT buffer.
    auto row = new double[1024];
    foreach (i, ref v; row)
        v = i;
    auto chains = [row];
    auto fast = McmcWorkspace(row.length, row.length);
    auto small = McmcWorkspace(row.length, 1023);
    assert(!small.spectrum.fits(1));
    auto odd = McmcWorkspace(2049, 2049);
    assert(odd.spectrum.fits(1024) && !odd.spectrum.fits(1025));
    enum lag = 64;

    // A short split leaves the freshly allocated buffer untouched.
    assert(isFinite(essMean([row[0 .. 1022]], fast)));
    assert(isNaN(fast.spectrum.lag(lag)));
    const direct = essMean(chains, small);
    assert(direct == essMean(chains));

    const accelerated = essMean(chains, fast);
    assert(abs(accelerated - direct) < 1e-11);
    // essMean leaves the centered split traces in the numerical workspace.
    const expected = autocovariance(fast.values, row.length / 2, lag);
    assert(abs(fast.spectrum.lag(lag) - expected) < 1e-12 * abs(expected));
}

@safe pure unittest
{
    // Reuse padded FFT storage across different split lengths and chain counts.
    static double[9] estimates(const double[][] x, McmcWorkspace work)
        @safe pure nothrow @nogc
    {
        return [essBulk(x, work), essTail(x, work), essQuantile(x, .25, work),
            essMean(x, work), essSd(x, work), mcseQuantile(x, .25, work),
            mcseMean(x, work), mcseSd(x, work), essLocal(x, .25, .5, work)];
    }

    auto fast = McmcWorkspace(3 * 1027, 1027);
    auto direct = McmcWorkspace(3 * 1027);
    auto small = McmcWorkspace(3 * 1027, 1025);
    foreach (n; [1027, 1024])
    {
        auto x = new double[][](3, n);
        foreach (c, row; x)
            foreach (i, ref v; row)
                v = i + c * 17;
        foreach (m; [3, 1])
        {
            auto chains = x[0 .. m];
            const expected = estimates(chains, direct);
            if (n == 1027)
            {
                assert(estimates(chains, small) == expected);
                assert(isNaN(small.spectrum.lag(64)));
            }
            const actual = estimates(chains, fast);
            foreach (i, value; expected)
                assert(abs(actual[i] - value) <= 2e-11 * max(1.0, abs(value)));
        }
        foreach (c, row; x)
            foreach (i, v; row)
                assert(v == i + c * 17);
    }
}

@safe pure unittest
{
    // Shifted ramps give a long positive sequence and discrete order statistics.
    auto x = new double[][](4, 100);
    foreach (c, row; x)
        foreach (i, ref v; row)
            v = i + c + 1;
    assert(abs(essSd(x) - 24.656171508789335) < 1e-11);
    assert(abs(mcseSd(x) - 2.6071902924949995) < 1e-12);
    assert(abs(essQuantile(x, .5) - 4.504299375368813) < 1e-12);
    assert(mcseQuantile(x, .5) == 20);
    assert(mcseQuantile(x, .25) == 11);
    assert(mcseQuantile(x, .95) == 3.5);
}
