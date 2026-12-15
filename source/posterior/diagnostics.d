/++
Markov chain Monte Carlo diagnostics for one scalar quantity.

Pass a chain-by-iteration Mir matrix or an indexable collection of equal-length
indexable series. Exclude warmup first. Chains may have separate backing stores
and either dimension may be strided. Inputs are borrowed for the call and
never reordered. Values are converted to double.

Each chain splits into two equal halves, dropping the middle observation
when the length is odd. The folding median, tail cutoffs and pooled standard
deviation use all draws. A single chain is allowed. Empty, ragged, nonfinite
or too short inputs return double.nan, including a nonfinite middle draw.
A constant pooled series (including a constant required transformation)
gives NaN. Distinct constant halves with zero within-chain variance give
infinite R-hat. Individual constant halves are allowed.

The estimators follow R posterior 1.8.1. Direct lag sums take quadratic worst-case time
per chain. Optional workspace FFT buffers accelerate persistent chains. See $(LINK2 https://doi.org/10.1214/20-BA1221, Vehtari et al.).

License: $(LINK2 https://www.apache.org/licenses/LICENSE-2.0, Apache-2.0)
Copyright: 2026 Mir Stat Authors.
+/
module posterior.diagnostics;

import posterior.internal.spectrum : Spectrum;
import std.math : abs, isFinite, isNaN, sqrt, log10, frexp;
import std.algorithm : min, max, sort;
import std.mathspecial : normalDistributionInverse;

// On Windows LDC 1.43, ldexp(0.0, 997) can produce a nonzero result.
// Preserve exact cancellation and signed zeros when changing units.
package double binaryScale(double x, int exponent) @safe pure nothrow @nogc
{
    import std.math : ldexp;
    return x == 0 || !exponent ? x : ldexp(x, exponent);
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
    package Spectrum spectrum;
    package double[] values;
    package Observation[] ordered;

    /++
    Params:
        draws = Capacity in observations across all chains, including odd middle draws.
        fftIterations = Optional maximum iterations per chain for FFT acceleration,
            at most draws. Zero (default) keeps direct summation.
    Returns: GC storage for draws observations and optional reusable FFT buffers.
    +/
    this(size_t draws, size_t fftIterations = 0) @safe pure nothrow
    {
        values = new double[draws];
        ordered = new Observation[draws];
        if (fftIterations && fftIterations <= draws)
            spectrum = Spectrum(fftIterations);
    }
}

/++
Compute the energy Bayesian fraction of missing information for one chain.
Params:
    Series = Indexable one-dimensional array or view with a length.
    energy = Post-warmup energies in iteration order.
Returns: Mean squared successive difference divided by sample variance as a
    double, or NaN for fewer than two values, constant or nonfinite energy.
    No scratch storage is needed.
+/
double eBfmi(Series)(Series energy)
    if (__traits(compiles, double(energy[0])) && __traits(compiles, energy.length))
{
    if (energy.length < 2)
        return double.nan;

    // A common binary scale cancels in the ratio and keeps squares in range.
    double largest = 0;
    foreach (i; 0 .. energy.length)
    {
        const double x = energy[i];
        if (!isFinite(x))
            return double.nan;
        largest = max(largest, abs(x));
    }
    if (!largest)
        return double.nan;
    int exponent;
    frexp(largest, exponent);
    const origin = binaryScale(double(energy[0]), -exponent);
    double mean = 0, ss = 0, differences = 0, previous = 0;
    foreach (i; 1 .. energy.length)
    {
        const x = binaryScale(double(energy[i]), -exponent) - origin;
        differences += (x - previous) ^^ 2;
        const delta = x - mean;
        mean += delta / (i + 1);
        ss += delta * (x - mean);
        previous = x;
    }
    return ss > 0 ? differences / ss : double.nan;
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

package enum isChains(T) = __traits(compiles, (T x) {
    size_t m = x.length;
    size_t n = x[0].length;
    double y = x[0][0];
});

private enum Estimate { split, modern, bulk, tail, mean, mcse, quantile, quantileError, sd, sdError }

/++
Compute classical split R-hat.
Params:
    Chains = Chain-by-iteration matrix or collection of indexable series.
    chains = One or more equal-length chains with at least 4 draws each.
    Work = McmcWorkspace or typeof(null) by default.
    work = Workspace for all draws. Null allocates temporary GC storage.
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
    Chains = Chain-by-iteration matrix or collection of indexable series.
    chains = One or more equal-length chains with at least 4 draws each.
    Work = McmcWorkspace or typeof(null) by default.
    work = Workspace for all draws. Null allocates temporary GC storage.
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
Estimate bulk effective sample size using pooled average ranks and normal scores.
Params:
    Chains = Chain-by-iteration matrix or collection of indexable series.
    chains = One or more equal-length chains with at least 6 draws each.
    Work = McmcWorkspace or typeof(null) by default.
    work = Workspace for all draws. Null allocates temporary GC storage.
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
    Chains = Chain-by-iteration matrix or collection of indexable series.
    chains = One or more equal-length chains with at least 6 draws each.
    Work = McmcWorkspace or typeof(null) by default.
    work = Workspace for all draws. Null allocates temporary GC storage.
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
    Chains = Chain-by-iteration matrix or collection of indexable series.
    chains = One or more equal-length chains with at least 6 draws each.
    Work = McmcWorkspace or typeof(null) by default.
    work = Workspace for all draws. Null allocates temporary GC storage.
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
    Chains = Chain-by-iteration matrix or collection of indexable series.
    chains = One or more equal-length chains with at least 6 draws each.
    Work = McmcWorkspace or typeof(null) by default.
    work = Workspace for all draws. Null allocates temporary GC storage.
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

/++
Estimate split ESS of the inclusive indicator at a pooled type 7 quantile.
Count draws at or below the cutoff through the median and at or above
the cutoff for probabilities greater than 0.5.
Params:
    Chains = Indexable collection of indexable series.
    chains = Borrowed equal-length post-warmup chains, at least six draws each.
    p = Probability strictly between zero and one.
    Work = McmcWorkspace or typeof(null) by default.
    work = Scratch for all observations. Null allocates temporary GC storage.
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
Estimate quantile MCSE by the posterior beta order-statistic method
using the same inclusive indicators as essQuantile.
Params:
    Chains = Indexable collection of indexable series.
    chains = Borrowed equal-length post-warmup chains, at least six draws each.
    p = Probability strictly between zero and one.
    Work = McmcWorkspace or typeof(null) by default.
    work = Scratch for all observations. Null allocates temporary GC storage.
Returns: Half the difference of the bounding order statistics as a double,
    or NaN on invalid input, insufficient space or a constant transformation.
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

/++
Estimate ESS of squared deviations from the full pooled mean.
Params:
    Chains = Indexable collection of indexable series.
    chains = Borrowed equal-length post-warmup chains, at least six draws each.
    Work = McmcWorkspace or typeof(null) by default.
    work = Scratch for all observations. Null allocates temporary GC storage.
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
Use the first-order delta method with ESS of squared deviations.
Params:
    Chains = Indexable collection of indexable series.
    chains = Borrowed equal-length post-warmup chains, at least six draws each.
    Work = McmcWorkspace or typeof(null) by default.
    work = Scratch for all observations. Null allocates temporary GC storage.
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

private double estimate(Estimate which, Chains, Work)(Chains chains, Work supplied,
    double p = 0)
{
    enum ranked = which == Estimate.modern || which == Estimate.bulk;
    enum quant = which == Estimate.quantile || which == Estimate.quantileError;
    enum squared = which == Estimate.sd || which == Estimate.sdError;
    enum ordered = ranked || which == Estimate.tail || quant;
    static if (quant)
        if (!(p > 0 && p < 1))
            return double.nan;
    enum effective = which != Estimate.split && which != Estimate.modern;
    const m = chains.length;
    if (!m)
        return double.nan;
    const n = chains[0].length;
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
    static if (!ordered)
        double largest = 0;
    foreach (c; 0 .. m)
    {
        auto chain = chains[c];
        if (chain.length != n)
            return double.nan;
        foreach (i; 0 .. n)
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

    static if (ordered)
        sort!"a.value < b.value"(items);
    static if (ranked)
    {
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
        return tailEss(items, values, half, work.spectrum);
    else static if (quant)
    {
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
            const width = items[j].value - items[i].value;
            return isFinite(width) ? width / 2 : items[j].value / 2 - items[i].value / 2;
        }
    }
    else
    {
        static if (which == Estimate.mcse || squared)
            auto full = work.values[0 .. total];
        else
            auto full = values;
        static if (squared)
            if (constantSquares(full))
                return double.nan;
        const exponent = normalize(full, largest);
        static if (which == Estimate.mcse)
        {
            const origin = full[0];
            double mean = 0, ss = 0;
            foreach (i, v; full)
            {
                const delta = (v - origin) - mean;
                mean += delta / (i + 1);
                ss += delta * ((v - origin) - mean);
            }
        }
        else static if (squared)
        {
            const origin = full[0];
            double sum = 0, correction = 0;
            foreach (v; full)
            {
                const x = v - origin;
                const nextSum = sum + x;
                correction += abs(sum) >= abs(x) ? (sum - nextSum) + x : (x - nextSum) + sum;
                sum = nextSum;
            }
            const mean = (sum + correction) / total;
            // Shift the squared values too, preserving small differences
            // when the deviations are nearly equal in magnitude.
            const first = mean ^^ 2;
            double offset = 0, scatter = 0;
            foreach (i, ref v; full)
            {
                v = ((v - origin) - mean) ^^ 2;
                const delta = (v - first) - offset;
                offset += delta / (i + 1);
                scatter += delta * ((v - first) - offset);
            }
            const variance = first + offset;
        }
        if ((which == Estimate.mcse || squared) && n % 2)
        {
            next = 0;
            foreach (i, v; full)
                if (i % n != half)
                    values[next++] = v;
        }
        const result = measure!effective(values, half, work.spectrum);
        static if (which == Estimate.mcse)
            return binaryScale(sqrt(ss / (total - 1) / result), exponent);
        else static if (which == Estimate.sdError)
            return binaryScale(0.5 * sqrt(scatter / total / variance / result), exponent);
        else
            return result;
    }
}

// Leave ample headroom even for fourth moments and long traces.
package int normalize(double[] x, double largest) @safe pure nothrow @nogc
{
    if (largest == 0 || (largest >= 0x1p-150 && largest <= 0x1p150))
        return 0;
    int exponent;
    frexp(largest, exponent);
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

private double indicatorEss(const(Observation)[] items, double[] values, size_t half,
    double p, Spectrum fft) @safe pure nothrow @nogc
{
    const cutoff = quantile7(items, p);
    foreach (item; items)
        if (item.index != size_t.max)
            values[item.index] = (p > 0.5 ? item.value >= cutoff : item.value <= cutoff) ? 1 : 0;
    return measure!true(values, half, fft);
}

package double quantile7(const(Observation)[] items, double p) @safe pure nothrow @nogc
{
    const h = p * (items.length - 1);
    const i = cast(size_t)h;
    if (i == items.length - 1 || items[i].value == items[i + 1].value)
        return items[i].value;
    const f = h - i;
    return (1 - f) * items[i].value + f * items[i + 1].value;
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
    const left = lo - a, right = b - hi;
    if (left != right)
        return left < right ? -1 : 1;
    // Equal rounded gaps can differ by the low part of the subtraction.
    const l = abs(lo) >= abs(a) ? (lo - left) - a : lo - (left + a);
    const r = abs(b) >= abs(hi) ? (b - right) - hi : b - (right + hi);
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
            if (t == 64 && n >= 512 && fft.fits(n))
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
    foreach (p; [.05, .25, .5, .95])
        assert(mcseQuantile(x, p, w) == (p == .05 || p == .95 ? 1.5 : 2.5));
    // The odd-length R fixture centers before discarding middle draws.
    foreach (c, ref row; x)
        row ~= (100 * 100 + 17 * 100 + 31 * c + 100 * c) % 101 - 50.0;
    assert(abs(essSd(x) - 291.0462479003459) < 1e-10);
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
