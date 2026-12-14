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

The estimators follow R posterior 1.5.0. Autocovariances are evaluated
directly through the last required pair of lags, with quadratic worst-case
time per chain. See $(LINK2 https://doi.org/10.1214/20-BA1221, Vehtari et al.).

License: $(HTTP www.apache.org/licenses/LICENSE-2.0, Apache-2.0)
Copyright: 2026 Mir Stat Authors.
+/
module posterior.diagnostics;

import std.math : abs, isFinite, isNaN, sqrt, log10;
import std.algorithm : min, max, sort;
import std.mathspecial : normalDistributionInverse;

private struct Observation
{
    double value;
    size_t index;
}

/++ Reusable storage for one parameter. Copies share storage, so use one
workspace per concurrent call. The payload is 24 bytes per draw on 64-bit
targets. No references to the caller's chains are retained. +/
struct McmcWorkspace
{
    private double[] values;
    private Observation[] ordered;

    /++
    Params:
        draws = Capacity in observations across all chains, including odd middle draws.
    Returns: A workspace with two GC-allocated buffers for up to draws observations.
    +/
    this(size_t draws) @safe pure nothrow
    {
        values = new double[draws];
        ordered = new Observation[draws];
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
    import std.math : frexp, ldexp;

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
    const origin = ldexp(double(energy[0]), -exponent);
    double mean = 0, ss = 0, differences = 0, previous = 0;
    foreach (i; 1 .. energy.length)
    {
        const x = ldexp(double(energy[i]), -exponent) - origin;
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

private enum isChains(T) = __traits(compiles, (T x) {
    size_t m = x.length;
    size_t n = x[0].length;
    double y = x[0][0];
});

private enum Estimate { split, modern, bulk, tail, mean, mcse }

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
Returns: The smaller split ESS of indicators for draws at or below the 5th and 95th
    percentiles as a double, or NaN for invalid input as described in the module.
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

private double estimate(Estimate which, Chains, Work)(Chains chains, Work supplied)
{
    enum ranked = which == Estimate.modern || which == Estimate.bulk;
    enum ordered = ranked || which == Estimate.tail;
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
    static if (which == Estimate.mcse)
    {
        double mean = 0, ss = 0;
        const double origin = chains[0][0];
    }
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
            static if (which == Estimate.mcse)
            {
                const delta = (x - origin) - mean;
                mean += delta / (c * n + i + 1);
                ss += delta * ((x - origin) - mean);
            }
            if (!skip)
            {
                static if (!ordered)
                    values[next] = x;
                ++next;
            }
        }
    }

    static if (ordered)
        sort!"a.value < b.value"(items);
    static if (ranked)
    {
        normalScores(items, values);
        const bulk = measure!effective(values, half);
        static if (which == Estimate.bulk)
            return bulk;
        else
        {
            const median = quantile7(items, 0.5);
            foreach (ref item; items)
                item.value = abs(item.value - median);
            sort!"a.value < b.value"(items);
            normalScores(items, values);
            const folded = measure!false(values, half);
            return isNaN(bulk) || isNaN(folded) ? double.nan : max(bulk, folded);
        }
    }
    else static if (which == Estimate.tail)
    {
        double result = double.infinity;
        foreach (p; [0.05, 0.95])
        {
            const cutoff = quantile7(items, p);
            foreach (item; items)
                if (item.index != size_t.max)
                    values[item.index] = item.value <= cutoff ? 1 : 0;
            const ess = measure!true(values, half);
            if (isNaN(ess))
                return double.nan;
            result = min(ess, result);
        }
        return result;
    }
    else static if (which == Estimate.mcse)
        return sqrt(ss / (total - 1) / measure!true(values, half));
    else
        return measure!effective(values, half);
}

private double quantile7(const(Observation)[] items, double p) @safe pure nothrow @nogc
{
    const h = p * (items.length - 1);
    const i = cast(size_t)h;
    if (items[i].value == items[i + 1].value)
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


// Scatter scores back into split-chain order. Middle observations affect
// folding and thresholds but do not participate in average ranks.
private void normalScores(const(Observation)[] items, double[] values) @safe pure nothrow @nogc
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

private double measure(bool effective)(double[] x, size_t n) @safe pure nothrow @nogc
{
    const m = x.length / n;
    const origin = x[0];
    double mean = 0, between = 0;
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
            v = (v - first) - offset;
    }
    const ac0 = autocovariance(x, n, 0);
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
        double rho(size_t lag)
        {
            return 1 - (within - autocovariance(x, n, lag)) / pooled;
        }
        double even = 1, pair = 1 + rho(1);
        double sum = 0, previous = double.infinity;
        size_t t = 0;
        while (t + 5 < n && pair > 0)
        {
            previous = min(previous, pair);
            sum += previous;
            t += 2;
            even = rho(t);
            pair = even + rho(t + 1);
        }
        // With no accepted pairs, posterior's 1:0 includes lag zero.
        const last = pair >= 0 || even > 0 ? even : 0;
        const tau = t == 0 ? 2.0 : -1 + 2 * sum + last;
        return x.length / max(tau, 1 / log10(double(x.length)));
    }
}

@safe pure unittest
{
    import std.range : evenChunks;
    import std.meta : AliasSeq;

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
            assert(result == contiguous || isNaN(result) && isNaN(contiguous));
            assert(result == target || isNaN(result) && isNaN(target)
                || abs(result - target) <= 2e-12 * max(1.0, abs(target)) && isFinite(target));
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
        365.5924427428739, 471.8140681922791, 1.328568070254207]);
    check(7, 0, 1, [0.8754859433912712, 0.9291917480054962, 12, 12, 12, 8.49963039968309]);
    check(20, 0, 1, [0.9486832980505138, double.nan, 40, double.nan, 40, 0.079555728417573], 1);
    check(100, 0, 1, [2.085201963093924, 1.731041934511164, 6.51032572012619,
        61.95477352163358, 5.652796132631802, 12.16536256727608], 2);
    check(101, 0, 1, [0.9941631351571413, 1.495630551978109, 430.0578691145456,
        253.2324875480052, 455.6712656149743, 1.191220600337842], 3);
    check(20, 0, 1, [double.infinity, double.infinity, 6.666666666666667,
        double.nan, 6.666666666666667, 0.4357446703305951], 4);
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
