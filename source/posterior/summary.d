/++
Summarize one quantity or a collection of posterior draws.
Choose statistics at compile time with `Statistic` flags. Supply finite,
equal-length chains. Reuse a workspace across successive calls and give
concurrent calls separate storage.

$(H2 Choosing a summary)
$(TABLE
    $(TR $(TH Input) $(TH Call) $(TH Output))
    $(TR $(TD One scalar across chains)
        $(TD $(LINK2 #summarizeDraws,`summarizeDraws`))
        $(TD One Summary plus optional quantiles in a caller buffer))
    $(TR $(TD Named draws or a selection)
        $(TD $(LINK2 #summarizeDraws.2,`summarizeDraws`))
        $(TD An allocated array in selection order))
    $(TR $(TD A batch of scalar matrices)
        $(TD $(LINK2 #summarizeParameters,`summarizeParameters`))
        $(TD One Summary per parameter in caller storage))
)

Use $(LINK2 #Statistic,`Statistic`) to request only the fields you need.
Unrequested fields in $(LINK2 #Summary,`Summary`) remain NaN.
For a single interval or diagnostic, call the estimator directly in
`posterior.interval` or `posterior.diagnostics`.
+/
module posterior.summary;

import posterior.diagnostics;
import posterior.internal.quantile : QuantilePosition;
import posterior.collection : DrawCollection;
import std.traits : isInstanceOf;

import posterior.result : Draws;
import std.traits : Unqual;

private enum isCollection(C) = isInstanceOf!(DrawCollection, C) || is(Unqual!C == Draws);
import posterior.draws : drawCount, isChains;
import std.math : abs, frexp, isFinite, isNaN, sqrt;
import std.algorithm : min, max, sort;

/// Combine flags with bitwise OR. Moments alone need no workspace.
enum Statistic : uint
{
    moments = 1, /// Pooled mean and sample standard deviation.
    median = 2, /// Pooled type 7 median.
    convergence = 4, /// Rank-normalized split R-hat with folding.
    bulk = 8, /// Bulk ESS.
    tail = 16, /// Tail ESS with inclusive lower and upper indicators.
    error = 32, /// Monte Carlo standard error of the mean.
    mad = 64, /// Median absolute deviation about the pooled median, scaled by 1.4826.
    all = 127 /// Default combination.
}

private enum orderedStats = Statistic.median | Statistic.mad | Statistic.convergence |
    Statistic.bulk | Statistic.tail;
private enum valueStats = Statistic.convergence | Statistic.bulk | Statistic.tail | Statistic.error;

// Allocate only the buffers used by this selection. Keep the moments-only
// path allocation-free even when no workspace was supplied.
private McmcWorkspace summaryWorkspace(uint stats, bool allowQuantiles = false)(
    size_t count, bool quantiles = false)
{
    McmcWorkspace work;
    static if ((stats & orderedStats) || allowQuantiles)
        if ((stats & orderedStats) || quantiles)
            work.ordered = new Observation[count];
    static if (stats & valueStats)
        work.values = new double[count];
    return work;
}

private bool fitsSummary(uint stats)(McmcWorkspace work, size_t count,
    bool quantiles = false) @safe pure nothrow @nogc
{
    return (!((stats & orderedStats) || quantiles) || work.ordered.length >= count) &&
        (!(stats & valueStats) || work.values.length >= count);
}

/// Unrequested or undefined statistics remain NaN.
struct Summary
{
    double mean; /// Pooled arithmetic mean.
    double sd; /// Sample standard deviation.
    double median; /// Pooled median.
    double rhat; /// Folded rank-normalized split R-hat.
    double bulk; /// Bulk effective sample size.
    double tail; /// Tail effective sample size.
    double mcse; /// Monte Carlo standard error of the mean.
    double mad; /// 1.4826 times the median absolute deviation, zero for a single draw.
}

private double quantile7(const(Observation)[] items, double p) @safe pure nothrow @nogc
{
    const q = QuantilePosition(items.length, p);
    return q.interpolate(items[q.lower].value, items[q.upper].value);
}

// The distances on either side of the median are sorted from the center
// outwards. For even counts subtract the common half-gap before comparing
// them, so rounding the midpoint cannot change the distances.
private double scaledMad(const(Observation)[] items) @safe pure nothrow @nogc
{
    enum scale = 1.4826;
    const n = items.length, k = n / 2;
    if (!k)
        return 0;
    const lo = items[(n - 1) / 2].value, hi = items[k].value;

    // For odd n, set aside the central zero. Find the k smallest remaining
    // distances, taking k-i from the left and i from the right.
    size_t first = 0, last = k;
    while (first < last)
    {
        const i = first + (last - first) / 2;
        if (lo - items[i].value > items[n - k + i].value - hi)
            first = i + 1;
        else
            last = i;
    }
    const i = first, j = n - k + i;
    const lower = max(i < k ? lo - items[i].value : 0.0,
                       i > 0 ? items[j - 1].value - hi : 0.0);
    if (n % 2)
        return scale * lower;

    const upper = min(i > 0 ? lo - items[i - 1].value : double.infinity,
                       i < k ? items[j].value - hi : double.infinity);
    const sum = (hi - lo) + lower + upper;
    if (isFinite(sum))
        return (scale / 2) * sum;
    // The sum can overflow even when the scaled average is representable.
    return scale * ((hi / 2 - lo / 2) + lower / 2 + upper / 2);
}

// Use compensated summation for the mean and shifted Welford for
// variance. Adjust units only for extreme inputs, even when real == double.
private struct Moments
{
    double origin = 0, offset = 0, ss = 0, sum = 0, correction = 0;
    int exponent;
    bool started;

    void add(double v, size_t count) @safe pure nothrow @nogc
    {
        if (v && (!started || abs(v) > 0x1p400 || exponent < 0))
        {
            int e;
            frexp(abs(v), e);
            if (e > 400 || e < -400)
            {
                if (!started)
                    exponent = e;
                else if (e > exponent)
                    rescale(e);
            }
            else if (exponent < 0)
                rescale(0);
            started = true;
        }
        const x = exponent ? binaryScale(v, -exponent) : v;
        const next = sum + x;
        correction += abs(sum) >= abs(x) ? (sum - next) + x : (x - next) + sum;
        sum = next;
        if (count == 1)
            origin = x;
        const delta = (x - origin) - offset;
        offset += delta / count;
        ss += delta * ((x - origin) - offset);
    }

    private void rescale(int e) @safe pure nothrow @nogc
    {
        const shift = exponent - e;
        sum = binaryScale(sum, shift);
        correction = binaryScale(correction, shift);
        origin = binaryScale(origin, shift);
        offset = binaryScale(offset, shift);
        ss = binaryScale(ss, 2 * shift);
        exponent = e;
    }
}

/++
Summarize one scalar quantity and optionally compute quantiles in the same call.

Params:
    stats = Bitwise combination of Statistic flags, all by default.
    C = An array or view indexed by chain, then by iteration.
    Work = McmcWorkspace or typeof(null) by default.
    chains = One or more equal-length chains in iteration order. The estimator
        may read the same draw twice to recover precision after cancellation.
    work = Scratch for all observations. Null allocates as needed.
    P = Probability array type or typeof(null) by default.
    probs = Optional type 7 probabilities in [0,1].
    output = Disjoint caller storage of equal length, filled in probability
        order. An invalid probability yields NaN at its own position.
Returns: Summary in double precision. Invalid shape, nonfinite observations,
    insufficient workspace or mismatched output length give an all-NaN
    summary and fill output with NaNs. Short chains still yield descriptive
    statistics. The sample standard deviation is undefined for a single observation.
+/
Summary summarizeDraws(uint stats = Statistic.all, C, Work = typeof(null), P = typeof(null))(
    C chains, Work work = Work.init, P probs = P.init, double[] output = null)
    if (isChains!C && (is(Work == McmcWorkspace) || is(Work == typeof(null))))
{
    const(double)[] levels = probs;
    output[] = double.nan;
    const total = drawCount(chains);
    if (!total || levels.length != output.length)
        return Summary.init;
    Summary result;
    static if (stats == Statistic.error)
        if (!levels.length)
        {
            result.mcse = mcseMean(chains, work);
            return result;
        }
    const n = chains[0].length;
    const half = n / 2;
    enum ranks = stats & (Statistic.convergence | Statistic.bulk);
    const needOrder = (stats & orderedStats) || levels.length;
    static if (is(Work == typeof(null)))
        auto w = summaryWorkspace!(stats, !is(P == typeof(null)))(total, levels.length != 0);
    else
    {
        auto w = work;
        if (!fitsSummary!stats(w, total, levels.length != 0))
            return Summary.init;
    }
    size_t retained = 0;
    static if (stats & Statistic.moments)
        Moments moments;
    foreach (c; 0 .. chains.length)
    {
        auto row = chains[c];
        foreach (i; 0 .. n)
        {
            const double v = row[i];
            if (!isFinite(v))
                return Summary.init;
            const k = size_t(c) * n + i;
            static if (stats & Statistic.moments)
                moments.add(v, k + 1);
            if (needOrder)
            {
                const skip = n % 2 && i == half;
                w.ordered[k] = Observation(v, skip ? size_t.max : retained++);
            }
        }
    }
    static if (stats & Statistic.moments)
    {
        const sum = moments.sum + moments.correction;
        if (moments.ss == 0)
            result.mean = binaryScale(moments.origin, moments.exponent);
        else if (moments.exponent > 0 && abs(sum) <= double.epsilon * total)
        {
            // Scaling large draws down can erase a small residual before
            // compensation. Revisit the original values only when the
            // scaled mean is within one epsilon of zero.
            DrawSum exact;
            foreach (c; 0 .. chains.length)
            {
                auto row = chains[c];
                foreach (i; 0 .. row.length)
                    exact.accumulate(row[i]);
            }
            int exponent = -1074;
            const scaled = exact.scaled(exponent);
            result.mean = binaryScale(scaled / total, exponent);
        }
        else
            result.mean = binaryScale(sum / total, moments.exponent);
        if (total > 1)
            result.sd = binaryScale(sqrt(moments.ss / (total - 1)), moments.exponent);
    }
    if (needOrder)
    {
        auto items = w.ordered[0 .. total];
        sort!"a.value < b.value"(items);
        foreach (i, p; levels)
            if (p >= 0 && p <= 1)
                output[i] = quantile7(items, p);
        static if (stats & Statistic.median)
            result.median = quantile7(items, .5);
        static if (stats & Statistic.mad)
            result.mad = scaledMad(items);
        static if (ranks || (stats & Statistic.tail))
        {
            auto x = w.values[0 .. retained];
            static if (ranks)
            {
                if (half >= ((stats & Statistic.convergence) ? 2 : 3))
                {
                    normalScores(items, x);
                    static if (stats & Statistic.convergence)
                        const z = measure!false(x, half);
                    static if (stats & Statistic.bulk)
                        if (half >= 3)
                            result.bulk = measure!true(x, half, w.spectrum);
                    static if (stats & Statistic.convergence)
                    {
                        foldedScores(items, x);
                        const folded = measure!false(x, half);
                        if (!isNaN(z) && !isNaN(folded))
                            result.rhat = max(z, folded);
                    }
                }
            }
            static if (stats & Statistic.tail)
            {
                if (half >= 3)
                    result.tail = tailEss(items, x, half, w.spectrum);
            }
        }
    }
    static if (stats & Statistic.error)
        result.mcse = mcseMean(chains, w);
    return result;
}

///
@safe pure unittest
{
    immutable x = [[1., 3, 2, 6, 4, 5], [2., 4, 1, 5, 3, 7]];
    auto s = summarizeDraws!(Statistic.moments | Statistic.median)(x);
    assert(s.median == 3.5 && isNaN(s.rhat) && isNaN(s.mad));
}

@safe unittest
{
    static struct Row
    {
        size_t length;
        size_t* reads;
        double opIndex(size_t i) { ++*reads; return i; }
    }
    auto reads = new size_t;
    auto x = [Row(6, reads)];
    auto work = McmcWorkspace(6);
    auto s = summarizeDraws!(Statistic.error)(x, work);
    assert(*reads == 6 && isNaN(s.mean));
    assert(s.mcse == mcseMean(x, work));
    double[1] output;
    auto q = summarizeDraws!(Statistic.error)(x, null, [.5], output[]);
    assert(q.mcse == s.mcse && output[0] == 2.5);
    assert(isNaN(summarizeDraws!(Statistic.error)(x, work, null, output[]).mcse));
    assert(isNaN(output[0]));
}

@safe pure unittest
{
    foreach (v; [.1, double.max, -double.max, 0x1p-1074])
    {
        auto x = [[v, v, v, v, v]];
        assert(summarizeDraws(x).mean == v);
        assert(summarizeDraws!(Statistic.moments)([x[0][0 .. 3]]).mean == v);
    }
    enum m = double.max;
    foreach (v; [1e-25, -1e-100, 1., 0., 0x1p-1072])
    {
        assert(summarizeDraws([[m, v, -m]]).mean == v / 3);
        assert(summarizeDraws!(Statistic.moments)([[v, -m, m]]).mean == v / 3);
    }
}

@safe pure unittest
{
    // The mean rounds to the even multiple of u. The sample SD is u / sqrt(2).
    enum u = 0x1p-1074;
    foreach (v; [u, -u])
    {
        const s = summarizeDraws!(Statistic.moments)([[v, 2 * v]]);
        assert(s.mean == 2 * v && s.sd == u);
    }
}

@safe pure unittest
{
    auto x = [[1., 2, 3, 1e300, 4, 5, 6]];
    const s = summarizeDraws(x);
    assert(abs(s.mcse / (s.sd / sqrt(essMean(x))) - 1) < 1e-15);
}

///
@safe pure unittest
{
    auto x = [[1., 2, 3], [4., 8, 99]];
    auto s = summarizeDraws!(Statistic.median | Statistic.mad)(x);
    assert(s.median == 3.5 && s.mad == 2.9652);
}

@safe pure unittest
{
    auto x = [[1.5, 1.5 + double.epsilon]];
    double[3] output;
    const s = summarizeDraws!(Statistic.median | Statistic.mad)(
        x, McmcWorkspace(2), [.01, .5, .99], output[]);
    assert(output[] == [1.5, 1.5, 1.5 + double.epsilon]);
    assert(s.median == output[1]);
    assert(s.mad == .7413 * double.epsilon);
}

@safe pure unittest
{
    static double mad(const double[][] x, McmcWorkspace work) @safe pure nothrow @nogc
    {
        const s = summarizeDraws!(Statistic.mad)(x, work);
        assert(isNaN(s.median) && isNaN(s.mean));
        return s.mad;
    }

    auto work = McmcWorkspace(6);
    assert(mad([[1., 1, 4, 5, 9]], work) == 4.4478);
    assert(mad([[1., 2, 3], [4., 8, 99]], work) == 2.9652);
    assert(mad([[1.]], work) == 0);
    assert(mad([[7., 7, 7, 99]], work) == 0);
    assert(isNaN(mad([[1., 2], [3.]], work)));
    assert(isNaN(mad([[1., double.infinity]], work)));
    assert(isNaN(mad([[1., 2]], McmcWorkspace(1))));
    assert(isNaN(mad([new double[0]], work)));

    // The exact center is halfway between adjacent representable draws.
    assert(mad([[0x1p52, 0x1p52, 0x1p52 + 1, 0x1p52 + 1]], work) == .7413);
    assert(abs(mad([[-1e308, 1e308]], work) / 1e308 - 1.4826) <= double.epsilon);
    assert(mad([[0., 0x1p-1074]], work) == 0x1p-1074);
}

@safe pure unittest
{
    // Compare with an independent sort of explicit absolute deviations.
    import posterior.interval : posteriorQuantile;
    auto work = McmcWorkspace(64);
    foreach (n; 1 .. 65)
    {
        auto row = new double[n];
        foreach (i, ref v; row)
            v = (i * i + 7 * n * i) % 31;
        const s = summarizeDraws!(Statistic.median | Statistic.mad)([row], work);
        const center = posteriorQuantile(row, .5);
        foreach (ref v; row)
            v = abs(v - center);
        assert(s.mad == 1.4826 * posteriorQuantile(row, .5));
    }
}

/++
Compute one summary per scalar column in the current selection.

Params:
    stats = Statistic flags, all by default.
    C = Draws or a DrawCollection from asDraws, fromPhases or a selection.
    draws = Borrowed scalar variables in the selected phase and name order.
Returns: GC-allocated array with one Summary per variable. Reuses one workspace
    across variables. Zero variables give an empty result without workspace.
    Use summarizeParameters for caller-provided storage.
+/
Summary[] summarizeDraws(uint stats = Statistic.all, C)(C draws)
    if (isCollection!C)
{
    if (!draws.length)
        return null;
    auto results = new Summary[draws.length];
    auto work = summaryWorkspace!stats(draws.drawCount);
    summarizeParameters!stats(draws, work, results);
    return results;
}

///
@safe pure unittest
{
    import posterior.collection : asDraws;
    auto x = asDraws([99., 98, 2, 3, 4, 5], [1, 3, 2], ["a", "b"], 1);
    auto s = summarizeDraws(x.select("b", "a"));
    assert(s[0].mean == 4 && s[1].mean == 3);
    assert(s[0].mad == 1.4826 && s[1].mad == 1.4826);
    assert(summarizeDraws!(Statistic.moments)(x.warmup)[0].mean == 99);
}

@safe pure unittest
{
    import posterior.collection : asDraws;
    auto fit = asDraws([1., 2, 3, 4, 5, 6], [1, 6, 1]);
    enum robust = Statistic.median | Statistic.mad;
    auto order = summaryWorkspace!robust(6);
    auto error = summaryWorkspace!(Statistic.error)(6);
    assert(order.ordered.length == 6 && !order.values.length);
    assert(error.values.length == 6 && !error.ordered.length);
    auto s = summarizeDraws!robust(fit)[0];
    assert(s.median == 3.5 && s.mad == 1.4826 * 1.5);
    assert(summarizeDraws!(Statistic.error)(fit)[0].mcse == mcseMean(fit[0]));
    Summary[1] output;
    output[0].mean = 42;
    assert(!summarizeParameters!robust(fit, error, output[]));
    assert(!summarizeParameters!(Statistic.error)(fit, order, output[]));
    assert(!summarizeParameters!(Statistic.bulk)(fit, order, output[]));
    assert(output[0].mean == 42);
}

/++
Write one summary per parameter into a caller-provided buffer.

Params:
    stats = Statistic flags, all by default.
    Parameters = Indexable collection of scalar chain matrices.
    parameters = Borrowed parameters in requested order. Indexing must be repeatable.
    work = Shared sequential workspace sized for the largest matrix across
        all chains. Moments alone require no workspace.
    output = Disjoint caller buffer, one Summary per parameter.
Returns: False without writing if the output length differs from the
    parameter count or the required workspace is too small, in that order.
    Otherwise returns true. An empty batch with empty output needs no
    workspace. Invalid matrices produce NaN summaries and
    undefined statistics remain NaN. The function allocates no scratch space.
+/
bool summarizeParameters(uint stats = Statistic.all, Parameters)(Parameters parameters,
    McmcWorkspace work, Summary[] output)
{
    if (output.length != parameters.length)
        return false;
    if (!output.length)
        return true;
    // Check the entire batch before writing, even when the largest matrix
    // comes last. Named collections share one shape across all columns.
    static if (stats & ~Statistic.moments)
    {
        static if (isCollection!Parameters)
        {
            if (!fitsSummary!stats(work, parameters.drawCount))
                return false;
        }
        else
        {
            foreach (i; 0 .. output.length)
                if (!fitsSummary!stats(work, drawCount(parameters[i])))
                    return false;
        }
    }
    foreach (i, ref s; output)
        s = summarizeDraws!stats(parameters[i], work);
    return true;
}

///
@safe pure unittest
{
    auto x = [[1., 2, 3, 4, 5, 6, 7]];
    Summary[2] results;
    assert(summarizeParameters([x, x], McmcWorkspace(7), results[]));
    assert(results[0].mean == 4 && results[1].bulk == essBulk(x));
}

@safe pure unittest
{
    auto draws = Draws(null, null, [2, 3, 0]);
    Summary[1] output;
    output[0].mean = 42;
    assert(summarizeParameters(draws, McmcWorkspace.init, null));
    assert(summarizeParameters(draws.all, McmcWorkspace.init, null));
    assert(!summarizeParameters(draws, McmcWorkspace.init, output[]));
    assert(output[0].mean == 42);
    assert(!summarizeDraws(draws).length);
    assert(!summarizeDraws(draws.sampling).length);
}

@safe pure unittest
{
    import posterior.collection : asDraws;
    auto small = [[1., 2, 3]];
    auto large = [[1., 1, 1], [1., 1, 1]];
    auto parameters = [small, large];
    auto work = McmcWorkspace(5);
    Summary[2] output;
    output[0].mean = 99;
    output[1].mean = 98;
    assert(!summarizeParameters(parameters, McmcWorkspace(6), output[0 .. 1]));
    assert(output[0].mean == 99);
    assert(!summarizeParameters(parameters, work, output[]));
    assert(output[0].mean == 99 && output[1].mean == 98);
    assert(summarizeParameters!(Statistic.moments)(parameters, McmcWorkspace.init, output[]));
    assert(output[0].mean == 2 && output[1].mean == 1);
    assert(summarizeParameters(parameters, McmcWorkspace(6), output[]));
    assert(isNaN(output[1].rhat) && output[1].mean == 1);
    auto ragged = [[1., 2, 3], [4.]];
    assert(summarizeParameters([small, ragged], work, output[]));
    assert(output[0].mean == 2 && isNaN(output[1].mean));

    auto draws = asDraws([99., 1, 2, 3, 99, 4, 5, 6], [2, 4, 1], ["x"], 1);
    assert(summarizeParameters(draws.warmup, work, output[0 .. 1]));
    assert(!summarizeParameters(draws, work, output[0 .. 1]));
    assert(output[0].mean == 99);
    assert(summarizeParameters(draws, McmcWorkspace(6), output[0 .. 1]));
    assert(output[0].mean == 3.5);
    assert(output[0].mad == 1.4826 * 1.5);
}

@safe pure nothrow @nogc unittest
{
    double[6][1][1] parameters = [[[1, 2, 3, 4, 5, 6]]];
    Summary[1] output;
    assert(!summarizeParameters(parameters[], McmcWorkspace.init, output[]));
    assert(summarizeParameters!(Statistic.moments)(parameters[], McmcWorkspace.init, output[]));
    assert(output[0].mean == 3.5);
}

@safe pure unittest
{
    import posterior.draws : paired;
    auto x = [[1., 3, 2, 7, 6, 4, 5], [2., 4, 1, 7, 5, 3, 9]];
    const original = x[0].dup;
    auto w = McmcWorkspace(14);
    double[3] outValues;
    auto s = summarizeDraws(x, w, [0., .5, 1], outValues[]);
    assert(outValues == [1., 4, 9]);
    assert(s.rhat == rhat(x) && s.bulk == essBulk(x));
    assert(s.tail == essTail(x) && s.mcse == mcseMean(x));
    auto binary = [[0., 1, 0, 1, 0, 1]];
    assert(summarizeDraws(binary).tail == 3);
    assert(summarizeDraws!(Statistic.tail)(binary, McmcWorkspace(6)).tail == 3);
    assert(x[0] == original);
    assert(isNaN(summarizeDraws(x, McmcWorkspace(1)).mean));
    assert(summarizeDraws(paired!((a,b) => a-b)(x,x)).sd == 0);
    import std.conv : text;
    foreach (scale; [1e300, 1e-300])
    {
        const sScaled = summarizeDraws([[scale, -scale]]);
        assert(sScaled.mean == 0, text(sScaled.mean));
        assert(abs(sScaled.sd / scale - sqrt(2.0)) < 1e-14, text(scale, " ", sScaled));
    }
    assert(summarizeDraws([[1e16, 1, -1e16]]).mean == 1.0 / 3);
}
