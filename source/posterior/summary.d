/++
Compile-time selection of posterior statistics. Inputs are borrowed, finite
and rectangular. Reuse work sequentially, including across parameters.
+/
module posterior.summary;

import posterior.diagnostics;
import posterior.collection : DrawCollection;
import std.traits : isInstanceOf;

import posterior.result : Draws;
import std.traits : Unqual;

private enum isCollection(C) = isInstanceOf!(DrawCollection, C) || is(Unqual!C == Draws);
import posterior.draws : drawCount;
import std.math : abs, frexp, isFinite, isNaN, sqrt;
import std.algorithm : max, sort;

/// Combine flags with bitwise OR. Moments alone stream without scratch.
enum Statistic : uint
{
    moments = 1, /// Pooled mean and sample standard deviation.
    median = 2, /// Pooled type 7 median.
    convergence = 4, /// Modern R-hat.
    bulk = 8, /// Bulk ESS.
    tail = 16, /// Tail ESS with inclusive lower and upper indicators.
    error = 32, /// Mean MCSE.
    all = 63 /// Default combination.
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
    double mcse; /// Mean MCSE.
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
Params:
    stats = Bitwise combination of Statistic flags, all by default.
    C = Indexable chains of indexable scalar values.
    Work = McmcWorkspace or typeof(null) by default.
    chains = One or more equal-length chains in iteration order.
    work = Scratch for all observations. Null allocates as needed.
    P = Probability array type or typeof(null) by default.
    probs = Optional type 7 probabilities in [0,1].
    output = Disjoint caller storage of equal length, filled in probability
        order. An invalid probability yields NaN at its own position.
Returns: Summary in double precision. Invalid shape, nonfinite observations,
    short required workspace or mismatched output length give an all-NaN
    summary and fill output with NaNs. Short chains still yield descriptive
    statistics. One observation has undefined sample deviation.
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
    const n = chains[0].length;
    const half = n / 2;
    enum ranks = stats & (Statistic.convergence | Statistic.bulk);
    enum order = ranks || (stats & (Statistic.median | Statistic.tail));
    const needOrder = order || levels.length;
    static if (is(Work == typeof(null)))
    {
        McmcWorkspace w;
        static if (order || !is(P == typeof(null)))
            if (needOrder)
                w.ordered = new Observation[total];
        static if (ranks || (stats & (Statistic.tail | Statistic.error)))
            w.values = new double[total];
    }
    else
    {
        auto w = work;
        if ((needOrder || (stats & Statistic.error)) && w.values.length < total)
            return Summary.init;
    }
    Summary result;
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
            const k = c * n + i;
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
        result.mean = binaryScale((moments.sum + moments.correction) / total, moments.exponent);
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
    assert(s.median == 3.5 && isNaN(s.rhat));
}

/++
Params:
    stats = Statistic flags, all by default.
    C = Draws or a DrawCollection from asDraws, fromPhases or a selection.
    draws = Borrowed scalar variables in the selected phase and name order.
Returns: GC-allocated array with one Summary per variable. Reuses one workspace
    across variables. Use summarizeParameters for caller-provided storage.
+/
Summary[] summarizeDraws(uint stats = Statistic.all, C)(C draws)
    if (isCollection!C)
{
    auto results = new Summary[draws.length];
    McmcWorkspace work;
    static if (stats & ~Statistic.moments)
        work = McmcWorkspace(draws.drawCount);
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
    assert(summarizeDraws!(Statistic.moments)(x.warmup)[0].mean == 99);
}

/++
Params:
    stats = Statistic flags, all by default.
    Parameters = Indexable collection of scalar chain matrices.
    parameters = Borrowed parameters in requested order. Indexing must be repeatable.
    work = Shared sequential workspace sized for the largest matrix across
        all chains. Moments alone require no workspace.
    output = Disjoint caller buffer, one Summary per parameter.
Returns: False without writing if the output length differs from the
    parameter count or the required workspace is too small, in that order.
    Otherwise returns true. Invalid matrices produce NaN summaries and
    undefined statistics remain NaN. No scratch allocation.
+/
bool summarizeParameters(uint stats = Statistic.all, Parameters)(Parameters parameters,
    McmcWorkspace work, Summary[] output)
{
    if (output.length != parameters.length)
        return false;
    // Check the entire batch before writing, even when the largest matrix
    // comes last. Named collections share one shape across all columns.
    static if (stats & ~Statistic.moments)
    {
        static if (isCollection!Parameters)
        {
            if (parameters.drawCount > work.values.length)
                return false;
        }
        else
        {
            foreach (i; 0 .. output.length)
                if (drawCount(parameters[i]) > work.values.length)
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
