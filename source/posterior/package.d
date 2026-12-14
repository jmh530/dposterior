/// Posterior analysis with Phobos. Import posterior.mir separately for ndslice adapters.
module posterior;
public import posterior.diagnostics;
public import posterior.draws;
public import posterior.result;
public import posterior.collection;
public import posterior.probability;
public import posterior.interval;
public import posterior.summary;

@safe pure nothrow @nogc unittest
{
    import std.math : isNaN;
    double[8] data = [1, 2, 3, 4, 2, 5, 4, 6];
    double[8] scratch;
    auto x = drawColumn(data[], [1, 8, 1], 0);
    McmcWorkspace empty;
    assert(isNaN(summarizeDraws(x, empty).bulk));
    assert(summarizeDraws!(Statistic.moments)(x).mean == 3.375);
    assert(isNaN(mcseSd(x, empty)));
    assert(isNaN(mcseQuantile(x, .5, empty)));
    assert(isNaN(essQuantile(x, .1, empty)));
    assert(isNaN(essSd(x, empty)));
    assert(probabilityGreater(x, x) == 0);
    assert(equalTailed(x, 1, scratch[]) == Interval(1, 6));
    assert(shortestInterval(x, .25, scratch[]) == Interval(2, 2));
}

@safe pure unittest
{
    import std.math : isNaN, abs;
    import std.range : evenChunks;
    import std.meta : AliasSeq;
    immutable float[] raw = [1, 4, 2, 8, 7, 3, 4, 3, 2, 2, 9, 4, 7, 1];
    auto x = raw.evenChunks(2);
    auto reversed = [x[1], x[0]];
    auto shifted = paired!((a, b) => 0x1p50 + 2*a)(x, x);
    auto monotone = paired!((a, b) => a*a)(x, x);
    static foreach (f; AliasSeq!(splitRhat, rhat, essMean, essBulk))
    {
        assert(abs(f(x) - f(reversed)) < 1e-12, __traits(identifier, f));
        assert(abs(f(x) - f(shifted)) < 1e-12, __traits(identifier, f));
    }
    assert(essBulk(x) == essBulk(monotone));
    assert(abs(mcseMean(shifted) - 2 * mcseMean(x)) < 1e-12);
    assert(isNaN(summarizeDraws([[1], [2, 3]]).mean));
    assert(isNaN(summarizeDraws([[1., double.nan]]).median));
    assert(essMean([[1.,2,3,1e300,4,5,6]]) == 3);
    assert(isNaN(rhat([[0., 0, 0, 1, 1, 1]])));
    assert(isNaN(rhat([[0x1p52, 0x1p52, 0x1p52, 0x1p52+1, 0x1p52+1, 0x1p52+1]])));
}

@safe pure unittest
{
    import std.algorithm : map;
    import std.range : iota;
    auto saved = [99., 99, 1, 10, 2, 20, 3, 30, 99, 99, 4, 40, 5, 50, 6, 60];
    auto parameters = iota(2).map!(j => drawColumn(saved, [2, 4, 2], j, 1));
    Summary[2] output;
    assert(summarizeParameters(parameters, McmcWorkspace(6), output[]));
    assert(output[0].median == 3.5 && output[1].mean == 35);
    const theta = parameters[0];
    assert(summarizeDraws(theta).mean == 3.5);
}

@safe pure unittest
{
    static void check(C)(C x, McmcWorkspace work) @safe pure nothrow @nogc
    {
        Summary[1] output;
        assert(summarizeParameters(x.sampling, work, output[]));
        assert(output[0].mean == 3.5);
        assert(summarizeDraws(x.warmup[0], work).mean == 99);
        assert(x.all[0][0][0] == 99);
    }

    immutable data = [99., 1, 2, 3, 4, 5, 6];
    auto work = McmcWorkspace(7);
    check(asDraws(data, [1, 7, 1], ["theta"], 1), work);
    check(fromPhases([[data[1 .. $]]], [[data[0 .. 1]]], ["theta"]), work);
}
