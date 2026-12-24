/++
Analyze posterior draws in D with Phobos.

Import `posterior` for the core API. A scalar matrix is indexed by
chain, then iteration. Use sampling draws for inference. Named collections
exclude saved warmup by default.

$(H2 Core modules)
$(UL
    $(LI $(LINK2 collection.html, Named collections and saved phases)
        built with `asDraws` or `fromPhases`.)
    $(LI $(LINK2 result.html, Inference results) with structured variables
        and reusable column layouts.)
    $(LI $(LINK2 draws.html, Borrowed views) for columns, pooled draws and
        paired transformations.)
    $(LI $(LINK2 summary.html, Summaries) for one quantity or a selection.)
    $(LI $(LINK2 diagnostics.html, Diagnostics) including R-hat, effective
        sample size, Monte Carlo standard error, divergence counts, maximum
        tree depth hits and E-BFMI.)
    $(LI $(LINK2 interval.html, Quantiles and intervals) and
        $(LINK2 probability.html, posterior probabilities).)
)

$(H2 Optional packages)
The core includes draw views. For selection and transformations alone,
a development checkout also provides `dposterior:views`.

For Mir ndslice views, add the `dposterior:mir` dependency and import
`posterior.mir` separately.

For argument binding, add `dposterior:functional` and import
`posterior.functional`.
+/
module posterior;
public import posterior.diagnostics;
public import posterior.draws;
public import posterior.result;
public import posterior.collection;
public import posterior.probability;
public import posterior.interval;
public import posterior.summary;

///
@safe pure unittest
{
    import posterior;
    auto saved = [99., 1, 3, 2, 6, 4, 5, 99, 2, 4, 1, 5, 3, 7];
    auto draws = asDraws(saved, [2, 7, 1], ["theta"], 1);
    assert(draws.warmup["theta"][0][0] == 99);
    auto theta = draws["theta"];
    auto work = McmcWorkspace(draws.drawCount);
    assert(summarizeDraws(theta, work).median == 3.5);
    assert(probability!(v => v > 3)(theta) == 0.5);
}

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

@safe pure unittest
{
    auto a = [[1., 4], [3., 5]];
    auto b = [[0., 1], [5., 4]];
    const delta = paired!((x, y) => x - y)(a, b);
    assert(summarizeDraws(delta).mean == .75);
    assert(posteriorQuantile(pooled(delta), .5) == 1);

    const rows = asDraws([99., 1, 2], [1, 3, 1], ["x"], 1);
    assert(summarizeDraws(rows)[0].mean == 1.5);
    const separate = fromPhases([[[1., 2]]], [[[99.]]], ["x"]);
    assert(summarizeDraws(separate.all["x"]).mean == 34);
}

@safe pure unittest
{
    import std.exception : assertThrown;
    auto input = [99., 1, 2, 3, 4, 99, 2, 3, 1, 4];
    const fit = Draws(input, ["theta"], [2, 5, 1], 1);
    assert(summarizeDraws(fit)[0].mean == 2.5);
    assert(rhat(fit["theta"]) == rhat([[1., 2, 3, 4], [2., 3, 1, 4]]));

    auto components = Draws([1., 2, 3, 4], ["x.1", "x.2"], [1, 2, 2]);
    const selected = components.select("x");
    const x = selected["x"];
    assertThrown(summarizeDraws(x));
    assertThrown(rhat(x));
    assert(summarizeDraws(selected)[1].mean == 3);
}

version (PosteriorDIP1008)
@safe pure unittest
{
    import std.exception : assertThrown;

    static double analyze(const Draws fit, McmcWorkspace work, string name) @safe pure @nogc
    {
        const theta = fit[name];
        const b = fit["b"].component(0);
        assert(theta[0][0] == b[0][0]);
        auto summary = summarizeDraws(theta, work);
        assert(summary.rhat == rhat(fit[name], work));
        return summary.mean;
    }

    auto fit = Draws([99., 99, 1, 1, 2, 2, 3, 3, 4, 4,
                      99., 99, 2, 2, 3, 3, 1, 1, 4, 4],
                     ["theta", "b.1"], [2, 5, 2], 1);
    auto work = McmcWorkspace(8);
    assert(analyze(fit, work, "theta") == 2.5);
    assertThrown(analyze(fit, work, "missing"));
    assertThrown(analyze(fit, work, "b"));
}
