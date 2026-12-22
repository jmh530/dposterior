// Opt-in client probe. See docs/validation.md for build instructions.
module clients;

import posterior;
import posterior.mir;
import cmdstan : samplerDiagnostics, column, variable, readSampleFit, DrawPhase;
import cmdstan.mir : cmdSlice = asSlice;
import dstan;
import mir.ndslice : sliced;
import std.file : write;
import std.math : abs, isNaN;
import client = cmdstan.convergence;

void main()
{
    checkSamplerDiagnostics();
    string[] files;
    double[][] expected = [[1., 3, 2, 6, 4, 5], [2., 4, 1, 5, 3, 7]];
    auto data = new double[28];
    foreach (c; 0 .. 2)
    {
        import std.conv : to;
        auto file = "build/probe" ~ to!string(c) ~ ".csv";
        auto csv = "# model = synthetic\n# method = sample\n# num_warmup = 1\n# num_samples = 6\n" ~
            "# thin = 1\n# save_warmup = 1\n# id = " ~ to!string(c + 1) ~
            "\nlp__,theta\n-1,99\n# Adaptation terminated\n";
        data[c * 14 + 1] = 99;
        foreach (i, v; expected[c])
        {
            csv ~= "-1," ~ to!string(v) ~ "\n";
            data[c * 14 + 2 * i + 3] = v;
        }
        write(file, csv);
        files ~= file;
    }
    auto fit = readSampleFit(files);
    auto col = fit.column("theta");
    auto traces = col.byChain;
    auto matrix = fit.variable!0("theta").cmdSlice;
    assert(fit.column("theta", DrawPhase.warmup).draws == [99., 99]);
    auto ds = Draws(data, ["lp__", "theta"], [2, 7, 2], 1);
    auto rows = ds.sampling;
    auto cube = asDraws(ds.values.sliced(ds.shape), ds.names, ds.savedWarmup);
    auto native = ds["theta"];
    auto view = ds.asMir["theta"];
    auto packed = fromPhases([traces], [fit.column("theta", DrawPhase.warmup).byChain], ["theta"]);
    auto slices = fromPhases([matrix],
        [fit.variable!0("theta", DrawPhase.warmup).cmdSlice], ["theta"]);
    static assert(is(typeof(slices["theta"]) == typeof(matrix)));
    assert(&slices.warmup["theta"][0, 0] == &fit.column("theta", DrawPhase.warmup).draws[0]);
    foreach (c; 0 .. 2)
        foreach (i; 0 .. 7)
        {
            const value = i ? expected[c][i - 1] : 99;
            assert(packed.all["theta"][c][i] == value);
            assert(slices.all["theta"][c][i] == value);
            assert(cube.all["theta"][c][i] == value);
            assert(rows.all["theta"][c][i] == value);
        }
    auto w = McmcWorkspace(12);
    auto reference = summarizeDraws(expected, w);
    foreach (c; 0 .. 2)
        foreach (i; 0 .. 6)
        {
            assert(&traces[c][i] == &col.draws[6*c+i]);
            assert(&matrix[c,i] == &traces[c][i]);
            assert(&view[c,i] == &data[c*14+2*i+3]);
            assert(&native[c][i] == &view[c,i]);
        }
    void check(T)(T x) @nogc
    {
        auto s = summarizeDraws(x, w);
        assert(s == reference);
        assert(essSd(x, w) == essSd(expected, w));
        assert(mcseSd(x, w) == mcseSd(expected, w));
        foreach (c; 0 .. 2)
            foreach (i; 0 .. 6)
                assert(x[c][i] == expected[c][i]);
    }
    assert(summarizeDraws(rows.select("theta"))[0] == reference);
    assert(summarizeDraws(slices)[0] == reference);
    check(packed["theta"]);
    check(slices["theta"]);
    check(traces);
    check(matrix);
    assert(summarizeDraws(native, w) == reference);
    check(drawColumn(ds.values, ds.shape, ds.columnIndex("theta"), ds.savedWarmup));
    check(ds["theta"].asSlice);
    assert(summarizeDraws(ds)[1] == reference);
    check(view);
    assert(abs(client.rhat(traces) - reference.rhat) < 1e-14);
    assert(client.essBulk(traces) == reference.bulk);
}

private void checkSamplerDiagnostics()
{
    enum config = "# method = sample\n# model = sampler\n# algorithm = hmc\n# engine = nuts\n" ~
        "# num_warmup = 2\n# num_samples = 6\n# thin = 2\n# save_warmup = 1\n";
    enum header = "divergent__,treedepth__,energy__\n1,99,1e200\n# Adaptation terminated\n";
    enum a = "build/sampler-a.csv", b = "build/sampler-b.csv";
    write(a, config ~ "# id = 7\n# max_depth = 4\n" ~ header ~ "0,2,1\n1,4,2\n0,5,4\n");
    write(b, config ~ "# id = 8\n# max_depth = 5\n" ~ header ~ "0,2,10\n0,4,11\n0,5,12\n");
    auto fit = readSampleFit(a, b);
    const report = fit.samplerDiagnostics;
    auto ds = Draws([
        1., 99, 1e200, 0, 2, 1, 1, 4, 2, 0, 5, 4,
        1., 99, 1e200, 0, 2, 10, 0, 4, 11, 0, 5, 12],
        ["divergent__", "treedepth__", "energy__"], [2, 4, 3], 1);
    auto before = ds.values.dup;
    auto flags = fit.column("divergent__").byChain;
    auto depths = fit.column("treedepth__").byChain;
    auto energy = fit.column("energy__").byChain;
    foreach (c, ref expected; report.chains)
    {
        auto limit = fit.chain(c).metadata.maxDepth.get;
        assert(expected.savedDraws == 3 && limit == 4 + c);
        assert(countDivergences(flags[c]) == expected.divergences);
        assert(countDivergences(ds["divergent__"][c]) == expected.divergences);
        assert(countMaxDepthHits(depths[c], limit) == expected.maxDepthHits);
        assert(countMaxDepthHits(ds.asMir["treedepth__"][c], limit) == expected.maxDepthHits);
        assert(abs(eBfmi(energy[c]) - expected.eBfmi.get) < 1e-14);
        assert(eBfmi(ds["energy__"][c]) == eBfmi(energy[c]));
    }
    assert(ds.values == before);
    assert(report.totalDivergences.get == 1 && report.totalMaxDepthHits.get == 3);

    foreach (bad; ["-1", "0.5", "nan", "inf", "2"])
    {
        write(a, config ~ "# max_depth = 4\n" ~ header ~
            "1,4,1\n" ~ bad ~ "," ~ bad ~ ",1\n0,2,1\n");
        auto invalid = readSampleFit(a);
        auto result = invalid.samplerDiagnostics.chains[0];
        auto chain = invalid.chain(0);
        assert(result.divergences.isNull && countDivergences(chain.column("divergent__")).isNull);
        assert(countMaxDepthHits(chain.column("treedepth__"), 4) == result.maxDepthHits);
        assert(result.eBfmi.isNull && isNaN(eBfmi(chain.column("energy__"))));
    }
    write(a, config ~ "divergent__,treedepth__\n1,99\n0,2\n0,4\n0,5\n");
    auto partial = readSampleFit(a);
    auto d = partial.samplerDiagnostics.chains[0];
    assert(d.maxDepthHits.isNull && d.eBfmi.isNull);
    assert(d.divergences.get == 0);
    assert(countDivergences(partial.chain(0).column("divergent__")) == d.divergences);
}
