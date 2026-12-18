// Run with tests/fft_fit.py in an isolated build directory.
import cmdstan : DrawPhase, readSampleFit, variable;
import posterior : McmcWorkspace, essMean, mcseMean, summarizeDraws;
import std.exception : enforce;
import std.file : mkdir, remove, rmdir;
import std.format : format;
import std.math : isClose;
import std.path : buildPath;
import std.process : thisProcessID;
import std.stdio : File, writefln;

private bool matches(const(double)[][] chains, McmcWorkspace direct, McmcWorkspace fast)
    @safe pure nothrow @nogc
{
    const a = summarizeDraws(chains, direct);
    const b = summarizeDraws(chains, fast);
    return a.mean == b.mean && a.sd == b.sd && a.rhat == b.rhat
        && isClose(a.bulk, b.bulk, 1e-11)
        && isClose(a.tail, b.tail, 1e-11)
        && isClose(essMean(chains, direct), essMean(chains, fast), 1e-11)
        && isClose(mcseMean(chains, direct), mcseMean(chains, fast), 1e-11);
}

private void check(string[] paths, size_t n, size_t saved)
{
    auto fit = readSampleFit(paths);
    auto chains = fit.variable("theta").series;
    auto warmup = fit.variable("theta", DrawPhase.warmup).series;
    enforce(chains.length == paths.length && warmup.length == chains.length);
    foreach (c, chain; chains)
    {
        enforce(chain is fit.chain(c).column("theta"));
        enforce(chain.length == n && warmup[c].length == saved);
    }

    auto direct = McmcWorkspace(chains.length * n);
    auto fast = McmcWorkspace(chains.length * n, n);
    enforce(matches(chains, direct, fast), "Direct and FFT-enabled diagnostics disagree");
    const result = summarizeDraws(chains, fast);
    if (paths.length == 1)
    {
        enforce(isClose(chains[0][0], 0.4112121588636225));
        enforce(isClose(warmup[0][$ - 1], 0.41875325037071298));
    }
    else
    {
        enforce(result.mean == (n - 1) * 0.5 + 3.5);
        foreach (c, chain; chains)
        {
            enforce(warmup[c] == [-9999., -9998.]);
            foreach (i, value; chain)
                enforce(value == i + c + 2);
        }
    }
    writefln("%d x %d, saved warmup %d, bulk ESS %.15g", chains.length, n, saved, result.bulk);
}

void main(string[] args)
{
    enforce(args.length == 2, "Pass the path to CmdStanD's bernoulli-2.39.0.csv");
    check(args[1 .. $], 16, 50);
    // Require a fresh directory even when invoked without the Python runner.
    const dir = format("fft-fit-%s", thisProcessID);
    mkdir(dir);
    scope (exit) rmdir(dir);
    foreach (n; [2048, 2049])
    {
        string[] paths;
        scope (exit) foreach (path; paths) remove(path);
        foreach (c; 0 .. 4)
        {
            const path = buildPath(dir, format("chain-%d.csv", c));
            auto file = File(path, "w");
            paths ~= path;
            file.writeln("# model = fixture\n# method = sample\n# num_warmup = 2");
            file.writeln("# num_samples = ", n);
            file.writeln("# thin = 1\n# save_warmup = 1\n# id = ", c + 1);
            file.writeln("lp__,theta\n-1,-9999\n-1,-9998\n# Adaptation terminated");
            foreach (i; 0 .. n)
                file.writeln("-1,", i + c + 2);
            file.writeln("# Elapsed Time: 1 seconds");
            file.close();
        }
        check(paths, n, 2);
    }
}
