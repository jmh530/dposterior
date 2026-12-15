// Use the CmdStanD checkout with FitVariable.series.
import cmdstan : DrawPhase, readSampleFit, variable;
import posterior;
import std.stdio : stderr, writefln;

int main(string[] args)
{
    if (args.length < 3)
    {
        stderr.writeln("Usage: posterior-csv SCALAR CHAIN.csv [CHAIN.csv ...]");
        return 1;
    }
    const name = args[1];
    auto fit = readSampleFit(args[2 .. $]);
    auto samples = fit.variable(name).series;
    auto warmup = fit.variable(name, DrawPhase.warmup).series;
    auto draws = fromPhases([samples], [warmup], [name]);
    auto s = summarizeDraws(draws[name]);
    writefln("%s   %d chains   %d saved warmup rows per chain   %d sampling draws",
        name, draws.chainCount, draws.warmup.iterationCount, draws.drawCount);
    writefln("Mean %.6g   SD %.6g   R-hat %.4g   bulk ESS %.6g   tail ESS %.6g",
        s.mean, s.sd, s.rhat, s.bulk, s.tail);
    return 0;
}
