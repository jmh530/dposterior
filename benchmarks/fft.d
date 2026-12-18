module fft;

import posterior.diagnostics;
import core.memory : GC;
import core.time : MonoTime;
import std.exception : enforce;
import std.stdio : readln, stdout, writefln;
import std.string : strip;
import std.traits : EnumMembers;

private enum Metric { bulk, tail, quantile, mean, mcse }

private double evaluate(Metric metric, double[][] chains, McmcWorkspace work)
    @safe pure nothrow @nogc
{
    final switch (metric)
    {
        case Metric.bulk: return essBulk(chains, work);
        case Metric.tail: return essTail(chains, work);
        case Metric.quantile: return essQuantile(chains, 0.25, work);
        case Metric.mean: return essMean(chains, work);
        case Metric.mcse: return mcseMean(chains, work);
    }
}

void main(string[] args)
{
    const direct = args[1] == "direct";
    foreach (n; [2049, 8192])
    {
        auto chains = new double[][](4, n);
        const before = GC.allocatedInCurrentThread;
        auto work = direct ? McmcWorkspace(4 * n) : McmcWorkspace(4 * n, n);
        const setup = GC.allocatedInCurrentThread - before;
        foreach (signal; ["noise", "ar99", "trend"])
        {
            uint seed = 4729;
            foreach (c, chain; chains)
                foreach (i, ref value; chain)
                {
                    seed = seed * 1664525 + 1013904223;
                    value = seed / 2147483648.0 - 1;
                    if (signal == "ar99" && i)
                        value += 0.99 * chain[i - 1];
                    if (signal == "trend")
                        value += 10.0 * i / n + 0.125 * c;
                }

            foreach (metric; [EnumMembers!Metric])
            {
                const expected = evaluate(metric, chains, work);
                writefln("%s,%s,%s,%s,%.17g", n, signal, metric, setup, expected);
                stdout.flush();
                // Wait for the coordinator outside each timed interval.
                while (readln().strip == "run")
                {
                    const allocated = GC.allocatedInCurrentThread;
                    const start = MonoTime.currTime;
                    const result = evaluate(metric, chains, work);
                    const ns = (MonoTime.currTime - start).total!"nsecs";
                    enforce(GC.allocatedInCurrentThread == allocated);
                    enforce(result == expected);
                    writefln("%s", ns);
                    stdout.flush();
                }
            }
        }
    }
}
