module persistence;

import posterior.diagnostics;
import core.time : MonoTime;
import std.math : abs;
import std.algorithm : max;
import std.stdio : writeln;
import std.exception : enforce;
version (WithClient)
    import client = cmdstan.convergence;

void runPersistence()
{
    writeln("chains,n,ar,mode,round,ms,result");
    foreach (m; [1, 4])
    foreach (n; [128, 1024, 4096, 16384])
    foreach (a; [-0.8, 0.0, 0.9, 0.9999])
    {
        auto x = new double[][](m, n);
        uint seed = 5489;
        foreach (chain; x)
        {
            double state = 0;
            foreach (ref value; chain)
            {
                seed = seed * 1664525 + 1013904223;
                value = state = a * state + seed / 2147483648.0 - 1;
            }
        }
        auto direct = McmcWorkspace(m * n);
        auto hybrid = McmcWorkspace(m * n, n);
        version (WithClient)
        {
            client.ConvergenceWorkspace other;
            enum modes = ["direct", "hybrid", "client"];
        }
        else
            enum modes = ["direct", "hybrid"];
        double run(size_t i)
        {
            version (WithClient)
                if (i == 2)
                    return client.essBulk(x, other);
            return essBulk(x, i ? hybrid : direct);
        }
        const refValue = run(0);
        foreach (i; 1 .. modes.length)
            enforce(abs(run(i) / refValue - 1) < (i == 2 ? 1e-6 : 2e-11));
        const reps = max(1, 8192 / (m * n));
        foreach (r; 0 .. 5)
            foreach (i; 0 .. modes.length)
            {
                const k = (i + r) % modes.length;
                double sum = 0;
                const start = MonoTime.currTime;
                foreach (_; 0 .. reps)
                    sum += run(k);
                const ms = (MonoTime.currTime - start).total!"nsecs" / 1e6 / reps;
                writeln(m, ",", n, ",", a, ",", modes[k], ",", r, ",", ms, ",", sum / reps);
            }
    }
}
