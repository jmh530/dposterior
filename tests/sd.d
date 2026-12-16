// Probe used by sd.py. Pass binary64 bit patterns to preserve subnormals.
module sd_probe;

import posterior.diagnostics : McmcWorkspace, essSd, mcseSd;
import std.conv : to;
import std.exception : enforce;
import std.math : isNaN;
import std.stdio : stdin, writefln;
import std.string : split;

private union Bits
{
    ulong bits;
    double value;
}

private bool same(double a, double b)
{
    return a == b || (isNaN(a) && isNaN(b));
}

void main()
{
    foreach (line; stdin.byLineCopy())
    {
        const fields = line.split();
        const n = fields[1].to!size_t;
        auto draws = new double[][]((fields.length - 2) / n, n);
        foreach (c, chain; draws)
            foreach (i, ref x; chain)
                x = Bits(fields[2 + c * n + i].to!ulong).value;

        auto workspace = McmcWorkspace(n * draws.length);
        const ess = essSd(draws, workspace);
        const mcse = mcseSd(draws, workspace);
        enforce(same(ess, essSd(draws)), fields[0] ~ " essSd overload mismatch");
        enforce(same(mcse, mcseSd(draws)), fields[0] ~ " mcseSd overload mismatch");
        writefln("%s %.17g %.17g", fields[0], ess, mcse);
    }
}
