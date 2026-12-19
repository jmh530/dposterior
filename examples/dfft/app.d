// Compare FFT-assisted diagnostics with direct lag sums on persistent chains.
import posterior : McmcWorkspace, essLocal, essMean, summarizeDraws;
import std.exception : enforce;
import std.math : abs;
import std.stdio : writeln;

version (DPosteriorDfft) {}
else static assert(0, "Select the dfft configuration of dposterior");

void main() @safe
{
    foreach (n; [1023, 1024, 2048, 2049, 2050])
    {
        auto x = new double[][](4, n);
        foreach (c, chain; x)
            foreach (i, ref value; chain)
                value = i + c + 2;

        auto direct = McmcWorkspace(x.length * n);
        auto fast = McmcWorkspace(x.length * n, n);
        auto expected = summarizeDraws(x, direct);
        auto actual = summarizeDraws(x, fast);
        enforce(abs(actual.bulk - expected.bulk) < 1e-11);
        enforce(abs(actual.tail - expected.tail) < 1e-11);
        enforce(abs(actual.mcse - expected.mcse) < 1e-11);
        enforce(abs(essLocal(x, .25, .5, fast) - essLocal(x, .25, .5, direct)) < 1e-11);
        enforce(abs(essMean(x, fast) - essMean(x, direct)) < 1e-11);
        auto small = McmcWorkspace(x.length * n, 256);
        enforce(essMean(x, small) == essMean(x, direct));
        writeln(n, " iterations per chain, bulk ESS = ", actual.bulk);
    }
}
