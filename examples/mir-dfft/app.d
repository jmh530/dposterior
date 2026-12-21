// Find a repeating pattern in a synthetic treatment effect.
import posterior : McmcWorkspace, Statistic, essMean, paired, summarizeDraws;
import posterior.mir : asDraws;
import dfft;
import dfft_mir : rcRfft;
import mir.ndslice.allocation : rcslice;
import std.complex : abs;
import std.exception : enforce;
import std.math : PI, sin, fabs;
import std.stdio : writefln;

version (DPosteriorDfft) {}
else static assert(0, "Select the dfft configuration of dposterior");

private double difference(double treatment, double control) @safe pure nothrow @nogc
{
    return treatment - control;
}

void main() @safe
{
    enum chains = 2, n = 2048, period = 512;
    auto saved = rcslice!double(chains, n, 2);
    foreach (c; 0 .. chains)
        foreach (i; 0 .. n)
        {
            const baseline = 10.0 + c + sin(2 * PI * i / 16);
            saved[c, i, 0] = baseline;
            saved[c, i, 1] = baseline + 2 + sin(2 * PI * i / period + c);
        }

    auto fit = asDraws(saved, ["control", "treatment"]);
    auto effect = paired!difference(fit["treatment"], fit["control"]);

    // DPosterior reads the paired view directly across both chains.
    const mean = summarizeDraws!(Statistic.moments)(effect).mean;
    enforce(fabs(mean - 2) < 1e-12, "Expected a mean treatment effect of +2");
    auto work = McmcWorkspace(fit.drawCount, fit.iterationCount);
    const ess = essMean(effect, work);
    const direct = essMean(effect, McmcWorkspace(fit.drawCount));
    enforce(fabs(ess - direct) < 1e-10, "FFT and direct lag sums disagree on mean ESS");
    writefln("ESS for the mean effect across %d draws: %.2f", fit.drawCount, ess);

    // A spectrum describes one time series. Keep chain boundaries intact
    // and materialize only the first chain for dfft's contiguous input.
    auto trace = rcslice!double(n);
    foreach (i; 0 .. n)
        trace[i] = effect[0][i];
    auto bins = rcRfft(trace);
    size_t peak = 1; // Skip bin zero, which measures the constant component.
    foreach (k; 2 .. bins.length)
        if (abs(bins[k]) > abs(bins[peak]))
            peak = k;
    enforce(peak == n / period, "The strongest cycle did not match the simulated period");
    writefln("Strongest cycle in chain 1: %.1f iterations", double(n) / peak);
}
