// Compare two group means that share an uncertain baseline.
import posterior;
import std.exception : enforce;
import std.math : PI, cos, log, sin, sqrt;
import std.random : Mt19937, uniform;
import std.stdio : writefln;

void main()
{
    enum chains = 4, warmup = 50, samples = 1_000;
    enum rows = warmup + samples;
    auto values = new double[chains * rows * 2];
    auto rng = Mt19937(5489);
    foreach (c; 0 .. chains)
        foreach (i; 0 .. rows)
        {
            // Box-Muller gives independent normal draws for the baseline
            // and effect. Add a transient offset to the saved warmup rows.
            const radius = sqrt(-2 * log(uniform!"()"(0.0, 1.0, rng)));
            const angle = 2 * PI * uniform(0.0, 1.0, rng);
            const offset = i < warmup ? 10.0 * (warmup - i) / warmup : 0.0;
            const baseline = 50 + 3 * radius * cos(angle) + offset;
            const effect = 2 + 1.5 * radius * sin(angle);
            const k = (c * rows + i) * 2;
            values[k] = baseline;
            values[k + 1] = baseline + effect;
        }

    auto fit = asDraws(values, [chains, rows, 2], ["control", "treatment"], warmup);
    writefln("Saved warmup rows per chain    %d", fit.warmup.iterationCount);
    writefln("Sampling draws per group       %d", fit.drawCount);

    auto work = McmcWorkspace(fit.drawCount);
    auto results = new Summary[fit.length];
    enforce(summarizeParameters(fit, work, results), "Check output and workspace sizes");
    foreach (i, s; results)
        writefln("%-12s mean %6.2f   R-hat %.3f   bulk ESS %.0f   tail ESS %.0f",
            fit.names[i], s.mean, s.rhat, s.bulk, s.tail);

    // Preserve the shared baseline by subtracting within each draw.
    auto effect = paired!((t, c) => t - c)(fit["treatment"], fit["control"]);
    double[2] bounds;
    auto s = summarizeDraws(effect, work, [.05, .95], bounds[]);
    writefln("Mean effect %.2f   MCSE %.3f   90%% interval [%.2f, %.2f]",
        s.mean, s.mcse, bounds[0], bounds[1]);
    writefln("Median effect %.2f   scaled MAD %.2f", s.median, s.mad);
    writefln("Relative bulk ESS %.3f   relative tail ESS %.3f",
        relativeEss(effect, s.bulk), relativeEss(effect, s.tail));
    writefln("Local ESS for the second quartile %.0f", essLocal(effect, .25, .5, work));
    writefln("Probability of an effect above 1    %.3f", probability!(v => v > 1)(effect));
    assert(fit.drawCount == chains * samples);
    assert(s.mean > 1.9 && s.mean < 2.1 && s.sd > 1.4 && s.sd < 1.6);
}
