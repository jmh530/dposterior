// Reuse a probability and scratch buffers across quantile estimates.
import posterior : McmcWorkspace, asDraws, essQuantile, mcseQuantile, posteriorQuantile;
import posterior.functional : bindArgs, Unbound;
import std.exception : enforce;
import std.stdio : writefln;

void main() @safe
{
    auto fit = asDraws([
        99., 1, 3, 2, 6, 4, 5, 9, 8, 7, 10, 14, 12, 11, 15, 13, 16,
        99., 2, 4, 1, 5, 3, 7, 6, 9, 8, 10, 16, 11, 12, 14, 13, 15
    ], [2, 17, 1], ["theta"], 1);
    auto theta = fit["theta"];
    auto work = McmcWorkspace(fit.drawCount);
    auto scratch = new double[fit.drawCount];

    alias quantileAt = bindArgs!(posteriorQuantile, theta, Unbound, scratch);
    double p;
    alias ess = bindArgs!(essQuantile, p, work);
    alias mcse = bindArgs!(mcseQuantile, p, work);

    foreach (level; [.25, .5, .75])
    {
        p = level;
        const estimate = quantileAt(level);
        const effective = ess(theta);
        const error = mcse(theta);
        enforce(estimate == posteriorQuantile(theta, level));
        enforce(effective == essQuantile(theta, level));
        enforce(error == mcseQuantile(theta, level));
        writefln("p %.2f   quantile %.2f   ESS %.2f   MCSE %.2f",
            level, estimate, effective, error);
    }
}
