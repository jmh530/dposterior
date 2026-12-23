import posterior.result : Draws;
import posterior.draws : pooled;
import std.exception : enforce;
import std.stdio : writeln;

// A views-only application should have no access to the estimators.
static assert(!__traits(compiles, () { import posterior.summary; }));

void main()
{
    // Each chain starts with one saved warmup draw.
    auto values = [99., 1, 3, 98, 5, 7];
    auto fit = Draws(values, ["theta"], [2, 3, 1], 1);
    auto theta = fit["theta"];
    enforce(fit.warmup["theta"][1][0] == 98);
    enforce(&theta[1][0] == &values[4]);

    auto samples = pooled(theta);
    enforce(samples.length == 4 && samples[2] == 5);
    foreach (i; 0 .. samples.length)
        writeln(samples[i]);
}
