# Using Mir slices

[Back to DPosterior](../README.md) · [Named draws](#named-draws) · [Structured variables](#structured-variables)

If you already have a two-dimensional Mir slice indexed by chain and iteration, pass it directly to a core estimator. Add the adapter for named three-dimensional data or to convert DPosterior results to Mir views.

```sdl
dependency "dposterior:mir" version="~>0.1.1"
```

The adapter includes the core library. Use `import posterior;` for the estimators and `import posterior.mir;` for the adapters. From a checkout, run `dub run --root=examples/mir`.

## Named draws

This example reshapes 14 values into two chains, seven saved rows and one column. The first row in each chain is warmup. The first call prints 99 and the summary uses the 12 remaining values.

```d run=mir
import posterior;
import posterior.mir;
import mir.ndslice : sliced;
import std.stdio : writeln;

void main()
{
    auto saved = [99., 1, 3, 2, 6, 4, 5, 99, 2, 4, 1, 5, 3, 7];
    auto draws = asDraws(saved.sliced(2, 7, 1), ["theta"], 1);
    auto theta = draws["theta"];
    writeln(draws.warmup["theta"][0, 0]);
    writeln(summarizeDraws(theta));
}
```

## Structured variables

Suppose `fit` is a `Draws` result with scalar columns `theta` and `alpha`, a vector `beta` and a matrix `Sigma`.

For DPosterior’s [shared Draws](draws.md#reusing-a-column-layout), choose the rank when requesting a structured slice. The rank counts only component axes. A mismatch throws. All views borrow the original values and preserve their qualifiers. Keep storage alive and stable.

```d
import posterior.mir;

auto theta = fit["theta"].asSlice;       // chain, iteration
auto beta = fit["beta"].asSlice!1;       // chain, iteration, element
auto sigma = fit["Sigma"].asSlice!2;     // chain, iteration, row, column
auto draws = fit.asMir;
auto alpha = draws["alpha"];             // native scalar matrix
auto trace = fit.select("theta").all.asMir["theta"];
```

For CmdStanD, see the [client guide](clients.md#cmdstand-v040).
