# dposterior

Analyze posterior draws in D with Phobos alone. Start with native arrays, independent chain buffers, Phobos `evenChunks` or a borrowed strided column. Use a named collection to keep track of saved warmup, or pass post-warmup matrices directly. The core needs no Mir, Stan, R or Python.

## Installation

DPosterior uses [BSD-3-Clause](#license) starting with 0.1.1. The examples below use `~>0.1.1` to exclude version 0.1.0, which uses Apache-2.0.

Choose one configuration for your project's `dub.sdl`. If 0.1.1 is unavailable on DUB, [run locally](#run-locally) from this checkout.

For the standalone core, use

```sdl
dependency "dposterior" version="~>0.1.1"
```

For the core with Mir ndslice support, use

```sdl
dependency "dposterior:mir" version="~>0.1.1"
```

For [argument binding](#binding-arguments) alone, use the standalone subpackage. Add the core dependency as well if you want to bind arguments to posterior estimators.

```sdl
dependency "dposterior:functional" version="~>0.1.1"
```

To combine Mir with the [optional dfft backend](#optional-dfft-backend), use all four lines. DUB needs the direct core dependency to apply the configuration. For dfft without Mir, omit only the `dposterior:mir` line.

```sdl
dependency "dposterior" version="~>0.1.1"
dependency "dposterior:mir" version="~>0.1.1"
dependency "dfft" version="~>0.3.0"
subConfiguration "dposterior" "dfft"
```

## Run locally

From this checkout run `dub run --root=examples/core`. In another project add a path dependency in `dub.sdl`, adjusting the path to this checkout.

```sdl
dependency "dposterior" path="../dposterior"
```

```d
import posterior;
import std.stdio : writeln;

void main()
{
    auto x = [[1., 3, 2, 6, 4, 5], [2., 4, 1, 5, 3, 7]];
    auto work = McmcWorkspace(12);
    writeln(summarizeDraws(x, work));
    writeln(equalTailed(x, .90));
    writeln(probability!(v => v > 3)(x));
}
```

These tiny examples illustrate the API. Use substantially longer chains for inference. Diagnostics require a rectangular matrix indexed by **chain, then post-warmup iteration**. Intervals and probabilities also accept a single series.

### Compare two groups

Run `dub run --root=examples/analysis` for a [complete analysis](examples/analysis/app.d) with four synthetic chains. Each group shares an uncertain baseline. The example excludes 50 saved warmup rows per chain and reuses a workspace to summarize 4,000 sampling draws per group.

```d
auto effect = paired!((t, c) => t - c)(fit["treatment"], fit["control"]);
double[2] bounds;
auto summary = summarizeDraws(effect, work, [.05, .95], bounds[]);
auto probabilityAboveOne = probability!(v => v > 1)(effect);
```

Pairing draws from the same chain and iteration cancels the shared baseline. The effect distribution has mean 2 and standard deviation 1.5. Its central 90% interval includes zero even though roughly three quarters of draws exceed one.

## Choose an operation

| Import | Operations |
| --- | --- |
| `posterior.diagnostics` | `splitRhat`, `rhat`, `essBulk`, `essTail`, `essMean`, `essSd`, `essQuantile`, `essLocal`, `relativeEss`, `mcseMean`, `mcseSd`, `mcseQuantile`, per-chain `eBfmi` |
| `posterior.summary` | `summarizeDraws`, `summarizeParameters`, `Statistic` flags and `Summary` |
| `posterior.interval` | `posteriorQuantile`, `equalTailed`, `shortestInterval` |
| `posterior.probability` | `probability!predicate`, `probabilityGreater` |
| `posterior.collection` | `asDraws`, `fromPhases`, phase and variable selection |
| `posterior.result` | `Draws`, `DrawLayout`, `Variable`, shared storage and component lookup |
| `posterior.draws` | `drawColumn`, `pooled`, `paired!fun` |

`import posterior;` brings in all seven. See [definitions and numerical limits](docs/analysis.md) before interpreting ESS for short, discrete or antithetic series. Invalid scalar estimates return NaN. The library supplies no model-specific warning thresholds.

The default summary reports the median and a robust measure of spread, the median absolute deviation (MAD) scaled by 1.4826. To request just those two values, use

```d
auto robust = summarizeDraws!(Statistic.median | Statistic.mad)(x, work);
writeln(robust.median, " ", robust.mad);
```

Use `essLocal(effect, .25, .5, work)` to check how efficiently the chains visit the second quartile of the effect distribution. The bounds are probabilities. See [local ESS](docs/analysis.md#local-ess) for how ties are handled.

Use `relativeEss(effect, summary.bulk)` in the paired example to get bulk ESS per draw retained after splitting. The helper reuses the estimate and excludes one middle draw per odd-length chain. See [relative ESS](docs/analysis.md#relative-ess) for the denominator and interpretation.

## Borrowing draws

A collection tracks scalar names and the number of saved warmup rows per chain. Named access defaults to sampling rows. Keep the backing buffers alive and their shape stable while using a view.

### DStan v0.2.0

With [DStan v0.2.0](https://github.com/jmh530/dstan/tree/v0.2.0), pass the four fields of the sampling result to `asDraws`. It borrows the contiguous array in chain, saved row, column order. No transpose or copy of the observations is needed.

This example uses a synthetic result so it runs without TinyStan. See the [DUB manifest](docs/validation.md#published-dstan-v020) to run it locally. In an application, replace the constructor with `auto fit = model.sample(options);`. Set `options.saveWarmup = true` before sampling to keep warmup.

```d
import dstan : Draws;
import posterior : asDraws, summarizeDraws;

void main()
{
    auto fit = Draws([99., 1, 2, 88, 3, 4], ["theta"], [2, 3, 1], 1);
    auto draws = asDraws(fit.values, fit.shape, fit.names, fit.savedWarmup);
    assert(summarizeDraws(draws["theta"]).mean == 2.5);
    assert(draws.warmup["theta"][1][0] == 88);
    assert(draws.all["theta"][1][1] == 3);
    assert(&draws["theta"][1][0] == &fit.values[4]);
}
```

Use distinct, nonempty flattened names such as `draws["beta.1"]` with this adapter. For standalone data in the same order, use `asDraws(values, [chains, savedRows, columns], names, savedWarmup)`.

### Shared Draws

DPosterior provides `posterior.result.Draws` directly. The [unreleased DStan integration](docs/validation.md#shared-result-integration) re-exports this type through `import dstan;`. With that draft, you can select variables directly from a sampling result. This example assumes the model has scalar outputs named `theta` and `sigma`.

```d
import posterior : summarizeDraws;

auto fit = model.sample(options);
auto theta = fit["theta"];               // sampling only
auto warm = fit.warmup["theta"];         // empty if warmup was discarded
auto trace = fit.all["theta"];           // warmup then sampling, per chain
auto selected = fit.select("theta", "sigma");
auto results = summarizeDraws(selected);  // results[i] corresponds to selected.names[i]
```

`Draws` builds one name index. Copies, phase changes and Mir conversions share it. If a name occurs more than once, lookup returns the first matching column. Use a numeric index to access later matches.

For all columns, call `summarizeDraws(fit)` directly. This returns one summary per flattened column in `fit.names` order, including diagnostics. A selection allocates its own index, so reuse it when analyzing the same subset repeatedly.

Use `fit.select("beta", "sigma")` to expand a vector followed by a scalar. A group requires contiguous one-based dotted coordinates in first-index-fastest order. For example, `fit["beta"].component(0)` and `fit["beta.1"]` identify the same scalar. Pass a scalar to `rhat` or `summarizeDraws`. A variable’s `length` always counts chains. Scalar indexing of an entire group throws an exception. Use `summarizeDraws(fit.select("beta"))` for all components, or `fit["beta"].component(0)` for one. Missing or misordered groups remain available by exact column name.

For compiler-checked `@nogc` access through `fit["theta"]`, see [named access and DIP1008](docs/analysis.md#named-access-and-nogc). The preview is optional.

### Read CmdStan CSV files

The [CSV example](examples/cmdstand/app.d) expects a checkout at `../cmdstand` with `FitVariable.series` (tested at `d279c4b`). For [CmdStanD v0.4.0](https://github.com/jmh530/cmdstand/tree/v0.4.0), use the column example below instead. Pass a scalar name followed by one CSV per chain. No CmdStan installation is needed.

```sh
dub run --root=examples/cmdstand -- theta chain1.csv chain2.csv
```

```d
import cmdstan : variable, DrawPhase;
import posterior;

auto samples = fit.variable("theta").series;
auto warmup = fit.variable("theta", DrawPhase.warmup).series;
auto draws = fromPhases([samples], [warmup], ["theta"]);
auto result = summarizeDraws(draws["theta"]);
```

Each call to `series` allocates the outer array of traces and borrows each chain's numeric storage. Reuse `samples` directly for sampling-only analysis. For a structured variable, `fit.variable("beta").series(0)` selects the first component.

For [CmdStanD v0.4.0](https://github.com/jmh530/cmdstand/tree/v0.4.0), use the column API to retain both phases.

```d
import cmdstan : column, DrawPhase;
import posterior;

auto draws = fromPhases(
    [fit.column("theta").byChain],
    [fit.column("theta", DrawPhase.warmup).byChain],
    ["theta"]);
auto result = summarizeDraws(draws["theta"]);
```

### Standard deviation diagnostics with CmdStanD

[CmdStanD v0.4.0](https://github.com/jmh530/cmdstand/tree/v0.4.0) stores phases separately. Pass the sampling chains for one scalar directly to DPosterior to estimate the effective sample size and Monte Carlo standard error of its posterior standard deviation.

```d
import cmdstan : column;
import posterior : essSd, mcseSd, McmcWorkspace;

auto traces = fit.column("theta").byChain;
auto work = McmcWorkspace(traces.length * traces[0].length);
auto effectiveSize = essSd(traces, work);
auto standardError = mcseSd(traces, work);
```

This example assumes at least one chain. For a single estimate, `mcseSd(traces)` allocates its own scratch space.

### Optional dfft backend

The built-in FFT processes two split traces per forward transform. For long, persistent chains, [dfft can further reduce ESS and MCSE computation time](docs/analysis.md#fft-backends). DUB can fetch [dfft 0.3.0](https://code.dlang.org/packages/dfft) from the registry. For an application next to a local dposterior checkout, add the following to the application's `dub.sdl`.

```sdl
dependency "dposterior" path="../dposterior"
dependency "dfft" version="~>0.3.0"
subConfiguration "dposterior" "dfft"
```

Keep the direct `dposterior` dependency even when using `dposterior:mir` so DUB applies the configuration. Adding dfft alone leaves the built-in FFT selected.

Pass `McmcWorkspace(totalDraws, iterationsPerChain)` to the usual diagnostics or summaries. Both backends start with direct lag sums and switch to an FFT only for sufficiently long lag sequences. The one-argument workspace always uses direct sums. The default build uses its own FFT and has no dfft dependency.

Run `dub run --root=examples/dfft --build=release` to [compare the results with direct sums](examples/dfft/app.d).

### Optional Mir adapter

If you already have a two-dimensional Mir slice, pass it directly. To use named collections with a three-dimensional ndslice, select the following dependency, which also brings in the core. Run `dub run --root=examples/mir` to try it.

```sdl
dependency "dposterior:mir" path="../dposterior"
```

```d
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

With the CmdStanD checkout above, import `cmdstan : variable` and `cmdstan.mir : cmdSlice = asSlice`. Use `fit.variable("theta").cmdSlice(0)[0 .. $]` for a Mir view of the first chain. CmdStanD v0.4.0 provides a matrix across chains via `fit.variable!0("theta").cmdSlice`.

For DPosterior’s [shared Draws](#shared-draws), choose the rank when requesting a structured slice. The rank counts only component axes. A mismatch throws. All views borrow the original values and preserve their qualifiers. Keep storage alive and stable.

```d
import posterior.mir;

auto theta = fit["theta"].asSlice;       // chain, iteration
auto beta = fit["beta"].asSlice!1;       // chain, iteration, element
auto sigma = fit["Sigma"].asSlice!2;     // chain, iteration, row, column
auto draws = fit.asMir;
auto alpha = draws["alpha"];             // native scalar matrix
auto trace = fit.select("theta").all.asMir["theta"];
```

## Binding arguments

To reuse an estimator at a given probability, add both local dependencies.

```sdl
dependency "dposterior" path="../dposterior"
dependency "dposterior:functional" path="../dposterior"
```

```d
import posterior : essQuantile, posteriorQuantile;
import posterior.functional : bindArgs, Unbound;

void main() @safe
{
    auto x = [[1., 2, 3, 4, 5, 6]];
    alias lower = bindArgs!(posteriorQuantile, .25);
    assert(lower(x) == 2.25);

    double p = .5;
    alias ess = bindArgs!(essQuantile, p);
    assert(ess(x) == essQuantile(x, .5));
    p = .25;
    assert(ess(x) == essQuantile(x, .25));

    alias at = bindArgs!(posteriorQuantile, x, Unbound);
    assert(at(.75) == 4.75);
}
```

By default, the adapter appends bound arguments after the call arguments. Use `Unbound` to mark explicit positions, filled from left to right. Binding a variable reads its current value on each call. Give a runtime expression such as `1 - p` a local name before binding it. Keep the variable and its backing storage alive while using the adapter.

If the target returns a borrowed view or saves a reference, keep the backing storage alive for as long as that reference is used. For example, a view of a local array can be read inside the function, but must not be returned. Use `@safe` with `-preview=dip1000` to check for escaping stack references.

Call arguments are evaluated before entering the adapter, even when the target parameter is `lazy`. For example, `bound(++count)` increments `count` even if the target ignores its argument. Use a direct call when you need D's lazy evaluation semantics.

Run `dub test :functional --skip-registry=all` to test the adapter independently. Run `dub run --root=examples/binding --skip-registry=all` for a [working example](examples/binding/app.d) that reuses scratch buffers and checks quantiles, ESS and MCSE against direct calls.

## More

- [Choosing statistics, preserving pairing and reusing memory](docs/analysis.md)
- [Reference generation, compiler matrix and client probes](docs/validation.md)
- [Performance measurements and reproduction](benchmarks/README.md)
- [Changelog](CHANGELOG.md)

Run `dub test` for the core and `dub test :mir` for the adapter. Generate module documentation with `dub build --build=docs` and `dub build :mir --build=docs`. Open `docs/package.html` for the core API and `docs/mir.html` for the optional adapter. The client probes and benchmarks are separate opt-in programs.

## License

DPosterior uses the [BSD 3-Clause License](LICENSE). The shared result implementation in [posterior.result](source/posterior/result.d) retains the [original DStan notice](THIRD_PARTY_NOTICES.md). The [v0.1.0 release](https://github.com/jmh530/dposterior/blob/v0.1.0/LICENSE) remains under Apache-2.0.
