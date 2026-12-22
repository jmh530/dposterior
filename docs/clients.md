# Using DStan and CmdStanD results

[Back to DPosterior](../README.md) · [DStan 0.3.0](#dstan-v030) · [DStan 0.2.0](#dstan-v020) · [CmdStanD 0.4.0](#cmdstand-v040) · [Development examples](#development-examples)

DStan stores all columns for a saved row together. CmdStanD can expose each scalar as a separate trace for each chain. DPosterior can read both layouts directly. Keep the original buffers alive and exclude warmup when computing diagnostics.

## DStan v0.3.0

[DStan v0.3.0](https://github.com/jmh530/dstan/tree/v0.3.0) re-exports `posterior.result.Draws` through `import dstan;`. You can select variables directly from a sampling result. The excerpt assumes you have a loaded model with scalar outputs named `theta` and `sigma` and have configured `options` for sampling.

```d
import posterior : summarizeDraws;

auto fit = model.sample(options);
auto theta = fit["theta"];               // sampling only
auto warm = fit.warmup["theta"];         // empty if warmup was discarded
auto trace = fit.all["theta"];           // warmup then sampling, per chain
auto selected = fit.select("theta", "sigma");
auto results = summarizeDraws(selected);  // results[i] corresponds to selected.names[i]
```

See [working with draws](draws.md) for structured names, selection costs and allocation-free lookup.

## DStan v0.2.0

With [DStan v0.2.0](https://github.com/jmh530/dstan/tree/v0.2.0), pass the four fields of the sampling result to `asDraws`. It borrows the contiguous array in chain, saved row, column order. No transpose or copy of the observations is needed.

This example uses a synthetic result so it runs without TinyStan. See the [DUB manifest](validation.md#published-dstan-v020) to run it locally. In an application, replace the constructor with `auto fit = model.sample(options);`. Set `options.saveWarmup = true` before sampling to keep warmup.

```d run=dstan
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

## CmdStanD v0.4.0

Assume `fit` is a CmdStanD result with a scalar column named `theta`. For sampling draws alone, use `fit.column("theta").byChain`.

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

The optional Mir adapter provides a matrix across chains via `fit.variable!0("theta").cmdSlice`. Import `cmdstan : variable` and `cmdstan.mir : cmdSlice = asSlice` first.

## Sampler diagnostics

These examples need the development version of DPosterior for the event counters. With DStan v0.3.0 and a NUTS result containing all three columns, replace the counting loop with calls on the sampling views. Use the configured depth and keep chain IDs for display.

```d
import posterior : countDivergences, countMaxDepthHits, eBfmi;

auto divergences = countDivergences(fit["divergent__"][c]);
auto hits = countMaxDepthHits(fit["treedepth__"][c], options.maxTreeDepth);
auto energyRatio = eBfmi(fit["energy__"][c]);
```

DStan's Mir example assumes valid inputs and requires both event columns. A missing name throws on lookup. For partial results, select only available columns. Unlike a simple equality or threshold test, an invalid observation makes that entire [count unavailable](analysis.md#sampler-diagnostics).

CmdStanD v0.4.0 already provides `fit.samplerDiagnostics`. For an individual metric, use `fit.column(name).byChain[c]` or borrow from a single chain. This example handles an absent depth column or limit.

```d
import posterior : countMaxDepthHits;
import std.algorithm : canFind;
import std.typecons : Nullable;

auto chain = fit.chain(c);
auto meta = chain.metadata;
Nullable!size_t hits;
if (meta.algorithm == "hmc" && meta.engine == "nuts" &&
    !meta.maxDepth.isNull && chain.columnNames.canFind("treedepth__"))
    hits = countMaxDepthHits(chain.column("treedepth__"), meta.maxDepth.get);
```

Keep the algorithm checks in the client. Static HMC has no NUTS depth statistic. CmdStanD skips HMC diagnostics for fixed-parameter and unknown algorithms. Map `eBfmi` NaN to a null `Nullable!double`. Compute totals and minimum E-BFMI only when every chain supplies the corresponding metric.

## Development examples

### Read CmdStan CSV files

The [CSV example](../examples/cmdstand/app.d) expects a checkout at `../cmdstand` with `FitVariable.series` (tested at `d279c4b`). For [CmdStanD v0.4.0](https://github.com/jmh530/cmdstand/tree/v0.4.0), use the [column example](#cmdstand-v040) instead. Pass a scalar name followed by one CSV per chain. No CmdStan installation is needed.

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

With the CmdStanD checkout above, import `cmdstan : variable` and `cmdstan.mir : cmdSlice = asSlice`. Use `fit.variable("theta").cmdSlice(0)[0 .. $]` for a Mir view of the first chain.
