# Using DStan and CmdStanD results

[Back to DPosterior](../README.md) · [DStan 0.2.0](#dstan-v020) · [CmdStanD 0.4.0](#cmdstand-v040) · [Development examples](#development-examples)

DStan stores all columns for a saved row together. CmdStanD can expose each scalar as a separate trace for each chain. DPosterior can read both layouts directly. Keep the original buffers alive and exclude warmup when computing diagnostics.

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

## Development examples

The following examples require client APIs beyond the versions above. Check the client version before using them.

### DStan with shared Draws

DPosterior provides `posterior.result.Draws` directly. The [unreleased DStan integration](validation.md#shared-result-integration) re-exports this type through `import dstan;`. With that draft, you can select variables directly from a sampling result. The excerpt assumes you have a loaded model with scalar outputs named `theta` and `sigma` and have configured `options` for sampling.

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
