# Choosing an operation

[Back to DPosterior](../README.md) · [Summaries](#summarize-one-quantity) · [Installation](#installation) · [FFT backend](#optional-dfft-backend)

Start with `import posterior;` to use all seven core modules. For a smaller set of names, import just the functions you need, for example `import posterior : equalTailed, probability;`.

| Question | Operation |
| --- | --- |
| Which estimates should I report together? | [Summarize one quantity](#summarize-one-quantity) with `summarizeDraws` or [summarize a batch](draws.md#working-directly-with-storage) with `summarizeParameters`. |
| Where is most of the posterior mass? | `equalTailed(x, .90)` gives the central 90% interval. `shortestInterval(x, .90)` searches for the narrowest contiguous interval. |
| How often does a draw meet a condition? | `probability!(v => v > 3)(x)` gives the fraction above three. |
| How do two quantities differ within a draw? | [Pair values by chain and iteration](draws.md#pairing-draws) before summarizing the difference. |
| Are chains mixing? | Inspect `rhat(x)` alongside bulk and tail effective sample sizes. |
| How much simulation error remains? | Match the error estimate to the statistic, for example `mcseMean(x)` for the mean. |

## Summarize one quantity

For one estimate, let DPosterior allocate scratch space. For repeated calls, allocate a workspace once with capacity for all draws of one scalar across all chains.

```d run=core
import posterior;
import std.stdio : writeln;

void main()
{
    auto x = [[1., 3, 2, 6, 4, 5], [2., 4, 1, 5, 3, 7]];
    auto work = McmcWorkspace(12);
    auto robust = summarizeDraws!(Statistic.median | Statistic.mad)(x, work);
    writeln(robust.median, " ", robust.mad);
    writeln(equalTailed(x, .90));
    writeln(probability!(v => v > 3)(x));
}
```

The default summary already includes the median and scaled median absolute deviation (MAD). Selecting just those fields skips the diagnostics. For many quantities, see [batch summaries](draws.md#working-directly-with-storage).

In the [paired example](../examples/analysis/app.d), `essLocal(effect, .25, .5, work)` measures how efficiently the chains visit the second quartile. Use `relativeEss(effect, s.bulk)` to express bulk ESS per draw retained after splitting. See [local ESS](analysis.md#local-ess) and [relative ESS](analysis.md#relative-ess) for boundaries and denominators.

## Check one sampler chain

The two event counters require this development checkout. Pass a single retained trace to each function. Arrays and strided columns are borrowed only during the call. No workspace is needed.

```d run=core
import posterior;
import std.math : abs;

void main()
{
    auto draws = asDraws([1., 99, 1e200, 0, 2, 1, 1, 4, 2, 0, 5, 4],
        [1, 4, 3], ["divergent__", "treedepth__", "energy__"], 1);
    assert(countDivergences(draws["divergent__"][0]).get == 1);
    assert(countMaxDepthHits(draws["treedepth__"][0], 4).get == 2);
    assert(abs(eBfmi(draws["energy__"][0]) - 15.0 / 14) < 1e-14);
}
```

The first saved row is warmup. Of the three retained rows, one diverged and two reached or exceeded the configured limit. Energy changes have squared sum 5 and the centered energies have squared sum 14/3. See [sampler diagnostics](analysis.md#sampler-diagnostics) for invalid inputs and [client examples](clients.md#sampler-diagnostics) for applying per-chain settings.

## Core modules

| Import | Operations |
| --- | --- |
| [`posterior.diagnostics`](../source/posterior/diagnostics.d) | `splitRhat`, `rhat`, `essBulk`, `essTail`, `essMean`, `essSd`, `essQuantile`, `essLocal`, `relativeEss`, `mcseMean`, `mcseSd`, `mcseQuantile`, `countDivergences`, `countMaxDepthHits`, `eBfmi` |
| [`posterior.summary`](../source/posterior/summary.d) | `summarizeDraws`, `summarizeParameters`, `Statistic` flags and `Summary` |
| [`posterior.interval`](../source/posterior/interval.d) | `posteriorQuantile`, `equalTailed`, `shortestInterval` |
| [`posterior.probability`](../source/posterior/probability.d) | `probability!predicate`, `probabilityGreater` |
| [`posterior.collection`](../views/source/posterior/collection.d) | `asDraws`, `fromPhases`, phase and variable selection |
| [`posterior.result`](../views/source/posterior/result.d) | `Draws`, `DrawLayout`, `Variable`, shared storage and component lookup |
| [`posterior.draws`](../views/source/posterior/draws.d) | `drawColumn`, `pooled`, `paired!fun` |

Invalid floating-point estimates return NaN. Unavailable event counts return null. See [definitions and numerical limits](analysis.md) before interpreting results for short, discrete or antithetic series. DPosterior supplies no model-specific warning thresholds.

## Installation

Choose a recipe for your application's `dub.sdl`. The constraint `~>0.1.1` excludes the Apache-2.0 release, 0.1.0.

### Standalone core

```sdl
dependency "dposterior" version="~>0.1.1"
```

### Draw views only

Use `dposterior:views` when your library needs to return a `Draws` result or select columns without building the estimators. The main package already includes these views. Applications using `import posterior;` need no changes.

The subpackage is available from a checkout. For a sibling checkout, point DUB at the repository root.

```sdl
dependency "dposterior:views" path="../dposterior"
```

Import `posterior.result` for `Draws` and `DrawLayout`, `posterior.collection` for named selections and phases, or `posterior.draws` for borrowed columns and transformations. The [views example](../examples/views/app.d) pools two chains while skipping saved warmup. Run it from the repository root with `dub run --root=examples/views --skip-registry=all`.

### Core with Mir

Use the [Mir adapter](mir.md) to work with named ndslices.

```sdl
dependency "dposterior:mir" version="~>0.1.1"
```

### Argument binding

For [argument binding](functional.md) alone, use the standalone subpackage. Add the core dependency as well if you want to bind arguments to posterior estimators.

```sdl
dependency "dposterior:functional" version="~>0.1.1"
```

### Mir and dfft

To combine Mir with the [optional dfft backend](#optional-dfft-backend), use all four lines. DUB needs the direct core dependency to apply the configuration. For dfft without Mir, omit only the `dposterior:mir` line.

```sdl
dependency "dposterior" version="~>0.1.1"
dependency "dposterior:mir" version="~>0.1.1"
dependency "dfft" version="~>0.3.0"
subConfiguration "dposterior" "dfft"
```

## Local checkout

If the two projects are siblings, use a path in place of the version. The path is relative to your application's manifest.

```sdl
dependency "dposterior" path="../dposterior"
```

## Optional dfft backend

The built-in FFT processes two split traces per forward transform. For long, persistent chains, [dfft can further reduce ESS and MCSE computation time](analysis.md#fft-backends). DUB can fetch [dfft 0.3.0](https://code.dlang.org/packages/dfft) from the registry. For an application next to a local dposterior checkout, add the following to the application's `dub.sdl`.

```sdl
dependency "dposterior" path="../dposterior"
dependency "dfft" version="~>0.3.0"
subConfiguration "dposterior" "dfft"
```

Keep the direct `dposterior` dependency even when using `dposterior:mir` so DUB applies the configuration. Adding dfft alone leaves the built-in FFT selected.

Pass `McmcWorkspace(totalDraws, iterationsPerChain)` to the usual diagnostics or summaries. Both backends start with direct lag sums and switch to an FFT only for sufficiently long lag sequences. The one-argument workspace always uses direct sums. The default build uses its own FFT and has no dfft dependency.

Run `dub run --root=examples/dfft --build=release` to [compare the results with direct sums](../examples/dfft/app.d). For a paired analysis and a frequency spectrum, see [Mir and dfft](mir.md#mir-and-dfft).
