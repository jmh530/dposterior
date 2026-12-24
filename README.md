# DPosterior

DPosterior summarizes posterior draws and computes Markov chain Monte Carlo (MCMC) diagnostics in D. The core uses only Phobos. You can work directly with arrays, strided columns or separate chain buffers.

[Documentation](https://jmh530.github.io/dposterior/) · [API reference](https://jmh530.github.io/dposterior/posterior.html) · [DUB package](https://code.dlang.org/packages/dposterior)

## Get started

Add the core library to your project's `dub.sdl`.

```sdl
dependency "dposterior" version="~>0.1.1"
```

You can now run the [summary program](#summarize-posterior-draws) in your project. To try the [core example](examples/core/app.d) without setting up a project, use the repository checkout.

```sh
git clone https://github.com/jmh530/dposterior.git
cd dposterior
dub run --root=examples/core
```

The summary and paired comparison below work with DUB release **0.1.1**.

These docs follow `master`. Use a [local checkout](docs/usage.md#local-checkout) for the standalone [views subpackage](docs/usage.md#draw-views-only) and the [sampler event counters](docs/usage.md#check-one-sampler-chain). See [unreleased changes](CHANGELOG.md#unreleased) for differences in energy diagnostics.

## Summarize posterior draws

Put one chain in each row and one post-warmup iteration in each column. All chains must have the same length.

```d run=core
import posterior;
import std.stdio : writeln;

void main()
{
    auto x = [[1., 3, 2, 6, 4, 5], [2., 4, 1, 5, 3, 7]];
    auto summary = summarizeDraws(x);
    writeln("Median: ", summary.median);                  // 3.5
    writeln("Pr(x > 3): ", probability!(v => v > 3)(x)); // 0.5
    writeln("90% interval: ", equalTailed(x, .90));      // Interval(1, 6.45)
}
```

The summary also includes the mean, sample standard deviation, scaled median absolute deviation, R-hat, bulk and tail effective sample sizes, and the Monte Carlo standard error of the mean. These two short chains illustrate the calls. Use longer, independent chains to [assess mixing and precision](docs/analysis.md#diagnostics).

## Compare two groups

What is the probability that treatment improves the outcome by more than one unit? In the [paired example](examples/analysis/app.d), treatment and control share an uncertain baseline. Subtracting values from the same chain and iteration cancels that baseline.

```sh
dub run --root=examples/analysis
```

The example saves 50 warmup rows per chain. Looking up `"treatment"` and `"control"` by name skips those rows, leaving 4,000 sampling draws per group. The example reuses the same workspace for both groups and their difference.

```d
auto effect = paired!((t, c) => t - c)(fit["treatment"], fit["control"]);
double[2] bounds;
auto summary = summarizeDraws(effect, work, [.05, .95], bounds[]);
auto probabilityAboveOne = probability!(v => v > 1)(effect);
```

In this simulation, **74.4%** of the paired differences exceed one unit. The central 90% credible interval runs from −0.47 to 4.42. It includes zero even though most draws favor treatment. See [posterior probabilities](docs/analysis.md#posterior-probabilities) for how to estimate the probability of crossing a threshold.

## Guides and API reference

Start with the [core API](source/posterior/package.d) or [build the searchable documentation](site/README.md). The core includes draw views and estimators. Add Mir for slice adapters or the standalone functional package for argument binding.

| Task | Start here |
| --- | --- |
| Choose a statistic or install optional packages | [Usage and configuration](docs/usage.md) |
| Select variables, exclude warmup or reuse a layout | [Working with draws](docs/draws.md) |
| Interpret diagnostics and choose a workspace | [Statistical guide](docs/analysis.md) |
| Analyze DStan results or CmdStan CSV files | [Client examples](docs/clients.md) |
| Use Mir slices without copying observations | [Mir adapter](docs/mir.md) |
| Bind arguments to an estimator | [Argument binding](docs/functional.md) |
| Compare FFT backends | [Set up dfft](docs/usage.md#optional-dfft-backend) · [Benchmarks](benchmarks/README.md) |

[Testing and API documentation](CONTRIBUTING.md) · [Validation](docs/validation.md) · [Changelog](CHANGELOG.md) · [BSD-3-Clause](LICENSE) · [Third-party notices](THIRD_PARTY_NOTICES.md)

DPosterior uses BSD-3-Clause starting with 0.1.1. [Version 0.1.0](https://github.com/jmh530/dposterior/blob/v0.1.0/LICENSE) remains under Apache-2.0.
