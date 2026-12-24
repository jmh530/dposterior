# Changelog

## Unreleased

The new `dposterior:views` subpackage provides draw storage, selection and transformations without building the statistical modules. The main package still exports the same API. When compiling the core directly, add `-Iviews/source` alongside `-Isource`.

Added `countDivergences` and `countMaxDepthHits` for individual sampling chains. The [E-BFMI estimator](docs/analysis.md#energy-diagnostics) now uses the energy trace’s floating-point type for both the calculation and the result. Version 0.1.1 returned `double`. Convert integer energies to a floating-point type before calling `eBfmi`.

Fixed rounding of subnormal means and sample standard deviations on LDC. Two distinct draws near zero could produce a sample standard deviation of zero.

## 0.1.1 (2026-12-20)

DPosterior and its `mir` and `functional` subpackages now use the [BSD 3-Clause License](LICENSE). The [v0.1.0 release](https://github.com/jmh530/dposterior/blob/v0.1.0/LICENSE) remains available under Apache-2.0. The [DStan notice](THIRD_PARTY_NOTICES.md) is unchanged.

## 0.1.0 (2026-12-20)

Initial release of dposterior, a D library for analyzing posterior draws. The core depends only on Phobos. The optional `dposterior:mir` package adds Mir ndslice support.

The standalone `dposterior:functional` subpackage provides `bindArgs` for trailing arguments and `Unbound` for explicit argument positions.

### Working with draws

- Analyze chain-by-iteration arrays, strided columns and separate chain buffers without copying observations.
- Keep saved warmup and sampling draws together with `Draws` or `asDraws`, or combine separate phase buffers with `fromPhases`. Named access defaults to sampling draws.
- Select scalar columns and structured components by name. Reuse a `DrawLayout` across fits with the same column order.
- Convert borrowed results to Mir views with `asMir` and `asSlice`. Keep the underlying data alive and its shape stable while using a view.

### Estimation and diagnostics

- Standalone quantile ESS, quantile MCSE, tail ESS and local ESS use partial selection to avoid sorting all draws in common cases. They reuse the existing workspace.
- Quantile MCSE returns positive zero for equal endpoints, including a mix of positive and negative zeros.
- Include scaled median absolute deviation in default summaries or request it with `Statistic.mad`. It shares the sorted draws with the median and quantiles.
- Summarize one quantity or a collection. Compute quantiles, equal-tailed and shortest contiguous intervals, and empirical probabilities. Use `paired` for transformations that preserve chain and iteration alignment.
- Compute split and rank-normalized R-hat, bulk and tail ESS, ESS and Monte Carlo standard errors for means, standard deviations and quantiles, and per-chain E-BFMI.
- Estimate local ESS for a quantile interval with `essLocal`. Adjacent intervals assign shared boundary ties to the lower interval.
- Use `relativeEss` to express any ESS estimate per draw retained after splitting.
- Include ties in the corresponding lower or upper tail and use squared deviations for SD diagnostics, following R posterior 1.8.1.
- Reuse `McmcWorkspace` for repeated analysis and optionally allocate FFT buffers for persistent chains. Batch summaries reject insufficient workspace or mismatched output lengths before writing results.
- Process two split traces per forward transform in the built-in FFT with no extra workspace. Select the optional `dfft` configuration with the DUB package `dfft ~>0.3.0` for further acceleration on persistent chains.

### Getting started

Run the [paired analysis example](examples/analysis/app.d) with `dub run --root=examples/analysis`. See the [analysis guide](docs/analysis.md) for estimator definitions and the [validation notes](docs/validation.md) for compiler versions, reference checks and optional client examples.
