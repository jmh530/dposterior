# Interpreting posterior summaries and diagnostics

[Back to DPosterior](../README.md) · [Intervals](#summaries-and-intervals) · [Diagnostics](#diagnostics) · [Workspace sizes](#memory-and-limits)

Choose the diagnostic that matches the quantity you plan to report. The posterior standard deviation describes the spread of the draws. The Monte Carlo standard error (MCSE) describes the uncertainty in a numerical estimate due to finite sampling. More draws can reduce the latter even when the posterior spread stays the same.

| To assess | Start with | What to look for |
| --- | --- | --- |
| Agreement across chains | `rhat` | Differences in location or spread can raise R-hat. A value near one alone cannot establish convergence. |
| Sampling efficiency | `essBulk` and `essTail` | Compare the effective sample size (ESS) for the center and the tails. A chain can explore one well and the other poorly. |
| Precision of a reported estimate | `mcseMean`, `mcseSd` or `mcseQuantile` | Compare the error with the precision you need in the units of the quantity. |
| Visits to a region | [Local ESS](#local-ess) | Give the bounds as probabilities, for example 0.25 and 0.5 for the second quartile. |

The examples below assume `import posterior;`, a [matrix of sampling draws](draws.md) called `x` and a workspace `work` sized for all its values.

## Summaries and intervals

The default `Summary` includes the mean, sample standard deviation (SD), median, scaled median absolute deviation (MAD), rank-normalized R-hat, bulk and tail ESS, and MCSE of the mean. Select flags at compile time to skip work you don't need.

If you want a central 90% interval and the median, request the 5th, 50th and 95th percentiles together. In the example below, `q[0]` and `q[2]` hold the endpoints and `q[1]` holds the median. The flags request only the moments and bulk ESS in `s`, so `s.median` is NaN.

```d
double[3] q;
auto s = summarizeDraws!(Statistic.moments | Statistic.bulk)(
    x, work, [.05, .50, .95], q[]);
```

### Choosing an interval

For a central 90% credible interval, use `equalTailed(x, .90)`. To find the narrowest interval containing at least 90% of the draws, use `shortestInterval(x, .90)`.

For N draws and probability p, a type 7 quantile interpolates at zero-based position `(N-1)*p` in the sorted draws. The endpoints give the sample extrema. Standalone and summary quantiles use the same interpolation, which stays between the two neighboring draws even when the exact result cannot be represented as a double.

Equal-tailed intervals use probabilities `(1-mass)/2` and `(1+mass)/2`, with zero mass yielding the median. Interpolated endpoints need not be observed or deliver exact empirical coverage. For a one-sided 95% upper bound, request the 95th percentile. For a 95% lower bound, request the 5th percentile.

The shortest interval scans consecutive windows of `ceil(N*mass)` observations for positive mass through one, breaking width ties toward the lower interval. A point mass may give width zero. A contiguous interval can span a low-density gap between modes. Estimating a potentially disjoint highest-density region would require density or discrete-probability assumptions beyond this operation.

### Posterior probabilities

How likely is an improvement of more than one unit? In the [group comparison](../README.md#compare-two-groups), first subtract control from treatment **within each draw** to preserve their shared uncertainty. Compute quantiles of those differences to get an interval for the effect. Subtracting the groups’ separate quantiles generally gives a different answer.

For equally weighted draws, the fraction of differences above one estimates the probability of that improvement. `probability!(v => v > 1)(effect)` excludes ties. Use `>=` if equality counts. Empty, ragged or nonfinite input gives NaN.

To estimate Monte Carlo error, replace each draw with 1 if the event occurred and 0 otherwise. Keep the original chain and iteration order and pass these indicator chains to `mcseMean`. If every indicator is the same, the error estimate is undefined.

### How summaries reuse work

The median, MAD, requested quantiles, ranks and tail thresholds share one sorted array. R-hat and bulk ESS share normal scores. Folded ranks come from comparing sorted extremes around the central order statistics, preserving ties even for an unrepresentable median.

Mean MCSE makes its own pass. Moments use compensated addition and shifted online variance with binary rescaling. Constant draws retain their original mean exactly.

When scaling large draws down leaves a mean within one machine epsilon of zero in scaled units, the summary rereads the draws. It accumulates their original values in a fixed-size integer buffer before converting the sum back to floating point for division. This preserves small residuals such as the middle term in `[double.max, 1e-25, -double.max]` without allocating a workspace.

`Summary.mad` is 1.4826 times the median of the absolute deviations from the pooled median, following [R's default scaling](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/mad.html). This makes MAD comparable to SD for normal draws. A single draw or a strict majority of identical draws gives zero. All draws count, including the middle iteration of an odd-length chain. Requesting only `Statistic.mad` leaves `Summary.median` as NaN.

Distances increase outward on either side of the median. A binary search finds the central distances in these two ordered sequences without sorting again or allocating another buffer. For an even count, the calculation accounts for half the gap between the central draws separately. This avoids rounding the center first, so results may differ from R when the midpoint is unrepresentable.

## Diagnostics

The definitions follow [Vehtari et al.](https://doi.org/10.1214/20-BA1221), the [Stan analysis manual](https://mc-stan.org/docs/reference-manual/analysis.html) and the [posterior 1.8.1 implementation](https://github.com/cran/posterior/blob/1.8.1/R/convergence.R).

### Splitting chains

DPosterior checks every draw, including the middle draw of an odd-length chain. Split diagnostics then drop that middle draw to give two halves of equal length `h`. Let `N` count all sampling draws and `S` count those retained after splitting. R-hat needs at least two draws per half. ESS and MCSE need at least three. A single chain is accepted, but multiple independent chains give more information about mixing.

### R-hat

Classical split R-hat compares variation within and between half-chains. Let W be the average sample variance within halves and V = W(h−1)/h + the sample variance of the half-chain means. Then `splitRhat` returns √(V/W). If every half is constant but their means differ, the result is positive infinity. If all values are identical, it is NaN. One constant half alone does not invalidate the estimate.

`rhat` takes the larger of two split R-hat estimates. One uses rank-normalized values and the other uses rank-normalized distances from the median of all N draws. Both must be defined.

For each transformation, rank only the retained draws and assign tied values their average rank. Convert each rank to a normal score with the inverse standard normal CDF at (rank−3/8)/(S+1/4). DPosterior reflects upper ranks before division to avoid rounding the probability to one.

DPosterior checks whether the transformed observations are constant. [R posterior 1.8.1](https://github.com/stan-dev/posterior/blob/v1.8.1/R/misc.R#L198-L203) also treats a finite range no larger than machine epsilon times the largest absolute observation as constant. The distinction matters for adjacent floating-point values.

### Effective sample size

The effective sample size estimates how many independent draws would give comparable precision. Divide S by the estimated integrated autocorrelation time. DPosterior caps the result at S log10(S). Negative correlations can make the estimate larger than S.

At lag zero, correlation is one. At positive lag k, use 1 − (W − A[k])/V. To compute A[k], center each half separately, add the products of values k steps apart within each half and divide the total by S. Never wrap across a boundary.

Group correlations into adjacent even and odd lags. Continue while the current pair has a positive sum and its even index plus five is below h. Limit each pair sum to the preceding sum. The estimated time is twice the accumulated sum minus one, plus the terminal even correlation. Drop a negative terminal contribution from a negative pair. If no pair advances, use an integrated time of two, as in R posterior.

### Means and standard deviations

`essBulk` uses rank scores. `essMean` uses the original values. Divide the sample standard deviation of all N draws by the square root of the mean ESS to get `mcseMean`.

`essSd` uses squared deviations Y from the full mean, following [posterior 1.8.1](https://github.com/cran/posterior/blob/1.8.1/R/convergence.R). Version 1.5.0 used absolute deviations for SD ESS but squares for SD MCSE. The first-order approximation for [SD MCSE](https://mc-stan.org/posterior/reference/mcse_sd.html) is `0.5 * sqrt(populationVariance(Y) / (mean(Y) * ESS(Y)))`. If Y is constant, its ESS is undefined.

### Quantiles and tails

Quantile ESS uses the pooled type 7 cutoff before splitting. For probabilities up to and including 0.5, count draws at or below the cutoff. Above 0.5, count draws at or above it. At a fractional position, compare directly with the lower neighbor for the lower tail and the upper neighbor for the upper tail.

This includes ties and avoids changing membership when interpolation rounds to an observed value. For binary draws with a 95th percentile of one, the upper indicator counts the ones.

Tail ESS takes the smaller ESS at 5% and 95% and requires both estimates to be defined. Quantile MCSE uses the same indicators. Inference requires interior probabilities even though descriptive quantiles allow the endpoints.

[Quantile MCSE](https://mc-stan.org/posterior/reference/mcse_quantile.html) takes the .1586553 and .8413447 quantiles of Beta(1 + p ESS, 1 + (1−p) ESS) via Phobos. Multiply by N, round the lower position down and the upper up, clamp to one-based sample ranks, and return half the order-statistic gap. This can be zero for discrete draws. Rounding close to an integer can change the selected rank.

### Sampler diagnostics

Divergences after warmup can signal biased exploration of the posterior. Reaching the maximum tree depth usually signals inefficient sampling. Low E-BFMI can indicate difficulty moving between energy levels. Review [Stan’s diagnostic guidance](https://mc-stan.org/learn-stan/diagnostics-warnings.html) when investigating these warnings.

Use one post-warmup trace per call, in saved iteration order. Keep chains separate even when they have the same length. If you thin the draws, the counts cover only retained transitions and successive energy values may be several transitions apart. Each function reads its own column. When comparing diagnostics, check that the rows match.

The two event counters require a development checkout. `countDivergences` counts ones in a binary trace. `countMaxDepthHits` counts finite nonnegative integer depths greater than or equal to the configured NUTS limit. Both return a `Nullable!size_t`.

A valid trace with no events gives zero. An empty trace, any invalid value or a nonpositive limit makes the affected count null. Check `isNull` before using `get`. Skip missing columns and leave depth hits unavailable when the limit is unknown. The largest observed depth cannot tell you the configured limit.

### Energy diagnostics

[E-BFMI](https://arxiv.org/abs/1604.00695) takes one post-warmup energy series of length at least two. It divides the sum of squared successive changes by the sum of squared deviations from the mean. There is no chain split, concatenation or automatic energy-column selection.

Version 0.1.1 computes and returns a `double`. In this development checkout, `eBfmi` accepts `float`, `double` and `real` traces. It uses the trace's element type for both calculation and result. Choose the precision before calling. For example, write `eBfmi([1.0, 2.0, 4.0])` for a double-precision calculation. Integer traces require explicit conversion. Both DStan and CmdStanD already supply `double` energies.

[CmdStanR 1.0](https://github.com/stan-dev/cmdstanr/blob/v1.0.0/R/utils.R#L396-L432) requires at least three observations and scales this ratio by (n−1)/n. For energies `[1, 2, 3]`, DPosterior returns 1 and CmdStanR returns 2/3. Both leave the diagnostic undefined for constant energy.

### Local ESS

Local ESS measures how efficiently chains estimate the probability of visiting a region of the posterior. Following [Vehtari et al., section 4.3](https://doi.org/10.1214/20-BA1221), form a binary series in the original draw order for each chain. Each draw contributes one inside the region and zero outside. Compute split ESS of these series with the same lag and truncation rules as mean ESS.

```d
auto secondQuartile = essLocal(x, .25, .5, work);
auto efficiency = relativeEss(x, secondQuartile);
```

Pass probabilities satisfying `0 <= lower < upper <= 1`. Both cutoffs are pooled type 7 quantiles computed before splitting. The interval includes its upper cutoff and normally excludes its lower cutoff.

At probability zero, DPosterior includes the sample minimum so adjacent intervals cover every draw exactly once. All ties at a shared boundary go to the lower interval. On discrete data, realized interval probabilities can differ substantially from the requested widths.

When a type 7 cutoff falls between two consecutive sorted draws, comparing against the smaller draw gives the same membership as the exact cutoff. `essLocal` uses that draw directly so rounding an interpolated quantile cannot move a draw across the boundary.

An empty interval, the full range or any other constant indicator after splitting gives NaN. For example, if only a discarded middle draw visits the region, the retained series contains only zeros.

Standalone `essLocal`, `essTail`, `essQuantile` and `mcseQuantile` select the required ranks in the pooled workspace. Selection falls back to sorting for small ranges or after repeated poor partitions. Quantile MCSE reuses the indicator partition once ESS determines the two interval endpoints. Combined summaries still share a full sort. The input order and workspace requirements are unchanged.

### Relative ESS

Pass the same scalar matrix and an existing ESS estimate to `relativeEss`. The helper checks chain lengths without reading the observations. It cannot verify that the estimate came from those draws.

```d
auto s = summarizeDraws(x, work);
auto bulkRatio = relativeEss(x, s.bulk);
auto tailRatio = relativeEss(x, s.tail);
auto quantileRatio = relativeEss(x, essQuantile(x, .25, work));
```

The denominator S is the number of draws used in the split-chain autocorrelations. For two chains of seven sampling draws each, S is 12. An ESS of 6 gives a ratio of 0.5. To measure efficiency per saved sampling draw instead, divide by all 14 draws. Both conventions agree for even chain lengths. Use the full draw count when sizing the workspace.

Antithetic draws can give ratios above one. An undefined ESS stays NaN. Keep using the absolute ESS for MCSE calculations.

## Memory and limits

Size `McmcWorkspace(N)` for one scalar across all chains, including any middle draws that splitting will omit. Reuse it sequentially across variables. Give concurrent calls separate workspaces.

| Operation | Extra buffer space on 64-bit systems |
| --- | --- |
| Moments alone, probabilities, E-BFMI | Constant |
| Standalone interval or quantile | 8N bytes, or supply a disjoint double slice |
| Mean MCSE alone | 8N bytes |
| Median, MAD or requested quantiles without diagnostics | 16N bytes |
| Raw diagnostics without workspace | 8N bytes |
| Rank and indicator diagnostics, default summary or `McmcWorkspace(N)` | 24N bytes |
| Optional `McmcWorkspace(N, iterations)` | Add 32P bytes for 1,024 ≤ iterations ≤ N, otherwise no FFT storage |

P is the smallest power of two covering both retained halves of one chain. For example, 2,048 and 2,049 iterations both use P = 2,048. At 2,050 iterations P increases to 4,096.

When allocating its own workspace, a collection summary reuses the requested buffers across variables. Median, MAD and quantiles share the sorted observations. Mean MCSE uses a separate value buffer. Requesting only `Statistic.error` without quantiles reads each observation once.

FFT storage comprises P complex values, P real powers and P/2 complex roots. It is initialized once at construction. Too little FFT space falls back to direct sums. Insufficient ordinary workspace yields NaN for affected calls.

Copies share buffers and retain no fit. Use one workspace per concurrent evaluation. Output and scratch must be disjoint from each other and the inputs. The estimates exclude GC overhead, stack and any allocations by user accessors, closures or predicates.

### FFT backends

The [optional dfft configuration](usage.md#optional-dfft-backend) uses the same storage and switching rule as the built-in transform. If the lag sequence reaches 64 and each half has at least 512 draws, a sufficiently large workspace enables the FFT. Splitting, centering, ranking, lag selection and rechecking near-zero pairs remain in dposterior.

Both backends pack two centered traces into the real and imaginary parts of one complex input and zero-pad to prevent wraparound. An unpaired trace gets a zero imaginary part. The real part of the complex autocorrelation sums the two separate autocorrelations because the cross terms are imaginary.

Both backends accumulate squared magnitudes in natural bin order and transform the resulting real spectrum once. Either transform sign gives the same real part. The built-in transform requires division by the FFT length, while dfft normalizes its inverse. Both then divide by the retained draw count.

In a four-chain AR(1) benchmark with coefficient 0.99, pairing reduced median diagnostic time by 12–25% with the built-in FFT. Switching from paired built-in transforms to paired dfft saved another 15–24%.

The study used LDC 1.43.0 on Windows and Ubuntu WSL on one machine, with 2,049 and 8,192 draws per chain. It compared bulk, tail, quantile and mean ESS and mean MCSE with initialized workspaces. Independent noise usually stopped before the FFT switch and saw no consistent benefit.

### Numerical precision

Most estimators use `double`. Floats promote and large integers may lose distinctions beyond 53 bits. For the precision of energy calculations, see [E-BFMI](#energy-diagnostics). Convert other numeric types explicitly if needed. Rescaling protects common extreme magnitudes, including underflow of squares.

Widely differing scales in the same trace can still lose small contributions. Unrepresentable results can overflow, and rounding near zero lag pairs may alter ESS truncation. No finite-sample guarantee follows from a small MCSE or R-hat near one.
