# Working with draws

## Storage and identities

The contract is structural. A scalar matrix has `x.length` chains and each `x[c]` has the same positive length and supports `[i]`. Access must be repeatable. Iterators with only forward access need materialization. A single chain can be wrapped in an array. Use slices for large buffers because D passes static arrays by value. A scalar matrix carries values, while a collection keeps metadata and exposes a matrix per variable. Compare R posterior's [draws_array](https://mc-stan.org/posterior/reference/draws_array.html) and [rvar](https://mc-stan.org/posterior/articles/rvar.html). The D interface preserves native indexing on each selected scalar. Use explicit component names such as `beta.1` for structured variables. The caller retains the mapping to model-specific dimensions, original chain IDs and unsaved or thinned iterations.

### Reusing a column layout

For repeated fits with the same flattened names and column order, build the index once. Each binding validates the dimensions and retains its own data slice. The layout retains no draw buffers. Both `DrawLayout` and `Draws` accept repeated names. Exact name lookup uses the first matching column. For example, with names `["x", "x"]`, `fit["x"]` selects column zero and `fit[1]` selects the second column.

```d
auto layout = DrawLayout(["theta", "beta.1", "beta.2"]);
auto fit = layout.bind(values, chains, savedRows, savedWarmup);
const selected = fit.select("beta");
auto summaries = summarizeDraws(selected);
auto first = selected["beta"].component(0);
```

Const views preserve read-only access through phase changes, component selection and Mir conversion. A variable reports its chain count at every rank. Reading a structured variable as a scalar throws an exception.

### Named access and @nogc

Successful scalar lookup and analysis with a preallocated workspace require no new GC storage. The compiler also considers the failure path. An unknown name, a rank mismatch or an invalid component throws an exception. Build the application and its dependencies with `-preview=dip1008` to allow checked access inside an `@nogc` function on DMD 2.114.0 and LDC 1.43.0. The library leaves this choice to the application because the preview affects exception lifetimes. Copy the message if needed and keep the caught exception within the handler.

```d
double convergence(const Draws fit, McmcWorkspace work) @safe pure @nogc
{
    return rhat(fit["theta"], work);
}
```

Without DIP1008, call the same estimators directly from ordinary code. For a strict `@nogc` kernel under default compiler settings, resolve the name first and pass a matrix such as `drawColumn(fit.values, fit.shape, fit.columnIndex("theta"), fit.savedWarmup)` or `fit["theta"].asSlice` into the kernel. Constructing the result, building a selection, allocating a workspace and requesting an array of summaries may still allocate.

### Selecting phases and variables

```d
auto draws = asDraws(data, [2, 7, 2], ["a", "b"], 1);
auto selected = draws.select("b", "a");
auto contrast = paired!((b, a) => b - a)(selected[0], selected[1]);
auto allB = selected.all["b"];
auto means = summarizeDraws!(Statistic.moments)(selected);
```

| View | Rows per chain in the example | Saved row for index zero |
| --- | ---: | ---: |
| `draws` or `draws.sampling` | 6 | 1 |
| `draws.warmup` | 1 | 0 |
| `draws.all` | 7 | 0 |

`chainCount` and chain order stay fixed. `iterationCount`, `drawCount` and `savedRow(i)` describe the selected phase. `savedWarmup` always describes the backing data. It counts retained rows, even if more warmup iterations were run. Zero means no warmup data are available. Either phase may be empty, in which case each chain still exists and estimates for it are undefined. Switching phases preserves the variable selection and leaves earlier views unchanged. Phase selection is part of the type so each representation can expose its native matrix. Branch before calling the estimator if the phase depends on a runtime option.

`asDraws` and `fromPhases` always support zero-based numeric indexing. For named access, supply one distinct, nonempty name per variable. Inconsistent shapes or invalid names cause an exception. These adapters copy the name descriptors and build a lookup table when names are supplied. Phase changes and numeric indexing require no new buffers.

For all variables in their original order, pass the collection directly to `summarizeDraws(collection)`. The result has one entry per variable in that order. `collection.length` equals `collection.variableCount`. Use `select` to subset or reorder variables. It allocates new metadata and shares the observations. Empty requests, unknown names and duplicate selections throw exceptions.

For repeated calculations, build the selection once and call `summarizeParameters(selected, work, output)` with one output slot per selected variable and workspace capacity for `selected.drawCount` observations per scalar. The same workspace serves every variable.

For `fromPhases(samples, warmup, names)` each argument before names is an array of scalar matrices in the same variable and chain order. Keep both arrays of matrix descriptors and their backing data stable for the view lifetime. Single phases return the original matrix type. The combined phase uses lazy row indexing with a boundary at `savedWarmup` within **each** chain. It reads as doubles. There is no contiguous slice spanning two independent buffers. In contrast, a Mir cube produces a native Mir slice in every phase, with its original strides and mutability.

### Working directly with storage

For contiguous storage use `pooledValues.evenChunks(chainCount)` with an exactly divisible length. For a row-oriented fit use `drawColumn(data, [chains, rows, width], j, skip)`. It reads `data[(c*rows + skip + i)*width + j]` through a read-only view. Adjacent rows are width elements apart. Excluding a prefix leaves gaps between chains. A Mir slice can instead express arbitrary physical strides or permutations. Preserve the logical axis order when transposing. No view extends the lifetime of stack or foreign memory. Reallocation, reshaping, freeing or concurrently writing the backing store can invalidate the view or its values.

For a collection, select names externally and keep the same order for results. For instance, with two rows of warmup excluded and indices supplied by a name lookup, use the following pattern.

```d
import std.algorithm : map;
auto matrices = indices.map!(j => drawColumn(data, shape, j, 2));
auto work = McmcWorkspace(shape[0] * (shape[1] - 2));
auto results = new Summary[indices.length];
auto ok = summarizeParameters(matrices, work, results);
assert(ok);
```

`summarizeParameters` leaves the whole output untouched on failure. If it returns `false`, check the output length against the number of parameters first. If they match, increase the workspace to the largest matrix's total draw count across chains. Named collections expose this as `drawCount`. Independent matrices must support repeatable indexing because the function checks their dimensions before computing any summaries. Moments alone need no scratch storage.

A successful call can still produce NaN. For example, constant draws have a mean but undefined R-hat. An invalid matrix produces an all-NaN summary for that parameter. The single-matrix `summarizeDraws` overload also returns an all-NaN summary for insufficient scratch.

An array of independent matrices or a packed Mir cube indexed by parameter works too. For native arrays, select chains with `chains[first .. last]` and iteration windows with `chains.map!(row => row[start .. end])`. Apply identical selections to all quantities before pairing. Do not thin or shuffle a series to improve a diagnostic.

```d
auto delta = paired!((x, y) => x - y)(a, b);
auto ratio = paired!((x, y) => x / y)(a, b);
auto contrast = paired!((x, y) => 2*x - 3*y)(a, b);
auto above = probabilityGreater(a, b);
auto rope = probability!(v => -0.1 <= v && v <= 0.1)(delta);
auto bound = posteriorQuantile(delta, .95);
```

Each operation uses the same chain and iteration on both sides. Shape checks cannot detect a permutation or unrelated fits. Ties count against strict superiority. Choose boundary inclusion explicitly in a predicate. Results give equal weight to each draw. A nonfinite transformed value, such as a division by zero, invalidates reductions. `pooled(x)` flattens in chain-major order for order-free operations. Never compute adjacent differences across its chain joins.

## Summaries and intervals

The default `Summary` includes mean, sample SD, median, scaled MAD, modern R-hat, bulk and tail ESS, and mean MCSE. Choose flags at compile time to omit work. The median, MAD, requested quantiles, ranks and tail thresholds share one sorted array. R-hat and bulk ESS share normal scores. Folded ranks come from comparing sorted extremes around the central order statistics, preserving ties even for an unrepresentable median. Mean MCSE makes its own pass. Moments use compensated addition and shifted online variance with binary rescaling. Constant draws retain their original mean exactly.

When scaling large draws down leaves a mean within one machine epsilon of zero in scaled units, the summary rereads the draws. It accumulates their original values in a fixed-size integer buffer before converting the sum back to floating point for division. This preserves small residuals such as the middle term in `[double.max, 1e-25, -double.max]` without allocating a workspace.

`Summary.mad` is 1.4826 times the median of the absolute deviations from the pooled median, following [R's default scaling](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/mad.html). This makes MAD comparable to SD for normal draws. A single draw or a strict majority of identical draws gives zero. All draws count, including the middle iteration of an odd-length chain. Requesting only `Statistic.mad` leaves `Summary.median` as NaN.

Distances increase outward on either side of the median. A binary search finds the central distances in these two ordered sequences without sorting again or allocating another buffer. For an even count, the calculation accounts for half the gap between the central draws separately. This avoids rounding the center first, so results may differ from R when the midpoint is unrepresentable.

```d
double[3] q;
auto s = summarizeDraws!(Statistic.moments | Statistic.bulk)(
    x, work, [.05, .50, .95], q[]);
```

Type 7 quantiles interpolate at zero-based position `(N-1)*p` on sorted draws. The endpoints give the sample extrema. Standalone and summary quantiles use the same interpolation, which stays between the two neighboring draws even when the exact result cannot be represented as a double.

Equal-tailed intervals use probabilities `(1-mass)/2` and `(1+mass)/2`, with zero mass yielding the median. Interpolated endpoints need not be observed or deliver exact empirical coverage. For a one-sided upper bound use the quantile at the desired mass, for a lower bound use its complement.

The shortest interval scans consecutive windows of `ceil(N*mass)` observations for positive mass through one, breaking width ties toward the lower interval. A point mass may give width zero. A contiguous interval can span a low-density gap between modes. Estimating a potentially disjoint highest-density region would require density or discrete-probability assumptions beyond this operation.

## Diagnostics

The definitions follow [Vehtari et al.](https://doi.org/10.1214/20-BA1221), the [Stan analysis manual](https://mc-stan.org/docs/reference-manual/analysis.html) and the [posterior 1.8.1 implementation](https://github.com/cran/posterior/blob/1.8.1/R/convergence.R).

- Validate all draws including an odd middle value. Split each chain into two halves of length h, dropping the middle for split statistics. S counts retained observations, N counts all. R-hat needs h ≥ 2, ESS and MCSE need h ≥ 3. One original chain is allowed. Multiple independent chains give more information about mixing.
- Let W be mean sample variance within halves and V = W(h−1)/h + sample variance of half means. Classical split R-hat is √(V/W). Distinct constant halves give infinity, a globally constant input gives NaN. One constant half is allowed. DPosterior checks the transformed observations for degeneracy. [R posterior 1.8.1](https://github.com/stan-dev/posterior/blob/v1.8.1/R/misc.R#L198-L203) also treats a finite range no larger than machine epsilon times the largest absolute observation as constant. This can suppress diagnostics for adjacent floating-point values.
- Modern R-hat takes the maximum across normal scores of the values and of distances from the full pooled median. Both components must be defined. Each transform ranks only the retained observations with average ties. Blom scores use the inverse standard normal at (rank−3/8)/(S+1/4). Reflecting counts before division avoids rounding an upper probability to one. The core calls Phobos `normalDistributionInverse`. In released mir-stat 0.3.1 the corresponding import forwards to mir-algorithm's piecewise rational inverse. Neither requires a public distribution API here.
- For ESS, lag zero correlation is one. For positive lags use 1 − (W − A[k])/V where A is the sum of within-half centered lag products divided by S, without wraparound. Accumulate positive adjacent even/odd pairs, limiting each by its predecessor. Advance while the current pair is positive and its even index plus five is below h. Use −1 plus twice the accumulated pairs plus the terminal even correlation, dropping a negative terminal contribution from a negative pair. If no pair advances, retain posterior's integrated time of two, including for very short chains. ESS is S divided by this time, capped at S log10(S). Antithetic draws can exceed S. Divide by S for a relative value on the split sample.
- Bulk ESS uses rank scores. Mean ESS uses raw values. Mean MCSE divides the full sample SD by √ESS(mean). SD ESS uses squared deviations from the full mean as in [posterior 1.8.1](https://github.com/cran/posterior/blob/1.8.1/R/convergence.R). Version 1.5.0 used absolute deviations for its SD ESS but squares for its SD MCSE. With Y the squared deviations, [SD MCSE](https://mc-stan.org/posterior/reference/mcse_sd.html) is half the square root of population variance(Y) divided by mean(Y) and ESS(Y), a first-order approximation. A constant Y makes that ESS undefined.
- Quantile ESS uses the pooled type 7 cutoff before splitting. For probabilities up to and including 0.5, count draws at or below the cutoff. Above 0.5, count draws at or above it. At a fractional position, compare directly with the lower neighbor for the lower tail and the upper neighbor for the upper tail. This includes ties and avoids changing membership when interpolation rounds to an observed value. For binary draws with a 95th percentile of one, the upper indicator counts the ones. Tail ESS takes the smaller ESS at 5% and 95% and requires both estimates to be defined. Quantile MCSE uses the same indicators. Inference requires interior probabilities even though descriptive quantiles allow the endpoints.
- [Quantile MCSE](https://mc-stan.org/posterior/reference/mcse_quantile.html) takes the .1586553 and .8413447 quantiles of Beta(1 + p ESS, 1 + (1−p) ESS) via Phobos. Multiply by N, round the lower position down and the upper up, clamp to one-based sample ranks, and return half the order-statistic gap. This can be zero for discrete draws. Rounding close to an integer can change the selected rank.
- [E-BFMI](https://arxiv.org/abs/1604.00695) takes one post-warmup energy series of length at least two. It divides the sum of squared successive changes by the sum of squared deviations from the mean. There is no chain split, concatenation or automatic energy-column selection. [CmdStanR 1.0](https://github.com/stan-dev/cmdstanr/blob/v1.0.0/R/utils.R#L396-L432) requires at least three observations and scales this ratio by (n−1)/n. For energies `[1, 2, 3]`, DPosterior returns 1 and CmdStanR returns 2/3. Both leave the diagnostic undefined for constant energy.

### Local ESS

Local ESS measures how efficiently chains estimate the probability of visiting a region of the posterior. Following [Vehtari et al., section 4.3](https://doi.org/10.1214/20-BA1221), form a binary series in the original draw order for each chain. Each draw contributes one inside the region and zero outside. Compute split ESS of these series with the same lag and truncation rules as mean ESS.

```d
auto secondQuartile = essLocal(x, .25, .5, work);
auto efficiency = relativeEss(x, secondQuartile);
```

Pass probabilities satisfying `0 <= lower < upper <= 1`. Both cutoffs are pooled type 7 quantiles computed before splitting. The interval excludes its lower cutoff and includes its upper cutoff. At probability zero, dposterior includes the sample minimum so adjacent intervals cover every draw exactly once. All ties at a shared boundary go to the lower interval. On discrete data, realized interval probabilities can differ substantially from the requested widths.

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

| Path | Additional numerical payload on 64-bit |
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

FFT storage comprises P complex values, P real powers and P/2 complex roots. It is initialized once at construction. Too little FFT space falls back to direct sums. Insufficient ordinary workspace yields NaN for affected calls. Copies share buffers and retain no fit. Use one workspace per concurrent evaluation. Output and scratch must be disjoint from each other and the inputs. The estimates exclude GC overhead, stack and any allocations by user accessors, closures or predicates.

### FFT backends

The [optional dfft configuration](../README.md#optional-dfft-backend) uses the same storage and switching rule as the built-in transform. If the lag sequence reaches 64 and each half has at least 512 draws, a sufficiently large workspace enables the FFT. Splitting, centering, ranking, lag selection and rechecking near-zero pairs remain in dposterior.

Both backends pack two centered traces into the real and imaginary parts of one complex input and zero-pad to prevent wraparound. An unpaired trace gets a zero imaginary part. The real part of the complex autocorrelation sums the two separate autocorrelations because the cross terms are imaginary. Both backends accumulate squared magnitudes in natural bin order and transform the resulting real spectrum once. Either transform sign gives the same real part. The built-in transform requires division by the FFT length, while dfft normalizes its inverse. Both then divide by the retained draw count.

In a four-chain AR(1) benchmark with coefficient 0.99, pairing reduced median diagnostic time by 12–25% with the built-in FFT. Switching from paired built-in transforms to paired dfft saved another 15–24%. The study used LDC 1.43.0 on Windows and Ubuntu WSL on one machine, with 2,049 and 8,192 draws per chain. It compared bulk, tail, quantile and mean ESS and mean MCSE with initialized workspaces. Independent noise usually stopped before the FFT switch and saw no consistent benefit.

Calculations target double. Floats promote, large integers may lose distinctions beyond 53 bits, and extra precision from real is not promised. Convert other numeric types explicitly if needed. Rescaling protects common extreme magnitudes, including underflow of squares. Widely differing scales in the same trace can still lose small contributions. Unrepresentable results can overflow, and rounding near zero lag pairs may alter ESS truncation. No finite-sample guarantee follows from a small MCSE or R-hat near one.
