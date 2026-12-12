# Draw layouts and MCMC diagnostics

This opt-in DUB project leaves the default benchmark set unchanged. Run from the repository root in PowerShell with the dependencies cached.

```powershell
$ldc = 'C:/Program Files/LDC 1.43/bin/ldc2.exe'
& $ldc --version
dub build --root=benchmarks --build=release --skip-registry=all --compiler="$ldc"
./build/draw-layouts.exe > build/layout.csv
./build/draw-layouts.exe reuse > build/reuse.csv
./build/draw-layouts.exe diagnostics > build/diagnostics.csv
dub test --skip-registry=all --compiler="$ldc"
Get-Content tests/reference.R -Raw | wsl -d Ubuntu -- Rscript -
```

## Calling the estimators

Use one scalar parameter at a time. For a DStan-style buffer, reshape to the saved shape and select the posterior rows and column. The slice retains the row stride and the warmup gap. CmdStanD v0.3.0 already uses the packed layout. Use `fit.column(name).byChain` or the optional Mir adapter as shown in the [package examples](../README.md#borrowing-draws). The separate layout models independently backed chains. Neither caller needs to convert the fit. Keep the backing buffers alive and stable through the call.

```d
import mir.ndslice : sliced;
import posterior.diagnostics;

void main()
{
    auto saved = [99., 0, 1, 0, 3, 0, 2, 0, 6, 0, 4, 0, 5, 0,
                  99., 0, 2, 0, 4, 0, 1, 0, 5, 0, 3, 0, 7, 0];
    auto draws = saved.sliced(2, 7, 2);
    auto x = draws[0 .. $, 1 .. $, 0];
    const(double)[][] columns = [[1., 3, 2, 6, 4, 5], [2., 4, 1, 5, 3, 7]];
    auto work = McmcWorkspace(12);
    assert(splitRhat(x, work) == splitRhat(columns));
    assert(rhat(x, work) == rhat(columns));
    assert(essBulk(x, work) == essBulk(columns));
    assert(essTail(x, work) == essTail(columns));
    assert(essMean(x, work) == essMean(columns));
    assert(mcseMean(x, work) == mcseMean(columns));
    // For energy diagnostics select the energy column instead.
    assert(eBfmi(x[0]) == eBfmi(columns[0]));
}
```

## Method

Windows 11 Pro, Core Ultra 7 258V, LDC 1.43.0 (LLVM 22.1.8), DUB 1.42.0 release defaults (`releaseMode`, `inline`, `optimize`, `warningsAsErrors`, no extra D flags), native D, mir-algorithm 3.22.5 and mir-core 1.7.4. These measurements predate extraction into dposterior and used libmir/mir-stat b5a35cd36af792342380361cf794948dadb77564. The standalone package builds against released mir-stat 0.3.1. Its quantile and normal quantile implementations may differ. Four chains, coordinate hash seeded with 5489, values on a binary grid in [-1, 1). The principal cases have 1,000 retained draws per chain and 17 warmup rows filled with 1e90. Odd-length checks cover both zero and nonzero warmup. The long case has 10,000 retained draws per chain with no warmup.

The layout study checks the physical layouts before and after the run. The timed loop excludes setup, column name lookup, reference calculations and validation. One warmup precedes five rotating rounds. CSV times are milliseconds per pass, normalized by the number of repetitions. Select one, approximately 10% (at least two), or all columns at regular offsets. Quantile selection always refills mutable scratch, so strided quantiles already include gathering. The all-column transpose writes a separate buffer in 32-column blocks. Hardware cache state and scheduling are uncontrolled.

The moment kernel uses identical sequential sums and sums of squares for these bounded, centered inputs. The grid keeps both sums exact at these sizes. A centered two-pass reference checks sample variance. This raw moment formula is unsuitable for general large-offset data. The other checks use full sorting with linear interpolation at five probabilities and per-chain first differences. An absolute tolerance of 2e-11 allows accumulated rounding in the centered reference over up to 40,000 values and interpolation at fractional indices. All checks passed.

## Layout study

Median milliseconds for all-column means and sample variances. Packed reads exclude the separately measured conversion. The last column gives the range of strided timings.

| Width | Separate | Strided | Gather | Rows | Pack once | Packed read | Strided range |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 10 | .0242 | .0245 | .0556 | .0511 | .0437 | .0242 | .0243–.0255 |
| 100 | .275 | .289 | .614 | .528 | .533 | .245 | .286–.293 |
| 1,000 | 2.84 | 15.78 | 18.14 | 6.79 | 7.10 | 2.78 | 14.92–18.50 |
| 10,000 | 35.40 | 251.99 | 291.00 | 73.87 | 94.41 | 33.14 | 201.60–274.13 |
| 10 (long) | .286 | .527 | 1.017 | .581 | .482 | .284 | .510–.531 |

At width 10,000 all-column adjacent differences took 264 ms strided, 253 ms gathered, 35.8 ms separate and 35.1 ms packed. Five pooled type 7 quantiles took 1,093 ms strided (1,033–1,298), 891 ms separate and 832 ms packed (818–917). Sorting or selection costs reduce the relative benefit of contiguous storage.

The following are estimates from medians, including conversion once. For k analyses compare k times the native pass with conversion plus k packed passes. The crossover is the first integer k where packing wins, assuming stable per-pass costs and preallocated storage.

| Width 10,000 | Native pass ms | Packed pass ms | Pack + 1 ms | Pack + 3 ms | Crossover |
|---|---:|---:|---:|---:|---:|
| All moments by row | 73.87 | 33.14 | 127.55 | 193.84 | 3 |
| All moments strided | 251.99 | 33.14 | 127.55 | 193.84 | 1 |
| 1,000 strided moments | 36.16 | 3.69 | 98.10 | 105.47 | 3 |
| One strided moment pair | .02484 | .00336 | 94.42 | 94.42 | about 4,400 |
| All strided differences | 263.86 | 35.09 | 129.50 | 199.68 | 1 |
| All strided quantiles | 1092.62 | 831.76 | 926.17 | 2589.69 | 1 |

For width 1,000, packing wins over row scans from two passes. The narrowest short case has overlapping ranges for packed and strided reads. Small differences and near-ties such as three passes on the 10% subset are poor grounds for automatic conversion.

Estimated incremental payloads at the widest size are 320 MB for conversion, 160 kB for row accumulators and 32 kB for one pooled double buffer. The benchmark holds all three layouts simultaneously, about 965 MB with warmup before outputs and scratch. These are storage calculations, not measured process peaks. Layout conversion and selection use preallocated buffers. The diagnostic study separately measures calls that allocate temporary storage.

### Direct reuse check

A second release run timed one and three passes in the same batch, charging the packed strategy for a fresh conversion at the start of each batch. These are measured medians and min–max ranges in ms for 10,000 columns. Absolute times varied between builds and runs, especially for strided access.

| Selection | Passes | Strided | Rows | Conversion included |
|---|---:|---:|---:|---:|
| All | 1 | 122.9 (120.7–136.5) | 70.7 (68.7–73.3) | 100.4 (96.7–106.8) |
| All | 3 | 470.5 (371.4–641.8) | 210.0 (194.1–218.8) | 189.5 (169.5–205.5) |
| 10% | 1 | 22.3 (21.9–26.9) | — | 72.1 (68.4–78.3) |
| 10% | 3 | 90.3 (72.8–106.7) | — | 92.5 (74.8–119.7) |

The three-pass result favors packing for all columns on the median, with overlapping ranges. For 10% there is no clear winner at three passes. Copying a single column to run one cheap reduction added work. When a calculation mutates or repeatedly revisits values, gathering just its selected series is a useful way to preserve order and bound memory.

## Public diagnostics

Median ms for 100 regularly spaced parameters out of 10,000, four chains of 1,000. Each column below uses the same public estimator. The first three reuse a workspace. The final column uses the strided view with workspace omitted and includes GC allocation. Packed timings assume the caller already has contiguous data.

| Estimator | Separate | Strided (range) | Packed | Allocating |
|---|---:|---:|---:|---:|
| splitRhat | 1.32 | 4.27 (4.22–4.64) | 1.26 | 5.19 |
| rhat | 61.77 | 65.46 (63.74–69.98) | 60.81 | 71.56 |
| essBulk | 39.57 | 42.31 (42.07–43.87) | 38.83 | 44.93 |
| essTail | 31.37 | 35.45 (34.44–36.47) | 31.41 | 37.23 |
| essMean | 3.21 | 6.64 (5.81–8.01) | 2.91 | 7.09 |
| mcseMean | 5.31 | 8.74 (8.11–10.28) | 5.25 | 9.45 |

For all 100 parameters of the narrower fit, modern R-hat took 60.04 ms strided and 60.34 ms separate. Rank transformations and sorting account for much of the work. Use the borrowed layout by default and reserve full conversion for a caller that can amortize it across many operations. These synthetic, weakly correlated draws do not predict the cost for slowly mixing chains. Direct lag sums can take quadratic time. FFT acceleration and sharing ranks across multiple estimators were not measured.

On 64-bit targets `McmcWorkspace(4000)` has 96 kB of payload, a double and a (value, index) pair per observation. Pass it by value and reuse sequentially. Copies share memory. The workspace calls are tested under `@nogc`. Without a workspace, raw split statistics need 32 kB and sorted statistics need 96 kB for this example. E-BFMI streams a single chain without a workspace.

### Reference checks

`reference.R` records the fixtures for R 4.3.3 and posterior 1.5.0. The tests compare all six estimates on nine matrices, including ties, odd and short lengths, shifts, scale changes and constant chains. The two layouts agreed exactly. Across 49 finite values the largest absolute difference divided by max(1, absolute reference) was below 1.76e-15 on LDC. The regression tolerance is 2e-12 to allow for FFT versus direct summation and numerical library differences. The remaining results agreed on NaN or infinity. E-BFMI uses the sum of squared increments divided by the sum of centered squares, checked independently for [1, 2, 4] and extreme rescalings.

Raw and rank-normalized split R-hat use sample variance within halves and between half means. Modern R-hat takes the maximum of rank-normalized and folded rank-normalized results. Average ranks use the Blom correction. Tail ESS takes the minimum of ESS for two inclusive indicators computed at the pooled 5% and 95% type 7 quantiles. Mean MCSE divides the full pooled sample standard deviation by the square root of raw mean ESS. ESS uses biased autocovariances, Geyer's positive monotone pairs, the final even lag and the posterior cap of retained count times its base-10 logarithm.

Differences from posterior outside these fixtures are possible. The D functions reject any nonfinite input before splitting and use exact degeneracy for constants, while posterior uses an absolute epsilon test. Raw variance calculations can overflow or underflow at extreme finite scales. Near a zero autocorrelation pair, rounding can change which lags enter ESS.
