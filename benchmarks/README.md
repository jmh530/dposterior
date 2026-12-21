# Draw layouts and MCMC diagnostics

[Back to DPosterior](../README.md) · [FFT comparisons](#paired-fft-backends) · [Layout study](#historical-layout-study)

Use these benchmarks to compare the cost of accessing draws in different layouts and computing diagnostics. Only the benchmarks depend on mir-stat. Run the commands from the repository root in PowerShell with the dependencies cached.

```powershell
$ldc = 'C:/Program Files/LDC 1.43/bin/ldc2.exe'
& $ldc --version
dub build --root=benchmarks --build=release --skip-registry=all --compiler="$ldc"
./build/draw-layouts.exe > build/layout.csv
./build/draw-layouts.exe reuse > build/reuse.csv
./build/draw-layouts.exe metadata > build/metadata.csv
./build/draw-layouts.exe diagnostics > build/diagnostics.csv
dub test --skip-registry=all --compiler="$ldc"
Get-Content tests/reference.R -Raw | wsl -d Ubuntu -- Rscript -
```

## Calling the estimators

Use one scalar parameter at a time. For a DStan-style buffer, reshape to the saved shape and select the posterior rows and column. The slice retains the row stride and the warmup gap. CmdStanD v0.3.0 already uses the packed layout.

Use `fit.column(name).byChain` or the optional Mir adapter as shown in the [package examples](../docs/clients.md). The separate layout models independently backed chains. Neither caller needs to convert the fit. Keep the backing buffers alive and stable through the call.

```d run=mir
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

## Paired FFT backends

The [FFT driver](fft.py) extends the [persistence benchmark](source/persistence.d) with a separate [worker](fft.d) for each mode. It uses Python 3 and LDC directly so the native and optional configurations can run side by side without changing the DUB project. Run from the repository root with the path to the dfft source tree.

For current comparisons use the [v0.3.0 release](https://github.com/jmh530/dfft/releases/tag/v0.3.0) or the package directory resolved by DUB. The timings below retain their original revisions. The commands below use PowerShell and Ubuntu WSL and assume logical CPU 2 is available.

```powershell
$ldc = 'C:/Program Files/LDC 1.43/bin/ldc2.exe'
$ubuntu = '/home/jhall/dlang/ldc2-1.43.0-linux-x86_64/bin/ldc2'
& $ldc --version
wsl -d Ubuntu -- $ubuntu --version
New-Item -ItemType Directory -Force build/fft | Out-Null
$process = Get-Process -Id $PID
$original = $process.ProcessorAffinity
try {
    $process.ProcessorAffinity = 4
    python benchmarks/fft.py $ldc "$HOME/Documents/Github/dfft" > build/fft/windows.csv
} finally {
    $process.ProcessorAffinity = $original
}
wsl -d Ubuntu -- taskset -c 2 python3 benchmarks/fft.py $ubuntu /mnt/c/Users/ss4jo/Documents/Github/dfft > build/fft/ubuntu.csv
```

DPosterior `bb53157`, dfft `8f24275`, LDC 1.43.0 (LLVM 22.1.8), Windows x64 and Ubuntu x86-64 under WSL on the same Core Ultra 7 258V. Both builds use `-O3 -mcpu=native -release -enable-inlining -boundscheck=on -i -preview=dip1000`.

Only the optional build adds the dfft import path and `--d-version=DPosteriorDfft`, matching the [dfft configuration](../dub.sdl). The native executable also runs the direct reference with `McmcWorkspace(4 * n)`. Both paired backends use `McmcWorkspace(4 * n, n)`.

Each signal resets the persistence study's LCG to 4729. Four chains use the innovations alone, AR(0.99) starting from zero or innovations plus a deterministic trend `10 * i / n + 0.125 * chain` with zero-based indices. Each worker warms up once per case.

Twelve matched rounds alternate the two FFT modes and rotate the direct reference through all three positions. Each permutation runs twice. Timing covers one diagnostic including ranking where applicable. Process startup, fixture and workspace construction, pipe traffic and checks are outside the timer.

The summary gives median microseconds and the median of **100 × (1 − dfft time / native time)** across matched rounds. Positive values mean less time with dfft. The `dfft_faster_trials` column counts rounds in which dfft took strictly less time than native.

Ties do not count. Raw timings, values, errors and construction bytes go to `build/fft/{win32,linux}/trials.csv`. The table shows percentage savings for bulk, tail, 25th-percentile and mean ESS and MCSE of the mean.

| Host | n | Signal | Bulk | Tail | Q25 | Mean | MCSE |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| Windows | 2,049 | Noise | −7.83 | −3.09 | −4.33 | 0.00 | 0.22 |
| Windows | 2,049 | AR | 11.37 | 16.30 | 12.06 | 22.03 | 20.32 |
| Windows | 2,049 | Trend | 12.79 | 14.19 | 12.33 | 22.69 | 19.94 |
| Windows | 8,192 | Noise | −0.98 | −1.58 | −1.13 | 0.06 | −2.26 |
| Windows | 8,192 | AR | 5.77 | 9.72 | 5.97 | 15.23 | 13.71 |
| Windows | 8,192 | Trend | 4.72 | 10.75 | 6.33 | 16.64 | 14.64 |
| Ubuntu | 2,049 | Noise | 1.61 | −1.16 | 1.22 | 0.21 | 0.00 |
| Ubuntu | 2,049 | AR | 11.06 | 23.76 | 18.24 | 27.35 | 25.97 |
| Ubuntu | 2,049 | Trend | 13.64 | 21.33 | 19.42 | 28.14 | 25.31 |
| Ubuntu | 8,192 | Noise | 0.37 | 0.92 | 4.84 | 0.13 | −1.45 |
| Ubuntu | 8,192 | AR | 7.10 | 7.80 | 11.15 | 24.04 | 19.47 |
| Ubuntu | 8,192 | Trend | 8.20 | 13.81 | 11.22 | 17.75 | 17.90 |

For the 8,192-draw trend, median bulk ESS times for direct, native and dfft were 60.05, 5.95 and 5.63 ms on Windows and 96.91, 10.81 and 9.94 ms on Ubuntu. The smaller gains varied across trials. For 8,192-draw bulk ESS, dfft was faster in 8 of 12 rounds for each persistent signal on each platform. Both FFT paths avoid long direct sums.

The additional dfft saving was generally larger for mean ESS, which skips ranking. Independent noise can stop before the lag-64 switch, and halves shorter than 512 always use direct sums. Small differences on noise can reflect scheduling and code layout. These are single-host warm runs with one process per mode. WSL affinity selects a virtual CPU.

Maximum relative error against direct sums was 7.78 × 10⁻¹⁶ or less on both platforms (limit 10⁻¹¹). Each timed result also matched its warmup exactly. This sample cannot bound errors near a lag truncation decision.

Construction used 204,800 and 794,624 thread GC bytes for direct workspaces at 2,049 and 8,192 draws respectively. Both FFT configurations used 348,160 and 1,069,056 bytes respectively. All repeated calls used zero additional thread GC bytes. The counter excludes non-GC memory and does not measure peak footprint.

The table above predates the change to size FFT buffers from retained draws. For four chains of 2,049 draws the FFT now uses 2,048 points instead of 4,096, saving 65,536 bytes. The 8,192-draw case keeps its original transform size.

The earlier dfft study used DPosterior `90244ff` diagnostics with draft spectrum blob `3af34d0` and dfft `8f24275`. It reported 13.5–24.0% savings on persistent signals by aggregating ratios of process medians across five runs and five diagnostics. The current per-diagnostic figures pair individual trials and use the committed transforms.

## Local release candidate measurements

These measurements used an early release candidate based on `4b75367` with uncommitted changes. The machine ran Windows 11 x86-64 build 26300 on a Core Ultra 7 258V. The build used DUB 1.42.0 and the LDC 1.43.0 release defaults (LLVM 22.1.8). The benchmark modules have SHA-256 prefixes e3ae8a36b7b5 (layouts) and 2e7fc1ef3027 (persistence) with Windows line endings.

The benchmark used mir-stat 0.3.1, mir-algorithm 3.22.5 and mir-core 1.7.4. Available physical memory exceeded 21 GiB before timing. Payload estimates below exclude process overhead. Peak working set was not measured.

```powershell
./build/draw-layouts.exe scores
./build/draw-layouts.exe persistence > build/persistence.csv
./build/draw-layouts.exe diagnostics > build/diagnostics.csv
# After exporting the client tag as in docs/validation.md
dub build --root=benchmarks/compare --build=release --skip-registry=all --compiler="$ldc"
./build/compare.exe > build/comparison.csv
```

### Persistence and lag strategy

The standalone driver and optional comparison use the same bulk ESS workload. The comparison adds [CmdStanD v0.3.0](https://github.com/jmh530/cmdstand/blob/v0.3.0/source/cmdstan/convergence.d). Each fixture initializes a 32-bit LCG to 5489, advances by 1664525 times state plus 1013904223 modulo 2³², and divides by 2³¹ then subtracts one. Each chain starts at zero and adds the innovation to the previous value times −.8, 0, .9 or .9999.

There is no burn-in. This deliberately includes transient drift. One and four chains, 128 to 16,384 draws each. Every mode warms up against the direct value before five rotating rounds. Repetitions are max(1, floor(8192 / total draws)). Timings include ranking, split handling and any FFTs. They exclude initialization, fixture generation and reporting. The checksum uses every repetition.

Four-chain bulk ESS, median milliseconds with minimum–maximum in parentheses.

| Draws per chain | Coefficient | Direct | Hybrid | CmdStanD |
| ---: | ---: | ---: | ---: | ---: |
| 128 | .9999 | .022 (.019–.028) | .022 (.019–.029) | .019 (.018–.030) |
| 1,024 | .9999 | .621 (.604–.729) | .354 (.333–.451) | .322 (.315–.331) |
| 4,096 | .9999 | 10.61 (8.07–11.02) | 2.17 (1.63–2.30) | 1.93 (1.39–2.02) |
| 16,384 | .9999 | 132.72 (131.41–136.65) | 7.47 (7.36–7.66) | 7.11 (6.66–10.50) |
| 16,384 | 0 | 4.73 (4.69–6.10) | 4.71 (4.65–4.76) | 4.74 (4.71–4.76) |

Direct sums are cheap when the positive sequence ends early. With `McmcWorkspace(total, iterations)` we adopted the client's starting heuristic of switching at lag 64 for halves of at least 512. The table supports this conservative policy on persistent data without establishing an optimal threshold. An unconditional transform pays for unused lags on independent traces.

Direct-only remains available with the ordinary one-argument workspace and allocating functions. All comparisons passed relative checks of 2e−11 for the double FFT and 1e−6 for CmdStanD. The first budget allows rounding over tens of thousands of terms. The client uses Phobos FFT with single-precision roots, so its check allows several float rounding units. These checks cannot bound discontinuities near truncation.

Phobos Fft's safety and allocation contracts prevent calling it directly from the existing pure, safe, allocation-free kernel. The original private radix-two transform used for these timings precomputes double roots, pads each centered half to at least twice its length, accumulates power across halves and transforms once more.

This computes linear autocovariances with one reusable buffer set. The mathematical basis is the autocorrelation theorem. Near-zero FFT pairs are checked directly. For 4 × 16,384, the workspace adds 524,288 bytes of FFT scratch to 1,572,864 bytes for ranks and values. Construction and trigonometric setup are outside these repeated-call timings.

The [current FFT backends](../docs/analysis.md#fft-backends) process two split traces per forward transform. The numbers above predate pairing and the optional dfft configuration.

### Sharing ranks and choosing a layout

The diagnostics mode uses the coordinate hash and rotating method below, validates before timing and checks results after each batch. Combined requests modern R-hat, bulk ESS and tail ESS in one summary. Individual calls compute the same three separately.

Each result contributes to the checksum. All modes reuse work except allocating, which includes GC allocation on a strided Mir view. The native column uses the Phobos-only drawColumn. Four chains of 1,000 with 17 warmup rows, median ms for 100 selected parameters.

| Width | Native combined | Native individual | Mir strided combined | Packed | Separate | Allocating |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 100 | 33.39 (32.35–37.46) | 71.65 (67.97–76.32) | 33.22 (32.91–35.96) | 33.50 | 33.59 | 35.10 |
| 10,000 | 37.07 (36.25–39.65) | 75.30 (74.77–80.56) | 36.57 (35.64–42.10) | 33.75 | 35.75 | 39.86 |

One native parameter at width 10,000 took .193 ms for bulk ESS and .321 ms combined versus .641 ms for three separate calls. The native and Mir strided ranges overlap. Shared sorting and scores explain a much larger difference than the adapter choice.

The score-only benchmark evaluated 4,000 reflected Blom ranks 50 times per round. Median times were .0468 ms (.0461–.0483) for Phobos and .0310 ms (.0303–.0332) for Mir. Both agreed within eight double epsilons scaled by max(1, magnitude). That small kernel saving alone does not justify a second estimator implementation.

## Historical layout study

The following measurements predate this release candidate. The old direct-only and raw-variance limitations refer to that revision. See [current definitions](../docs/analysis.md) for the new behavior.

## Method

Windows 11 Pro, Core Ultra 7 258V, LDC 1.43.0 (LLVM 22.1.8), DUB 1.42.0 release defaults (`releaseMode`, `inline`, `optimize`, `warningsAsErrors`, no extra D flags), native D, mir-algorithm 3.22.5 and mir-core 1.7.4. These measurements predate extraction into dposterior and used libmir/mir-stat b5a35cd36af792342380361cf794948dadb77564. The standalone package builds against released mir-stat 0.3.1.

Its quantile and normal quantile implementations may differ. Four chains, coordinate hash seeded with 5489, values on a binary grid in [-1, 1). The principal cases have 1,000 retained draws per chain and 17 warmup rows filled with 1e90. Odd-length checks cover both zero and nonzero warmup. The long case has 10,000 retained draws per chain with no warmup.

The layout study checks the physical layouts before and after the run. The timed loop excludes setup, column name lookup, reference calculations and validation. One warmup precedes five rotating rounds. CSV times are milliseconds per pass, normalized by the number of repetitions.

Select one, approximately 10% (at least two), or all columns at regular offsets. Quantile selection always refills mutable scratch, so strided quantiles already include gathering. The all-column transpose writes a separate buffer in 32-column blocks. Hardware cache state and scheduling are uncontrolled.

The moment kernel uses identical sequential sums and sums of squares for these bounded, centered inputs. The grid keeps both sums exact at these sizes. A centered two-pass reference checks sample variance. This raw moment formula is unsuitable for general large-offset data.

The other checks use full sorting with linear interpolation at five probabilities and per-chain first differences. An absolute tolerance of 2e-11 allows accumulated rounding in the centered reference over up to 40,000 values and interpolation at fractional indices. All checks passed.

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

For all 100 parameters of the narrower fit, modern R-hat took 60.04 ms strided and 60.34 ms separate. Rank transformations and sorting account for much of the work. Use the borrowed layout by default and reserve full conversion for a caller that can amortize it across many operations.

These synthetic, weakly correlated draws do not predict the cost for slowly mixing chains. Direct lag sums can take quadratic time. FFT acceleration and sharing ranks across multiple estimators were not measured.

On 64-bit targets `McmcWorkspace(4000)` has 96 kB of payload, a double and a (value, index) pair per observation. Pass it by value and reuse sequentially. Copies share memory. The workspace calls are tested under `@nogc`. Without a workspace, raw split statistics need 32 kB and sorted statistics need 96 kB for this example. E-BFMI streams a single chain without a workspace.

### Reference checks

`reference.R` records the fixtures for R 4.3.3 and posterior 1.8.1. The tests compare all six estimates on nine matrices, including ties, odd and short lengths, shifts, scale changes and constant chains. The two layouts agreed exactly. Across 51 finite values the largest absolute difference divided by max(1, absolute reference) was below 1.76e-15 on LDC.

The regression tolerance is 2e-12 to allow for FFT versus direct summation and numerical library differences. The remaining results agreed on NaN or infinity. E-BFMI uses the sum of squared increments divided by the sum of centered squares, checked independently for [1, 2, 4] and extreme rescalings.

Raw and rank-normalized split R-hat use sample variance within halves and between half means. Modern R-hat takes the maximum of rank-normalized and folded rank-normalized results. Average ranks use the Blom correction. Tail ESS takes the minimum of ESS for draws at or below the pooled 5% type 7 quantile and draws at or above the 95% quantile.

Mean MCSE divides the full pooled sample standard deviation by the square root of raw mean ESS. ESS uses biased autocovariances, Geyer's positive monotone pairs, the final even lag and the posterior cap of retained count times its base-10 logarithm.

Differences from posterior outside these fixtures are possible. The D functions reject any nonfinite input before splitting and use exact degeneracy for constants, while posterior uses an absolute epsilon test. Raw variance calculations can overflow or underflow at extreme finite scales. Near a zero autocorrelation pair, rounding can change which lags enter ESS.

## Reusing the draw layout

The `metadata` mode measures construction plus one of 16 rotating column lookups. Both paths use the same preallocated buffer of four chains by eight rows with two warmup rows. The fresh path builds a `Draws` index each time.

The reuse path builds one `DrawLayout` before timing and calls `bind` for each fit. Each round alternates the run order and checks the sum of column indices. The table shows medians over seven measured rounds after warmup on Windows x86-64 with LDC 1.43.0 in release mode.

| Columns | Names | Fresh | Reused | Fresh GC bytes per fit | Reused GC bytes per fit |
| ---: | --- | ---: | ---: | ---: | ---: |
| 32 | Distinct scalars | 3.39 us | 33 ns | 7,072 | 0 |
| 32 | One vector | 6.08 us | 34 ns | 7,952 | 0 |
| 512 | Distinct scalars | 56.65 us | 40 ns | 83,056 | 0 |
| 512 | One vector | 77.93 us | 47 ns | 83,936 | 0 |
| 4096 | Distinct scalars | 915.01 us | 45 ns | 390,256 | 0 |
| 4096 | One vector | 883.71 us | 45 ns | 391,136 | 0 |

Fresh construction uses 65,536 divided by the width repetitions per round. Reuse uses 262,144 repetitions so each timed batch lasts long enough to measure. GC bytes are differences in thread allocation counters. Timings vary with machine load and collection activity. The benchmark excludes inference, numerical buffer allocation and the initial cost of constructing the cached layout. Reuse requires identical names in identical order.
