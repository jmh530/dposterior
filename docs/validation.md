# Checking DPosterior results

[Back to DPosterior](../README.md) · [Windows](#windows) · [Ubuntu](#ubuntu) · [Numerical checks](#numerical-evidence) · [Client checks](#real-client-representations) · [Release history](#release-history)

For routine builds and tests, start with [Contributing](../CONTRIBUTING.md). The checks here reproduce numerical comparisons, exercise optional integrations and record the versions used for past results. Run commands from the repository root and adjust compiler and cache paths for your machine.

## Public package checks for 0.1.1

On Windows x64 and Ubuntu x86-64 under WSL, DMD 2.114.0 and LDC 1.43.0 each built and ran five standalone applications against [DPosterior 0.1.1](https://code.dlang.org/packages/dposterior). Each compiler and platform started with an empty DUB home. The applications had fresh selections and no local package registrations.

To check public package resolution, use the [installation recipes](usage.md#installation) in separate DUB applications. Skip the [views-only recipe](usage.md#draw-views-only) because version 0.1.1 did not include the `dposterior:views` subpackage. Set the version of each DPosterior dependency to `0.1.1` and run `dub run`.

DUB may select newer versions of optional packages and their dependencies. To reproduce the dependency selections from the release, match the versions in each application's `dub.selections.json` to the table below and rerun the application.

| Consumer | Packages selected in addition to DPosterior |
| --- | --- |
| Core or functional | None |
| Mir | mir-algorithm 3.22.5, mir-core 1.7.4 and silly 1.1.1 |
| dfft | dfft 0.3.0 |
| Mir with dfft | Both sets of optional packages |

The core consumer exercised `DrawLayout.bind`, named selection and summaries. The FFT consumers compared accelerated estimates with direct lag sums. The [hosted tests](https://github.com/jmh530/dposterior/actions/runs/50658995458) ran on the release commit. The GitHub source archive matched all 52 tagged files after line-ending normalization.

## Windows

Run the first block as a single script in PowerShell 7.4 or later so a nonzero exit code stops the checks. To include the instrumented tests, append the second block to the same script. Start with the Mir dependencies cached in your usual DUB home and choose an empty directory for `$isolated`. The script restores the previous `DUB_HOME` when the offline checks finish or fail.

During the `2e26c51` audit, Microsoft LINK reported `LNK1104` for generated functional test executables with paths of 260 or 261 characters. Both compilers passed with the same source directories after shortening `DUB_HOME`. If the failing path is deep inside the DUB cache, choose a short, writable directory for `$isolated` below.

```powershell
#Requires -Version 7.4
$ErrorActionPreference = 'Stop'
$PSNativeCommandUseErrorActionPreference = $true
$d = 'C:/D/dmd2/windows/bin64/dmd.exe'
$l = 'C:/Program Files/LDC 1.43/bin/ldc2.exe'
& $d --version
& $l --version
$isolated = "$HOME/dp-dub"
$prior = $env:DUB_HOME
try {
    $env:DUB_HOME = $isolated
    foreach ($cc in $d,$l) {
        dub test --compiler="$cc" --skip-registry=all
        dub test :views --compiler="$cc" --skip-registry=all
        dub run --root=examples/views --build=release --compiler="$cc" --skip-registry=all
        dub test :functional --compiler="$cc" --skip-registry=all
        dub run --root=examples/core --build=release --compiler="$cc" --skip-registry=all
    }
    (dub describe --root=examples/core --compiler="$d" --skip-registry=all | ConvertFrom-Json).packages.name
    dub build --build=release --compiler="$l" --skip-registry=all
    dub build --build=docs --compiler="$d" --skip-registry=all
    dub build :views --build=docs --compiler="$d" --skip-registry=all
} finally {
    $env:DUB_HOME = $prior
}
foreach ($cc in $d,$l) {
    dub test :mir --compiler="$cc" --skip-registry=all
    dub run --root=examples/mir --compiler="$cc" --skip-registry=all
}
dub build :mir --build=release --compiler="$l" --skip-registry=all
dub build :mir --build=docs --compiler="$d" --skip-registry=all
```

For instrumented core tests use the following process-local flags. Include `-unittest` because DFLAGS overrides DUB's test build settings.

```powershell
$flags = $env:DFLAGS
try {
    $env:DFLAGS = '-unittest -preview=dip1000 -preview=dip1008'
    dub test --d-version=PosteriorDIP1008 --compiler="$d" --skip-registry=all
    dub test :mir --d-version=PosteriorDIP1008 --compiler="$d" --skip-registry=all
    $env:DFLAGS = '-unittest -O2 -enable-inlining -preview=dip1000 -preview=dip1008'
    dub test --d-version=PosteriorDIP1008 --compiler="$l" --skip-registry=all
    dub test :mir --d-version=PosteriorDIP1008 --compiler="$l" --skip-registry=all
    $env:DFLAGS = '-unittest -d-version=PosteriorAudit'
    dub test --compiler="$l" --skip-registry=all
} finally {
    $env:DFLAGS = $flags
}
& $d -i -Isource -Iviews/source -of=build/stress.exe -run tests/stress.d
python tests/normal.py
```

The `PosteriorDIP1008` test version requires the DIP1008 preview. It compiles `@safe pure @nogc` functions covering named access, component selection, summaries, R-hat and Mir views and tests their failure paths. The suite exercises `@safe pure nothrow @nogc` consumers with caller storage.

DMD also type-checked the Mir tests with both previews. A negative DMD DIP1000 check rejected returning `drawColumn(local[], [2,6,1], 0)` from an `@safe` function with a local `double[12]`. The client test checks allocation-free consumption after client lookup and workspace creation. These are compiler checks, not process heap profiles.

## Ubuntu

The following direct builds keep Linux artifacts separate. Point the package paths at the prepared source directories. See [earlier results](#earlier-review) for historical module counts.

```bash
set -e
mkdir -p build/linux
d=/home/jhall/dlang/dmd-2.114.0/linux/bin64/dmd
l=/home/jhall/dlang/ldc2-1.43.0-linux-x86_64/bin/ldc2
for cc in "$d" "$l"; do
    "$cc" --version | head -2
    "$cc" -unittest -main -Isource -Iviews/source -of=build/linux/core source/posterior/*.d source/posterior/internal/*.d views/source/posterior/*.d
    build/linux/core
    "$cc" -unittest -main -Isource -Iviews/source -Imir/source \
        -Ibuild/cache/packages/mir-core/1.7.4/mir-core/source \
        -Ibuild/cache/packages/mir-algorithm/3.22.5/mir-algorithm/source \
        -of=build/linux/optional source/posterior/*.d source/posterior/internal/*.d views/source/posterior/*.d mir/source/posterior/mir.d
    build/linux/optional
done
Rscript tests/reference.R
```

## Paired FFT checks

The core tests check that a persistent chain with 512 draws per half writes the expected autocovariance at lag 64 into the FFT workspace. A 511-draw half or an undersized FFT buffer must leave the fresh lag slot untouched. Requests below 1,024 iterations allocate no FFT buffers. A 2,049-iteration request must fit halves of length 1,024 but not 1,025.

CI runs the views and core tests and their release consumers with registry access disabled before fetching [dfft](https://code.dlang.org/packages/dfft). The [dfft consumer](../examples/dfft/dub.sdl) requires `~>0.3.0` and selects the `dfft` configuration explicitly. The direct compiler tests use [v0.3.0](https://github.com/jmh530/dfft/tree/f1121a3a1150aef4a36ef2f69e408f8b08a1797d) to exercise the full core suite with the backend enabled.

The default core suite checks every lag for one, two and three traces. It compares bulk, tail, quantile, mean and SD ESS and quantile, mean and SD MCSE with direct sums. Reusing workspaces across one and three chains at 1,024 and 1,027 iterations exercises padding, the omitted middle draw and the fallback for undersized FFT storage.

To repeat the registry check locally, run the consumer first, then use DUB's resolved source directory for the core tests. In PowerShell, set `$d` and `$l` to the compiler paths in the [Windows example](#windows).

```powershell
foreach ($cc in $d,$l) {
    dub run --root=examples/dfft --build=release --compiler="$cc"
    $graph = dub describe --root=examples/dfft --skip-registry=all --compiler="$cc" | ConvertFrom-Json
    $fft = ($graph.packages | Where-Object name -eq dfft).path
    $flag = if ($cc -eq $l) { '--d-version=DPosteriorDfft' } else { '-version=DPosteriorDfft' }
    & $cc -unittest -main -i -Isource -Iviews/source "-I$fft/source" $flag -preview=dip1000 -run source/posterior/package.d
}
```

Windows and Ubuntu WSL passed the core and Mir checks with both backends on DMD 2.114.0 and LDC 1.43.0. Each compiler started with an empty DUB home and no sibling dfft checkout. The offline release graph contained only `example-core` and `dposterior`. DUB 1.42.0 on Windows and 1.36.0 on Ubuntu then fetched dfft 0.3.0 for the optional consumer. The source files matched the pinned release commit.

The release consumer checks direct and FFT-assisted estimates at 1,023, 1,024, 2,048, 2,049 and 2,050 iterations per chain. These cases cover the switching threshold and two different transform sizes.

In isolated Windows consumers, DMD coverage previously showed that the built-in transform ran both without dfft and with dfft present but unselected. Explicit selection ran 44 dfft forward transforms and 11 inverses across those checks.

With the revised sizing, a Windows LDC probe with four chains of 2,049 draws recorded 282,624 thread GC bytes at workspace construction, down from 348,160. Repeated workspace-backed summaries used zero additional thread GC bytes.

### Borrowed CmdStanD columns with both backends

Run [the optional consumer](../tests/fft_fit.py) from the DPosterior root with Python 3 and paths to CmdStanD and the dfft source tree. The dfft path can point to the package directory resolved above. These commands use PowerShell and Ubuntu WSL on the same host. Change the checkout roots for other layouts.

```powershell
$repos = "$HOME/Documents/Github"
$linux = '/mnt/c/Users/ss4jo/Documents/Github'
$ldc = 'C:/Program Files/LDC 1.43/bin/ldc2.exe'
$ubuntu = '/home/jhall/dlang/ldc2-1.43.0-linux-x86_64/bin/ldc2'
python tests/fft_fit.py $ldc "$repos/cmdstand" "$repos/dfft"
wsl -d Ubuntu -- python3 tests/fft_fit.py $ubuntu "$linux/cmdstand" "$linux/dfft"
```

DPosterior `bb53157`, CmdStanD `d279c4b` and dfft `8f24275` passed on Windows x64 and Ubuntu WSL with LDC 1.43.0 (LLVM 22.1.8). Each build uses `-i -preview=dip1000 -cov` in a fresh directory under `build/fft`. Only the second adds the dfft import path and `--d-version=DPosteriorDfft`.

The runner uses relative paths where possible to keep Windows coverage filenames short. It checks positive line hits in `internal/spectrum.d` for the native transform or both dfft calls across the run. It depends on the call-site spellings and LDC listing format. The [DUB example](../examples/dfft/dub.sdl) covers package selection separately.

[The probe](../tests/fft_fit.d) calls `readSampleFit` and passes `fit.variable("theta").series` directly to diagnostics. It checks identity with each chain's sampling column, phase lengths and values at the warmup boundary of the thinned Bernoulli fixture. Synthetic ramps retain two negative warmup sentinels per chain. The probe checks every sampling value and the pooled sampling mean after analysis.

| Input | Chains | Saved warmup per chain | Sampling rows per chain | Bulk ESS |
| --- | ---: | ---: | ---: | ---: |
| `bernoulli-2.39.0.csv`, thin 2 | 1 | 50 | 16 | 14.68307335 |
| Ramp | 4 | 2 | 2,048 | 6.09200028 |
| Ramp | 4 | 2 | 2,049 | 6.09199345 |

With direct and FFT-enabled workspaces, `summarizeDraws` agreed exactly on mean, SD and R-hat. Bulk and tail ESS, `essMean` and `mcseMean` agreed within relative tolerance 1e−11. The comparison compiles under `@safe pure nothrow @nogc`.

Parsing and workspace setup allocate separately. This checks saved CSV consumption without running a sampler. The direct reference shares DPosterior's estimators. See [paired timings](../benchmarks/README.md#paired-fft-backends) for optimized runs without coverage.

## Numerical evidence

Use [the R reference script](../tests/reference.R) with posterior 1.8.1 for the diagnostic comparisons. The [Python reference](../tests/normal.py) checks the inverse normal calculation separately.

### Comparisons with R posterior

The nine reference matrices cover shifts, changes in scale, ramps, ties and constants. The R script uses iterations as rows and chains as columns. DPosterior uses the opposite order. With R 4.3.3 and [posterior 1.8.1](https://github.com/cran/posterior/blob/1.8.1/R/convergence.R), both Windows compilers agreed with R on all three nonfinite results. Across 51 finite values, the largest absolute difference divided by `max(1, abs(reference))` was 1.7512880154100908e−15.

The regression tolerance of 2e−12 allows for accumulated rounding and R's FFT. It does not bound the error when a small change in correlation changes the truncation lag.

Two conventions changed between posterior 1.5.0 and 1.8.1. The table shows their effect on four chains of 100 draws generated with modular arithmetic.

| Estimate | Earlier convention | Current convention |
| --- | --- | --- |
| Upper-tail ESS | 365.592442742874 | 375.426069818910 with inclusive ties |
| SD ESS | 307.745826347627 with absolute deviations | 290.740007449909 with squared deviations |

For the same chains, SD MCSE is 0.745160622649. Quantile MCSE at probabilities 0.05, 0.25, 0.5 and 0.95 is 1.5, 2.5, 2.5 and 1.5, respectively. For 20 alternating binary draws, tail ESS is 10 and the 95th percentile MCSE is zero. Tests use exact order-statistic gaps and scaled tolerances around 1e−12 or tighter for smooth estimates.

For local ESS, `tests/reference.R` computes pooled type 7 cutoffs, constructs a binary matrix and passes it to `ess_mean`. The four-chain modular fixtures give 359.645591405788 for the second quartile at 100 iterations and 266.187126097708 for the central 90% at 101 iterations. The odd case includes all observations in the cutoffs before dropping the middle iteration of each chain for ESS.

### Stress tests and independent checks

The two-million-draw binary stress case gives bulk ESS 1,000,000. Flipping just the second observation reaches 12,602,059.991327962, the cap. R warns as expected. First-pair cancellation previously changed this decision. The guarded evaluation uses the sum of squared adjacent sums including zero endpoints. The guard scales with the number of terms and double epsilon. It triggers recomputation, never clipping a correlation to zero.

The independent Python reference calculation uses 760 decimal digits, Gauss–Legendre π and Newton refinement against an integrated exponential series. Extra digits absorb cancellation down to the smallest positive binary64 probability. Tests compare central, extreme and reflected rank inputs within a few binary64 rounding units. The optional score benchmark checks all 4,000 ranks against Mir.

Independent checks include E-BFMI 5/(14/3) for energies 1, 2, 4, explicit lag products, order statistics, interval ties, paired counts, chain permutations, affine rescaling and monotone rank transformations. The [performance study](../benchmarks/README.md) compares direct, accelerated and client ESS.

The single-precision E-BFMI regression starts at zero and alternates between `1 + 2⁻¹²` and `1` for the remaining 999,999 draws. Each squared change after the first is half the spacing between consecutive floats near one. Ordinary summation can lose these changes. The test scales the values to 0, 4097 and 4096 and computes the reference (approximately 1.044278) from integer counts of successive changes and pairwise squared distances.

## Standard deviation precision

Run `python tests/sd.py --compiler /path/to/dmd` or substitute the path to `ldc2`. The script uses Python 3.10 or newer and its standard library. It compiles a temporary D probe and sends binary64 bit patterns so subnormal inputs survive the round trip.

The 1,238 cases cover ordinary and tied draws, large offsets, nearly symmetric traces, and cancellation across chains and scales. The reference computes squared deviations, autocovariances and lag pairs with integers and rational arithmetic, then uses 90-digit decimal arithmetic for the ESS bound and MCSE.

Both D overloads must agree exactly, including where results are undefined. The reference check requires matching NaNs and exact zeros. For finite nonzero results it allows a relative error of 2 × 10⁻¹¹ or two units in the last place, whichever is larger.

The 13-draw ramp in `tests/reference.R` checks the ordinary case against posterior 1.8.1. For the extreme cases in `posterior.diagnostics`, direct fourth powers overflow in double precision. Use the analytic limit instead.

When one middle draw M dominates a chain of N observations, the retained squared deviations approach a common constant plus a term proportional to each retained draw. Their ESS approaches the mean ESS of the retained chain. Dividing SD MCSE by |M| gives (N − 2) / (2 N √ESS) in the limit. A second case checks cancellation when two chains have opposite extreme middle draws.

The reverse case uses six alternating draws of +1 and −1 with a tiny middle draw. With pooled mean μ, the retained squared deviations are 1 + μ² − 2μx. Their ESS is exactly the retained mean ESS for every nonzero middle draw, even when μ underflows. For an exactly zero middle the squared deviations are constant and both SD diagnostics are undefined.

The 12-draw regression perturbs the first observation of a balanced ±1 trace from −1 to −1 + δ, with δ = 2⁻⁵⁰. Subtracting 1 + μ² from the squared deviations and multiplying by 6/δ gives −11 + 5δ for the first observation and −x elsewhere.

The test checks ESS against that equivalent trace. Near cancellation the implementation accumulates the residual relative to two retained values before rounding. The threshold selects the arithmetic method and never declares a nonzero residual to be zero.

## Real client representations

### Published DStan v0.2.0

The [DStan adapter example](clients.md#dstan-v020) uses `asDraws` with [DStan v0.2.0](https://github.com/jmh530/dstan/tree/v0.2.0) (`e9fd6de`). To reproduce it, save the example as `source/app.d` in a new application next to the DPosterior checkout. Use this `dub.sdl` and run `dub run` from the application directory.

```sdl
name "dstan-adapter"
targetType "executable"
dependency "dstan" version="0.2.0"
dependency "dposterior" path="../dposterior"
```

DStan v0.2.0 defines its own `Draws` type. The example uses `asDraws` to borrow a synthetic result without TinyStan. It checks the mean across two chains, saved warmup, combined row order and the address of a borrowed value.

On Windows x64, DUB fetched DStan 0.2.0 into an empty DUB home and selected the local DPosterior checkout at `828da0d`. The example passed with DMD 2.114.0 and LDC 1.43.0.

### Optional probe with DStan v0.3.0 and CmdStanD v0.4.0

Export [DStan v0.3.0](https://github.com/jmh530/dstan/tree/v0.3.0) (`66f4484`) and [CmdStanD v0.4.0](https://github.com/jmh530/cmdstand/tree/v0.4.0) (`9962dc0`) into unused directories under `build`. The [probe manifest](../tests/integration/dub.sdl) selects the local Mir adapter. Check that the only `dposterior` core in the output points to this checkout and that both clients resolve under `build`. If DUB still selects a sibling checkout, set aside the old `tests/integration/dub.selections.json` and rerun `dub describe`. Use the compiler variables from the [Windows instructions](#windows).

```powershell
New-Item -ItemType Directory -Force build | Out-Null
git -C ../dstan archive -o "$PWD/build/dstan.zip" v0.3.0
Expand-Archive build/dstan.zip build/dstan-0.3.0
git -C ../cmdstand archive -o "$PWD/build/client.zip" v0.4.0
Expand-Archive build/client.zip build/client
(dub describe --root=tests/integration --compiler="$l" | ConvertFrom-Json).packages | Format-Table name,path
foreach ($cc in $d,$l) {
    dub run --root=tests/integration --compiler="$cc"
}
```

The [client probe](../tests/clients.d) writes deterministic sample CSVs under `build`, parses them with CmdStanD and constructs DStan draws over independent row-major data. It checks addresses, saved warmup, every coordinate in combined views, named selections and the complete default summary. It compares SD ESS and MCSE against ordinary D arrays and checks R-hat and bulk ESS against CmdStanD. Neither client is required for ordinary library builds or unit tests.

The sampler fixture retains every second iteration and excludes one extreme warmup row per chain. The same depths `[2, 4, 5]` give two hits at limit 4 and one at limit 5. The probe compares counts and E-BFMI across DStan views, CmdStanD columns and the CmdStanD report. It also checks invalid flags and depths, constant energy, a missing energy column and an unknown limit.

### CmdStanD with separate chain buffers

To exercise the `FitVariable.series` API, use a sibling CmdStanD checkout at `d279c4b` and reuse the two files generated by the probe. The [CSV example](../examples/cmdstand/app.d) should report two chains, one saved warmup row per chain, 12 sampling draws and a mean of 3.58333. The warmup value of 99 is excluded.

```powershell
foreach ($cc in $d,$l) {
    dub run --root=examples/cmdstand --compiler="$cc" --skip-registry=all -- theta "$PWD/build/probe0.csv" "$PWD/build/probe1.csv"
}
```

The [standalone example](../examples/analysis/app.d) needs neither client. Run `dub run --root=examples/analysis --skip-registry=all` to check the paired effect against its known simulated mean and standard deviation.

## Release history

### Local checks for 0.1.0

The release audit used DUB 1.42.0 on Windows and 1.36.0 on Ubuntu.

DMD 2.114.0 and LDC 1.43.0 passed the core, functional and Mir suites on Windows x64 and Ubuntu x86-64 under WSL using a Git archive of `2e26c51`. Each run started with an empty DUB home. The standalone release example ran offline with only DPosterior in its dependency graph.

The optional FFT example fetched dfft 0.3.0 from DUB. Both compilers also passed the [client checks](#real-client-representations), including the adapter for published DStan v0.2.0 and a separate probe with the shared Draws draft.

On each platform and compiler, five applications resolved `~>0.1.0` against the archive registered **locally** as `0.1.0`. The core and functional consumers selected only DPosterior. The other consumers exercised Mir, dfft and both together. The Mir graph included mir-algorithm 3.22.5, mir-core 1.7.4 and silly 1.1.1.

These checks cover local package resolution. To check the published release, run the [0.1.0 installation examples](https://github.com/jmh530/dposterior/blob/v0.1.0/README.md#installation) with fresh DUB homes, no local registrations or path dependencies, and no existing `dub.selections.json` files. To test that exact release, replace `~>0.1.0` with `0.1.0` in each DPosterior dependency.

### Earlier review

The Ubuntu module counts and the direct LDC link failure on Windows reported below come from an earlier review of `4b75367` with local changes. That review used DUB 1.42.0, DMD 2.114.0 and LDC 1.43.0 (LLVM 22.1.8).

On Windows, tests and consumers passed with both compilers, as did LDC release builds and DMD documentation generation. DUB listed only example-core and dposterior for the isolated consumer. The optional graph added dposterior:mir, mir-algorithm 3.22.5, mir-core 1.7.4 and silly 1.1.1. Silly appears through an alternative mir-algorithm configuration and was absent from the selected build steps.

The optional cache here was a project-local copy of the released packages. The tests used no sibling overrides. LDC reports an LLVM_version deprecation in released mir-core. In this Windows environment a direct LDC link crashed even on an empty main. DUB's separate compile and link steps worked throughout.

On Ubuntu, both compilers passed nine core modules and ten with the adapter.

### Shared result integration

The later DStan draft used `~>0.1.1` from the registry. On Windows and Ubuntu under WSL, DMD 2.114.0 and LDC 1.43.0 passed the core, DIP1000 and Mir tests and built standalone consumers. LDC also ran the TinyStan 0.3.3 integration suite, standalone consumer and both Mir models. These were local checks of an unreleased DStan worktree.

The original DStan draft based on `dab59ec` used DPosterior `828da0d` through a sibling path dependency. On Windows x64 and Ubuntu x86-64 under WSL, DMD 2.114.0 and LDC 1.43.0 passed DStan core and DIP1000 tests and built standalone consumers. LDC also passed the Mir example tests and the full TinyStan 0.3.3 integration suite on both platforms.

The structured model checked vector and matrix dimensions, arrays of vectors, saved warmup and component access after model closure. Two fits reused the column index and held independent draw buffers. Writing through a borrowed column changed the pooled mean for that fit alone.

The standalone consumer checked R-hat and bulk and tail ESS after closing a two-chain model. The four-chain Mir example excluded saved warmup and reported a mean of 2.49 and sample standard deviation of 1.00 across 16,000 normal-model draws on both platforms.

An earlier Windows LDC release probe rotated 16 scalar names through a four-chain result with 17 saved warmup rows and 64 sampling rows. Each timed iteration selected a variable and read the first sampling value.

With 4,096 columns, the medians over nine rounds of 262,144 lookups were 38 ns for a cached `fit.asMir` collection, 40 ns for `fit[name]` and 40 ns for `fit[name].asSlice`. All three recorded zero additional thread GC bytes in the timed loops. This excludes result construction, selection metadata and statistical calculations. The small timing differences are specific to this run.

## Licensing

The [BSD 3-Clause License](../LICENSE) credits the dposterior Authors and DStan contributors. The shared Draws implementation in [posterior.result](../views/source/posterior/result.d) derives from DStan and retains its [original notice](../THIRD_PARTY_NOTICES.md). The 0.1.0 audit covered the [Apache-2.0 release](https://github.com/jmh530/dposterior/blob/v0.1.0/LICENSE).

The standalone core uses Phobos under its distributed licenses. Optional [dfft 0.3.0](https://github.com/jmh530/dfft/blob/v0.3.0/LICENSE) is BSD-3-Clause and credits both dfft and CmdStanD contributors.

The Mir adapter uses Apache-2.0 mir-algorithm and mir-core. The resolver also sees ISC-licensed silly through an alternative configuration. Check the notices for the dependencies included in any distribution, including mir-algorithm's Ryu notice when applicable.

The benchmarks use Apache-2.0 mir-stat, BSL-1.0 mir-linux-kernel and BSL-1.0 mir-random with Apache-2.0 for PCG. Client checks use BSD-3-Clause CmdStanD and DStan. Client and R implementations were read for definitions and comparison. The R reference script runs separately from the library. No R source or coefficient tables are vendored.
