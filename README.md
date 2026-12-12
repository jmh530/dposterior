# dposterior

Compute diagnostics for posterior draws in D. The library works with Mir slices and indexable collections of chains. It has no Stan or R runtime dependency.

## Local use

Add a path dependency to your application's `dub.sdl`, adjusting the relative path as needed.

```sdl
dependency "dposterior" path="../dposterior"
```

Pass one scalar parameter at a time, with chains on the first axis and post-warmup iterations on the second. The input stays in iteration order.

```d
import posterior.diagnostics;
import std.stdio : writeln;

void main()
{
    const(double)[][] draws = [
        [1., 3, 2, 6, 4, 5],
        [2., 4, 1, 5, 3, 7]
    ];
    auto work = McmcWorkspace(draws.length * draws[0].length);
    writeln(rhat(draws, work));
    writeln(essBulk(draws, work));
    writeln(essTail(draws, work));
    writeln(mcseMean(draws, work));
}
```

The example uses short chains to illustrate the calls. Use substantially longer chains for inference.

| Function | Quantity |
| --- | --- |
| `splitRhat` | Classical split R-hat |
| `rhat` | Maximum of rank-normalized split and folded rank-normalized split R-hat |
| `essBulk` | Effective sample size of rank-normalized draws |
| `essTail` | Smaller ESS of the 5% and 95% quantile indicators |
| `essMean` | Effective sample size for the arithmetic mean |
| `mcseMean` | Monte Carlo standard error of the mean using `essMean` |
| `eBfmi` | Energy Bayesian fraction of missing information for a single energy series |

R-hat needs at least four draws per chain. ESS and MCSE need six. The chains must have equal lengths. Splitting drops the middle draw of an odd-length chain, while the folding median, tail thresholds and pooled standard deviation use all draws. Empty, ragged, too short or nonfinite inputs yield NaN. A constant required transformation also gives NaN. Distinct constant halves can produce infinite R-hat.

Omitting the workspace allocates temporary buffers. A reusable `McmcWorkspace` needs capacity for the total number of draws of one parameter across all chains. On 64-bit systems its payload is 24 bytes per draw. Insufficient capacity gives NaN. Copies share their buffers, so use one workspace per concurrent call. E-BFMI takes one series of at least two energies and needs no workspace.

## Borrowing draws

For a DStan draw buffer, exclude warmup and select the column. The resulting view keeps the physical strides.

```d
import mir.ndslice : sliced;
import posterior.diagnostics : rhat;

auto draws = fit.values.sliced(fit.shape);
auto theta = draws[0 .. $, fit.savedWarmup .. $, fit.columnIndex("theta")];
auto estimate = rhat(theta);
```

CmdStanD v0.3.0 stores each scalar column contiguously across chains. Use its core `byChain` view directly, or select a rank-checked variable with the optional `cmdstand:mir` adapter. Qualify the diagnostic name because CmdStanD also provides its own R-hat and bulk ESS.

```d
import cmdstan : column, variable;
import cmdstan.mir : asSlice;
import diag = posterior.diagnostics;

auto traces = fit.column("theta").byChain;
auto matrix = fit.variable!0("theta").asSlice;
auto fromTraces = diag.rhat(traces);
auto fromMatrix = diag.rhat(matrix);
```

## Validation

Run `dub test` for the D examples and regression tests. To regenerate the reference values, run `Rscript tests/reference.R` with R posterior 1.5.0. The [layout study](benchmarks/README.md) includes reproduction commands, timing data and numerical limitations. Direct autocovariance sums can take quadratic time for slowly mixing chains.
