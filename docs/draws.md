# Working with draws

[Back to DPosterior](../README.md) · [Saved phases](#selecting-phases-and-variables) · [Column layouts](#reusing-a-column-layout) · [Pairing](#pairing-draws)

A chain is one run of the sampler. An iteration identifies a step within that run. Keep the saved rows in time order within each chain. Exclude warmup, when the sampler may still be adapting, before estimating posterior quantities. If you pass raw arrays, DPosterior cannot tell which rows are warmup.

The core includes the views used here. For storage and selection alone, see [draw views only](usage.md#draw-views-only).

For a single quantity, use `x[chain][iteration]`. Each chain must have the same positive length. Wrap a single chain in an array. If you have a forward-only iterator, collect it first so estimators can read each value more than once. Pass slices of large static arrays to avoid copying them.

For several variables in a flat buffer, use `asDraws` with the shape `[chains, savedRows, columns]`. Each saved row contains all the columns for one iteration. The view borrows the observations. Keep the buffer alive and its shape stable while using it.

```d run=core
import posterior;

void main()
{
    auto data = [99., 10, 1, 2, 3, 4, 88, 20, 5, 6, 7, 8];
    auto fit = asDraws(data, [2, 3, 2], ["a", "b"], 1);
    assert(fit.warmup["a"][0][0] == 99);
    assert(fit["a"][0][0] == 1);
    assert(fit.all["b"][1][0] == 20);
    assert(summarizeDraws(fit["a"]).mean == 4);
}
```

Keep your own mapping to model dimensions, original chain IDs and thinned or discarded iterations. For comparison, see R posterior's [draws_array](https://mc-stan.org/posterior/reference/draws_array.html) and [rvar](https://mc-stan.org/posterior/articles/rvar.html).

## Selecting phases and variables

Each line of the buffer below holds one chain of seven saved rows. The first pair of values in each chain is warmup. Selecting `b` first makes it column zero in the new view.

```d run=core
import posterior;

void main()
{
    auto data = [
        99., 10, 1, 2, 3, 4, 5, 6, 2, 3, 4, 5, 6, 7,
        88,  20, 5, 6, 7, 8, 1, 2, 3, 4, 2, 3, 6, 7
    ];
    auto draws = asDraws(data, [2, 7, 2], ["a", "b"], 1);
    auto selected = draws.select("b", "a");
    auto contrast = paired!((b, a) => b - a)(selected[0], selected[1]);
    auto allB = selected.all["b"];
    auto means = summarizeDraws!(Statistic.moments)(selected);
    assert(allB[0][0] == 10);
    assert(selected[0][0][0] == 2);
    assert(contrast[0][0] == 1);
    assert(means[0].mean == 4.75);
}
```

| View | Rows per chain in the example | Saved row for index zero |
| --- | ---: | ---: |
| `draws` or `draws.sampling` | 6 | 1 |
| `draws.warmup` | 1 | 0 |
| `draws.all` | 7 | 0 |

`chainCount` and chain order stay fixed. `iterationCount`, `drawCount` and `savedRow(i)` describe the selected phase. `savedWarmup` always describes the backing data. It counts retained rows, even if more warmup iterations were run. Zero means no warmup data are available. Either phase may be empty, in which case each chain still exists and estimates for it are undefined. Switching phases preserves the variable selection and leaves earlier views unchanged.

Phase selection is part of the type so each representation can expose its native matrix. Branch before calling the estimator if the phase depends on a runtime option.

`asDraws` and `fromPhases` always support zero-based numeric indexing. For named access, supply one distinct, nonempty name per variable. Inconsistent shapes or invalid names cause an exception. These adapters copy the name descriptors and build a lookup table when names are supplied. Phase changes and numeric indexing require no new buffers.

For all variables in their original order, pass the collection directly to `summarizeDraws(collection)`. The result has one entry per variable in that order. `collection.length` equals `collection.variableCount`. Use `select` to subset or reorder variables. It allocates new metadata and shares the observations. Empty requests, unknown names and duplicate selections throw exceptions.

For repeated calculations, build the selection once and call `summarizeParameters(selected, work, output)` with one output slot per selected variable and workspace capacity for `selected.drawCount` observations per scalar. The same workspace serves every variable.

### Separate warmup and sampling buffers

In `fromPhases(samples, warmup, names)`, both `samples` and `warmup` contain one matrix per scalar. Use the same variable order and chain order in both arrays. Keep both arrays of matrix descriptors and their backing data stable for the view lifetime.

Single phases return the original matrix type. The `.all` view reads each value as a `double`, switching from warmup to sampling at row `savedWarmup` within each chain. There is no contiguous slice spanning two independent buffers.

A [Mir cube](mir.md) produces a native Mir slice in every phase, with its original strides and mutability.

## Reusing a column layout

For repeated fits with the same flattened names and column order, build the index once. Each binding validates the dimensions and retains its own data slice. The layout retains no draw buffers. Both `DrawLayout` and `Draws` accept repeated names. Exact name lookup uses the first matching column. For example, with names `["x", "x"]`, `fit["x"]` selects column zero and `fit[1]` selects the second column.

```d
auto layout = DrawLayout(["theta", "beta.1", "beta.2"]);
auto fit = layout.bind(values, chains, savedRows, savedWarmup);
const selected = fit.select("beta");
auto summaries = summarizeDraws(selected);
auto first = selected["beta"].component(0);
```

Const views preserve read-only access through phase changes, component selection and Mir conversion. A variable reports its chain count at every rank. Reading a structured variable as a scalar throws an exception.

For all columns, call `summarizeDraws(fit)` directly. This returns one summary per flattened column in `fit.names` order, including diagnostics. A selection allocates its own index, so reuse it when analyzing the same subset repeatedly.

The layout above has two columns for `beta`. On a fit that also contains `sigma`, `fit.select("beta", "sigma")` selects both components followed by the scalar.

To form a group, store its columns together and number each dimension from one. The first index changes fastest. For example, a two-by-two matrix uses `A.1.1`, `A.2.1`, `A.1.2` and `A.2.2` in that order. Component access in D starts at zero, so `fit["beta"].component(0)` and `fit["beta.1"]` identify the same scalar. Pass a scalar to `rhat` or `summarizeDraws`.

A variable’s `length` always counts chains. Scalar indexing of an entire group throws an exception. Use `summarizeDraws(fit.select("beta"))` for all components, or `fit["beta"].component(0)` for one. Missing or misordered groups remain available by exact column name.

## Named access and @nogc

Successful scalar lookup and analysis with a preallocated workspace require no new GC storage. The compiler also considers the failure path. An unknown name, a rank mismatch or an invalid component throws an exception.

Build the application and its dependencies with `-preview=dip1008` to allow checked access inside an `@nogc` function on DMD 2.114.0 and LDC 1.43.0. The library leaves this choice to the application because the preview affects exception lifetimes. Copy the message if needed and keep the caught exception within the handler.

```d
double convergence(const Draws fit, McmcWorkspace work) @safe pure @nogc
{
    return rhat(fit["theta"], work);
}
```

Without DIP1008, resolve the name before entering an `@nogc` function. Pass the resulting matrix to the function using `drawColumn(fit.values, fit.shape, fit.columnIndex("theta"), fit.savedWarmup)`. With the optional [Mir adapter](mir.md#structured-variables) and `import posterior.mir;`, you can also pass `fit["theta"].asSlice`.

Constructing the result, building a selection, allocating a workspace and requesting an array of summaries may still allocate.

## Working directly with storage

For contiguous storage use `pooledValues.evenChunks(chainCount)` with an exactly divisible length. For a row-oriented fit use `drawColumn(data, [chains, rows, width], j, skip)`. It reads `data[(c*rows + skip + i)*width + j]` through a read-only view. Adjacent rows are width elements apart. Excluding a prefix leaves gaps between chains.

A Mir slice can instead express arbitrary physical strides or permutations. Preserve the logical axis order when transposing. No view extends the lifetime of stack or foreign memory. Reallocation, reshaping, freeing or concurrently writing the backing store can invalidate the view or its values.

For a batch of scalar quantities, pass an array of matrices or a Mir cube indexed by parameter. Keep the variables and their output slots in the same order. For instance, with two rows of warmup excluded and indices supplied by a name lookup, use the following pattern.

```d
import std.algorithm : map;
auto matrices = indices.map!(j => drawColumn(data, shape, j, 2));
auto work = McmcWorkspace(shape[0] * (shape[1] - 2));
auto results = new Summary[indices.length];
auto ok = summarizeParameters(matrices, work, results);
assert(ok);
```

`summarizeParameters` leaves the whole output untouched on failure. If it returns `false`, check the output length against the number of parameters first. If they match, increase the workspace to the largest matrix's total draw count across chains.

Named collections expose this as `drawCount`. Independent matrices must support repeatable indexing because the function checks their dimensions before computing any summaries. Moments alone need no scratch storage.

A successful call can still produce NaN. For example, constant draws have a mean but undefined R-hat. An invalid matrix produces an all-NaN summary for that parameter. The single-matrix `summarizeDraws` overload also returns an all-NaN summary for insufficient scratch.

## Pairing draws

For a paired comparison, keep the same chains and iterations in both inputs. With native arrays, select chains with `chains[first .. last]` and iteration windows with `chains.map!(row => row[start .. end])`. Do not thin or shuffle a series to improve a diagnostic.

```d
auto delta = paired!((x, y) => x - y)(a, b);
auto ratio = paired!((x, y) => x / y)(a, b);
auto contrast = paired!((x, y) => 2*x - 3*y)(a, b);
auto above = probabilityGreater(a, b);
auto rope = probability!(v => -0.1 <= v && v <= 0.1)(delta);
auto bound = posteriorQuantile(delta, .95);
```

Each operation uses the same chain and iteration on both sides. Shape checks cannot detect a permutation or unrelated fits. Ties count against strict superiority. Choose boundary inclusion explicitly in a predicate.

Results give equal weight to each draw. A nonfinite transformed value, such as a division by zero, invalidates reductions. `pooled(x)` flattens in chain-major order for order-free operations. Never compute adjacent differences across its chain joins.
