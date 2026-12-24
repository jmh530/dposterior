/++
Zero-copy adapters in `dposterior:mir`. Import `posterior` separately for estimators.

Use $(LINK2 #asDraws,`asDraws`) to name columns of a Mir cube.
In the other direction, use $(LINK2 #asMir,`asMir`) for a result or
$(LINK2 #asSlice,`asSlice`) for one variable. Keep the underlying storage
alive and stable while using the returned views.
+/
module posterior.mir;

import posterior.collection : SamplePhase, collection, DrawCollection;
import posterior.result : Draws, ResultStorage, Variable;
import std.traits : isInstanceOf, Unqual;

/++
View one scalar or structured variable as a Mir slice without copying its values.

Params:
    rank = Number of component axes, zero for a scalar by default.
    V = Variable with mutable or read-only storage.
    v = Borrowed variable. Keep its storage live and stable while using the slice.
Returns: A native Universal Mir slice in chain, iteration, then component
    order, sharing storage and element qualifiers. Empty phases have zero iterations.
Throws: Exception if rank differs from the number of component axes.
+/
auto asSlice(size_t rank = 0, V)(return scope V v) @safe pure
    if (isInstanceOf!(Variable, Unqual!V))
{
    alias T = typeof(v.data[0]);
    import mir.ndslice.slice : Slice, Universal;
    if (v.shape.length != rank) throw new Exception("Requested rank differs from variable rank");
    size_t[rank + 2] lengths;
    ptrdiff_t[rank + 2] strides;
    lengths[0] = v.chains;
    lengths[1] = v.iterations;
    strides[0] = v.rows * v.width;
    strides[1] = v.width;
    size_t step = 1;
    foreach (i, extent; v.shape)
    {
        lengths[i + 2] = extent;
        strides[i + 2] = step;
        step *= extent;
    }
    // Draws validates the storage product. Each group fits within one row
    // and the phase fits within a chain. Empty slices need no pointer offset.
    auto tail = v.data[v.iterations && v.chains ? v.start * v.width + v.column : 0 .. $];
    alias Result = Slice!(T*, rank + 2, Universal);
    return (() @trusted => Result(lengths, strides, tail.ptr))();
}

///
@safe pure unittest
{
    import std.exception : assertThrown;
    auto data = new double[2 * 3 * 9];
    auto fit = Draws(data, ["a", "b.1", "b.2", "m.1.1", "m.2.1", "m.1.2",
        "m.2.2", "m.1.3", "m.2.3"], [2, 3, 9], 1);
    auto a = fit["a"].asSlice;
    auto b = fit["b"].asSlice!1;
    auto m = fit["m"].asSlice!2;
    assert(a.shape == [2, 2] && b.shape == [2, 2, 2]);
    assert(m.shape == [2, 2, 2, 3] && m.strides == [27, 9, 1, 2]);
    assert(&b[0, 1, 1] == &data[20]);
    assert(&m[1, 0, 1, 2] == &data[44]);
    m[1, 0, 1, 2] = 7;
    assert(fit[1, 1, "m.2.3"] == 7);
    assertThrown(fit["a"].asSlice!1);
    assertThrown(fit["m"].asSlice);
    const frozen = fit;
    auto c = frozen["a"].asSlice;
    static assert(is(typeof(c[0, 0]) == const(double)));
    static assert(!__traits(compiles, c[0, 0] = 0));
}

/++
Expose the sampling rows of a contiguous result as named Mir matrices.

Params:
    R = Draws, optionally const or immutable.
    fit = Contiguous result whose storage must outlive the view.
Returns: A sampling collection sharing the name index and values. Index
    scalar names or positions for native Mir slices. For structured
    variables use fit[name].asSlice!rank.
+/
auto asMir(R)(return scope R fit)
    if (is(R : const Draws))
{
    return asMir(fit.sampling);
}

///
@safe pure unittest
{
    auto fit = Draws([1., 2, 3, 4], ["a", "b"], [1, 2, 2], 1);
    auto draws = fit.asMir;
    static auto convert(Draws fit) @safe pure nothrow @nogc
    {
        return fit.asMir;
    }
    assert(convert(fit).names.ptr == fit.sampling.names.ptr);
    assert(&draws["b"][0, 0] == &fit.values[3]);
    assert(draws.warmup["a"][0, 0] == 1);
    assert(fit.select("b").all.asMir[0][0, 0] == 2);
    immutable f = immutable Draws([1.], ["x"], [1, 1, 1], 1);
    auto empty = f.asMir["x"];
    assert(empty.shape == [1, 0]);
    static assert(is(typeof(empty[0, 0]) == immutable(double)));
}

/++
Convert a selection to Mir matrices while keeping its variables and saved phase.

Params:
    V = DrawCollection over contiguous Draws storage, in any phase.
    view = Borrowed Draws view. Keep backing storage alive.
Returns: A scalar Mir collection sharing the selection, phase and index.
+/
auto asMir(V)(return scope V view)
    if (isInstanceOf!(DrawCollection, Unqual!V) &&
        isInstanceOf!(ResultStorage, Unqual!(typeof(view.storage))))
{
    enum phase = V.selectedPhase;
    alias S = ResultStorage!(typeof(view.storage.data[0]), asSlice);
    auto s = view.storage;
    return DrawCollection!(S, phase)(S(s.data, s.chains, s.rows, s.width, s.prefix), view.labels);
}

private struct CubeStorage(Cube)
{
    Cube data;
    size_t chains, rows, width, prefix;

    auto matrix(SamplePhase phase, this R)(size_t j) return scope
    {
        const start = phase == SamplePhase.sampling ? prefix : 0;
        const end = phase == SamplePhase.warmup ? prefix : rows;
        return data[0 .. $, start .. end, j];
    }
}

/++
Treat a three-dimensional Mir slice as a collection of scalar variables.

Params:
    Cube = Three-dimensional Mir slice in chain, saved row, column order.
    data = Borrowed cube. Keep its backing storage alive and stable.
    names = Optional distinct scalar names in column order. Descriptors are copied.
    savedWarmup = Leading saved rows per chain, zero by default.
Returns: Sampling collection. Each scalar is a native two-dimensional slice
    preserving strides and element mutability. Only name metadata is allocated.
Throws: Exception for invalid names, empty chain or column axes or excess warmup.
+/
auto asDraws(Cube)(return scope Cube data, scope const(string)[] names = null,
    size_t savedWarmup = 0)
    if (is(typeof(data[0 .. $, 0 .. $, size_t(0)])) && Cube.N == 3)
{
    auto shape = data.shape;
    return collection(CubeStorage!Cube(data, shape[0], shape[1], shape[2], savedWarmup), names);
}

///
@safe pure unittest
{
    import posterior.diagnostics;
    import mir.ndslice : sliced;

    // Two chains, one warmup row, six retained rows, two columns.
    auto draws = [99., 0, 1, 0, 3, 0, 2, 0, 6, 0, 4, 0, 5, 0,
                  99., 0, 2, 0, 4, 0, 1, 0, 5, 0, 3, 0, 6, 0].sliced(2, 7, 2);
    auto fit = asDraws(draws, ["theta", "beta"], 1);
    auto column = fit["theta"];
    assert(fit.warmup["theta"][1, 0] == 99);
    auto work = McmcWorkspace(12);
    assert(rhat(column, work) > 1);
    assert(essBulk(column, work) == 6);
}

@safe pure unittest
{
    import mir.ndslice : sliced;
    import posterior;
    auto saved = new double[2 * 9 * 3];
    saved[] = 1e90;
    auto cube = saved.sliced(2, 9, 3);
    auto x = [[1., 2, 3, 4, 6, 7, 8], [7., 6, 2, 5, 1, 4, 9]];
    foreach (c, row; x)
        foreach (i, v; row)
            cube[c, i + 2, 1] = v;
    auto before = saved.dup;
    auto fit = asDraws(cube, ["lp", "theta", "b"], 2);
    auto view = fit.select("theta")[0];
    static assert(is(typeof(view) == typeof(cube[0 .. $, 2 .. $, 1])));
    assert(&view[1, 4] == &cube[1, 6, 1]);
    assert(fit.all["theta"][0, 0] == 1e90);
    auto other = drawColumn(saved, [2, 9, 3], 1, 2);
    auto w = McmcWorkspace(14);
    const summary = summarizeDraws(view, w);
    assert(summary == summarizeDraws(x));
    assert(relativeEss(view, summary.bulk) == summary.bulk / 12);
    assert(relativeEss(other, summary.tail) == summary.tail / 12);
    assert(summarizeDraws(other, w) == summarizeDraws(x));
    assert(essSd(view) == essSd(x));
    assert(essLocal(view, .25, .5, w) == essLocal(x, .25, .5));
    assert(mcseQuantile(view, .5) == mcseQuantile(x, .5));
    assert(probabilityGreater(view, other) == 0);
    assert(shortestInterval(view) == shortestInterval(x));
    assert(saved == before);
    auto packed = [1., 2, 3, 4, 6, 7, 8, 7, 6, 2, 5, 1, 4, 9].sliced(1, 2, 7);
    Summary[1] output;
    assert(summarizeParameters(packed, w, output[]));
    assert(output[0] == summarizeDraws(x));
}

@safe pure unittest
{
    import mir.ndslice : sliced;
    import posterior;
    auto raw = [1., 2, 3, 4, 5, 6, 7, 8];
    auto x = asDraws(raw.sliced(2, 2, 2), ["a", "b"]);
    assert(x.warmup["b"].shape == [2, 0]);
    auto column = x["b"];
    column[0, 0] = 12;
    assert(raw[1] == 12);
    auto onlyWarmup = asDraws(raw.sliced(2, 2, 2), ["a", "b"], 2);
    assert(onlyWarmup["b"].shape == [2, 0]);
    assert(onlyWarmup.all["b"][0, 0] == 12);
    assert(summarizeDraws(x.select("b"))[0].mean == 7.5);
}

@safe pure unittest
{
    auto fit = Draws([1., 2, 3, 4], ["x.1", "x.2"], [1, 2, 2]);
    const selected = fit.select("x");
    const x = fit["x"];
    auto vector = x.asSlice!1;
    auto scalar = selected.asMir["x.2"];
    auto first = x.component(0).asSlice;
    static assert(is(typeof(vector[0, 0, 0]) == const(double)));
    static assert(is(typeof(scalar[0, 0]) == const(double)));
    static assert(is(typeof(first[0, 0]) == const(double)));
    assert(&scalar[0, 1] == &vector[0, 1, 1]);
    assert(&first[0, 1] == &fit.values[2]);
    const m = fit.asMir;
    assert(m["x.1"][0, 0] == 1);
    static assert(!__traits(compiles, m["x.1"][0, 0] = 9));
    import mir.ndslice : sliced;
    const standalone = asDraws(fit.values.sliced(fit.shape), fit.names);
    assert(standalone.all["x.2"][0, 0] == 2);
    static assert(!__traits(compiles, standalone[0][0, 0] = 9));
    immutable frozen = immutable Draws([1., 2], ["b.1", "b.2"], [1, 1, 2]);
    auto b = frozen["b"].component(1).asSlice;
    static assert(is(typeof(b[0, 0]) == immutable(double)));
    assert(b[0, 0] == 2);
}

version (PosteriorDIP1008)
@safe pure unittest
{
    import std.exception : assertThrown;

    static double read(const Draws fit, string name) @safe pure @nogc
    {
        const vector = fit["b"].asSlice!1;
        const theta = fit[name].asSlice;
        assert(theta[0, 0] == fit.asMir[name][0, 0]);
        return theta[0, 0] + vector[0, 0, 1];
    }

    auto fit = Draws([1., 2, 3], ["theta", "b.1", "b.2"], [1, 1, 3]);
    assert(read(fit, "theta") == 4);
    assertThrown(read(fit, "b"));
    assertThrown(read(fit, "missing"));
}
