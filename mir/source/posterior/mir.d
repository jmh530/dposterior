/// Optional zero-copy adapters. Import posterior separately for estimators.
module posterior.mir;

import posterior.collection : SamplePhase, collection, DrawCollection;
import posterior.result : Draws, ResultStorage, Variable;

/++
Params:
    rank = Number of component axes, zero for a scalar by default.
    T = Qualified storage element type.
    v = Borrowed variable. Keep its storage live and stable while using the slice.
Returns: A native Universal Mir slice in chain, iteration, then component
    order, sharing storage and element qualifiers. Empty phases have zero iterations.
Throws: Exception if rank differs from the number of component axes.
+/
auto asSlice(size_t rank = 0, T)(return scope Variable!T v) @safe pure
{
    import mir.ndslice.slice : Slice, Universal;
    import std.exception : enforce;
    enforce(v.shape.length == rank, "Requested rank differs from variable rank");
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
Params:
    T = Qualified storage element type.
    phase = Selected saved rows.
    view = Borrowed Draws view. Keep backing storage alive.
Returns: A scalar Mir collection sharing the selection, phase and index.
+/
auto asMir(T, SamplePhase phase)(return scope DrawCollection!(ResultStorage!T, phase) view)
{
    alias S = ResultStorage!(T, asSlice);
    auto s = view.storage;
    return DrawCollection!(S, phase)(S(s.data, s.chains, s.rows, s.width, s.prefix), view.labels);
}

private struct CubeStorage(Cube)
{
    Cube data;
    size_t chains, rows, width, prefix;

    auto matrix(SamplePhase phase)(size_t j) return scope
    {
        const start = phase == SamplePhase.sampling ? prefix : 0;
        const end = phase == SamplePhase.warmup ? prefix : rows;
        return data[0 .. $, start .. end, j];
    }
}

/++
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
    assert(summarizeDraws(view, w) == summarizeDraws(x));
    assert(summarizeDraws(other, w) == summarizeDraws(x));
    assert(essSd(view) == essSd(x));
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
