/++
Read columns, pool chains or transform matching draws without copying slices.
Views store their inputs by value. Pass slices of large static arrays to
avoid copying the elements. Keep the backing storage alive and its shape
stable, and use only indices within each view's length.

Use $(LINK2 #drawColumn,`drawColumn`) for strided storage and
$(LINK2 #paired,`paired`) to transform two quantities at matching indices.
Keep chain boundaries for diagnostics. Use $(LINK2 #pooled,`pooled`)
only when the operation can treat the draws as one series.
+/
module posterior.draws;

package enum isChains(T) = __traits(compiles, (T x) {
    size_t m = x.length;
    size_t n = x[0].length;
    double y = x[0][0];
});

package struct Series(T)
{
    T data;
    size_t start, length, step;

    auto ref opIndex(size_t i) const return scope
    {
        assert(i < length);
        return data[start + step * i];
    }
}

private struct Column(T)
{
    T data;
    size_t length, rows, width, column, skip;
    package size_t lengthPerChain;

    auto opIndex(size_t c) const return scope
    {
        assert(c < length);
        return Series!T(data, (c * rows + skip) * width + column, lengthPerChain, width);
    }
}

/++
Read one column across chains, optionally skipping the first rows of each chain.

Params:
    T = Numeric element type.
    data = Borrowed contiguous storage in chain, saved row, column order.
    shape = Exact extents of data in that order.
    column = Zero-based column index.
    skip = Leading rows to exclude per chain, zero by default.
Returns: Read-only chain matrix with iteration stride shape[2]. Invalid
    shape, index or prefix yields an empty view.
+/
auto drawColumn(T)(return scope const(T)[] data, size_t[3] shape, size_t column, size_t skip = 0)
    @safe pure nothrow @nogc
{
    alias View = Column!(const(T)[]);
    const m = shape[0], n = shape[1], w = shape[2];
    if (!m || column >= w || skip > n || data.length % w ||
        data.length / w % m || data.length / w / m != n)
        return View.init;
    return View(data, m, n, w, column, skip, n - skip);
}

///
@safe pure nothrow @nogc unittest
{
    double[8] x = [99, 0, 1, 0, 98, 0, 2, 0];
    const view = drawColumn(x[], [2, 2, 2], 0, 1);
    assert(view[1][0] == 2);
    x[6] = 3;
    assert(view[1][0] == 3);
    assert(!drawColumn(x[], [size_t.max, 2, 2], 0).length);
}

package size_t drawCount(C)(C x)
{
    static if (isChains!C)
    {
        const size_t m = x.length;
        if (!m)
            return 0;
        const size_t n = x[0].length;
        if (!n || n > size_t.max / m)
            return 0;
        foreach (i; 1 .. x.length)
            if (x[i].length != n)
                return 0;
        return n * m;
    }
    else
        return x.length;
}

private struct Flat(C)
{
    C chains;
    size_t length;

    double opIndex(this R)(size_t i)
    {
        assert(i < length);
        const n = chains[0].length;
        return chains[i / n][i % n];
    }
}

/++
Visit all draws in chain order without allocating a flat array.

Params:
    C = Indexable matrix or scalar series.
    x = Borrowed draws, with equal lengths for multiple chains.
Returns: Lazy chain-major sequence, empty for ragged chains. A scalar
    sequence passes through unchanged. Pool only for order-free statistics.
+/
auto pooled(C)(return scope C x)
{
    static if (isChains!C)
        return Flat!C(x, drawCount(x));
    else
        return x;
}

///
@safe pure unittest
{
    immutable x = [[1, 2], [3, 4]];
    assert(pooled(x)[2] == 3);
}

private struct PairSeries(alias fun, A, B)
{
    A a;
    B b;
    size_t length;

    double opIndex(this R)(size_t i)
    {
        assert(i < length);
        return fun(double(a[i]), double(b[i]));
    }
}

private struct PairMatrix(alias fun, A, B)
{
    A a;
    B b;
    size_t length;

    auto opIndex(this R)(size_t c) return scope
    {
        assert(c < length);
        return PairSeries!(fun, typeof(a[c]), typeof(b[c]))(a[c], b[c], a[c].length);
    }
}

/++
Apply a function to corresponding draws from two quantities as you read them.

Params:
    fun = Deterministic binary operation on two doubles, such as (x,y) => x-y.
    A = Indexable matrix or scalar series.
    B = Same rank as A, possibly different storage. Mixing a scalar series
        and a matrix fails at compile time.
    a = First borrowed quantity.
    b = Second borrowed quantity in identical chain and iteration order.
Returns: Lazy double view with matching dimensions, empty for unequal extents
    or ragged chains. The operation determines how nonfinite operands propagate.
+/
auto paired(alias fun, A, B)(return scope A a, return scope B b)
    if (isChains!A == isChains!B)
{
    const count = drawCount(a);
    const n = count && a.length == b.length && count == drawCount(b) ? a.length : 0;
    static if (isChains!A)
        return PairMatrix!(fun, A, B)(a, b, n);
    else
        return PairSeries!(fun, A, B)(a, b, n);
}

///
@safe pure unittest
{
    auto a = [[1, 4], [3, 5]];
    auto b = [[0, 1], [5, 4]];
    auto d = paired!((x, y) => x - y)(a, b);
    assert(d[1][0] == -2 && d[0][1] == 3);
    assert(!paired!((x, y) => x / y)(a, b[0 .. 1]).length);
}

@safe pure unittest
{
    static assert(!__traits(compiles, paired!((x, y) => x - y)([1], [[1]])));
    static assert(!__traits(compiles, paired!((x, y) => x - y)([[1]], [1])));
}

@safe pure unittest
{
    auto a = [[1., 4], [3., 5]];
    auto b = [[0., 1], [5., 4]];
    const delta = paired!((x, y) => x - y)(a, b);
    const row = delta[0];
    const flat = pooled(delta);
    assert(row[1] == 3 && flat[2] == -2);
    assert(flat.length == 4 && flat[0] == 1 && flat[3] == 1);
}
