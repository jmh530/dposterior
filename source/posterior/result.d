/*
BSD 3-Clause License

Copyright (c) 2026, DStan contributors
All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are met:

1. Redistributions of source code must retain the above copyright notice, this
   list of conditions and the following disclaimer.

2. Redistributions in binary form must reproduce the above copyright notice,
   this list of conditions and the following disclaimer in the documentation
   and/or other materials provided with the distribution.

3. Neither the name of the copyright holder nor the names of its
   contributors may be used to endorse or promote products derived from
   this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

*/
/// Contiguous inference results and named variables.
module posterior.result;

import posterior.collection;

/// Reusable column metadata for repeated fits with identical column order.
/// A layout owns its name descriptors and index. It retains no observations.
struct DrawLayout
{
    private immutable(Labels)* labels;

    /++
    Index the column names once for reuse with multiple fits.

    Params:
        names = Flattened column names in saved order, including diagnostics.
    Returns: A reusable layout with an immutable name and component index.
        Duplicate names keep the first matching column.
    +/
    this(scope immutable(string)[] names) @safe pure
    {
        labels = Labels.forResult(names);
    }

    /// Returns: Indexed column names in saved order, empty for a default layout.
    @property immutable(string)[] names() const @safe pure nothrow @nogc
    {
        return labels ? labels.names : null;
    }

    /++
    Attach a new draw buffer to this layout without rebuilding the name index.

    Params:
        values = Mutable storage in chain, saved row, column order. Keep
            the buffer live and stable for the lifetime of the result.
        chains = Number of chains.
        rows = Saved rows per chain, including any saved warmup.
        savedWarmup = Leading warmup rows per chain, zero by default.
    Returns: Draws sharing this index and the supplied values. The result
        retains the index independently of the lifetime of this layout.
    Throws: Exception if dimensions overflow, storage has the wrong size
        or the saved warmup exceeds the row count.
    +/
    Draws bind(return scope double[] values, size_t chains, size_t rows,
        size_t savedWarmup = 0) const @safe pure
    {
        return Draws([chains, rows, names.length], savedWarmup, names, values, labels);
    }

    ///
    @safe pure unittest
    {
        import std.exception : assertThrown;
        auto layout = DrawLayout(["b.1", "b.2"]);
        auto a = layout.bind([1., 2], 1, 1);
        auto b = layout.bind([3., 4, 5, 6], 1, 2, 1);
        assert(a.sampling.names.ptr == b.sampling.names.ptr);
        assert(b["b"].component(0)[0][0] == 5);
        assert(a["b.1"][0][0] == 1);
        assertThrown(layout.bind([1.], 1, 1));
        assertThrown(layout.bind([1., 2], 1, 1, 2));
    }
}

/// Inference draws over contiguous D storage with flattened column names.
struct Draws
{
    private immutable(Labels)* labels;
    private double[] storage;
    private immutable(string)[] columnNames;
    private size_t[3] dimensions;
    private size_t warmupRows;

    // The public overloads give literals and null the element type of the requested result.
    private this(size_t[3] shape, size_t savedWarmup, return scope immutable(string)[] names,
                 return scope inout(double)[] values, immutable(Labels)* index = null) inout pure @safe
    {
        import core.checkedint : mulu;
        // With no columns the storage product is zero even if drawCount wraps.
        if (!shape[2] && shape[0] && shape[1] > size_t.max / shape[0])
            throw new Exception("Saved draw count overflows size_t");
        bool overflow;
        const perChain = mulu(shape[1], shape[2], overflow);
        const count = mulu(shape[0], perChain, overflow);
        if (overflow || count > size_t.max / double.sizeof || count != values.length)
            throw new Exception("Draw dimensions do not match the backing storage");
        if (names.length != shape[2]) throw new Exception("Draw column count differs from its names");
        if (savedWarmup > shape[1]) throw new Exception("Saved warmup exceeds rows per chain");
        labels = index ? index : Labels.forResult(names);
        storage = values;
        columnNames = names;
        dimensions = shape;
        warmupRows = savedWarmup;
    }

    /**
    Construct a result over existing D storage. The default-initialized result is empty.
    Params:
        values = Contiguous doubles in chain, saved row, column order. The result shares the
            storage and preserves its element qualifiers. Keep supplied storage live while using its views.
        names = Immutable flattened names in output order, including diagnostic columns. The result shares this slice.
        shape = Number of chains, saved rows per chain and columns. Their product must equal values.length.
        savedWarmup = Number of leading warmup rows in each chain, zero by default.
    Returns: A `Draws` result with the supplied layout. Mutable draws have writable numerical elements.
    Throws: Exception for overflowing dimensions, mismatched names or storage, or excess warmup.
    */
    this(return scope double[] values, return scope immutable(string)[] names,
         size_t[3] shape, size_t savedWarmup = 0) pure @safe
    {
        this(shape, savedWarmup, names, values);
    }
    ///
    pure @safe unittest
    {
        double[] buffer = [4.0, 5.0];
        auto fit = Draws(buffer, ["theta"], [1, 2, 1], 1);
        fit.values[1] = 6.0;
        assert(buffer[1] == 6.0);
    }
    /// ditto
    this(return scope const(double)[] values, return scope immutable(string)[] names,
         size_t[3] shape, size_t savedWarmup = 0) const pure @safe
    {
        this(shape, savedWarmup, names, values);
    }
    /// ditto
    this(return scope immutable(double)[] values, return scope immutable(string)[] names,
         size_t[3] shape, size_t savedWarmup = 0) immutable pure @safe
    {
        this(shape, savedWarmup, names, values);
    }
    @safe unittest
    {
        double[4] buffer = [0, 1, 2, 3];
        immutable string[2] names = ["lp__", "theta"];
        auto fit = Draws(buffer[], names[], [1, 2, 2], 1);
        assert(fit.names is names[] && fit.shape == [1, 2, 2] && fit.savedWarmup == 1);
        assert(fit.chainValues(0) is buffer[] && fit.warmupValues(0) is buffer[0 .. 2]);
        assert(fit.posteriorValues(0) is buffer[2 .. $]);
        immutable char[5] key = "theta";
        auto theta = fit.posteriorColumn(0, key[]);
        theta.front = 4;
        assert(fit[0, 1, "theta"] == 4 && buffer[3] == 4);

        immutable double[] frozen = [1.0, 2.0];
        immutable Draws readOnly = immutable Draws(frozen, ["theta"], [1, 2, 1]);
        auto column = readOnly.posteriorColumn(0, "theta");
        assert(readOnly.values is frozen && column.back == 2);
        assert(readOnly[0, 1, "theta"] == frozen[1]);
        static assert(!__traits(compiles, column.front = 3.0));
    }
    pure @safe unittest
    {
        auto literal = immutable Draws([3.0], ["theta"], [1, 1, 1]);
        assert(literal.values[0] == 3.0);
        double[2] buffer = [1, 2];
        const(double)[] readBuffer = buffer[];
        auto borrowed = const Draws(readBuffer, ["theta"], [1, 2, 1]);
        assert(borrowed.values is readBuffer);
    }
    unittest
    {
        import std.exception : assertThrown;
        assertThrown(Draws([1.0], ["a"], [1, 2, 1]));
        assertThrown(Draws([1.0], [], [1, 1, 1]));
        assertThrown(Draws([1.0], ["a"], [1, 1, 1], 2));
        // Each product would wrap to zero and appear to match empty storage.
        assertThrown(Draws(null, ["a", "b"], [1, size_t.max / 2 + 1, 2]));
        assertThrown(Draws(null, ["a"], [size_t.max / 2 + 1, 2, 1]));
        assertThrown(Draws(null, null, [size_t.max / 2 + 1, 2, 0], 1));
        auto noColumns = Draws(null, null, [1, size_t.max, 0], 1);
        assert(noColumns.all.drawCount == size_t.max && noColumns.drawCount == size_t.max - 1);
        Draws empty;
        assert(empty.shape == [0, 0, 0] && empty.names.length == 0 && empty.values.length == 0);
        static assert(!__traits(compiles, empty.shape = [1, 1, 1]));
        static assert(!__traits(compiles, empty.shape[0] = 1));
        static assert(!__traits(compiles, empty.names = ["other"]));
        static assert(!__traits(compiles, empty.savedWarmup = 1));
        static assert(!__traits(compiles, empty.values = null));
    }

    /++
    Compare the saved observations and their layout.

    Params:
        other = Result to compare by layout and stored values.
    Returns: True when names, dimensions, warmup and values match. The
        derived name index does not participate in equality.
    +/
    bool opEquals(scope const Draws other) const scope pure nothrow @safe @nogc
    {
        return dimensions == other.dimensions && warmupRows == other.warmupRows &&
            columnNames == other.columnNames && storage == other.storage;
    }

    /// Returns: A hash of the result layout and values, independent of the index.
    size_t toHash() const scope pure nothrow @safe @nogc
    {
        return hashOf(storage, hashOf(columnNames, hashOf(dimensions, warmupRows)));
    }

    @safe unittest
    {
        auto a = Draws([1.], ["a"], [1, 1, 1]);
        auto b = Draws([1.], ["a"], [1, 1, 1]);
        assert(a == b && a.toHash == b.toHash);
        assert(a == Draws([1.], ["a"], [1, 1, 1]));
        b.values[0] = 2;
        assert(a != b);
    }

    /// Returns: A slice of all numerical elements in chain, saved row, column order.
    @property inout(double)[] values() inout return scope @safe pure nothrow @nogc { return storage; }
    /// Returns: Immutable column names in saved order, including any diagnostic columns.
    @property immutable(string)[] names() const return scope @safe pure nothrow @nogc { return columnNames; }
    /// Returns: A read-only reference to the chain, saved-row and column counts, immutable for immutable draws.
    @property ref inout(const(size_t[3])) shape() inout scope return @safe pure nothrow @nogc { return dimensions; }
    @safe unittest
    {
        static const(size_t)[] borrowShape(return ref const Draws fit) @safe { return fit.shape[]; }
        auto fit = Draws([1.0, 2.0], ["x"], [1, 2, 1]);
        assert(borrowShape(fit).ptr == fit.shape.ptr);

        immutable frozen = immutable Draws([1.0, 2.0], ["x"], [1, 2, 1]);
        immutable(size_t)[] dimensions = frozen.shape[];
        assert(dimensions.ptr == frozen.shape.ptr);
    }
    /// Returns: The number of leading warmup rows saved in each chain.
    @property size_t savedWarmup() const scope @safe pure nothrow @nogc { return warmupRows; }

    /// Returns: Number of scalar columns, including diagnostics.
    @property size_t length() const scope @safe pure nothrow @nogc { return dimensions[2]; }

    /// Returns: Number of sampling draws across chains.
    @property size_t drawCount() const scope @safe pure nothrow @nogc
    {
        return dimensions[0] * (dimensions[1] - savedWarmup);
    }

    /// Returns: A borrowed view of sampling rows, with the original element qualifiers.
    @property auto sampling(this R)() return scope
    {
        alias S = ResultStorage!(typeof(values[0]));
        return DrawCollection!S(S(values, dimensions[0], dimensions[1], length, savedWarmup), labels);
    }

    /// Returns: A borrowed view of the saved warmup rows only, possibly empty.
    @property auto warmup(this R)() return scope { return sampling.warmup; }

    /// Returns: A borrowed view of all rows in saved order.
    @property auto all(this R)() return scope { return sampling.all; }

    /++
    Select and reorder variables from the sampling rows.

    Params:
        requested = Distinct variable or scalar names in desired order.
    Returns: A sampling view with shared values and new selection metadata.
    Throws: Exception for missing, overlapping or empty selections.
    +/
    auto select(this R)(scope const(string)[] requested...) return scope
    {
        return sampling.select(requested);
    }

    /++
    Look up a scalar or structured variable by name, excluding warmup.

    Params:
        name = Scalar name or base of a rectangular sequence of dotted
            one-based coordinates in first-coordinate-fastest order.
    Returns: A borrowed variable over sampling rows.
    Throws: Exception for an unknown name.
    +/
    auto opIndex(this R)(scope string name) return scope { return sampling[name]; }

    /++
    Select a scalar column by position, excluding warmup.

    Params:
        j = Zero-based column index below length.
    Returns: A scalar variable over sampling rows.
    +/
    auto opIndex(this R)(size_t j) return scope { return sampling[j]; }

    /**
    Find the first column with this exact name.

    Params:
        name = Exact column name, including any component indices. Lookup is case-sensitive.
    Returns: The zero-based index of the first matching column.
    Throws: Exception if the name is absent.
    */
    size_t columnIndex(scope string name) const scope @safe pure
    {
        if (labels is null) throw new Exception("Empty result");
        return labels.index(name);
    }
    ///
    unittest
    {
        auto fit = Draws([1.0, 2.0], ["lp__", "theta.1"], [1, 1, 2]);
        assert(fit.columnIndex("theta.1") == 1);
    }
    unittest
    {
        import std.exception : assertThrown;
        auto fit = Draws([1.0, 2.0], ["x", "x"], [1, 1, 2]);
        assert(fit.columnIndex("x") == 0);
        assertThrown(fit.columnIndex("X"));
    }

    /**
    Read one saved value by chain, row and column, counting warmup rows.

    Params:
        chain = Zero-based chain index.
        draw = Zero-based saved draw index.
        column = Zero-based output column.
    Returns: The value at the requested indices.
    Throws: Exception for out-of-range indices.
    */
    double opIndex(size_t chain, size_t draw, size_t column) const scope @safe pure
    {
        if (chain >= dimensions[0] || draw >= dimensions[1] || column >= dimensions[2])
            throw new Exception("Draw index outside result dimensions");
        return storage[(chain * dimensions[1] + draw) * dimensions[2] + column];
    }
    ///
    unittest
    {
        auto draws = Draws([0.1, 2.0, 0.2, 3.0], ["lp__", "theta"], [1, 2, 2]);
        assert(draws[0, 1, 1] == 3.0);
    }

    /**
    Read one saved value by chain, row and name, counting warmup rows.

    Params:
        chain = Zero-based chain index.
        draw = Zero-based saved row index, including saved warmup.
        name = Exact column name, including any component indices.
    Returns: The value at the requested row in the first matching column.
    Throws: Exception for an unknown name or out-of-range coordinates.
    */
    double opIndex(size_t chain, size_t draw, scope string name) const scope @safe pure
    {
        return this[chain, draw, columnIndex(name)];
    }
    ///
    unittest
    {
        auto fit = Draws([1.0, 2.0], ["lp__", "theta"], [1, 1, 2]);
        assert(fit[0, 0, "theta"] == 2.0);
    }

    /**
    View every saved row of one chain as a flat slice.

    Params:
        chain = Zero-based chain index.
    Returns: A flat slice of all saved rows in the chain, with shape[2] consecutive values per row.
        Writes through a mutable slice update the original result.
    Throws: Exception if the chain is out of range.
    */
    inout(double)[] chainValues(size_t chain) inout return scope @safe
    {
        if (chain >= dimensions[0]) throw new Exception("Chain index outside result dimensions");
        const perChain = dimensions[1] * dimensions[2];
        const start = chain * perChain;
        return storage[start .. start + perChain];
    }
    ///
    unittest
    {
        auto fit = Draws([1.0, 2.0, 3.0, 4.0], ["theta"], [2, 2, 1]);
        assert(fit.chainValues(1) == [3.0, 4.0]);
    }

    /**
    View only the warmup rows saved for one chain.

    Params:
        chain = Zero-based chain index.
    Returns: A flat slice of this chain's saved warmup rows, empty when savedWarmup is zero.
    Throws: Exception if the chain is out of range.
    */
    inout(double)[] warmupValues(size_t chain) inout return scope @safe
    {
        return chainValues(chain)[0 .. warmupRows * dimensions[2]];
    }
    ///
    unittest
    {
        auto fit = Draws([1.0, 2.0], ["theta"], [1, 2, 1], 1);
        assert(fit.warmupValues(0) == [1.0]);
    }

    /**
    View the sampling rows of one chain without its warmup prefix.

    Params:
        chain = Zero-based chain index.
    Returns: A flat slice of the chain's rows following saved warmup, empty if all rows are warmup.
    Throws: Exception if the chain is out of range.
    */
    inout(double)[] posteriorValues(size_t chain) inout return scope @safe
    {
        return chainValues(chain)[warmupRows * dimensions[2] .. $];
    }
    ///
    unittest
    {
        auto fit = Draws([1.0, 2.0], ["theta"], [1, 2, 1], 1);
        assert(fit.posteriorValues(0) == [2.0]);
    }

    /**
    Read a named column across the sampling rows of one chain.

    Params:
        T = Inferred type of the receiving Draws, including its qualifiers.
        chain = Zero-based chain index.
        name = Exact column name, including any component indices.
    Returns: A borrowed random-access range over one posterior value per row in the first
        matching column. Successive elements are shape[2] doubles apart. A mutable result
        yields writable elements. The range is empty when the chain has no posterior rows.
    Throws: Exception for an unknown name or out-of-range chain.
    */
    auto posteriorColumn(this T)(size_t chain, scope string name) return scope @safe
    {
        import std.range : stride;
        const column = columnIndex(name);
        auto rows = posteriorValues(chain);
        if (rows.length) rows = rows[column .. $];
        return rows.stride(dimensions[2]);
    }
    ///
    unittest
    {
        auto fit = Draws([0.0, 10, 1, 11, 2, 12], ["lp__", "theta"], [1, 3, 2], 1);
        auto theta = fit.posteriorColumn(0, "theta");
        assert(theta.length == 2 && theta[0] == 11 && theta[1] == 12);
        theta[0] = 42;
        assert(fit[0, 1, "theta"] == 42);
    }
    @safe unittest
    {
        static auto columnFromLocalResult() @safe
        {
            auto fit = Draws([0.0, 10, 1, 11], ["lp__", "theta"], [1, 2, 2]);
            return fit.posteriorColumn(0, "theta");
        }
        auto theta = columnFromLocalResult();
        assert(theta.front == 10 && theta.back == 11);
    }
    unittest
    {
        import std.exception : assertThrown;
        auto fit = Draws([0.0, 1, 2, 3, 4, 5, 6, 7], ["x", "y"], [2, 2, 2]);
        assert(fit.warmupValues(1).length == 0);
        assert(fit.posteriorValues(1) == fit.chainValues(1));
        const readOnly = fit;
        auto y = readOnly.posteriorColumn(1, "y");
        assert(&y[1] == &fit.values[7]);
        static assert(!__traits(compiles, y[0] = 1.0));
        assertThrown(fit.posteriorColumn(2, "y"));
        assertThrown(fit.posteriorColumn(1, "z"));
        assertThrown(fit[0, 2, "x"]);
        assertThrown(fit[2, 0, 0]);
        assertThrown(fit[0, 0, 2]);
        auto warm = Draws([1.0, 2.0], ["x", "y"], [1, 1, 2], 1);
        assert(warm.posteriorColumn(0, "y").empty);
        auto noRows = Draws(null, ["x"], [2, 0, 1]);
        assert(noRows.chainValues(1).length == 0 && noRows.posteriorColumn(1, "x").empty);
        assertThrown(Draws.init.chainValues(0));
    }
}

package struct ResultStorage(T, alias project = identity)
{
    T[] data;
    size_t chains, rows, width, prefix;

    auto variable(SamplePhase phase, this R)(size_t j, return scope immutable(size_t)[] shape) return scope
    {
        const start = phase == SamplePhase.sampling ? prefix : 0;
        const end = phase == SamplePhase.warmup ? prefix : rows;
        return project(Variable!(typeof(data[0]))(data, chains, rows, width, start, end - start, j, shape));
    }

    auto matrix(SamplePhase phase, this R)(size_t j) return scope
    {
        return this.variable!phase(j, null);
    }
}

private V identity(V)(return scope V v) { return v; }

/// Borrowed variable in one phase. Scalar variables support x[chain][iteration].
/// Params:
///     T = Element type, including storage qualifiers.
struct Variable(T)
{
    package T[] data;
    package size_t chains, rows, width, start, iterations, column;
    private immutable(size_t)[] extents;

    /// Returns: Component dimensions excluding chain and iteration, empty for a scalar.
    @property immutable(size_t)[] shape() const return scope @safe pure nothrow @nogc
    {
        return extents;
    }

    /// Returns: Number of chains, independent of component rank.
    @property size_t length() const scope @safe pure nothrow @nogc
    {
        return chains;
    }

    /++
    Select one scalar component using zero-based coordinates.

    Params:
        indices = One zero-based coordinate per component dimension.
    Returns: A scalar view sharing the phase and backing values.
    Throws: Exception for a rank mismatch or out-of-bounds coordinate.
    +/
    auto component(this R)(scope size_t[] indices...) return scope
    {
        if (indices.length != shape.length) throw new Exception("Wrong variable rank");
        size_t offset = column;
        size_t stride = 1;
        foreach (i, index; indices)
        {
            if (index >= shape[i]) throw new Exception("Component index out of range");
            offset += stride * index;
            stride *= shape[i];
        }
        return Variable!(typeof(data[0]))(data, chains, rows, width, start, iterations, offset, null);
    }

    /++
    Read the iterations of one chain for a scalar variable.

    Params:
        chain = Zero-based chain below length. Select a scalar component first.
    Returns: A read-only strided series of iterations for that chain.
    Throws: Exception when a structured variable is used as a scalar.
    +/
    auto opIndex(size_t chain) const return scope
    {
        import posterior.draws : Series;
        if (extents.length)
            throw new Exception("Use component(...) or select(...) for a structured variable");
        assert(chain < chains);
        return Series!(typeof(data))(data, (chain * rows + start) * width + column, iterations, width);
    }
}

///
@safe pure unittest
{
    import posterior.summary : summarizeDraws;
    import std.exception : assertThrown;
    auto fit = Draws([99., 0, 0, 1, 2, 3, 4, 5, 6], ["a", "b.1", "b.2"], [1, 3, 3], 1);
    assert(fit["b"].shape == [2]);
    assert(fit["b"].component(1)[0][0] == 3);
    assert(fit.warmup["a"][0][0] == 99);
    assert(summarizeDraws(fit)[0].mean == 2.5);
    auto s = fit.select("b", "a").all;
    assert(s.names == ["b.1", "b.2", "a"]);
    assert(s.select("b").sampling["b"].component(0)[0][1] == 5);
    assertThrown(s.select("a")["b"]);
    assertThrown(fit.select("b", "b.1"));
    assertThrown(fit["b"].component(2));
}

@safe pure unittest
{
    import std.exception : assertThrown;
    import posterior.diagnostics : rhat;
    foreach (names; [["x.1", "x.3"], ["x.2", "x.1"], ["x.0", "x.1"],
                    ["x.01", "x.2"], ["x.1", "x.2.1"], ["x.1", "x."],
                    ["x.1", "x.999999999999999999999999999"]])
    {
        auto fit = Draws([1., 2], names.idup, [1, 1, 2]);
        assertThrown(fit["x"]);
        assert(fit[names[0]][0][0] == 1);
    }
    auto split = Draws([1., 2, 3], ["x.1", "a", "x.2"], [1, 1, 3]);
    assertThrown(split["x"]);
    auto input = [99., 1, 2, 3, 4, 99, 2, 3, 1, 4];
    const fit = Draws(input, ["theta"], [2, 5, 1], 1);
    assert(rhat(fit["theta"]) == rhat([[1., 2, 3, 4], [2., 3, 1, 4]]));
    Draws empty;
    assert(empty.sampling.names.length == 0);
    assertThrown(empty["x"]);
}

@safe pure unittest
{
    import std.exception : assertThrown;
    import posterior.summary : summarizeDraws;
    import posterior.diagnostics : rhat;
    auto fit = Draws([1., 2, 3, 4], ["x.1", "x.2"], [1, 2, 2]);
    const selected = fit.select("x");
    const x = selected["x"];
    assert(x.length == 1);
    assertThrown(summarizeDraws(x));
    assertThrown(rhat(x));
    assert(x.component(1)[0][1] == 4);
    assert(summarizeDraws(selected)[1].mean == 3);
    assert(selected.all.select("x.1")[0][0][1] == 3);
    assert(selected.warmup[1][0].length == 0);
}

version (PosteriorDIP1008)
@safe pure unittest
{
    import posterior.diagnostics : McmcWorkspace, rhat;
    import posterior.summary : summarizeDraws;
    import std.exception : assertThrown;

    static double analyze(const Draws fit, McmcWorkspace work, string name) @safe pure @nogc
    {
        const theta = fit[name];
        const b = fit["b"].component(0);
        assert(theta[0][0] == b[0][0]);
        auto summary = summarizeDraws(theta, work);
        assert(summary.rhat == rhat(fit[name], work));
        return summary.mean;
    }

    auto fit = Draws([99., 99, 1, 1, 2, 2, 3, 3, 4, 4,
                      99., 99, 2, 2, 3, 3, 1, 1, 4, 4],
                     ["theta", "b.1"], [2, 5, 2], 1);
    auto work = McmcWorkspace(8);
    assert(analyze(fit, work, "theta") == 2.5);
    assertThrown(analyze(fit, work, "missing"));
    assertThrown(analyze(fit, work, "b"));
}
