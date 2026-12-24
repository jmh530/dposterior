/++
Select variables and switch between sampling, saved warmup and all saved rows.
By default, each scalar column exposes only sampling rows, indexed by chain
and iteration. The collection owns its name index and borrows the observations.
Keep the underlying storage alive and its shape stable while using a view.

Use $(LINK2 #asDraws,`asDraws`) for a single buffer or
$(LINK2 #fromPhases,`fromPhases`) for separate phases.
Choose a $(LINK2 #SamplePhase,`SamplePhase`) and use
$(LINK2 #DrawCollection.select,`select`) to retain a subset of columns.
For variables with component dimensions, see `posterior.result`.
+/
module posterior.collection;

import std.exception : enforce;

/// Which saved rows a collection exposes, independently in every chain.
enum SamplePhase { sampling, warmup, all }

package struct Group
{
    size_t first, count, localStart;
    immutable(size_t)[] shape;
}

// Stan writes the first coordinate fastest. Accept only complete rectangular
// runs starting at one, and keep every physical name independently usable.
private immutable(size_t)[] dimensions(scope const(string)[] run) pure @safe
{
    import std.string : indexOf, split;
    auto last = run[$ - 1];
    auto fields = last[last.indexOf('.') + 1 .. $].split(".");
    auto shape = new size_t[fields.length];
    size_t count = 1;
    foreach (axis, field; fields)
    {
        if (!field.length || field[0] == '0') return null;
        size_t n;
        foreach (char digit; field)
        {
            if (digit < '0' || digit > '9') return null;
            n = n * 10 + digit - '0';
            if (n > run.length) return null;
        }
        if (n > run.length / count) return null;
        shape[axis] = n;
        count *= n;
    }
    if (count != run.length) return null;
    foreach (i, label; run)
    {
        auto rest = label[label.indexOf('.') + 1 .. $];
        size_t offset = i;
        foreach (axis, extent; shape)
        {
            if (!rest.length || rest[0] == '0') return null;
            size_t n;
            while (rest.length && rest[0] >= '0' && rest[0] <= '9')
            {
                n = n * 10 + rest[0] - '0';
                if (n > extent) return null;
                rest = rest[1 .. $];
            }
            if (n != offset % extent + 1) return null;
            offset /= extent;
            if (axis + 1 < shape.length)
            {
                if (!rest.length || rest[0] != '.') return null;
                rest = rest[1 .. $];
            }
        }
        if (rest.length) return null;
    }
    return shape.idup;
}

package struct Labels
{
    string[] names;
    size_t[string] lookup;
    size_t[] columns;
    Group[string] groups;

    static immutable(Labels)* forResult(scope immutable(string)[] names) pure @safe
    {
        import std.string : indexOf;
        auto result = new Labels;
        result.names = names.dup;
        Group[string] runs;
        foreach (j, name; result.names)
        {
            if (name !in result.lookup) result.lookup[name] = j;
            auto dot = name.indexOf('.');
            if (dot > 0)
            {
                auto base = name[0 .. dot];
                if (base !in runs) runs[base] = Group(j);
                runs[base].count++;
            }
        }
        foreach (base, group; runs)
        {
            if (base in result.lookup) continue;
            const first = group.first, count = group.count;
            auto run = result.names[first .. first + count];
            import std.algorithm : all, startsWith;
            auto prefix = base ~ ".";
            if (!run.all!(s => s.startsWith(prefix))) continue;
            auto shape = dimensions(run);
            if (shape.length) result.groups[base] = Group(first, count, first, shape);
        }
        return result;
    }

    this(scope const(string)[] labels, size_t width) @safe pure
    {
        enforce(!labels.length || labels.length == width, "Expected one name per column");
        names = labels.dup;
        foreach (j, name; names)
        {
            enforce(name.length && name !in lookup, "Expected distinct, nonempty names");
            lookup[name] = j;
        }
    }

    // Infer @nogc when the caller enables DIP1008. Keep the throw direct
    // so the compiler can use its non-GC exception path.
    auto index(scope string name) const scope @safe pure
    {
        auto j = name in lookup;
        if (j is null) throw new Exception("Unknown posterior variable");
        return *j;
    }
}

/// Use `asDraws` or `fromPhases` to create a view of saved draws.
/// Params:
///     Storage = Internal adapter determining the scalar matrix type.
///     phase = Active saved rows, sampling by default.
struct DrawCollection(Storage, SamplePhase phase = SamplePhase.sampling)
{
    package Storage storage;
    package const(Labels)* labels;

    /// Active phase, known at compile time.
    enum selectedPhase = phase;

    /// Returns: Number of chains, including when the selected phase is empty.
    @property size_t chainCount() const { return storage.chains; }
    /// Returns: Number of saved warmup rows per chain across all phases.
    @property size_t savedWarmup() const { return storage.prefix; }
    /// Returns: Number of scalar variables in the selection.
    @property size_t variableCount() const
    {
        return labels && labels.columns.length ? labels.columns.length : storage.width;
    }

    /// Alias for variableCount for indexable algorithms.
    alias length = variableCount;

    /// Returns: Names in selection order, empty for unnamed storage.
    @property const(string)[] names() const return scope { return labels ? labels.names : null; }

    /++
    Returns: Number of selected rows per chain. An unavailable phase has zero rows.
    +/
    @property size_t iterationCount() const
    {
        static if (phase == SamplePhase.warmup)
            return savedWarmup;
        else static if (phase == SamplePhase.sampling)
            return storage.rows - savedWarmup;
        else
            return storage.rows;
    }

    /// Returns: Total selected draws per scalar, across all chains.
    @property size_t drawCount() const { return chainCount * iterationCount; }

    /++
    Map an iteration in this view to its row in the original chain.

    Params:
        i = Zero-based iteration within the active phase, below iterationCount.
    Returns: Original zero-based saved row within its chain, before phase selection.
        This does not reconstruct iterations discarded by thinning.
    +/
    size_t savedRow(size_t i) const
    {
        assert(i < iterationCount);
        return i + (phase == SamplePhase.sampling ? savedWarmup : 0);
    }

    /// Returns: Borrowed sampling view, preserving the variable selection.
    @property auto sampling(this R)() return scope
    {
        return DrawCollection!(typeof(storage), SamplePhase.sampling)(storage, labels);
    }

    /// Returns: Borrowed saved warmup view, possibly empty.
    @property auto warmup(this R)() return scope
    {
        return DrawCollection!(typeof(storage), SamplePhase.warmup)(storage, labels);
    }

    /// Returns: Every saved row, warmup first within each chain.
    @property auto all(this R)() return scope
    {
        return DrawCollection!(typeof(storage), SamplePhase.all)(storage, labels);
    }

    /++
    Select a scalar column by its position in the current selection.

    Params:
        j = Zero-based index below variableCount in the current selection.
    Returns: Borrowed chain-by-iteration matrix for this phase, without allocation.
    +/
    auto opIndex(this R)(size_t j) return scope
    {
        assert(j < length);
        return storage.matrix!phase(labels && labels.columns.length ? labels.columns[j] : j);
    }

    /++
    Look up a scalar column or a structured variable by name.

    Params:
        name = Exact scalar name or a supported variable group in this selection.
    Returns: Borrowed variable or matrix in the active phase.
    Throws: Exception for absent names or unnamed storage.
    +/
    auto opIndex(this R)(scope string name) return scope
    {
        if (labels is null) throw new Exception("Empty collection");
        static if (__traits(hasMember, Storage, "variable"))
            if (auto group = name in labels.groups)
                return storage.variable!phase(group.first, group.shape);
        return this[labels.index(name)];
    }

    /++
    Choose variables and set their order without copying observations.

    Params:
        requested = Distinct names in desired order. Groups expand to their scalar columns.
    Returns: Collection sharing the observations, with new GC-allocated
        selection metadata. Phase changes retain this order.
    Throws: Exception for empty, duplicate or unknown names.
    +/
    auto select(this R)(scope const(string)[] requested...) return scope
    {
        enforce(requested.length, "Expected at least one variable");
        if (labels is null) throw new Exception("Empty collection");
        string[] expanded;
        Group[string] groups;
        foreach (name; requested)
        {
            if (auto group = name in labels.groups)
            {
                Group selected = *group;
                selected.localStart = expanded.length;
                groups[name] = selected;
                const start = group.localStart;
                expanded ~= labels.names[start .. start + group.count];
            }
            else
                expanded ~= name;
        }
        auto subset = new Labels(expanded, expanded.length);
        subset.groups = groups;
        subset.columns = new size_t[expanded.length];
        foreach (i, name; expanded)
        {
            const j = labels.index(name);
            subset.columns[i] = labels.columns.length ? labels.columns[j] : j;
        }
        return DrawCollection!(typeof(storage), phase)(storage, subset);
    }
}

package auto collection(S)(return scope S storage, scope const(string)[] names)
{
    enforce(storage.chains && storage.width && storage.prefix <= storage.rows &&
        storage.rows <= size_t.max / storage.chains, "Invalid posterior dimensions or warmup count");
    return DrawCollection!S(storage, names.length ? new Labels(names, storage.width) : null);
}

private struct Rows(T)
{
    const(T)[] data;
    size_t chains, rows, width, prefix;

    auto matrix(SamplePhase phase)(size_t j) const return scope
    {
        import posterior.draws : drawColumn;
        auto x = drawColumn(data, [chains, rows, width], j,
            phase == SamplePhase.sampling ? prefix : 0);
        static if (phase == SamplePhase.warmup)
            x.lengthPerChain = prefix;
        return x;
    }
}

/++
View a flat buffer as named columns, skipping saved warmup by default.

Params:
    T = Numeric element type convertible to double.
    data = Borrowed flat storage in chain, saved row, column order.
    shape = Exact extents in that order, with positive chain and column counts.
    names = Optional unique scalar names in column order. Descriptors are copied.
    savedWarmup = Leading saved rows per chain, zero by default.
Returns: Sampling collection with read-only strided columns. Named construction
    allocates metadata only. Use .warmup or .all to change phase.
Throws: Exception for invalid dimensions, warmup count or names.
+/
auto asDraws(T)(return scope const(T)[] data, size_t[3] shape,
    scope const(string)[] names = null, size_t savedWarmup = 0)
{
    const m = shape[0], n = shape[1], w = shape[2];
    enforce(m && w && data.length % w == 0 && data.length / w % m == 0 &&
        data.length / w / m == n, "Storage does not match the saved shape");
    return collection(Rows!T(data, m, n, w, savedWarmup), names);
}

///
@safe pure unittest
{
    auto data = [99., 98, 1, 10, 2, 20, 97, 96, 3, 30, 4, 40];
    auto x = asDraws(data, [2, 3, 2], ["a", "b"], 1);
    assert(x["a"][1][0] == 3 && x.warmup["a"][1][0] == 97);
    assert(x.drawCount == 4 && x.warmup.drawCount == 2 && x.all.drawCount == 6);
    auto y = x.select("b", "a").warmup;
    assert(y.names == ["b", "a"] && y[0][1][0] == 96);
    assert(y.select("a").sampling[0][0][1] == 2);
    assert(y.savedRow(0) == 0 && x.savedRow(0) == 1);
    data[2] = 12;
    assert(x["a"][0][0] == 12);
}

@safe unittest
{
    import std.exception : assertThrown;
    auto data = [1., 2, 3, 4];
    auto x = asDraws(data, [2, 2, 1]);
    assert(x.names.length == 0 && x.warmup.iterationCount == 0);
    assert(x.warmup[0].length == 2 && x.warmup[0][1].length == 0);
    assert(x.all[0][1][1] == 4);
    assertThrown(x["theta"]);
    assertThrown(asDraws(data, [2, 3, 1]));
    assertThrown(asDraws(data, [2, 2, 1], null, 3));
    assertThrown(asDraws(data, [2, 2, 1], [""]));
    assertThrown(asDraws(data, [2, 2, 1], ["x", "y"]));
    assertThrown(asDraws(data, [1, 2, 2], ["x", "x"]));
    auto names = ["x", "y"];
    auto named = asDraws(data, [1, 2, 2], names, 2);
    names[0] = "modified";
    assert(named.names[0] == "x" && named["x"][0].length == 0);
    assert(named.warmup["x"][0][1] == 3);
    assertThrown(named.select("x", "x"));
    assertThrown(named.select("y")["x"]);
    assertThrown(named.select());
    auto empty = asDraws(data[0 .. 0], [2, 0, 1]);
    assert(empty.all[0].length == 2 && empty.all[0][0].length == 0);
}

private struct JoinedRow(R)
{
    R warm, sample;
    size_t length;

    double opIndex(this R)(size_t i)
    {
        assert(i < length);
        return i < warm.length ? warm[i] : sample[i - warm.length];
    }
}

private struct Joined(M)
{
    M warm, sample;
    size_t length, rows;

    auto opIndex(this R)(size_t c) return scope
    {
        assert(c < length);
        return JoinedRow!(typeof(sample[c]))(warm[c], sample[c], rows);
    }
}

private struct Phases(M)
{
    M[] sample, warm;
    size_t chains, rows, width, prefix;

    auto matrix(SamplePhase phase, this R)(size_t j) return scope
    {
        static if (phase == SamplePhase.sampling)
            return sample[j];
        else static if (phase == SamplePhase.warmup)
            return warm[j];
        else
            return Joined!(typeof(sample[j]))(warm[j], sample[j], chains, rows);
    }
}

/++
Combine separate sampling and warmup matrices without copying their values.

Params:
    M = Indexable scalar chain matrix, typically an evenChunks view or Mir slice.
    sampling = One borrowed sampling matrix per variable in the same chain order.
    warmup = Corresponding saved warmup matrices. Use zero-length rows when
        warmup was discarded. Keep both arrays of matrix descriptors stable.
    names = Optional unique scalar names in the same order, copied into metadata.
Returns: Sampling collection preserving each matrix type. The `.all` view joins
    rows lazily per chain and exposes double values without packing the data.
Throws: Exception for empty variable or chain axes, differing counts or
    nonrectangular phases, length overflow or invalid names.
+/
auto fromPhases(M)(return scope M[] sampling, return scope M[] warmup,
    scope const(string)[] names = null)
{
    enforce(sampling.length && sampling.length == warmup.length && sampling[0].length &&
        sampling[0].length == warmup[0].length, "Expected matching phases");
    const m = sampling[0].length;
    const size_t n = sampling[0][0].length, w = warmup[0][0].length;
    enforce(n <= size_t.max - w, "Too many saved rows");
    foreach (j; 0 .. sampling.length)
    {
        enforce(sampling[j].length == m && warmup[j].length == m, "Mismatched chain count");
        foreach (c; 0 .. m)
            enforce(sampling[j][c].length == n && warmup[j][c].length == w, "Ragged phase");
    }
    return collection(Phases!M(sampling, warmup, m, n + w, sampling.length, w), names);
}

///
@safe pure unittest
{
    auto x = fromPhases([[[1., 2], [3., 4]]], [[[9.], [8.]]], ["a"]);
    assert(x.all["a"][1][0] == 8);
    assert(x.all["a"][1][1] == 3);
    assert(x.warmup.sampling["a"][0][0] == 1);
}

@safe unittest
{
    import std.exception : assertThrown;
    static struct Row
    {
        uint length;
        double opIndex(size_t i) const { return i; }
    }
    auto sample = [[Row(uint.max)]];
    auto warm = [[Row(1)]];
    static if (size_t.sizeof > uint.sizeof)
    {
        auto draws = fromPhases(sample, warm);
        assert(draws.iterationCount == uint.max);
        assert(draws.all.iterationCount == size_t(uint.max) + 1);
        auto row = draws.all[0][0];
        assert(row.length == draws.all.iterationCount);
        assert(row[uint.max] == uint.max - 1);
    }
    else
        assertThrown(fromPhases(sample, warm));
}

@safe unittest
{
    import std.exception : assertThrown;
    auto sample = [[[1., 2], [3., 4]]];
    double[][][] empty = [[null, null]];
    auto x = fromPhases(sample, empty, ["a"]);
    assert(x.savedWarmup == 0 && x.all["a"][1][0] == 3);
    assertThrown(fromPhases(sample, [[[1.]]]));
    assertThrown(fromPhases(sample, [[[1.], [2., 3]]]));
    assertThrown(fromPhases(sample, empty[0 .. 0]));
    assertThrown(fromPhases([[[1.], [2., 3]]], empty));
}

@safe pure unittest
{
    const rows = asDraws([99., 1, 2], [1, 3, 1], ["x"], 1);
    assert(rows.select("x").all["x"][0][0] == 99);
    assert(rows["x"][0][0] == 1 && rows["x"][0][1] == 2);
    const separate = fromPhases([[[1., 2]]], [[[99.]]], ["x"]);
    assert(separate.warmup[0][0][0] == 99);
    assert(separate.all["x"][0][2] == 2);
    const joined = separate.all["x"];
    const row = joined[0];
    assert(row[0] == 99 && row[1] == 1);
    assert(row[2] == 2);
}
