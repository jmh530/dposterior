/++
Fix some arguments of a function and supply the rest when you call it.
This module is available separately in the `dposterior:functional` package.

Use $(LINK2 #bindArgs,`bindArgs`) for trailing arguments. Insert
$(LINK2 #Unbound,`Unbound`) at each position the caller should supply
when fixing an earlier argument.
+/
module posterior.functional;

/// Use this type as a placeholder in a `bindArgs` argument list.
struct Unbound {}

/++
Bind trailing arguments or specify their positions with `Unbound`.
Without placeholders, the call arguments precede all bound arguments.
With placeholders, supply one argument per placeholder, from left to right.

An alias to a variable reads that variable at each call. Store a runtime
expression in a local variable before binding it. The variable and any
borrowed storage must remain valid while the adapter is used and while
any result or retained reference still depends on them. Use `@safe`
with `-preview=dip1000` to check for escaping stack references.

Call arguments are evaluated before entering the adapter, even if `fun`
declares a `lazy` parameter. Pass a callable explicitly when evaluation
must be deferred.

Params:
    fun = Function, function template, delegate or callable object.
    bound = Arguments to bind, optionally interspersed with `Unbound`.
Returns: A callable template. Its original callable and argument list
    are available through `std.traits.TemplateArgsOf`.
+/
template bindArgs(alias fun, bound...)
{
    // Count preceding placeholders once per position. The last entry
    // gives the arity when explicit positions are used.
    private enum offsets = () {
        size_t[bound.length + 1] result;
        static foreach (i, arg; bound)
            result[i + 1] = result[i] + __traits(isSame, arg, Unbound);
        return result;
    }();

    /++
    Call the original function with the bound and supplied arguments.

    Params:
        Args = Inferred types of the remaining arguments.
        args = Leading arguments, or values for the placeholders.
    Returns: The result of calling `fun` with the combined arguments,
        preserving reference returns. A void callable returns void.
    Throws: Exceptions raised by the underlying call propagate to the caller.
    +/
    auto ref bindArgs(Args...)(auto ref Args args)
        if (!offsets[$ - 1] || offsets[$ - 1] == Args.length)
    {
        import core.lifetime : move;
        import std.conv : to;

        // core.lifetime.forward captures rvalues in nested functions, hiding
        // their lifetimes from DIP1000. Keep each move in the call itself.
        enum arguments = () {
            string[Args.length] values;
            static foreach (i; 0 .. Args.length)
            {
                values[i] = "args[" ~ i.to!string ~ "]";
                static if (!__traits(isRef, args[i]) && is(typeof(move(args[i]))))
                    values[i] = "move(" ~ values[i] ~ ")";
            }
            string result;
            static if (!offsets[$ - 1])
                foreach (value; values)
                    result ~= value ~ ",";
            static foreach (i, arg; bound)
            {
                static if (__traits(isSame, arg, Unbound))
                    result ~= values[offsets[i]] ~ ",";
                else
                    result ~= "bound[" ~ i.to!string ~ "],";
            }
            return result;
        }();
        return mixin("fun(" ~ arguments ~ ")");
    }
}

///
@safe pure nothrow @nogc unittest
{
    static double above(double x, double limit) { return x > limit ? 1 : 0; }
    double threshold = 2;
    alias test = bindArgs!(above, threshold);
    assert(test(3.0) == 1);
    threshold = 4;
    assert(test(3.0) == 0);
}

///
@safe pure nothrow @nogc unittest
{
    static bool between(T)(T lo, T x, T hi) { return lo <= x && x <= hi; }
    alias inUnit = bindArgs!(between, 0.0, Unbound, 1.0);
    assert(inUnit(0.5));
    assert(!inUnit(2.0));
}

@safe pure nothrow @nogc unittest
{
    import std.traits : isInstanceOf, TemplateArgsOf;

    static int digits(int a, int b, int c, int d) { return 1000 * a + 100 * b + 10 * c + d; }
    int second = 2;
    alias fill = bindArgs!(digits, Unbound, second, 3, Unbound);
    static assert(isInstanceOf!(bindArgs, fill));
    alias parts = TemplateArgsOf!fill;
    static assert(__traits(isSame, parts[0], digits));
    static assert(__traits(isSame, parts[2], second));
    static assert(!__traits(compiles, fill(1)));
    static assert(!__traits(compiles, fill(1, 4, 5)));
    assert(fill(1, 4) == 1234);
    second = 9;
    assert(fill(1, 4) == 1934);
    assert(bindArgs!(digits, 3, 4)(1, 2) == 1234);
    assert(bindArgs!(digits, 1, 2, 3, 4)() == 1234);
    alias last = bindArgs!(digits, 4);
    assert(bindArgs!(last, 3)(1, 2) == 1234);
    alias middle = bindArgs!(digits, 1, Unbound, Unbound, 4);
    assert(middle(2, 3) == 1234);
    assert(bindArgs!(digits, Unbound, Unbound, Unbound, Unbound)(1, 2, 3, 4) == 1234);
    assert(bindArgs!digits(1, 2, 3, 4) == 1234);
}

@safe pure nothrow @nogc unittest
{
    static void add(ref int x, int delta) { x += delta; }
    static ref int at(return ref int[2] a, size_t i) { return a[i]; }
    int[2] values = [3, 5];
    bindArgs!(add, 4)(values[0]);
    int x = 5;
    bindArgs!(add, x, Unbound)(2);
    assert(values[0] == 7 && x == 7);
    bindArgs!(at, 1)(values) = 11;
    assert(values[1] == 11);
    bindArgs!(at, Unbound, 0)(values) = 13;
    assert(values[0] == 13);
}

@safe pure nothrow @nogc unittest
{
    static struct Item
    {
        int value;
        @disable this(this);
    }

    static void add(ref Item item, int delta) { item.value += delta; }
    static int consume(Item item, int factor) { return item.value * factor; }

    Item item = Item(3);
    bindArgs!(add, 2)(item);
    bindArgs!(add, item, Unbound)(4);
    assert(item.value == 9);
    assert(bindArgs!(consume, 2)(Item(3)) == 6);
    assert(bindArgs!(consume, Unbound, 2)(Item(3)) == 6);
    static assert(!__traits(compiles, bindArgs!(consume, 2)(item)));
    static assert(!__traits(compiles, bindArgs!(add, 2)(Item(3))));
}

@safe pure unittest
{
    static void fail(Exception error, int code)
    {
        if (code)
            throw error;
    }

    auto error = new Exception("Expected failure");
    try
    {
        bindArgs!(fail, 1)(error);
        assert(0);
    }
    catch (Exception e)
        assert(e is error);
}

version (PosteriorDIP1000)
@safe unittest
{
    static int[] borrow(return scope int[] data, int index) { return data[index .. $]; }
    static int[] saved;
    static void keep(int[] data, int index) { saved = data[index .. $]; }

    static int[] escape(alias get)() @safe
    {
        int[2] local;
        return get(local[]);
    }

    static void retain(alias store)() @safe
    {
        int[2] local;
        store(local[]);
    }

    import std.meta : AliasSeq;

    int[2] data = [1, 2];
    static foreach (get; AliasSeq!(bindArgs!(borrow, 1), bindArgs!(borrow, Unbound, 1)))
    {
        static assert(!__traits(compiles, escape!get()));
        assert(get(data[])[0] == 2);
        static assert(__traits(compiles, get(new int[2])));
    }
    static foreach (store; AliasSeq!(bindArgs!(keep, 1), bindArgs!(keep, Unbound, 1)))
    {
        static assert(!__traits(compiles, retain!store()));
        static assert(__traits(compiles, store(new int[2])));
    }
}

@safe unittest
{
    static int choose(lazy int value, bool useValue) { return useValue ? value : 0; }

    int calls;
    assert(choose(++calls, false) == 0 && calls == 0);
    assert(bindArgs!(choose, false)(++calls) == 0 && calls == 1);
    assert(bindArgs!(choose, Unbound, false)(++calls) == 0 && calls == 2);
}

@safe pure nothrow @nogc unittest
{
    int offset = 2;
    scope f = (int a, int b) => a * b + offset;
    alias scale = bindArgs!(f, 3);
    assert(scale(4) == 14);
    offset = 1;
    assert(scale(4) == 13);
}

@safe pure nothrow @nogc unittest
{
    static struct Count
    {
        size_t opCall(T)(scope const(T)[] data, scope const(T)[] limits) const
        {
            size_t hits;
            foreach (v; data)
                if (limits[0] <= v && v <= limits[1])
                    ++hits;
            return hits;
        }
    }

    Count count;
    double[4] data = [1, 2, 3, 4];
    double[2] bounds = [1, 3];
    auto limits = bounds[];
    alias inRange = bindArgs!(count, limits);
    assert(inRange(data[]) == 3);
    bounds[0] = 2;
    assert(inRange(data[]) == 2);
}
