/++
Estimate event probabilities from equally weighted draws.

Use $(LINK2 #_probability,probability) for a predicate on one quantity or
$(LINK2 #probabilityGreater,`probabilityGreater`) for a strict comparison
of two quantities from the same draws. A nonfinite draw makes the estimate
undefined. Neither operation needs a sorting buffer.
+/
module posterior.probability;

import posterior.draws : isChains, paired, pooled;
import std.math : isFinite;

/++
Estimate the probability of an event by counting the draws that satisfy a predicate.

Params:
    predicate = Boolean test on a double, defining inclusivity and ties.
    C = A single series or a matrix of equal-length chains.
    draws = Borrowed post-warmup draws.
Returns: Fraction satisfying predicate as a double, NaN for empty, ragged or
    nonfinite data. One pass without scratch storage.
+/
double probability(alias predicate, C)(C draws)
{
    auto x = pooled(draws);
    size_t hits = 0;
    foreach (i; 0 .. x.length)
    {
        const double v = x[i];
        if (!isFinite(v))
            return double.nan;
        hits += predicate(v) ? 1 : 0;
    }
    return x.length ? double(hits) / x.length : double.nan;
}

///
@safe pure unittest
{
    auto x = [-1., 0, 1, 2];
    assert(probability!(v => v > 0)(x) == 0.5);
    assert(probability!(v => -1 <= v && v <= 1)(x) == 0.75);
}

/++
Estimate how often the first quantity exceeds the second at the same draw.

Params:
    A = A single series or a matrix of equal-length chains.
    B = Same rank as A. Mixing a scalar series and a matrix fails at compile time.
    a = Borrowed first quantity.
    b = Borrowed second quantity, paired in the same draw order.
Returns: Empirical probability of a strictly exceeding b, ties counted as
    failures. Empty, ragged or nonfinite data and unequal extents give NaN.
    No scratch storage is needed.
+/
double probabilityGreater(A, B)(A a, B b)
    if (isChains!A == isChains!B)
{
    return probability!(v => v > 0)(paired!((x, y) =>
        isFinite(x) && isFinite(y) ? (x > y ? 1.0 : 0.0) : double.nan)(a, b));
}

///
@safe pure unittest
{
    import std.math : isNaN;
    assert(probabilityGreater([1, 3], [1, 2]) == .5);
    assert(isNaN(probabilityGreater([1], [1, 2])));
    assert(isNaN(probabilityGreater([1.], [double.infinity])));
}

@safe pure unittest
{
    import std.math : isNaN;
    static assert(!__traits(compiles, probabilityGreater([1], [[1]])));
    static assert(!__traits(compiles, probabilityGreater([[1]], [1])));
    assert(isNaN(probabilityGreater([[1, 2]], [[1], [2]])));
    assert(isNaN(probabilityGreater([[1, 2]], [[1]])));
}
