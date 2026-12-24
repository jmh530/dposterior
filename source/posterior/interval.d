/++
Estimate quantiles and intervals from one series or a set of equal-length chains.
The estimators pool the draws without changing the order of the input.

To reuse scratch space, supply a separate buffer with room for one double per
observation. Each call overwrites that buffer. Omitting it allocates temporary
storage. Empty or unequal-length chains, nonfinite values, invalid arguments
or insufficient scratch space give a NaN estimate or two NaN endpoints.

Use $(LINK2 #posteriorQuantile,`posteriorQuantile`) for a single cutoff,
$(LINK2 #equalTailed,`equalTailed`) for a central credible interval or
$(LINK2 #shortestInterval,`shortestInterval`) for the narrowest sample window.
To estimate the mass above a fixed cutoff, use `posterior.probability`.
+/
module posterior.interval;

import posterior.draws : pooled;
import posterior.internal.quantile : QuantilePosition;
import std.algorithm : sort, min, max;
import std.math : isFinite, ceil;

/// Closed interval in the original units.
struct Interval
{
    double lower; /// Inclusive lower endpoint.
    double upper; /// Inclusive upper endpoint.
}

private auto sorted(C, S)(C draws, S supplied)
{
    auto x = pooled(draws);
    static if (is(S == typeof(null)))
        auto scratch = new double[x.length];
    else
        auto scratch = supplied;
    if (scratch.length < x.length)
        return scratch[0 .. 0];
    scratch = scratch[0 .. x.length];
    foreach (i, ref v; scratch)
    {
        v = x[i];
        if (!isFinite(v))
            return scratch[0 .. 0];
    }
    sort(scratch);
    return scratch;
}

private double interpolate(const(double)[] x, double p) @safe pure nothrow @nogc
{
    const q = QuantilePosition(x.length, p);
    return q.interpolate(x[q.lower], x[q.upper]);
}

/++
Estimate a quantile by interpolating between neighboring ordered draws.

Params:
    C = A single series or a matrix of equal-length chains.
    draws = Borrowed posterior values.
    p = Probability in [0,1], including extrema for one-sided bounds.
    S = double[] or typeof(null) by default.
    scratch = Optional temporary storage as described in the module.
Returns: Pooled type 7 quantile as a double, or NaN on invalid input.
+/
double posteriorQuantile(C, S = typeof(null))(C draws, double p, S scratch = S.init)
    if (is(S == typeof(null)) || is(S == double[]))
{
    auto x = sorted(draws, scratch);
    return x.length && p >= 0 && p <= 1 ? interpolate(x, p) : double.nan;
}

///
@safe pure unittest
{
    assert(posteriorQuantile([1, 4, 2, 3], .25) == 1.75);
}

@safe pure unittest
{
    auto adjacent = [1.5, 1.5 + double.epsilon];
    assert(posteriorQuantile(adjacent, .01) == adjacent[0]);
    assert(posteriorQuantile(adjacent, .99) == adjacent[1]);
    assert(posteriorQuantile([0x1p52 + 1, 0x1p52 + 2], .25) == 0x1p52 + 1);
    assert(posteriorQuantile([0x1p-1074, 0x1p-1073], .5) == 0x1p-1073);
    // Separately rounded half-products can place a lower quantile above
    // the median when both draws are subnormal.
    enum unit = 0x1p-1074;
    auto tiny = [-69. * unit, 98. * unit];
    assert(posteriorQuantile(tiny, .5 - 0x1p-54) == 14 * unit);
    assert(posteriorQuantile(tiny, .5) == 14 * unit);
    enum m = double.max;
    assert(posteriorQuantile([-m, m], .5) == 0);
    assert(posteriorQuantile([m / 2, m], .5) == .75 * m);
    assert(posteriorQuantile([-m, -m / 2], .5) == -.75 * m);
}

/++
Find a central interval with equal probability in each tail.

Params:
    C = A single series or a matrix of equal-length chains.
    draws = Borrowed posterior values.
    mass = Central probability in [0,1], default 0.95.
    S = double[] or typeof(null) by default.
    scratch = Optional temporary storage as described in the module.
Returns: Two type 7 quantiles with equal tail probabilities. Zero mass
    gives the median twice, one gives the full range. Invalid endpoints are NaN.
+/
Interval equalTailed(C, S = typeof(null))(C draws, double mass = .95, S scratch = S.init)
    if (is(S == typeof(null)) || is(S == double[]))
{
    auto x = sorted(draws, scratch);
    if (!x.length || !(mass >= 0 && mass <= 1))
        return Interval.init;
    const tail = (1 - mass) / 2;
    return Interval(interpolate(x, tail), interpolate(x, 1 - tail));
}

///
@safe pure unittest
{
    assert(equalTailed([1, 2, 3, 4], .5) == Interval(1.75, 3.25));
}

@safe pure unittest
{
    auto x = [1.5, 1.5 + double.epsilon];
    assert(equalTailed(x, .98) == Interval(x[0], x[1]));
    assert(equalTailed([-0x1p1023, 0x1p1023], .5) == Interval(-0x1p1022, 0x1p1022));
}

/++
Find the shortest contiguous interval containing the requested fraction of draws.

Params:
    C = A single series or a matrix of equal-length chains.
    draws = Borrowed posterior values.
    mass = Minimum empirical probability above zero and at most one, default 0.95.
    S = double[] or typeof(null) by default.
    scratch = Optional temporary storage as described in the module.
Returns: Narrowest contiguous interval covering ceil(mass * count) ordered
    observations. Ties prefer the lowest start. Repeated values can increase
    coverage. Invalid endpoints are NaN. This need not be a highest-density region.
+/
Interval shortestInterval(C, S = typeof(null))(C draws, double mass = .95, S scratch = S.init)
    if (is(S == typeof(null)) || is(S == double[]))
{
    import posterior.diagnostics : compareWidths;

    auto x = sorted(draws, scratch);
    if (!x.length || !(mass > 0 && mass <= 1))
        return Interval.init;
    const span = min(x.length, max(size_t(1), cast(size_t)ceil(mass * x.length))) - 1;
    size_t best = 0;
    foreach (i; 1 .. x.length - span)
        if (compareWidths(x[i], x[i + span], x[best], x[best + span]) < 0)
            best = i;
    return Interval(x[best], x[best + span]);
}

///
@safe pure unittest
{
    auto x = [[0, 1, 1], [2, 3, 90]];
    assert(shortestInterval(x, .5) == Interval(0, 1));
    assert(shortestInterval(x, .3) == Interval(1, 1));
}

@safe pure unittest
{
    // Both widths round to one. Only an exact tie prefers the lower interval.
    assert(shortestInterval([-1., 1e-30, 1.], .5) == Interval(1e-30, 1));
    assert(shortestInterval([-1., -1e-30, 1.], .5) == Interval(-1, -1e-30));
    assert(shortestInterval([-1., 0., 1.], .5) == Interval(-1, 0));

    // Both three-draw windows overflow when their widths are computed as doubles.
    enum m = double.max;
    assert(shortestInterval([-m, -m / 2, .75 * m, m], .75) == Interval(-m / 2, m));
}

@safe pure unittest
{
    import std.math : isNaN;
    assert(isNaN(shortestInterval([1], 0).lower));
    assert(isNaN(equalTailed([1., double.nan]).upper));
    assert(equalTailed([3], 0) == Interval(3, 3));
    assert(shortestInterval([3, 1], 1) == Interval(1, 3));
    assert(isNaN(posteriorQuantile([1, 2], .5, new double[1])));
}
