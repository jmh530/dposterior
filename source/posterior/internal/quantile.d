/// Type 7 positions in a nonempty sorted sample of finite draws.
module posterior.internal.quantile;

package(posterior) struct QuantilePosition
{
    size_t lower, upper;
    private double fraction;

    @safe pure nothrow @nogc:

    this(size_t count, double p)
    {
        const h = p * (count - 1);
        lower = cast(size_t)h;
        fraction = h - lower;
        upper = lower + (fraction != 0);
    }

    double interpolate(double a, double b) const
    {
        if (a == b)
            return a;
        // Keep products of tiny draws from rounding to subnormal values
        // independently before adding them. Restore the scale only once.
        if (a > -2 * double.min_normal && b < 2 * double.min_normal)
            return blend(a * 0x1p54, b * 0x1p54, fraction) * 0x1p-54;
        return blend(a, b, fraction);
    }

    private static double blend(double a, double b, double t)
    {
        // Add before halving to preserve tiny midpoints, unless the sum
        // could overflow. Opposite signs always allow direct addition.
        if (t == .5)
        {
            if ((a > 0 && b > double.max / 2) || (b < 0 && a < -double.max / 2))
                return a / 2 + b / 2;
            return (a + b) / 2;
        }
        // Across zero the difference can overflow. On one side of zero,
        // interpolate from the nearer endpoint to avoid cancellation.
        if (a < 0 && b > 0)
            return (1 - t) * a + t * b;
        return t < .5 ? a + t * (b - a) : b - (1 - t) * (b - a);
    }
}
