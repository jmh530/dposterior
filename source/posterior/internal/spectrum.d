/// Optional scratch for linear autocovariances of equal-length traces.
module posterior.internal.spectrum;

import std.complex : Complex, complex;
import std.math : cos, sin, PI;

package(posterior) struct Spectrum
{
    private alias Z = Complex!double;
    private Z[] roots, buffer;
    private double[] power;

    @safe pure nothrow:

    this(size_t iterations)
    {
        size_t n = 1;
        while (n < iterations)
            n *= 2;
        buffer = new Z[n];
        power = new double[n];
        roots = new Z[n / 2];
        foreach (k, ref z; roots)
        {
            const angle = (2 * PI * k) / n;
            z = complex(double(cos(angle)), double(sin(angle)));
        }
    }

    @nogc:

    bool fits(size_t half) const
    {
        return half <= buffer.length / 2;
    }

    // In-place radix two. A single table serves every butterfly width.
    private void transform()
    {
        import std.algorithm : swap;
        const n = buffer.length;
        size_t j = 0;
        foreach (i; 1 .. n)
        {
            size_t bit = n / 2;
            while (j & bit)
            {
                j ^= bit;
                bit >>= 1;
            }
            j |= bit;
            if (i < j)
                swap(buffer[i], buffer[j]);
        }
        for (size_t h = 1; h < n; h *= 2)
        {
            const step = n / (2 * h);
            for (size_t b = 0; b < n; b += 2 * h)
                foreach (k; 0 .. h)
                {
                    const u = buffer[b + k];
                    const v = buffer[b + k + h] * roots[k * step];
                    buffer[b + k] = u + v;
                    buffer[b + k + h] = u - v;
                }
        }
    }

    void compute(const(double)[] x, size_t half)
    {
        // Zero padding prevents products across split boundaries. The real
        // part of the power transform is even, so either sign works.
        power[] = 0;
        for (size_t b = 0; b < x.length; b += half)
        {
            foreach (i; 0 .. half)
                buffer[i] = complex(x[b + i], 0.0);
            buffer[half .. $] = complex(0.0, 0.0);
            transform();
            foreach (i, z; buffer)
                power[i] += z.re * z.re + z.im * z.im;
        }
        foreach (i, p; power)
            buffer[i] = complex(p, 0.0);
        transform();
        foreach (i; 0 .. half)
            power[i] = buffer[i].re / buffer.length / x.length;
    }

    double lag(size_t k) const
    {
        return power[k];
    }
}

@safe pure nothrow unittest
{
    import std.math : abs;
    auto fft = Spectrum(10);
    double[] x = [-2., 1, 2, 1, -2, 3, 0, -2, 1, -2];
    fft.compute(x, 5);
    foreach (k; 0 .. 5)
    {
        double sum = 0;
        foreach (i; 0 .. 5 - k)
            sum += x[i] * x[i+k] + x[i+5] * x[i+k+5];
        assert(abs(fft.lag(k) - sum / 10) < 32 * double.epsilon);
    }
}
