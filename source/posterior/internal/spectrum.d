/// Optional scratch for linear autocovariances of equal-length traces.
module posterior.internal.spectrum;

import std.complex : Complex, complex;
version (DPosteriorDfft)
    import dfft : FftComplexPlan, FftStatus;
else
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
        version (DPosteriorDfft)
        {
            // Power-of-two complex transforms need n/2 coefficients and no scratch.
            if (!Plan.requirements(n).initialize(roots))
                assert(0, "Invalid dfft coefficient storage");
        }
        else foreach (k, ref z; roots)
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

    version (DPosteriorDfft)
        private alias Plan = FftComplexPlan!double;
    // In-place radix two. A single table serves every butterfly width.
    else private void transform()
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
        version (DPosteriorDfft)
            const spec = Plan.requirements(buffer.length);

        // Zero padding prevents products across split boundaries.
        power[] = 0;
        for (size_t b = 0; b < x.length; b += 2 * half)
        {
            // For a + i*b the real autocorrelation is the sum of the two
            // autocorrelations. Cross terms affect only the imaginary part.
            const paired = b + half < x.length;
            foreach (i; 0 .. half)
                buffer[i] = complex(x[b + i], paired ? x[b + half + i] : 0.0);
            buffer[half .. $] = complex(0.0, 0.0);
            version (DPosteriorDfft)
            {
                if (spec.tryFftInto(roots, buffer, buffer, null) != FftStatus.success)
                    assert(0, "Invalid dfft forward transform");
            }
            else transform();
            foreach (i, z; buffer)
                power[i] += z.re * z.re + z.im * z.im;
        }
        foreach (i, p; power)
            buffer[i] = complex(p, 0.0);
        version (DPosteriorDfft)
        {
            if (spec.tryIfftInto(roots, buffer, buffer, null) != FftStatus.success)
                assert(0, "Invalid dfft inverse transform");
            foreach (i; 0 .. half)
                power[i] = buffer[i].re / x.length;
        }
        else
        {
            // The power spectrum is real but need not be even. Reversing
            // the transform sign conjugates the result, preserving its real part.
            transform();
            foreach (i; 0 .. half)
                power[i] = buffer[i].re / buffer.length / x.length;
        }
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
    immutable x = [-2., 1, 2, 1, -2, 3, 0, -2, 1, -2, 0, -1, 3, -2, 0];
    foreach (count; [3, 2, 1])
    {
        auto traces = x[0 .. count * 5];
        fft.compute(traces, 5);
        foreach (k; 0 .. 5)
        {
            double sum = 0;
            foreach (b; 0 .. count)
                foreach (i; 0 .. 5 - k)
                    sum += traces[5*b + i] * traces[5*b + i+k];
            assert(abs(fft.lag(k) - sum / traces.length) < 32 * double.epsilon);
        }
    }
}
