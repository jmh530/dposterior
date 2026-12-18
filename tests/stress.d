// Opt-in long regressions. Run with DMD -i -Isource -run tests/stress.d.
module stress;

import posterior;
import std.math : abs, log10;
import std.stdio : writeln;

void main()
{
    auto x = new double[2_000_000];
    foreach (i, ref v; x)
        v = i % 2;
    auto w = McmcWorkspace(x.length);
    const a = essBulk([x], w);
    x[1] = 0;
    const b = essBulk([x], w);
    writeln(a, " ", b);
    assert(a == x.length / 2);
    assert(abs(b / (x.length * log10(double(x.length))) - 1) < 1e-12);
    assert(abs(relativeEss([x], b) - log10(double(x.length))) < 1e-12);
}
