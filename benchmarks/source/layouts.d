// Opt-in layout study. Run from the repository root (see README.md).
module layouts;

import core.time : MonoTime;
import mir.ndslice : sliced;
import mir.stat.descriptive.univariate : quantile;
import std.algorithm : max, min, sort;
import std.exception : enforce;
import std.math : abs;
import std.meta : AliasSeq;
import std.stdio : writeln, stdout;

enum Layout { separate, strided, gather, packed, rows, transpose }
enum Job { moments, differences, quantiles }
enum probabilities = [0.025, 0.25, 0.5, 0.75, 0.975];

double draw(size_t c, size_t i, size_t j)
{
    uint x = cast(uint)(5489 + (c * 100003 + i) * 10007 + j);
    x = (x ^ (x >> 16)) * 0x7feb352d;
    x = (x ^ (x >> 15)) * 0x846ca68b;
    return ((x ^ (x >> 16)) & 65535) / 32768.0 - 1;
}

alias Result = double[5];

void study(size_t n, size_t width, size_t prefix, bool checkOnly = false, bool diagnostics = false, bool reuse = false)
{
    const count = 4 * n;
    const pitch = (n + prefix) * width;
    auto data = new double[4 * pitch];
    auto packed = new double[count * width];
    auto scratch = new double[count];
    double[][4] chains;
    foreach (c, ref chain; chains)
    {
        chain = new double[n * width];
        data[c * pitch .. c * pitch + prefix * width] = 1e90;
        foreach (i; 0 .. n)
            foreach (j; 0 .. width)
                data[c * pitch + (prefix + i) * width + j] = chain[j * n + i] = draw(c, i, j);
    }

    void convert()
    {
        foreach (c; 0 .. 4)
            for (size_t b = 0; b < width; b += 32)
                foreach (i; 0 .. n)
                    foreach (j; b .. min(width, b + 32))
                        packed[j * count + c * n + i] = data[c * pitch + (prefix + i) * width + j];
    }

    void verify()
    {
        foreach (c, chain; chains)
        {
            foreach (x; data[c * pitch .. c * pitch + prefix * width])
                enforce(x == 1e90);
            foreach (j; 0 .. width)
                foreach (i; 0 .. n)
                {
                    const x = draw(c, i, j);
                    enforce(chain[j * n + i] == x && packed[j * count + c * n + i] == x
                        && data[c * pitch + (prefix + i) * width + j] == x);
                }
        }
    }
    convert();
    verify();

    auto results = new Result[width];
    auto reference = new Result[width];
    auto sums = new double[width];
    auto squares = new double[width];

    if (diagnostics)
    {
        import posterior;
        double combined(T, W = typeof(null))(T x, W w = W.init)
        {
            auto s = summarizeDraws!(Statistic.convergence | Statistic.bulk | Statistic.tail)(x, w);
            return s.rhat + s.bulk + s.tail;
        }
        double individual(T, W = typeof(null))(T x, W w = W.init)
        {
            return rhat(x, w) + essBulk(x, w) + essTail(x, w);
        }
        auto work = McmcWorkspace(count);
        auto matrix = data.sliced(4, n + prefix, width);
        auto transposed = packed.sliced(width, 4, n);
        auto columns = new const(double)[][][](width);
        foreach (j; 0 .. width)
            foreach (c; 0 .. 4)
                columns[j] ~= chains[c][j * n .. (j + 1) * n];

        foreach (selected; [size_t(1), min(width, 100)])
        {
            static foreach (fn; AliasSeq!(splitRhat, rhat, essBulk, essTail, essMean, mcseMean, combined, individual))
            {{
                foreach (k; 0 .. selected)
                    reference[k][0] = fn(columns[k * width / selected], work);
                enum modes = ["separate", "strided", "packed", "allocating", "native"];
                foreach (k; 0 .. selected)
                {
                    const j = k * width / selected;
                    auto native = drawColumn(data, [size_t(4), n + prefix, width], j, prefix);
                    enforce(fn(native, work) == reference[k][0]);
                    enforce(fn(matrix[0 .. $, prefix .. $, j], work) == reference[k][0]);
                    enforce(fn(transposed[j], work) == reference[k][0]);
                    enforce(fn(native) == reference[k][0]);
                    static if (__traits(identifier, fn) == "combined")
                        enforce(individual(native, work) == reference[k][0]);
                }
                foreach (round; 0 .. 6)
                    foreach (pos; 0 .. modes.length)
                    {
                        const mode = (pos + round) % modes.length;
                        const reps = selected == 1 ? 10 : 1;
                        auto start = MonoTime.currTime;
                        foreach (_; 0 .. reps)
                            foreach (k; 0 .. selected)
                            {
                                const j = k * width / selected;
                                auto view = matrix[0 .. $, prefix .. $, j];
                                results[k][0] = mode == 0 ? fn(columns[j], work)
                                    : mode == 1 ? fn(view, work)
                                    : mode == 2 ? fn(transposed[j], work)
                                    : mode == 3 ? fn(view)
                                    : fn(drawColumn(data, [size_t(4), n + prefix, width], j, prefix), work);
                            }
                        const ticks = MonoTime.currTime.ticks - start.ticks;
                        double checksum = 0;
                        foreach (k; 0 .. selected)
                        {
                            enforce(results[k][0] == reference[k][0]);
                            checksum += results[k][0];
                        }
                        if (round)
                            writeln(n, ",", width, ",", selected, ",", __traits(identifier, fn),
                                ",", modes[mode], ",", round, ",", reps, ",",
                                ticks * 1e3 / MonoTime.ticksPerSecond / reps, ",", checksum);
                    }
            }}
        }
        verify();
        return;
    }

    void run(Layout layout, Job job, size_t selected)
    {
        if (layout == Layout.transpose)
            return convert();
        if (layout == Layout.rows)
        {
            sums[] = squares[] = 0;
            foreach (c; 0 .. 4)
                foreach (i; 0 .. n)
                    foreach (j; 0 .. width)
                    {
                        const x = data[c * pitch + (prefix + i) * width + j];
                        sums[j] += x;
                        squares[j] += x * x;
                    }
            foreach (j; 0 .. width)
            {
                results[j][0] = sums[j] / count;
                results[j][1] = (squares[j] - sums[j] * results[j][0]) / (count - 1);
            }
            return;
        }
        foreach (k; 0 .. selected)
        {
            const j = k * width / selected;
            double sum = 0, sq = 0;
            foreach (c; 0 .. 4)
            {
                auto series = layout == Layout.separate ? chains[c][j * n .. (j + 1) * n]
                    : layout == Layout.packed ? packed[j * count + c * n .. j * count + (c + 1) * n]
                    : data[c * pitch + prefix * width + j .. (c + 1) * pitch];
                size_t step = layout == Layout.separate || layout == Layout.packed ? 1 : width;
                if (layout == Layout.gather || job == Job.quantiles)
                {
                    auto dest = scratch[c * n .. (c + 1) * n];
                    if (step == 1)
                        dest[] = series[];
                    else
                        foreach (i; 0 .. n)
                            dest[i] = series[i * step];
                    series = dest;
                    step = 1;
                }
                if (job == Job.moments)
                {
                    foreach (i; 0 .. n)
                    {
                        const x = series[i * step];
                        sum += x;
                        sq += x * x;
                    }
                }
                else if (job == Job.differences)
                {
                    double d = 0;
                    foreach (i; 1 .. n)
                    {
                        const dx = series[i * step] - series[(i - 1) * step];
                        d += dx * dx;
                    }
                    results[k][c] = d;
                }
            }
            if (job == Job.moments)
            {
                results[k][0] = sum / count;
                results[k][1] = (sq - sum * results[k][0]) / (count - 1);
            }
            if (job == Job.quantiles)
            {
                auto q = scratch.sliced.quantile!("type7", true)(0.025, 0.25, 0.5, 0.75, 0.975);
                foreach (a; 0 .. 5)
                    results[k][a] = q[a];
            }
        }
    }

    if (reuse)
    {
        // Time conversion inside each batch, once for all passes.
        foreach (selected; [width / 10, width])
        {
            run(Layout.separate, Job.moments, selected);
            reference[] = results[];
            auto modes = [Layout.strided, Layout.packed];
            if (selected == width)
                modes ~= Layout.rows;
            foreach (passes; [1, 3])
                foreach (round; 0 .. 6)
                    foreach (pos; 0 .. modes.length)
                    {
                        const mode = modes[(round + pos) % modes.length];
                        double checksum = 0;
                        auto start = MonoTime.currTime;
                        if (mode == Layout.packed)
                            convert();
                        foreach (pass; 0 .. passes)
                        {
                            run(mode, Job.moments, selected);
                            checksum += results[pass][0];
                        }
                        const ticks = MonoTime.currTime.ticks - start.ticks;
                        foreach (k; 0 .. selected)
                            enforce(results[k][0 .. 2] == reference[k][0 .. 2]);
                        if (round)
                            writeln(n, ",", width, ",", selected, ",batch", passes, ",", mode,
                                ",", round, ",1,", ticks * 1e3 / MonoTime.ticksPerSecond, ",", checksum);
                    }
        }
        verify();
        return;
    }

    foreach (job; [Job.moments, Job.differences, Job.quantiles])
    {
        foreach (j; 0 .. width)
        {
            double s = 0, ss = 0;
            foreach (c; 0 .. 4)
            {
                double d = 0;
                foreach (i; 0 .. n)
                {
                    const x = scratch[c * n + i] = chains[c][j * n + i];
                    s += x;
                    if (i)
                        d += (x - scratch[c * n + i - 1]) ^^ 2;
                }
                if (job == Job.differences)
                    reference[j][c] = d;
            }
            if (job == Job.moments)
            {
                foreach (x; scratch)
                    ss += (x - s / count) ^^ 2;
                reference[j][0] = s / count;
                reference[j][1] = ss / (count - 1);
            }
            if (job == Job.quantiles)
            {
                sort(scratch);
                foreach (a, p; probabilities)
                {
                    const h = (count - 1) * p;
                    const i = cast(size_t)h;
                    reference[j][a] = scratch[i] + (h - i) * (scratch[i + 1] - scratch[i]);
                }
            }
        }
        foreach (selected; [size_t(1), max(2, width / 10), width])
        {
            auto modes = [Layout.separate, Layout.strided, Layout.packed];
            if (job != Job.quantiles)
                modes ~= Layout.gather;
            if (job == Job.moments && selected == width)
                modes ~= [Layout.rows, Layout.transpose];
            foreach (round; 0 .. (checkOnly ? 1 : 6))
                foreach (pos; 0 .. modes.length)
                {
                    const mode = modes[(pos + round) % modes.length];
                    const reps = round ? max(1, 200_000 / (count * selected)) : 1;
                    auto start = MonoTime.currTime;
                    foreach (_; 0 .. reps)
                        run(mode, job, selected);
                    const ticks = MonoTime.currTime.ticks - start.ticks;
                    double checksum = 0;
                    if (mode == Layout.transpose)
                        checksum = packed[$ - 1];
                    else
                        foreach (k; 0 .. selected)
                            foreach (a; 0 .. (job == Job.moments ? 2 : job == Job.differences ? 4 : 5))
                            {
                                const x = results[k][a];
                                enforce(abs(x - reference[k * width / selected][a]) <= 2e-11);
                                checksum += x;
                            }
                    if (round)
                        writeln(n, ",", width, ",", selected, ",", job, ",", mode, ",", round,
                            ",", reps, ",", ticks * 1e3 / MonoTime.ticksPerSecond / reps, ",", checksum);
                }
        }
        stdout.flush();
    }
    verify();
}

// Compare constructing metadata with binding new observations to a saved
// layout. Include one scalar lookup in both cases and exclude data generation.
private void studyLayoutReuse()
{
    import core.memory : GC;
    import posterior.result : DrawLayout, Draws;
    import std.conv : to;

    writeln("width,grouped,reuse,round,repetitions,ns_per_fit,bytes_per_fit,checksum");
    foreach (size_t width; [32, 512, 4096])
    foreach (grouped; [false, true])
    {
        auto names = new string[width];
        foreach (i, ref name; names)
            name = grouped ? "x." ~ (i + 1).to!string : "x" ~ i.to!string;
        auto labels = names.idup;
        auto data = new double[4 * 8 * width];
        size_t[3] shape = [4, 8, width];
        auto layout = DrawLayout(labels);
        string[16] queries;
        size_t expected;
        foreach (i, ref query; queries)
        {
            const column = i * width / queries.length;
            query = labels[column];
            expected += column;
        }
        foreach (round; 0 .. 8)
        foreach (mode; 0 .. 2)
        {
            const reuse = (mode + round) % 2 != 0;
            const reps = reuse ? 262144 : 65536 / width;
            size_t checksum;
            const before = GC.stats.allocatedInCurrentThread;
            auto start = MonoTime.currTime;
            foreach (i; 0 .. reps)
            {
                auto fit = reuse ? layout.bind(data, 4, 8, 2) : Draws(data, labels, shape, 2);
                checksum += fit.columnIndex(queries[i % queries.length]);
            }
            const ns = (MonoTime.currTime - start).total!"nsecs";
            const bytes = GC.stats.allocatedInCurrentThread - before;
            enforce(checksum == expected * (reps / queries.length), "Column lookup mismatch");
            if (round)
                writeln(width, ",", grouped, ",", reuse, ",", round, ",", reps, ",",
                    double(ns) / reps, ",", double(bytes) / reps, ",", checksum);
        }
    }
}

void main(string[] args)
{
    if (args.length == 2 && args[1] == "metadata")
    {
        studyLayoutReuse();
        return;
    }
    if (args.length == 2 && args[1] == "persistence")
    {
        import persistence : runPersistence;
        return runPersistence();
    }
    writeln("n,width,selected,job,layout,round,reps,ms,checksum");
    if (args.length == 2 && args[1] == "diagnostics")
    {
        foreach (w; [100, 10000])
            study(1000, w, 17, false, true);
        return;
    }
    if (args.length == 2 && args[1] == "reuse")
    {
        study(1000, 10000, 17, false, false, true);
        return;
    }
    if (args.length == 2 && args[1] == "scores")
    {
        import std.mathspecial : normalDistributionInverse;
        import mir.stat.distribution.normal : normalInvCDF;
        enum n = 4000;
        auto values = new double[n];
        foreach (round; 0 .. 6)
            foreach (mode; 0 .. 2)
            {
                const mir = (round + mode) % 2;
                double sum = 0;
                const start = MonoTime.currTime;
                foreach (rep; 0 .. 50)
                {
                    foreach (i, ref v; values)
                    {
                        const p = (min(i, n - 1 - i) + .625L) / (n + .25L);
                        const z = mir ? normalInvCDF(double(p)) : double(normalDistributionInverse(p));
                        v = i < n/2 ? z : -z;
                    }
                    sum += values[rep];
                }
                const ms = (MonoTime.currTime - start).total!"nsecs" / 50e6;
                foreach (i, v; values)
                {
                    import std.conv : text;
                    const z = normalDistributionInverse((min(i, n-1-i) + .625L) / (n + .25L))
                        * (i < n/2 ? 1 : -1);
                    enforce(abs(v - z) <= 8 * double.epsilon * max(1.0L, abs(z)), text(mir, " ", i, " ", v, " ", z, " ", v-z));
                }
                if (round)
                    writeln("4000,1,1,scores,", mir ? "mir" : "phobos", ",", round, ",50,", ms, ",", sum);
            }
        return;
    }
    enforce(args.length == 1, "Expected metadata, diagnostics, persistence, scores, reuse or no argument");
    study(9, 10, 0, true);
    study(11, 10, 3, true);
    foreach (w; [10, 100, 1000, 10000])
        study(1000, w, 17);
    study(10000, 10, 0);
}
