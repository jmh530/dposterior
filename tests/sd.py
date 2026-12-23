"""Check essSd and mcseSd against exact moments of small binary64 inputs."""

import argparse
from decimal import Decimal, getcontext
from fractions import Fraction
import math
import os
from pathlib import Path
import random
import shutil
import struct
import subprocess
import sys
import tempfile


def reference(rows):
    # All denominators are powers of two. Squared deviations below are
    # integers in units of 1 / (count * denominator)^2, even for subnormals.
    ratios = [float(x).as_integer_ratio() for row in rows for x in row]
    denominator = max(b for _, b in ratios)
    values = [a * (denominator // b) for a, b in ratios]
    count = len(values)
    total = sum(values)
    squares = [(count * x - total)**2 for x in values]

    # Only the ESS calculation omits the middle of an odd chain.
    n = len(rows[0])
    half = n // 2
    parts = [squares[i:i + half] for start in range(0, count, n)
             for i in (start, start + n - half)]
    chains = len(parts)
    kept = chains * half
    sums = [sum(part) for part in parts]
    centered = [[half * x - s for x in part] for part, s in zip(parts, sums)]

    def cross(lag):
        return sum(a * b for row in centered for a, b in zip(row, row[lag:]))

    # Work in units of half^2 times the variance of the integer squares.
    zero = cross(0)
    between = Fraction(chains * sum(s*s for s in sums) - sum(sums)**2,
                       chains * (chains - 1))
    pooled = Fraction(zero, kept) + between
    if not pooled:
        return math.nan, math.nan
    within = Fraction(zero, chains * (half - 1))

    def rho(lag):
        return 1 - (within - Fraction(cross(lag), kept)) / pooled

    # Initial positive, monotone pairs with the posterior terminal lag rule.
    pairs = []
    even = Fraction(1)
    for lag in range(0, half, 2):
        if lag:
            even = rho(lag)
        pair = even + rho(lag + 1)
        if lag + 5 >= half or pair <= 0:
            break
        pairs.append(min(pairs[-1], pair) if pairs else pair)
    last = even if pair >= 0 or even > 0 else 0
    tau = 2 * sum(pairs) - 1 + last if pairs else Fraction(2)
    ess = Decimal(kept) / max(Decimal(tau.numerator) / tau.denominator,
                              1 / Decimal(kept).log10())
    scatter = count * sum(x*x for x in squares) - sum(squares)**2
    mcse = (Decimal(scatter) / (count * sum(squares)) / ess).sqrt()
    return float(ess), float(mcse / (2 * count * denominator))


def cases():
    rng = random.Random(731)
    for n in (6, 7, 12, 13, 32, 33):
        for chains in (1, 4):
            for _ in range(10):
                yield "normal", [[rng.gauss(0, 1) for _ in range(n)] for _ in range(chains)]
                yield "ties", [[rng.randrange(-3, 4) for _ in range(n)] for _ in range(chains)]

    for power in (0, 20, 48, 49, 50, 51, 52, 53, 54, 55, 60, 100, 149, 151, 300, 700, 1000):
        x = 2.0**power
        for sign in (1, -1, 0):
            yield "small_middle", [[x, -x, x, sign, -x, x, -x]]
            yield "unit", [[1, -1, 1, sign/x, -1, 1, -1]]
            yield "large_middle", [[0, 1, 2, sign*x, 0, 1, 2]]
            yield "cancel", [[0, 1, 2, mid, 0, 1, 2] for mid in (x, -x, sign)]

    for n in (12, 13, 32, 33):
        for power in (10, 30, 40, 45, 48, 49, 50, 51, 52):
            for _ in range(4):
                row = [1., -1.] * (n // 2)
                rng.shuffle(row)
                row[0] += 2.0**-power
                if n % 2:
                    row.insert(n // 2, 0.)
                yield "near_balanced", [row]
                yield "offset", [[2.0**power + rng.randrange(10) for _ in range(n)]]

    for n in (7, 13, 33):
        for power in (-1074, -1022, -750, -151, 151, 700, 1018):
            yield "scaled", [[rng.randint(-7, 7) * 2.0**power for _ in range(n)]]
    yield "ramp", [list(range(13))]

    # Doubling the perturbed draw or scaling an anchor in binary64
    # would overflow. Exercise both signs and non-power-of-two weights.
    for sign in (-1, 1):
        x = sign * sys.float_info.max
        near = math.nextafter(x, 0.)
        yield "weighted", [[x, -x, near, -x] * 7]
        yield "weighted", [[x, -x, near, -near] * 7]

    rng = random.Random(2310)
    powers = (-900, -150, 0, 150, 900)
    for n in (6, 7, 12, 13, 32, 33):
        for power in powers:
            for bits in (8, 10, 11, 20, 40, 50, 52):
                delta = 2.0**-bits
                for chains in (1, 2):
                    rows = []
                    for _ in range(chains):
                        row = [1., -1.] * (n // 2)
                        for i in range(3):
                            row[i] += rng.choice([-1, 1]) * delta
                        rng.shuffle(row)
                        if n % 2:
                            row.insert(n // 2, rng.choice([0, 1, -1]) * delta)
                        rows.append([x * 2.0**power for x in row])
                    yield "perturbed", rows

    for n in (7, 13, 33):
        for power in powers:
            for middle in (0., 2.0**-1074, 2.0**-1000, -2.0**-1074):
                row = [2.0**power, -2.0**power] * (n // 2)
                rng.shuffle(row)
                row.insert(n // 2, middle)
                yield "binary", [row]


def check(label, actual, expected):
    if actual == expected or (math.isnan(actual) and math.isnan(expected)):
        return
    if expected and math.isfinite(actual) and math.isfinite(expected):
        if abs(actual - expected) <= max(2 * math.ulp(expected), 2e-11 * abs(expected)):
            return
    raise ValueError(f"{label}: got {actual}, expected {expected}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compiler", required=True)
    args = parser.parse_args()
    compiler = shutil.which(args.compiler)
    if not compiler:
        parser.error(f"compiler not found: {args.compiler}")
    getcontext().prec = 90
    inputs = []
    expected = {}
    for i, (group, rows) in enumerate(cases()):
        label = f"{group}_{i}"
        bits = [int.from_bytes(struct.pack(">d", x), "big") for row in rows for x in row]
        inputs.append(" ".join(map(str, [label, len(rows[0]), *bits])))
        expected[label] = reference(rows)

    root = Path(__file__).resolve().parents[1]
    with tempfile.TemporaryDirectory() as tmp:
        probe = Path(tmp) / ("sd_probe.exe" if os.name == "nt" else "sd_probe")
        subprocess.run([Path(compiler).resolve(), "-i", f"-I{root / 'source'}",
                        f"-I{root / 'views/source'}", f"-of={probe}", root / "tests/sd.d"],
                       cwd=tmp, check=True)
        result = subprocess.run([probe], input="\n".join(inputs) + "\n", cwd=tmp,
                                text=True, stdout=subprocess.PIPE, check=True)

    for line in result.stdout.splitlines():
        label, ess, mcse = line.split()
        ref_ess, ref_mcse = expected.pop(label)
        check(f"{label} essSd", float(ess), ref_ess)
        check(f"{label} mcseSd", float(mcse), ref_mcse)
    if expected:
        raise ValueError(f"missing results for {len(expected)} cases")
    print(f"Passed {len(inputs)} SD diagnostic cases")


if __name__ == "__main__":
    main()
