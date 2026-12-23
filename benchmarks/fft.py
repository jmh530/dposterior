"""Build both FFT configurations and interleave warmed diagnostic calls."""

import argparse
import csv
import subprocess
import sys
from contextlib import ExitStack
from pathlib import Path
from statistics import median

root = Path(__file__).resolve().parents[1]
build = root / "build" / "fft" / sys.platform
modes = ("direct", "native", "dfft")
rounds = 12


def compile_worker(ldc, dfft):
    name = "dfft" if dfft else "native"
    exe = build / (name + (".exe" if sys.platform == "win32" else ""))
    flags = ["-O3", "-mcpu=native", "-release", "-enable-inlining", "-boundscheck=on", "-i",
             "-preview=dip1000", f"-I{root / 'source'}", f"-I{root / 'views/source'}"]
    if dfft:
        flags.extend(["--d-version=DPosteriorDfft", f"-I{dfft / 'source'}"])
    subprocess.run([ldc, *flags, f"-of={exe}", root / "benchmarks/fft.d"],
                   cwd=build, check=True)
    return exe


def send(worker, command):
    print(command, file=worker.stdin, flush=True)


def measure(workers, raw, summary):
    raw.writerow(["n", "signal", "metric", "round", "order", "mode", "ns",
                  "value", "relative_error", "setup_gc_bytes"])
    summary.writerow(["n", "signal", "metric", "direct_us", "native_us", "dfft_us",
                      "dfft_time_saved_pct", "dfft_faster_trials"])
    while True:
        lines = [worker.stdout.readline() for worker in workers.values()]
        if not any(lines):
            break
        values, errors, setup = {}, {}, {}
        for mode, line in zip(modes, lines):
            n, signal, metric, setup[mode], value = line.strip().split(",")
            if mode == "direct":
                case = (n, signal, metric)
            values[mode] = float(value)
            errors[mode] = abs(values[mode] / values["direct"] - 1)
            if case != (n, signal, metric) or not errors[mode] < 1e-11:
                raise ValueError((case, mode, line, errors[mode]))

        times = {mode: [] for mode in modes}
        savings = []
        for trial in range(rounds):
            order = ["native", "dfft"] if trial % 2 == 0 else ["dfft", "native"]
            order.insert(trial % 3, "direct")
            for index, mode in enumerate(order):
                send(workers[mode], "run")
                ns = int(workers[mode].stdout.readline())
                times[mode].append(ns)
                raw.writerow([*case, trial, index, mode, ns, values[mode],
                              errors[mode], setup[mode]])
            savings.append(100 * (1 - times["dfft"][-1] / times["native"][-1]))
        summary.writerow([*case, *(round(median(times[m]) / 1000, 2) for m in modes),
                          round(median(savings), 2), sum(s > 0 for s in savings)])
        for worker in workers.values():
            send(worker, "next")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ldc", type=Path)
    parser.add_argument("dfft", type=Path)
    args = parser.parse_args()
    build.mkdir(parents=True, exist_ok=True)
    ldc = args.ldc.resolve()
    native = compile_worker(ldc, None)
    optional = compile_worker(ldc, args.dfft.resolve())
    with ExitStack() as stack:
        workers = {}
        for mode in modes:
            exe = optional if mode == "dfft" else native
            workers[mode] = stack.enter_context(subprocess.Popen(
                [exe, mode], cwd=build, stdin=subprocess.PIPE,
                stdout=subprocess.PIPE, text=True))
            stack.callback(workers[mode].kill)
        with (build / "trials.csv").open("w", newline="") as raw:
            measure(workers, csv.writer(raw), csv.writer(sys.stdout, lineterminator="\n"))
        for worker in workers.values():
            if worker.wait():
                raise RuntimeError("Diagnostic worker failed")


if __name__ == "__main__":
    main()
