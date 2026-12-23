"""Verify FFT execution on borrowed CmdStanD columns with LDC coverage."""

import argparse
import os
from pathlib import Path
import subprocess
import sys
import tempfile

root = Path(__file__).resolve().parents[1]


def check(ldc, cmdstand, dfft, directory):
    def source_path(path):
        # LDC embeds source paths in coverage filenames. Keep them short on Windows.
        if path.drive == directory.drive:
            return os.path.relpath(path, directory)
        return path

    exe = directory / ("fit.exe" if sys.platform == "win32" else "fit")
    flags = ["-i", "-cov", "-preview=dip1000", f"-I{source_path(root / 'source')}",
             f"-I{source_path(root / 'views/source')}", f"-I{source_path(cmdstand / 'source')}"]
    if dfft:
        flags.extend(["--d-version=DPosteriorDfft", f"-I{source_path(dfft / 'source')}"])
    subprocess.run([ldc, *flags, f"-of={exe}", source_path(root / "tests/fft_fit.d")],
                   cwd=directory, check=True)
    fixture = cmdstand / "tests/fixtures/bernoulli-2.39.0.csv"
    subprocess.run([exe, fixture], cwd=directory, check=True)

    report, = directory.glob("*spectrum.lst")
    executed = []
    for line in report.read_text(encoding="utf-8").splitlines():
        hits, _, source = line.partition("|")
        if hits.strip().isdigit() and int(hits):
            executed.append(source.strip())
    required = ["spec.tryFftInto(", "spec.tryIfftInto("] if dfft else ["transform();"]
    for call in required:
        if not any(call in line for line in executed):
            raise RuntimeError(f"No coverage for {call}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ldc", type=Path)
    parser.add_argument("cmdstand", type=Path)
    parser.add_argument("dfft", type=Path)
    args = parser.parse_args()
    build = root / "build" / "fft"
    build.mkdir(parents=True, exist_ok=True)
    for backend in (None, args.dfft.resolve()):
        print("dfft" if backend else "native", flush=True)
        with tempfile.TemporaryDirectory(dir=build) as directory:
            check(args.ldc.resolve(), args.cmdstand.resolve(), backend, Path(directory))


if __name__ == "__main__":
    main()
