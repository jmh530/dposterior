"""Check local Markdown links, run standalone D examples and generate Ddoc."""

import argparse
from pathlib import Path, PurePosixPath
import posixpath
import re
import subprocess
import tempfile
from urllib.parse import unquote, urlsplit


LINK = re.compile(r"""]\(([^)\s]+)(?:\s+(?:"[^"]*"|'[^']*'|\([^)]*\)))?\)""")


def scan(path, links, examples):
    """Read the ATX headings, inline links and fenced blocks used in our guides."""
    anchors = set()
    fence = None
    lines = path.read_text(encoding="utf-8").splitlines()
    for number, line in enumerate(lines, 1):
        if fence is not None:
            if line.strip() == fence:
                if info and info[0] == "d" and len(info) > 1:
                    if len(info) != 2 or info[1] not in (
                            "run=core", "run=mir", "run=functional", "run=dstan"):
                        raise SystemExit(f"{path}:{start}: unknown D example configuration")
                    code = "\n".join(lines[start:number - 1])
                    examples.append((f"{path}:{start}", info[1], code))
                fence = None
            continue

        match = re.match(r"^(```+|~~~+)(.*)", line)
        if match:
            fence = match[1]
            info = match[2].split()
            start = number
            continue
        heading = re.match(r"^#{1,6}\s+(.+)", line)
        if heading:
            slug = re.sub(r"[^\w -]", "", heading[1].lower()).replace(" ", "-")
            anchor = slug
            i = 0
            while anchor in anchors:
                i += 1
                anchor = f"{slug}-{i}"
            anchors.add(anchor)
        for target in LINK.findall(re.sub(r"`[^`]*`", "", line)):
            url = urlsplit(target)
            if not url.scheme and not url.netloc:
                links.append((path, number, url))
    if fence is not None:
        raise SystemExit(f"{path}:{start}: unclosed code fence")
    return anchors


def check_markdown():
    # Match Git's spelling even on case-insensitive filesystems. Ignore local
    # notes, generated files and dependencies checked out under build/.
    tracked = subprocess.check_output(["git", "ls-files", "-z"]).decode().rstrip("\0").split("\0")
    targets = set(tracked)
    for name in tracked:
        targets.update(str(parent) for parent in PurePosixPath(name).parents)
    links, examples = [], []
    anchors = {name: scan(Path(name), links, examples)
               for name in tracked if name.endswith(".md")}
    errors = []
    for path, number, url in links:
        target = path.as_posix()
        if url.path:
            target = posixpath.normpath(posixpath.join(posixpath.dirname(target), unquote(url.path)))
        if target not in targets or (url.fragment and target in anchors
                                     and unquote(url.fragment) not in anchors[target]):
            errors.append(f"{path}:{number}: broken link to {url.geturl()}")
    if errors:
        raise SystemExit("\n".join(errors))
    print(f"Checked {len(links)} local links in {len(anchors)} Markdown files")
    if not examples:
        raise SystemExit("No standalone D examples found")
    return examples


def example_imports(mir, dstan):
    core = ["-Isource", "-Iviews/source"]
    return {
        "run=core": core,
        "run=functional": [*core, "-Ifunctional/source"],
        "run=dstan": [*core, f"-I{dstan / 'source'}"],
        "run=mir": mir,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compiler", required=True)
    parser.add_argument("--dstan", type=Path, default=Path("build/dstan-0.2.0"))
    args = parser.parse_args()
    examples = check_markdown()
    mir = subprocess.check_output(
        ["dub", "describe", ":mir", "--import-paths", "--skip-registry=all",
         f"--compiler={args.compiler}"], text=True)
    imports = ["-I" + line.strip() for line in mir.splitlines() if line.strip()]
    profiles = example_imports(imports, args.dstan)

    Path("build").mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir="build") as tmp:
        output = Path(tmp)
        modules = sorted(path for base in ("source", "views/source", "mir/source", "functional/source")
                         for path in Path(base, "posterior").glob("*.d"))
        subprocess.run([args.compiler, "-o-", "-D", f"-Dd{output}", *imports,
                        "-Ifunctional/source", *modules],
                       check=True)
        for module in modules:
            page = output / (module.stem + ".html")
            if not page.is_file() or not page.stat().st_size:
                raise SystemExit(f"Missing Ddoc page for {module}")
        print(f"Generated {len(modules)} API pages")

        for location, profile, code in examples:
            print(f"Running {location} ({profile})", flush=True)
            source = output / "example.d"
            source.write_text(code + "\n", encoding="utf-8")
            subprocess.run([args.compiler, "-i", *profiles[profile],
                            f"-of={output / 'example.exe'}", "-run", source], check=True)
        print(f"Passed {len(examples)} standalone examples")


if __name__ == "__main__":
    main()
