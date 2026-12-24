# Contributing to DPosterior

[Back to DPosterior](README.md) · [Validation](docs/validation.md) · [Benchmarks](benchmarks/README.md)

## Run the tests

Run these commands from the repository root with DUB and a D compiler on your path. The first three suites work offline. The Mir suite needs its dependencies in the DUB cache or access to the registry.

```sh
dub test --skip-registry=all
dub test :views --skip-registry=all
dub test :functional --skip-registry=all
dub test :mir
```

Run the [paired example](examples/analysis/app.d) with `dub run --root=examples/analysis`. For changes to autocorrelation calculations, also run the dfft examples below. See the [CI workflow](.github/workflows/test.yml) for the compiler matrix and the [validation guide](docs/validation.md) for reference values and platform-specific commands.

### Test Mir and dfft offline

The combined example depends on both Mir and dfft. Run this command with registry access to populate the DUB cache without compiling the example.

```sh
dub describe --root=examples/mir-dfft --import-paths
```

Using the same cache, run the checks offline as CI does.

```sh
dub run --root=examples/dfft --build=release --skip-registry=all
dub test :mir --skip-registry=all
dub run --root=examples/mir-dfft --build=release --skip-registry=all
```

### Test draw views in isolation

Statistical modules can import `posterior.draws`, `posterior.collection` and `posterior.result`. Keep these three modules independent of statistical code so you can test selection, indexing and borrowed storage on their own. Put tests that combine views with estimators in [the package tests](source/posterior/package.d).

CI tests `dposterior:views` with DIP1000 and runs the [views example](examples/views/app.d) with only that dependency. The example checks that the compiler cannot import `posterior.summary`. When compiling the full library directly, pass both `-Isource` and `-Iviews/source`.

```sh
dub run --root=examples/views --build=release --skip-registry=all
```

## Check the documentation

[Build the documentation site](site/README.md) to review the guides, search and API together. The site build validates generated links. Run the example checks separately.

The Ubuntu DMD job checks local links in tracked Markdown files, generates a fresh Ddoc page for each public module and runs standalone D examples. It skips external links.

For a complete program, put `d run=core` after the opening backticks. Use `d run=mir`, `d run=functional` or `d run=dstan` if the program also needs that package. The checker compiles each program with the selected dependencies and runs its assertions. Use plain `d` for fragments that need surrounding code.

To run the same checks from the repository root, first run `dub test :mir` to cache the Mir dependencies. The client example needs the [DStan v0.2.0](https://github.com/jmh530/dstan/tree/v0.2.0) sources. It uses synthetic draws and does not load TinyStan.

```sh
git clone --branch v0.2.0 --depth 1 https://github.com/jmh530/dstan.git build/dstan-0.2.0
python -B tests/test_docs.py
python tests/docs.py --compiler dmd
```

If you already have that release, skip the clone and pass `--dstan PATH` with the path to its root. The checker uses Python 3 and writes temporary files under `build/`.

## Build the API documentation

```sh
dub build --build=docs
dub build :views --build=docs
dub build :mir --build=docs
dub build :functional --build=docs
```

For this native Ddoc build, open `docs/package.html` for the core API, `docs/mir.html` for the Mir adapter and `docs/functional.html` for argument binding. Check that the generated links and examples work before submitting documentation changes.

## Changes to estimators and views

Document public inputs and outputs with Ddoc. Include the shape, indexing order and lifetime of borrowed storage. Explain what happens for empty or invalid inputs. Place examples and tests beside the declarations they cover.

Keep optional dependencies out of the core. For numerical changes, include a small regression case and explain how you obtained the reference value. For performance comparisons, record the compiler, build flags, data layout and whether the measurement includes workspace allocation.
