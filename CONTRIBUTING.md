# Contributing to DPosterior

[Back to DPosterior](README.md) · [Validation](docs/validation.md) · [Benchmarks](benchmarks/README.md)

## Run the tests

Run these commands from the repository root with DUB and a D compiler on your path. The first two suites work offline. The Mir suite needs its dependencies in the DUB cache or access to the registry.

```sh
dub test --skip-registry=all
dub test :functional --skip-registry=all
dub test :mir
```

Run the [paired example](examples/analysis/app.d) with `dub run --root=examples/analysis`. For changes to autocorrelation calculations, also run `dub run --root=examples/dfft --build=release`. See the [CI workflow](.github/workflows/test.yml) for the compiler matrix and the [validation guide](docs/validation.md) for reference values and platform-specific commands.

## Build the API documentation

```sh
dub build --build=docs
dub build :mir --build=docs
dub build :functional --build=docs
```

Open `docs/package.html` for the core API, `docs/mir.html` for the Mir adapter and `docs/functional.html` for argument binding. Check that the generated links and examples work before submitting documentation changes.

## Changes to estimators and views

Document public inputs and outputs with Ddoc. Include the shape, indexing order and lifetime of borrowed storage. Explain what happens for empty or invalid inputs. Place examples and tests beside the declarations they cover.

Keep optional dependencies out of the core. For numerical changes, include a small regression case and explain how you obtained the reference value. For performance comparisons, record the compiler, build flags, data layout and whether the measurement includes workspace allocation.
