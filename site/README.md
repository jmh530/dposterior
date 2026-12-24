# Build the docs

Run these commands from the DPosterior repository root with Git, DUB and DMD installed. CI uses DMD 2.114.0. DUB downloads [ddoc-site 0.2.1](https://code.dlang.org/packages/ddoc-site) on first use.

## Get the Mir sources

The API pages include Mir adapters. Run these commands once to get the versions used in CI. If you already have these sources, adjust the last two import paths in the commands below. The site build needs neither a Stan client nor an FFT backend.

```sh
git clone --depth 1 --branch v3.22.5 https://github.com/libmir/mir-algorithm.git build/mir-algorithm
git clone --depth 1 --branch v1.7.4 https://github.com/libmir/mir-core.git build/mir-core
```

## Preview the site

```sh
dub run ddoc-site@0.2.1 -- build --output build/preview --import views/source --import mir/source --import functional/source --import build/mir-algorithm/source --import build/mir-core/source
```

Open `build/preview/index.html` directly. Press **/** to search for a heading or function. Choose a fresh output directory for each build, such as `build/preview-2`. The generator preserves existing directories.

To use a specific DMD, put `--compiler="/absolute/path/to/dmd"` before the standalone `--` and append `--compiler "/absolute/path/to/dmd"` to the command. Use the same executable for both steps.

## Check changes

[The manifest](../ddoc-site.json) sets navigation order. The overview combines [the introduction](intro.html) with the [README starting at Get started](../README.md#get-started). To validate the site without keeping a preview, run

```sh
dub run ddoc-site@0.2.1 -- check --import views/source --import mir/source --import functional/source --import build/mir-algorithm/source --import build/mir-core/source
```

Also run the [documentation tests](../CONTRIBUTING.md#check-the-documentation) to compile and execute the examples. Their Markdown link check covers Git-tracked files, so include new files in the index before checking links.

The [documentation workflow](../.github/workflows/docs.yml) builds the site for each pull request. Only pushes to `master` in `jmh530/dposterior` deploy to GitHub Pages.
