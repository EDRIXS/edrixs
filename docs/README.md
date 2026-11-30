# Building the EDRIXS documentation

From a source checkout on Linux or macOS, use Pixi to install the documentation
dependencies and complex PETSc/SLEPc stack and build the HTML:

```bash
pixi run -e docs docs
```

Sphinx-Gallery reuses unchanged example output. To rerun every gallery example,
as the release documentation build does, use:

```bash
pixi run -e docs docs-fresh
```

Alternatively, in an environment with compatible complex PETSc/SLEPc and MPI,
install the package's documentation extra and build with Sphinx:

```bash
python -m pip install '.[docs]'
bash scripts/build-docs.sh
```

Set `EDRIXS_DOCS_RERUN_EXAMPLES=1` when running the script to rerun every
gallery example. Pixi's docs environment requires Linux or macOS because it
includes the PETSc feature.

The HTML output is written to `docs/build/html`. To preview it locally, run:

```bash
python -m http.server --directory docs/build/html 8000
```

and open <http://localhost:8000>. A standalone build displays the installed
package version. The version dropdown is populated only when the build is part
of an assembled versioned site.

## Building distributions

Pixi also provides a separate environment for the build and metadata-checking
frontends:

```bash
pixi run -e release build-dist
pixi run -e release check-dist
```

The build frontend creates an isolated environment for the backend dependencies
declared in `pyproject.toml`.

Release distributions are built from the tagged upstream checkout. GitHub
source archives derive development versions from tags present in the repository
hosting the archive; a fork missing upstream tags can therefore produce a
different version for the same commit. Use the upstream release archive or
published source distribution when an authoritative release version is needed.

## Published versions

GitHub Pages uses these paths:

- `/edrixs/` redirects to `/edrixs/stable/`;
- `/edrixs/stable/` contains the latest non-prerelease;
- `/edrixs/dev/` contains the current `master` documentation; and
- `/edrixs/X.Y.Z/` contains an immutable release build.

A push to `master` updates `dev`. Publishing a GitHub release creates its
immutable version and, unless it is a prerelease, updates `stable`. Historical
versions can be built with the workflow's manual `ref`, `docs_version`, and
`make_stable` inputs.

The publishing workflow is self-initializing. On a push to `master`, it compares
the version recorded in `stable-version.txt` with GitHub's latest
non-prerelease. If `stable` is missing or outdated, it builds that release tag
and creates or repairs the immutable release, the `stable` alias, and the root
redirect before deploying `dev`.

## Previewing versioned documentation from a pull request

Pull-request CI builds the latest stable release, assembles it with the pull
request's `dev` documentation and the existing Pages content, validates the
result, and uploads a `versioned-docs-preview` artifact. It does not modify
GitHub Pages.

Download and extract the artifact, then serve its parent directory:

```bash
python -m http.server --directory /path/to/extracted/artifact 8000
```

Open <http://localhost:8000/edrixs/> to exercise the root redirect, version
selector, and version-specific pages using the same `/edrixs/` path as the
published site.
