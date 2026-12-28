# Contributing to FLINT

Thank you for helping. A clear report of a problem is as useful as a new feature, and corrections to the documentation are
always welcome.

## Reporting a problem

Open an issue on [GitHub](https://github.com/MarcoGrossi92/FLINT/issues/new/choose). There are templates for bugs, requests and
questions. Please look through the existing issues first.

For a bug, tell us:

- what you did, what you expected and what happened, with the error messages
- your system, your compiler and its version, and the build options
- the releases of ORION and OSLO, which are in `deps.lock`

A small input folder or program that shows the problem helps more than anything else.

For a request, tell us what you want to do and why you can't do it now.

## Sending a change

### 1. Get the code and build it

Fork [the repository](https://github.com/MarcoGrossi92/FLINT) on GitHub, then:

```bash
git clone https://github.com/YOUR_USERNAME/FLINT.git
cd FLINT
git remote add upstream https://github.com/MarcoGrossi92/FLINT.git

./install.sh build --compilers=gnu
cd build && ctest -L quick
```

The first build needs the network, to fetch ORION and OSLO.
[Installation](https://marcogrossi92.github.io/FLINT/getting-started/installation/) explains the options.

### 2. Make the change on a branch

Name the branch after what it does, for example `fix/table-step` or `feature/new-mechanism`.

**Code.** Write it like the code around it: free-form Fortran, 2 spaces of indentation, names that say what a variable is, and
comments where the reason isn't obvious. It must compile with both gfortran and ifx.

**Tests.** A fix or a new feature needs a test. [Testing](https://marcogrossi92.github.io/FLINT/development/testing/) explains how
to add one. Before you send the change, run

```bash
ctest --test-dir build -L quick
```

and all the tests, without `-L quick`, if you touched the loaders, the thermodynamics or the kinetics. Mind the build folder:
from anywhere else, CTest finds no tests and doesn't complain.

**Documentation.** If the change is visible to users, update the pages in `docs/`. To see the result in your browser:

```bash
pip install -r requirements-docs.txt
zensical serve          # http://localhost:8000
```

A broken link makes the check on GitHub fail.

**Changelog.** Add a line under `[Unreleased]` in
[CHANGELOG.md](https://github.com/MarcoGrossi92/FLINT/blob/main/CHANGELOG.md) for anything a user will notice. If results change,
say which ones and by how much. If users have to change their code, start the line with **Breaking.**;
[Versions and releases](https://marcogrossi92.github.io/FLINT/development/versioning/) says when that is the case.

**Commits.** Make one commit per change. The subject names the part of FLINT it touches, and the body says why:

```text
Loaders: refuse a table whose temperature step is not 1 K

Why: a table on a 2 K step was accepted and row T held the value at 2T - 1 K.
Before and after: such a table is refused with an [ERROR] line and ios = 6;
tables on a 1 K step are read as before.
```

### 3. Open a pull request

Push the branch to your fork and open a pull request. The template asks what changed, why, and how you tested it. Mention the
issue it solves, as in `Fixes #123`.

GitHub runs the quick tests. A maintainer then reviews the change, and may ask for corrections: push them to the same branch.

If `main` has moved in the meantime, bring your branch up to date:

```bash
git fetch upstream
git merge upstream/main
```

## Changing ORION or OSLO together with FLINT

FLINT builds released versions of these two libraries. To try your own copy, build with

```bash
./install.sh build --include-orion=../ORION     # or --include-oslo=../OSLO
```

or, with CMake, `-DFETCHCONTENT_SOURCE_DIR_ORION=/path/to/ORION`. Your copy is used as it is, uncommitted changes included.

When it works:

1. Merge the change into ORION and publish a release.
2. If FLINT needs it, raise the version it asks for in FLINT's `CMakeLists.txt`, with a comment that says why. GitHub builds
   the released version, so your pull request to FLINT passes only after the release.
3. Go back to the releases with `cmake -UFETCHCONTENT_SOURCE_DIR_ORION <build>`, or build again without `--include-orion`.

## License and credit

What you contribute is released under FLINT's license, the GPL v3, and you keep the copyright.

Contributors are listed in [AUTHORS.md](https://github.com/MarcoGrossi92/FLINT/blob/main/AUTHORS.md). Those who contribute
regularly may be given commit access.
