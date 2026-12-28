# Versions and releases

FLINT, ORION and OSLO number their releases `MAJOR.MINOR.PATCH`, with the rules of
[Semantic Versioning](https://semver.org/spec/v2.0.0.html). If you use FLINT in a project of your own, you can take any minor
or patch release without changing your code. A major one may ask you for changes. The
[changelog](https://github.com/MarcoGrossi92/FLINT/blob/main/CHANGELOG.md) lists what is in each.

## What a release may change

The rules cover the parts that other projects rely on:

- **Fortran**: the modules, procedures, arguments, return codes and module variables described in the
  [user guide](../user/index.md)
- **Input files**: the [native format](../user/input/native.md), the [YAML mechanisms](../user/input/yaml.md) that FLINT accepts,
  and the names that select a compiled routine
- **Build**: the targets `FLINT` and `FLINT::FLINT`, the installed package and its `FLINT_*` variables, `FLINT_SRC` and
  `link_FLINT_dependencies`, the options `USE_CANTERA`, `USE_OPENMP` and `USE_MPI`, and the commands and options of `install.sh`
- **Requirements**: the releases of ORION and OSLO that FLINT accepts

The tests, and anything these pages don't describe, can change at any time.

| Release | When | For example |
|---|---|---|
| Major, 2.1.0 → 3.0.0 | Something that projects rely on is removed, renamed or means something else. | Remove or rename a procedure, an argument, a module variable, a target or an option. Change the meaning of a return code or of an input field. Refuse an input that the previous release read. Require a new major release of ORION or OSLO. |
| Minor, 2.1.0 → 2.2.0 | Something new, and existing projects keep working. | Add a procedure, an optional argument, a mechanism, an optional block of an input file, an option. Require a later minor release of ORION or OSLO. Deprecate something, which the next major release may remove. |
| Patch, 2.1.0 → 2.1.1 | A fix. | Correct a wrong result, a crash, the refusal of a valid input. Documentation and tests. |

In the changelog, **Breaking.** marks what forces a major release, with the change your project needs.

### Changes of results

Correcting a wrong result is not a breaking change, so it can come in a patch or a minor release. The exact gas constant of
1.1.0 is an example. The changelog says which results change and by how much, so that you know what to run again.

### The releases of ORION and OSLO

A build has a single copy of ORION and of OSLO, shared by all the projects that use them. A solver that uses both FLINT and
ORION gets the same ORION as FLINT. This gives two rules:

- **If FLINT starts to require a new major release of ORION or OSLO, that is a major release of FLINT.** Otherwise a solver that
  asks for ORION 2 would stop building after a minor update of FLINT.
- **If it requires a later minor release, that is a minor release of FLINT.** ORION 2.2 satisfies a solver that asks for ORION 2.

This is one of the reasons why FLINT 2.0.0 was a major release: it went from ORION 1 to ORION 2.

## How FLINT requires its libraries

`CMakeLists.txt` asks for a range of releases, with a function from `cmake/SemVerDeps.cmake`:

```cmake
semver_dependency(ORION GIT_REPOSITORY https://github.com/MarcoGrossi92/ORION.git VERSION 2.1)
```

The range goes from the release you write to the next one that may break something:

| Requirement | Accepts |
|---|---|
| `2.1` | 2.1.0 and later, up to 3.0.0 excluded |
| `2` | 2.0.0 and later, up to 3.0.0 excluded |
| `2.1.3` | 2.1.3 and later, up to 3.0.0 excluded |
| `0.3` | 0.3.0 and later, up to 0.4.0 excluded, because before 1.0.0 a minor release may break |
| `0.0.3` | 0.0.3 only |
| `1.7 2` | 1.7.0 and later 1.x, or any 2.x |

Only tags like `v2.1.0` or `2.1.0` count as releases. A pre-release such as `v2.2.0-rc1` is never selected. To try one, build a
[local copy](../getting-started/installation.md#orion-and-oslo). For a library without such tags, write `GIT_TAG <tag>` in place
of `VERSION`.

FLINT asks for the oldest minor release that has all it needs. When you raise a requirement, add a comment that says why. For
example, ORION is at `2.1` because `install.sh` uses `ORION_TECIO_DIR`, which came with ORION 2.1.0.

### Which release a build gets

CMake looks in this order:

1. your local copy, if you gave one with `-DFETCHCONTENT_SOURCE_DIR_<NAME>=<folder>`
2. the release written in `deps.lock`, in the top source folder, if it is in the range
3. the newest release on GitHub that is in the range

It then writes its choice in `deps.lock`, so that the next build gets the same release.
[Installation](../getting-started/installation.md#orion-and-oslo) has the commands to update it.

The first project that asks for a library chooses the release. The others only check that it suits them, and if it doesn't, CMake
stops and names the two requirements. For this reason, a project at the top of a build should ask for all its libraries before
it makes any of them available.

If you write an application, you may commit its `deps.lock`, so that everyone builds the same thing. A library such as FLINT
shouldn't, because the application chooses.

## Requiring FLINT

Your project can ask for FLINT in the same way, with its own copy of `cmake/SemVerDeps.cmake`:

```cmake
include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/SemVerDeps.cmake)
semver_dependency(FLINT GIT_REPOSITORY https://github.com/MarcoGrossi92/FLINT.git VERSION 2.0
                  GIT_SUBMODULES "")      # lib/cantera is cloned by FLINT, if USE_CANTERA is on
FetchContent_MakeAvailable(FLINT)
```

With `VERSION 2.0` you get any 2.x release of FLINT, but never 3.0.0, which could break your code.
[FLINT in a CMake project](../user/cmake.md) describes the targets and the flags.

## Making a release

1. Choose the number from what is under `[Unreleased]` in `CHANGELOG.md`: major if something is **Breaking**, minor if
   something is new, patch otherwise.
2. In `CHANGELOG.md`, rename `[Unreleased]` to `[X.Y.Z] - YYYY-MM-DD`, and open a new, empty `[Unreleased]` above it.
3. In `CITATION.cff`, set `version` and `date-released`. CMake reads the version of the installed package from there.
4. Merge into `main` through a pull request.
5. Tag the merge commit and push the tag:
   ```bash
   git fetch origin
   git tag vX.Y.Z origin/main
   git push origin vX.Y.Z
   ```
6. Optionally, publish a GitHub release from the tag, with the section of the changelog as its notes.

Projects that use FLINT get the new release when they run `cmake -DSEMVER_UPDATE=FLINT <build>`, or when they build for the first
time.

!!! warning "Never move or delete a tag"
    Other projects have it in their `deps.lock`, and would get different sources under the same number. If a release has a
    mistake, correct it in the next one.
