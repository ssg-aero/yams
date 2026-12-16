# conda-forge recipe

`recipe.yaml` + `conda_build_config.yaml` are the recipe submitted to
[conda-forge/staged-recipes](https://github.com/conda-forge/staged-recipes).
Once merged, conda-forge creates `conda-forge/yams-feedstock`, which becomes
the reference copy (version bumps are then PRs by the autotick bot).

## Submit

1. Merge the packaging changes into `master` and tag the release
   (tags have no `v`): `git tag 0.2.0 && git push origin 0.2.0`.
2. Fill in the sha256 of the GitHub archive:

   ```bash
   curl -sL https://github.com/ssg-aero/yams/archive/refs/tags/0.2.0.tar.gz | shasum -a 256
   ```

3. In a fork of `conda-forge/staged-recipes`, from `main`, copy this folder to
   `recipes/yams/` and open a PR. Use the PR template checklist; ask
   `@conda-forge/help-c-cpp` (or `@conda-forge/staged-recipes`) for review
   once the CI is green.

## C++ use (Turbo Blade Forge)

The package installs the headers in `include/yams` and a CMake package. The
`yams::api` target is the header-only solver core (`meridionalapi.h`, no VTK),
and depends only on gbs (`GBS::gbs`):

```cmake
find_package(yams 0.2 CONFIG REQUIRED)
target_link_libraries(app PRIVATE yams::api)  # #include <meridionalapi.h>
```

The installed headers are `meridionalapi.h` and the ones it includes, no
others. `yams::api` links neither VTK nor gbs-render, so none of the MSVC
options of the VTK targets (`cmake/MsvcImportedOptions.cmake`) reaches an
application built with clang++ on Windows. gbs' CMake package still looks for
its own dependencies by their CMake packages: besides `yams`, the
application's environment needs `cmake`, a C++23 compiler, `eigen`,
`libboost-devel`, `tbb-devel`, `vtk-io-ffmpeg` and, with vtk 9.7.2,
`fast_float 8.*` (VTK and libIGES come with gbs; vtk-base's CMake package
references the library of `vtk-io-ffmpeg`, and asks for FastFloat 8 without
the package constraining it).
`test/` is such an application, built by the recipe's tests.

## Build locally

```bash
rattler-build build --recipe recipe/conda-forge/recipe.yaml -c conda-forge
```

Before the tag exists, build a local commit instead: in a copy of the recipe,
replace `url` and `sha256` by `path: <folder>`, the folder holding
`git archive <commit> | tar -x -C <folder>` (what the GitHub archive has).

To build as conda-forge does (its compilers and pinned versions), add its
pinning: the `conda_build_config.yaml` of the `conda-forge-pinning` package,
reduced to one `python` and its `is_python_min` (zipped keys), then

```bash
rattler-build build --recipe <copy>/recipe.yaml \
    -m <pinning>/conda_build_config.yaml -m recipe/conda-forge/conda_build_config.yaml
conda-smithy recipe-lint --conda-forge recipe/conda-forge
```

(no `-c`: the pinning names the channel; the file must keep its name for its
`# [linux]` selectors to be read).

## Temporary pins

To drop when their reason is gone (each has its comment in the recipe):

- `libboost_devel: "1.90"` in `conda_build_config.yaml`: every vtk-base 9.7.2
  needs it and the global pinning still has 1.88 (libboost190 migration).
- `fast_float 8.*` in `host` and in the consumer test: vtk-base 9.7.2 does not
  constrain the fast_float its CMake package asks for.

The other files in `recipe/` build the legacy `ssg-aero` channel package from
the source tree.
