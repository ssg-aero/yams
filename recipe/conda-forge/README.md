# conda-forge recipe

The recipe of the conda-forge package **`yams-turbo`**
(`micromamba install yams-turbo`), submitted to
[conda-forge/staged-recipes](https://github.com/conda-forge/staged-recipes)
(PR #36183). Once merged, conda-forge creates
`conda-forge/yams-turbo-feedstock`, which becomes the reference copy (version
bumps are then PRs by the autotick bot).

The conda package is not named `yams`: that is another project on PyPI
(Logilab's entity / relation schema library). Only the conda package has the
other name: the Python module is `pyams.yams` and the CMake package `yams`.

`LICENSE-SMTK.txt` is the license of Kitware's SMTK, from which
`python/vtk_bind.h` is derived; the recipe packages it.

## Release

1. Tag the release on `master` (annotated, no `v`):
   `git tag -a 0.2.2 -m "yams 0.2.2" && git push origin 0.2.2`.
2. The sha256 of the GitHub archive, for the recipe:

   ```bash
   curl -sL https://github.com/ssg-aero/yams/archive/refs/tags/0.2.2.tar.gz | sha256sum
   ```

3. Before the feedstock exists: in a fork of `conda-forge/staged-recipes`,
   copy `recipe.yaml`, `conda_build_config.yaml`, `LICENSE-SMTK.txt` and
   `test/` to `recipes/yams-turbo/` and open a PR; the maintainers listed in
   the recipe confirm in a comment, then ask for the review
   (`@conda-forge/help-c-cpp, ready for review!`) once the CI is green.

## C++ use (Turbo Blade Forge)

The package installs the headers in `include/yams` and a CMake package. The
`yams::api` target is the header-only solver core (`meridionalapi.h`, no VTK),
and depends only on gbs (`GBS::gbs`):

```cmake
find_package(yams 0.2 CONFIG REQUIRED)
target_link_libraries(app PRIVATE yams::api)  # #include <meridionalapi.h>
```

The installed headers are `meridionalapi.h`, `streamtube.h` (the stream tubes
of a result and the blade-to-blade case along one; since 0.2.1) and the ones
they include, no others. A given blockage (`Inlet::blockage`,
`BladeRow::blockage_le`, `blockage_te`) is there since 0.2.2. `yams::api` links neither VTK nor gbs-render, so none of the MSVC
options of the VTK targets (`cmake/MsvcImportedOptions.cmake`) reaches an
application built with clang++ on Windows. gbs' CMake package still looks for
its own dependencies by their CMake packages: besides `yams-turbo`, the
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
