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
`libboost-devel`, `tbb-devel` and `vtk-io-ffmpeg` (VTK and libIGES come with
gbs; vtk-base's CMake package references the library of `vtk-io-ffmpeg`).
`test/` is such an application, built by the recipe's tests.

## Build locally

```bash
rattler-build build --recipe recipe/conda-forge/recipe.yaml -c conda-forge
```

Before the tag exists, build a local commit instead: in a copy of the recipe,
replace `url` and `sha256` by `git: <path of the repository>` and
`rev: <commit>`.

The other files in `recipe/` build the legacy `ssg-aero` channel package from
the source tree.
