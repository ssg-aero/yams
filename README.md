# yams

Meridional (throughflow) solver for turbomachinery: a streamline-curvature
solver on a structured meridional grid, with a C++23 core and the Python
bindings `pyams.yams`.

C++ applications use the header-only solver core (`meridionalapi.h`, no VTK)
through CMake:

```cmake
find_package(yams 0.2 CONFIG REQUIRED)
target_link_libraries(app PRIVATE yams::api)
```

Packaging: [recipe/conda-forge](recipe/conda-forge/README.md).

## License

The program yams is Copyright (C) 2020 SSG AERO S.A.S, www.ssg-aero.com.

You may use, distribute and copy the program yams under the terms of the GNU
Lesser General Public License version 3 (LGPL-3.0-only), in
[COPYING.LESSER](COPYING.LESSER). This license refers to version 3 of the GNU
General Public License, in [COPYING](COPYING).
