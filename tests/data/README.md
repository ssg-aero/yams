# Input grids of the C++ tests

Meridional grids read by `tests_curvaturesolver`. They are outputs of the tbs
tests (`tbs/tests/tests_merid_mesh.cpp`, cases `for_test005` to `for_test007`,
inputs in `tbs/tests/in`), generated with tbs f7d1953:

| File | tbs test |
|---|---|
| test_005.vts | merid_mesh.for_test005 |
| test_006.vts | merid_mesh.for_test006 |
| test_007.vts | merid_mesh.for_test007 |

They are versioned (13.3 KB in all; `.gitignore` excludes the other `*.vts`).
`tests_curvature_solver.vtk_non_otrtho_channel_*_dir` check on them that the run
converges, keeps the total temperature along each stream line and the mass flow
along the channel. `test_006` and `test_007` converge (264 and 307 iterations;
`test_006` since the stations' Vm is solved again when the secant fails, at
`tol_rel_mf` 1e-7). `test_005` keeps its mass flow (1e-4) without converging:
that known fault is a warning, not a failure (see the test file). A warning
prints only the day its fault is gone, and ctest does not show it: run
`tests_curvaturesolver -tc="*non_otrtho*"` itself to see it.

The other grids the tests refer to (`test_001*`, `test_002` to `test_004`,
`test_008`, `test_009`, `alpx001`, `turbine_grid`) came from the former tbslib
and cannot be regenerated: their inputs are private data that could not be found.
The test cases that need them are skipped (`yams_tests::data_missing`).
