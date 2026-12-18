# Vectorizing the meridional solver: the baseline

Where the solver spends its time before any change, measured with
`bench/bench_solver` (`-DBUILD_BENCH=ON`). It is the reference a vectorized
variant will be measured against, and it says which loops are worth one.

## 1. How it was measured

- Machine: AMD EPYC 7702 (AVX2, no AVX-512), shared, load average about 40 of
  64 cores during the runs. Release build, GCC 15.3, no `-march=native`.
- One thread (`--threads=1`), at most 100 iterations, best of 5 runs:
  `YAMS_BLADE_MODELS= bench_solver --csv=times.csv`.
- Cases: NASA Rotor 37, the centrifugal impeller with its vaneless diffuser,
  the propeller (metal angles in yams' sign); the headers of `tests/`. No
  blade models plugin (`YAMS_BLADE_MODELS=`): no loss or slip model runs.
  The fan with its OGV is not measured: its grid is a data file of the tests.
- Phases: three iterations of each run are played again by the bench from a
  copy of the case, each phase timed. The replay ends on the run's grid
  exactly (no value differs on any case: every value of the points, the
  metrics, the stations' parameters, the losses held), and its phases sum to 95 to 101 % of the measured iteration: the
  rest is what the loop does between them (the copy of the positions, the
  residuals, the check of the stations' crossing) and the solver's set-up.
- Profile: callgrind on Rotor 37, 61 x 21, 40 iterations. It counts
  instructions, not time, and those of the whole bench (the making of the
  case, 8 %, the copies and the replays with the solver's runs): its shares
  say where to look, the times of section 2 say how much. `perf` is not
  available to users on this machine.

## 2. Time of an iteration

Per case and grid (stations x stream lines): the time of one iteration, the
same per grid point, and the phases' shares.

| Case | Grid | Iteration | Per point | Stations | Relocation | Metrics | Gradients | Gas properties |
|---|---|---|---|---|---|---|---|---|
| Rotor 37 | 31 x 11 | 0.50 ms | 1.5 us | 61 % | 31 % | 8 % | - | 28 % |
| Rotor 37 | 61 x 21 | 2.15 ms | 1.7 us | 66 % | 25 % | 7 % | - | 31 % |
| Rotor 37 | 121 x 41 | 8.56 ms | 1.7 us | 63 % | 28 % | 7 % | - | 30 % |
| Rotor 37 | 241 x 81 | 32.6 ms | 1.7 us | 57 % | 33 % | 7 % | - | 27 % |
| Centrifugal | 30 x 11 | 0.52 ms | 1.6 us | 51 % | 29 % | 7 % | 7 % | 23 % |
| Centrifugal | 62 x 21 | 2.00 ms | 1.5 us | 55 % | 28 % | 7 % | 7 % | 25 % |
| Centrifugal | 121 x 41 | 8.63 ms | 1.7 us | 57 % | 27 % | 6 % | 6 % | 26 % |
| Centrifugal | 241 x 81 | 36.3 ms | 1.9 us | 55 % | 30 % | 6 % | 6 % | 26 % |
| Propeller | 31 x 11 | 0.55 ms | 1.6 us | 64 % | 30 % | 7 % | - | 31 % |
| Propeller | 61 x 21 | 2.03 ms | 1.6 us | 61 % | 31 % | 7 % | - | 30 % |
| Propeller | 121 x 41 | 7.92 ms | 1.6 us | 57 % | 33 % | 7 % | - | 28 % |
| Propeller | 241 x 81 | 31.2 ms | 1.6 us | 56 % | 38 % | 7 % | - | 28 % |

- The cost is linear in the number of points: 1.5 to 1.9 us per point and
  iteration, about 5 000 cycles. The cases differ little.
- Stations: the march of `compute_vm_distribution`. Each station evaluates
  its mass flow (`eq_massflow`) about 2.6 to 3.9 times per iteration, the
  secant being already near its solution.
- Gas properties: `compute_gas_properties`, inside the stations' share. An
  evaluation of the mass flow computes them twice, before the integration
  across the span ("needed for span grad") and after it: together 45 to 54 %
  of an evaluation, 23 to 31 % of the iteration. The integral of the mass
  flow is 1 to 2 % of an evaluation.
- Relocation: `balance_massflow` at every station.
- The blade info and the models' hold are under 0.5 %.

## 3. What the instructions are

Shares of the instructions of the bench on Rotor 37, 61 x 21:

- **Elementary functions of libm, about 44 %**: `pow` 13 %, `atan2` 9 %,
  `tan` 8 %, `log` 6 %, `sin` and `cos` 7 %, `hypot` 1 %. By what calls them:
  - `pow` and `log`, 18 %: `compute_gas_properties` (the isentropic
    relations and the entropy), 27 % with its own code; 1 % of `pow` is the
    curvature's.
  - In the integration across the span, from the Vm being integrated, 8 %:
    on the stations outside the blade rows the right-hand side (`eq_vu`, its
    term `K`) takes `atan2(Vu, Vm)` and its sine and cosine at each of its
    two evaluations per point. They are part of the recurrence.
  - Of angles that the integration does not change, about 16 %: `tan(beta)`
    in `eval_span_grad` (3.5 %), `atan2` for beta before the integration
    (`eq_massflow_no_blade`, 2.5 %; the blade modes, 1 %), the sines, cosines
    and tangents of beta and eps in the rows' right-hand side (`eq_bet`: `D`,
    `E`, `F`, 3 %) and of eps in `eq_vu` (1.5 %), the grid's angles
    (`compute_angles`, 3 %). eps, phi and gamma do not change during an
    iteration; `eqcurvaturesolver.h` asks in a comment whether to cache them.
- **B-splines of gbs, about 15 % in the iterations**: `balance_massflow`
  interpolates a curve through each station's points and its cumulated mass
  flow at every iteration (`gbs::interpolate`, `basis_funcs`,
  `ders_basis_funs`, `find_span`), with their allocations.
- The solver's own arithmetic is the rest: no loop of it stands out.

## 4. What it says for a vectorized variant

- The time is not in the memory layout nor in arithmetic a compiler would
  vectorize by itself: it is in elementary functions called one point at a
  time. A SIMD variant gains where it calls them four points at a time
  (AVX2), which needs the points of a station in contiguous arrays and a
  vectorized math library (xsimd).
- What qualifies, the points of a station being independent there:
  - the gas properties: 23 to 31 % of the iteration, measured;
  - the functions of the angles that the integration does not change: about
    16 % of the instructions, their share of the time not measured.
- What does not: the RK2 recurrence along the span with the functions of
  the flow angle it carries (8 % of the instructions) and the secant; the
  relocation (25 to 38 % of the iteration), whose cost is the B-spline
  interpolation, an algorithmic matter.
- Two gains are not a matter of SIMD and must be measured apart, in scalar
  code, or they would be counted as gains of the vectorization: the
  functions of eps, phi and gamma computed once per iteration, and the gas
  properties computed once per evaluation instead of twice if the first
  computation can be cut down to what the span's gradients need.
- An upper bound of the SIMD gain, by Amdahl's law on the one share that is
  timed: the gas properties, 23 to 31 % of the iteration, four wide at an
  ideal speedup of 4, make the iteration 1.2 to 1.3 times faster. The
  functions of xsimd are not four times faster than libm's, and the
  stations' points must be copied to arrays and back: 1.1 to 1.2 is the
  expectation from the gas properties, to be measured.
- The functions of the angles add to it what is left of them once those of
  eps, phi and gamma are computed once per iteration in scalar code. Their
  16 % is a share of the instructions of the whole bench, not of the time of
  an iteration: it is not in the bound above, and has to be timed first.
