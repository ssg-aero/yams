"""Non-regression of the meridional curvature solver on an annular channel without blades.

The case and the sequence of calls reproduce what cosapp-turbo does
(ChannelSetAeroMeridianPreprocessor + ChannelAeroSolverMeridian.compute): inlet
VmMoy/Ts/Ps/Vu, compressible, stream lines relocation, uniform mass flow.

The reference values are the converged solution (max_geom raised from 200 to
1000: the channel converges in 221 iterations; the former references stopped at
200, 2e-5 short of tol_rel_pos, within 1.6e-5 of these on the inlet Vm and 2e-6
elsewhere). A fix that changes the
solution must update them on purpose and say why in its commit.
"""
import math

import numpy as np
import pygbs.gbs as gbs
import pyams.yams as yams
import pytest
from pytest import approx

# Relative tolerance on the reference values: tight, to detect any change of the solution.
REL = 1e-5

# Converged within tol_rel_pos, before max_geom
REF_GEOM_ITERATIONS = 221
REF_INLET_VM = [29.592071701974035, 27.097743769856066, 28.78171038276083, 29.115203868123846,
                28.919742595469017, 28.481881938824237, 27.921865053273358]
REF_OUTLET_VM = [39.13203122089209, 38.328172754913396, 37.908935204056604, 37.69975776925334,
                 37.62641821008636, 37.65081054903615, 37.750467320027624]
REF_OUTLET_PS = [99077.34885029162, 99114.74702752067, 99133.94729903003, 99143.44923833518,
                 99146.76841188989, 99145.66518133535, 99141.15051205723]
REF_MASS_FLOW_IN = 428.81512567237644


@pytest.fixture
def channel_case():
    hub = gbs.BSCurve2d([[0., 0.], [0.9, 1.], [3., 1.]], [0., 1.], [3, 3], 2)
    shroud = gbs.BSCurve2d(
        [[0., 2.], [0.45, 2.], [0.9, 1.9], [1.5, 1.9], [2.1, 1.9], [3., 2.]],
        [0., 0.2, 0.4, 0.6, 1.], [3, 1, 1, 1, 3], 2,
    )
    # 31 stations from inlet to outlet, 7 stream lines from hub to shroud
    pts, ni, nj, _, _ = yams.mesh_channel([hub, shroud], [0., 1.], 7, 31)

    solver_case = yams.SolverCase()
    solver_case.gi = yams.make_grid_info(gbs.make_structuredgrid(pts, ni, nj))

    solver_case.max_geom = 1000
    solver_case.tol_rel_pos = 1e-5
    solver_case.relocate = True
    solver_case.mf_uniform = True
    solver_case.gi.rho_cst = False
    solver_case.gi.RF = 0.05
    solver_case.gi.j_0 = 0.
    solver_case.gi.R = 287.04

    solver_case.inlet.mode = yams.MeridionalBC.INLET_VmMoy_Ts_Ps_Vu
    solver_case.inlet.Vm_moy = 30.
    solver_case.inlet.Vu = lambda l_rel: 0.
    solver_case.inlet.Ps = lambda l_rel: 1.e5
    solver_case.inlet.Ts = lambda l_rel: 288.15

    g = solver_case.gi.g
    for i, j in np.ndindex(g.nRows(), g.nCols()):
        g(i, j).Cp = 1004.5
    return solver_case


def mass_flow(g, i):
    """Mass flow through station i, trapezoidal rule along the span."""
    nj = g.nCols()
    return 2 * math.pi * sum(
        0.5 * (g(i, j).rho * g(i, j).Vm * g(i, j).y + g(i, j - 1).rho * g(i, j - 1).Vm * g(i, j - 1).y)
        * (g(i, j).l - g(i, j - 1).l)
        for j in range(1, nj)
    )


def test_channel_without_blades(channel_case):
    solver_case = channel_case
    g = solver_case.gi.g

    yams.curvature_solver(solver_case)

    ni, nj = g.nRows(), g.nCols()
    assert (ni, nj) == (31, 7)
    values = np.array([[g(i, j).Vm, g(i, j).Ps, g(i, j).Ts, g(i, j).rho] for i in range(ni) for j in range(nj)])
    assert np.all(np.isfinite(values))

    # Physics: no work and no loss without blades, mass conserved along the channel
    assert all(g(i, j).Tt == approx(288.15) for i in range(ni) for j in range(nj))
    mf = [mass_flow(g, i) for i in range(ni)]
    assert max(mf) - min(mf) < 0.03 * mf[0]

    # Converged, not stopped by max_geom
    assert solver_case.converged
    assert len(solver_case.log.delta_pos_max) < solver_case.max_geom

    # Non-regression (see module docstring)
    assert len(solver_case.log.delta_pos_max) == REF_GEOM_ITERATIONS
    assert [g(0, j).Vm for j in range(nj)] == approx(REF_INLET_VM, rel=REL)
    assert [g(ni - 1, j).Vm for j in range(nj)] == approx(REF_OUTLET_VM, rel=REL)
    assert [g(ni - 1, j).Ps for j in range(nj)] == approx(REF_OUTLET_PS, rel=REL)
    assert mf[0] == approx(REF_MASS_FLOW_IN, rel=REL)


# Rotor row in DIRECT mode (metal angle imposed) with a non-uniform inlet total
# enthalpy, so that the span gradient of rothalpy dI_dl matters. Reference values
# computed after the dI_dl fix (it was only computed at the hub before): the
# solution was oscillating, with negative work at the hub, and did not converge.
REF_ROTOR_GEOM_ITERATIONS = 188
REF_ROTOR_OUTLET_VM = [30.957613653401285, 33.064532764177976, 34.462343434363035, 35.7156156089264,
                       36.84608407629142, 37.87890105620643, 38.83257679600115, 39.72084960376482,
                       40.55416125853153, 41.34070082387587, 42.087332724218015]
REF_ROTOR_OUTLET_VU = [7.637182116993376, 11.539949536233609, 14.659411791537616, 17.28025792141593,
                       19.564018082068486, 21.6029568262659, 23.45519096351598, 25.16024168923725,
                       26.746731576453413, 28.23660112281076, 29.648052634776512]
REF_ROTOR_WORK = [143.95749711757526, 266.570056863653, 388.9752652159659, 509.4677502489649,
                  627.8917660520528, 744.3535636184388, 859.0268806785461, 972.1070721958531,
                  1083.8019635217497, 1194.3354902406572, 1303.9894387023523]


@pytest.fixture
def rotor_direct_case():
    hub = gbs.BSCurve2d([[0., 0.5], [1.5, 0.6], [3., 0.6]], [0., 1.], [3, 3], 2)
    shroud = gbs.BSCurve2d([[0., 1.5], [1.5, 1.4], [3., 1.4]], [0., 1.], [3, 3], 2)
    # 41 stations from inlet to outlet, 11 stream lines from hub to shroud
    pts, ni, nj, _, _ = yams.mesh_channel([hub, shroud], [0., 1.], 11, 41)

    blade = yams.BladeInfo()
    blade.i1, blade.i2 = 15, 25
    blade.mode = yams.MeridionalBladeMode.DIRECT
    blade.omg = 300. * math.pi / 30  # 300 rpm
    k1, k2 = math.radians(-50.), math.radians(-20.)
    solver_case = yams.make_solver_case(
        gbs.make_structuredgrid(pts, ni, nj),
        [(blade, lambda m, l: (1 - m) * k1 + m * k2)],
    )

    solver_case.max_geom = 300
    solver_case.tol_rel_pos = 1e-5
    solver_case.relocate = True
    solver_case.mf_uniform = True
    solver_case.gi.rho_cst = False
    solver_case.gi.RF = 0.05
    solver_case.gi.R = 287.04

    solver_case.inlet.mode = yams.MeridionalBC.INLET_VmMoy_Ts_Ps_Vu
    solver_case.inlet.Vm_moy = 30.
    solver_case.inlet.Vu = lambda l_rel: 0.
    solver_case.inlet.Ps = lambda l_rel: 1.e5
    solver_case.inlet.Ts = lambda l_rel: 288.15 + 20. * l_rel  # non-uniform total enthalpy

    g = solver_case.gi.g
    for i, j in np.ndindex(g.nRows(), g.nCols()):
        g(i, j).Cp = 1004.5
    return solver_case, blade


def test_rotor_direct(rotor_direct_case):
    solver_case, blade = rotor_direct_case
    g = solver_case.gi.g

    yams.curvature_solver(solver_case)

    ni, nj = g.nRows(), g.nCols()
    assert np.all(np.isfinite([g(i, j).Vm for i in range(ni) for j in range(nj)]))
    # Converged before max_geom
    assert len(solver_case.log.delta_pos_max) < solver_case.max_geom

    # Physics: the flow leaves at the metal angle, rothalpy is conserved through the
    # rotor, the rotor gives work on every stream line, increasing with radius
    assert all(g(blade.i2, j).bet == approx(math.radians(-20.)) for j in range(nj))
    i_in = blade.i1 - 1
    assert all(g(blade.i2, j).I == approx(g(i_in, j).I, rel=1e-12) for j in range(nj))
    work = [g(blade.i2, j).H - g(i_in, j).H for j in range(nj)]
    assert all(w > 0 for w in work)
    assert all(b > a for a, b in zip(work, work[1:]))

    # Non-regression
    assert len(solver_case.log.delta_pos_max) == REF_ROTOR_GEOM_ITERATIONS
    assert [g(ni - 1, j).Vm for j in range(nj)] == approx(REF_ROTOR_OUTLET_VM, rel=REL)
    assert [g(ni - 1, j).Vu for j in range(nj)] == approx(REF_ROTOR_OUTLET_VU, rel=REL)
    assert work == approx(REF_ROTOR_WORK, rel=REL)


def test_on_iteration_returning_none(channel_case):
    """A progress callback returning None (a plain function) lets the run go on;
    False stops it."""
    solver_case = channel_case
    solver_case.max_geom = 5
    calls = []
    solver_case.on_iteration = lambda it, r_max, r_moy: calls.append(it)
    yams.curvature_solver(solver_case)
    assert not solver_case.cancelled
    assert calls == [1, 2, 3, 4, 5]

    calls.clear()
    solver_case.on_iteration = lambda it, r_max, r_moy: calls.append(it) or it < 2
    yams.curvature_solver(solver_case)
    assert solver_case.cancelled
    assert calls == [1, 2]

    # None removes the callback
    solver_case.on_iteration = None
    assert solver_case.on_iteration is None
    yams.curvature_solver(solver_case)
    assert not solver_case.cancelled


def test_curvature_methods(channel_case):
    """The curvature method of a case and its relaxation constant, from Python."""
    methods = [yams.CurvatureMethod.DoubleDifferentiation, yams.CurvatureMethod.Blended,
               yams.CurvatureMethod.ThreePoint]
    assert [yams.default_relax_constant(m) for m in methods] == approx([12., 6., 3.])
    assert all(yams.default_relax_constant(m) < yams.max_relax_constant(m) for m in methods)
    # for Blended they follow the share of the three-point curvature
    blended = yams.CurvatureMethod.Blended
    assert yams.max_relax_constant(blended, 0.2) == approx(15.36)
    assert yams.default_relax_constant(blended, blend=0.2) == approx(9.6)
    # a share outside [0, 1] is refused
    with pytest.raises(ValueError):
        yams.max_relax_constant(blended, 1.5)

    solver_case = channel_case
    gi = solver_case.gi
    assert gi.curvature == yams.CurvatureMethod.DoubleDifferentiation
    gi.curvature = yams.CurvatureMethod.Blended
    assert gi.curvature == yams.CurvatureMethod.Blended
    assert gi.curvature_blend == 0.5
    gi.curvature_blend = 0.2
    assert gi.rho_update_residual == 1e-2
    gi.RF_local = True
    gi.RF_B = yams.default_relax_constant(gi.curvature, gi.curvature_blend)
    solver_case.max_geom = 20

    yams.curvature_solver(solver_case)

    g = gi.g
    assert np.all(np.isfinite([g(i, j).Vm for i in range(g.nRows()) for j in range(g.nCols())]))
