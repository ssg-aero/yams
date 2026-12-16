import os
from test_mesh import channel1, channel2, channel3, channel4
import pygbs.gbs as gbs
from pygbs import vtkplot as vbs
import pyams.yams as yams
from pytest import approx
import pytest
import vtk
from math import cos, isnan, pi, radians, sin
plot_on = bool(os.environ.get("YAMS_TESTS_PLOT"))  # interactive VTK plots, off by default

def config_solver(state, solver_case):
    solver_case.max_geom = state['max_geom']
    solver_case.gi.RF = state['relax_factor']
    solver_case.inlet.Ts = lambda l_rel : state['Ts_min'] + state['Ts_delta'] * sin(l_rel * pi)
    solver_case.inlet.Vm_moy = state['Vm_moy']


@pytest.mark.parametrize("state, expected", [
    ({
        "nu": 30,
        "nv": 21,
        "Vm_moy":30.,
        "Ts_min":300.,
        "Ts_delta":30,
        "max_geom":500,
        "relax_factor":0.05,
    },
    {
        "ral":1.4
    })
])


def test_solve_base_channel(channel2, state, expected):
    crv_lst = channel2
    knots = crv_lst[1].knots()

    nu = state['nu']
    nv = state['nv']

    pts, ni, nj, n_iso_ksi, n_iso_eth = yams.mesh_channel(crv_lst, knots, nv, nu)
    sgrid = gbs.make_structuredgrid(pts, ni, nj)

    solver_case = yams.SolverCase()
    solver_case.gi = yams.make_grid_info(sgrid)
    config_solver(state, solver_case)
    # With the default tol_rel_mf (1e-4), the stations' mass flow balance leaves
    # the stream lines a noise floor of 1.3e-5 to 2.5e-5 in mean relative
    # position, at or above tol_rel_pos (1e-5): the case converged only when the
    # noise dipped under it (279 iterations with clang -O3 on arm64, 1539 with
    # -ffp-contract=off, past max_geom on Linux x86_64; never at nu 32 or 34).
    # At 1e-7, the floor is 2.4e-8: 187 to 202 iterations for nu 26 to 34 and
    # nv 17 to 25, with -O3, -O0 and -ffp-contract=off alike.
    solver_case.tol_rel_mf = 1e-7

    yams.curvature_solver(solver_case)

    # did not converge before the stations' Vm was solved again when the secant
    # failed (stopped at 120 iterations)
    assert solver_case.converged
    assert solver_case.gi.g(0,0).Tt == approx( solver_case.gi.g(ni-1,0).Tt )
    assert solver_case.gi.g(0,int(nj/2)).Vm > solver_case.gi.g(ni-1,int(nj/2)).Vm *expected["ral"]
    assert solver_case.gi.g(0,int(nj/2)).Tt == approx( solver_case.gi.g(ni-1,int(nj/2)).Tt )
    if plot_on: 
        yams.plot(solver_case.gi.g,"Vm",False,True)
        yams.plot(solver_case.gi.g,"Ts",False)
        yams.plot(solver_case.gi.g,"cur",True)
        yams.plot_residual(solver_case.log)


@pytest.mark.xfail(reason="known failure on master: error on the structure of the solver case", strict=False)
def test_solve_mixed_channel( ):
    reader = vtk.vtkXMLStructuredGridReader()
    reader.SetFileName("C:/Users/sebastien/workspace/tbslib/tests/out/test_001.vts")
    reader.Update() 
    sgrid = reader.GetOutput()
    solver_case = yams.SolverCase()
    solver_case.gi = yams.make_grid_info(sgrid)

    yams.curvature_solver(solver_case)

    if plot_on: 
        yams.plot(solver_case.gi.g,"Vm",True,True)
        yams.plot_residual(solver_case.log)

@pytest.mark.parametrize("state, expected", [
    ({
        "nu": 15,
        "nv": 11,
        "Vm_moy":30.,
        "Ts_min":300.,
        "Ts_delta":15,
        "max_geom":500,
        "relax_factor":0.05,
        "k1":radians(0.),
        "k2":radians(30.),
    },
    {
        "beta1":radians(0.),
        "beta2":radians(30.),
    })
])

def test_solve_base_stator(channel2,state, expected):
    crv_lst = channel2
    knots = crv_lst[1].knots()

    nu = state['nu']
    nv = state['nv']

    pts, ni, nj, n_iso_ksi, n_iso_eth = yams.mesh_channel(crv_lst, knots, nv, nu)
    sgrid = gbs.make_structuredgrid(pts, ni, nj)

    blade_info = yams.BladeInfo()
    blade_info.i1 = int(ni/3.0)
    blade_info.i_s = int(ni/2.0)
    blade_info.i2 = int(2*ni/3.0)
    blade_info.mode = yams.MeridionalBladeMode.DIRECT

    solver_case = yams.make_solver_case(sgrid, [(blade_info, lambda m, l : (1-m) * state['k1'] + m *state['k2'] )])
    config_solver(state, solver_case)

    yams.curvature_solver(solver_case)

    for j in range(nj):
        assert solver_case.gi.g( blade_info.i2,j).bet == approx(expected['beta2'])
        assert solver_case.gi.g( blade_info.i1,j).bet == approx(expected['beta1'])

    if plot_on: 
        yams.plot(solver_case.gi.g,"Vu",True)
        yams.plot(solver_case.gi.g,"Vm",True)
        yams.plot(solver_case.gi.g,"Ts",True)
        yams.plot_residual(solver_case.log)

@pytest.mark.parametrize("state, expected", [
    ({
        "nu": 30,
        "nv": 21,
        "Vm_moy":100.,
        "Ts_min":300.,
        "Ts_delta":30.,
        "max_geom":500,
        "relax_factor":0.05,
        "k1":radians(0.),
        "k2":radians(30.),
        "rpm":5000,
    },
    {
        "beta1":radians(0.),
        "beta2":radians(30.),
    })
])


def test_solve_base_rotor(channel4,state, expected):
    crv_lst = channel4
    knots = crv_lst[1].knots()

    nu = state['nu']
    nv = state['nv']

    pts, ni, nj, n_iso_ksi, n_iso_eth = yams.mesh_channel(crv_lst, knots, nv, nu)
    sgrid = gbs.make_structuredgrid(pts, ni, nj)

    i1 = int(ni/3.0)
    i2 = int(2.0*ni/3.0)

    blade_info     = yams.BladeInfo()
    blade_info.i1  = i1
    blade_info.i_s = int(ni/2.0)
    blade_info.i2  = i2
    blade_info.mode= yams.MeridionalBladeMode.DESIGN_PSI
    blade_info.psi = lambda l : (1-l)*1.2+0.8 * l
    blade_info.omg = state['rpm'] / 30 * pi

    solver_case = yams.make_solver_case(sgrid, [(blade_info, lambda m, l : 0.)])
    config_solver(state, solver_case)

    yams.curvature_solver(solver_case)

    # did not converge before the stations' Vm was solved again when the secant
    # failed. Its residual has no floor at the default tol_rel_mf (it goes on
    # down to 1e-9): 204 to 211 iterations with -O3, -O0 and -ffp-contract=off,
    # 123 to 334 for nu 26 to 34, nv 17 to 25 and relax_factor 0.03 to 0.08
    assert solver_case.converged
    for j in range(nj):
        l   = solver_case.gi.g(i2,j).l / solver_case.gi.g(i2,nj-1 ).l
        U   = solver_case.gi.g(i2,j).y * blade_info.omg
        phi = ( solver_case.gi.g(i2,j).Vu - solver_case.gi.g(i1,j).Vu ) / U
        assert phi ==approx( blade_info.psi(l ) )


    if plot_on: 
        yams.plot(solver_case,"Pt",True)
        yams.plot(solver_case,"alf",True)
        yams.plot(solver_case,"Vm",True)
        yams.plot(solver_case,"Tt",True)
        yams.plot_residual(solver_case.log)


# The slip models, slip distributions, incidence blendings and deviation models come
# from a blade models plugin (the YAMS_BLADE_MODELS environment variable, or
# yams.load_blade_models): without one these tests are skipped.
needs_blade_models = pytest.mark.skipif(not yams.blade_models()["plugins"], reason="no blade models plugin (YAMS_BLADE_MODELS)")


def test_blade_models_registry():
    models = yams.blade_models()
    # yams' own distribution, whatever the plugins
    assert "linear" in models["slip_distribution"]
    with pytest.raises(ValueError):
        yams.slip_factor("nobody", 0., 12., 0.5, 1.)
    with pytest.raises(RuntimeError):
        yams.load_blade_models("/nonexistent/blade_models.so")
    b = yams.BladeInfo()
    assert not b.has_slip()
    b.set_slip_distribution("linear")
    with pytest.raises(ValueError):
        b.set_slip_distribution("nobody")
    with pytest.raises(ValueError):
        b.set_slip_model("nobody", 12., 0.5, 1.)
    assert yams.effective_blade_count(9, 9, 0.5) == 13.5


@needs_blade_models
def test_slip_models():
    models = yams.blade_models()
    for name in ("wiesner", "aungier", "qiu"):
        assert name in models["slip"]
    # Aungier, Centrifugal Compressors, eq. 4-7 to 4-10 worked by hand: 12 blades,
    # 30 deg of backsweep, r1 / r2 = 0.7; under the limit, Wiesner's value
    assert yams.slip_factor("aungier", -radians(30.), 12., 0.7, 1.) == approx(0.8328315, rel=1e-6)
    assert yams.slip_factor("aungier", -radians(30.), 12., 0.5, 1.) == approx(yams.slip_factor("wiesner", -radians(30.), 12., 0.5, 1.))
    assert yams.slip_factor("wiesner", 0., 12., 0.5, 1.) == approx(1. - 1. / 12.**0.7)
    # the default model
    assert yams.slip_factor("", 0., 12., 0.5, 1.) == yams.slip_factor("wiesner", 0., 12., 0.5, 1.)
    # Qiu, thin radial blades: F = cos(2 pi / Z)
    assert yams.slip_factor("qiu", 0., 8., 0.03, 0.078, phi2=0.186) == approx(1. - cos(pi / 4.) * pi / 8.)
    # outside a model's domain (not centrifugal): not a number
    assert isnan(yams.slip_factor("wiesner", 0.5, 12., 0.05, 0.05))

    # as BladeInfo.slip_flow takes them: (l, phi2, k2, dk_dm, sin_gamma, r2)
    b = yams.BladeInfo()
    b.omg = 1000.
    b.set_slip_model("aungier", 12., 0.7, 1.)
    assert b.has_slip()
    assert b.slip_flow(0.5, 0.3, -radians(30.), 0., 1., 1.) == approx(0.8328315, rel=1e-6)
    b.set_slip_distribution("casey_robinson")
    b.set_slip_distribution()
    b.set_incidence_blending()
    b.set_deviation_model("lieblein")
    b.slip_pitch = 2 * pi / 12
    b.incidence_pitch = 2 * pi / 12
    assert b.slip_pitch == approx(2 * pi / 12)


@pytest.mark.parametrize("slip_flow", [False, True])
def test_solve_rotor_slip(channel4, slip_flow):
    # a rotor in DIRECT mode without metal angle: Vu2 = sigma U2 at the trailing edge,
    # the slip factor given against the span or by a function of the flow
    crv_lst = channel4
    knots = crv_lst[1].knots()
    pts, ni, nj, n_iso_ksi, n_iso_eth = yams.mesh_channel(crv_lst, knots, 21, 30)
    sgrid = gbs.make_structuredgrid(pts, ni, nj)
    i1 = int(ni / 3.0)
    i2 = int(2.0 * ni / 3.0)

    blade_info = yams.BladeInfo()
    blade_info.i1 = i1
    blade_info.i_s = int(ni / 2.0)
    blade_info.i2 = i2
    blade_info.mode = yams.MeridionalBladeMode.DIRECT
    blade_info.omg = 5000 / 30 * pi
    sigma = lambda l: 0.9 - 0.05 * l
    seen = []
    if slip_flow:
        def model(l, phi2, k2, dk_dm, sin_gamma, r2):
            seen.append((phi2, k2, r2))
            return sigma(l)
        blade_info.slip_flow = model
    else:
        blade_info.slip = sigma

    solver_case = yams.make_solver_case(sgrid, [(blade_info, lambda m, l: 0.)])
    config_solver({"max_geom": 500, "relax_factor": 0.05, "Ts_min": 300., "Ts_delta": 30., "Vm_moy": 100.}, solver_case)
    yams.curvature_solver(solver_case)
    assert solver_case.converged
    g = solver_case.gi.g
    for j in range(nj):
        p = g(i2, j)
        l = p.l / g(i2, nj - 1).l
        assert p.Vu == approx(sigma(l) * p.y * blade_info.omg, rel=1e-6)
    if slip_flow:
        # the flow coefficient, the metal angle and the radius of the trailing edge
        phi2, k2, r2 = seen[-1]
        assert phi2 > 0.
        assert k2 == 0.
        assert r2 == approx(g(i2, nj - 1).y)
