import os
from test_mesh import channel1, channel2, channel3, channel4
import pygbs.gbs as gbs
from pygbs import vtkplot as vbs
import pyams.yams as yams
from pytest import approx
import pytest
import vtk
from math import pi, radians, sin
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
