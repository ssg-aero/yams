import math

from pygbs import gbs
from pyams import yams


def passage(stream, thickness, n_planes=11, n_pitch=5, blades=20, mass_flow=2.0):
    """A passage of flat plates along the stream line, its sheet thickness set by
    `thickness(solver, n_planes)`, solved."""
    pitch = 2 * math.pi / blades
    pts = [[j / (n_planes - 1), pitch * i / (n_pitch - 1)] for j in range(n_planes) for i in range(n_pitch)]
    solver = yams.BladeToBladeCurvatureSolver(pts, n_planes, stream, blades, 3, 7)
    solver.full_passage_mass_flow = mass_flow
    thickness(solver, n_planes)
    solver.computeW()
    return solver


def test_thickness_axial_same_as_radial_dr():
    # On an axial stream line the sheet thickness normal to it is the radial one
    axial = gbs.BSCurve2d([[0.0, 1.0], [1.0, 1.0]], [0.0, 0.0, 1.0, 1.0], 1)
    a = passage(axial, lambda s, n: s.setDr([0.1] * n))
    b = passage(axial, lambda s, n: s.setThickness([0.1] * n))
    assert a.converged and b.converged
    assert max(abs(x - y) for x, y in zip(a.data.W, b.data.W)) < 1e-12


def test_thickness_radial_stream_line():
    # A radial stream line, r from 1 to 2: its slope is 90 deg and, the sheet
    # thickness normal to it constant, rho W b r is: W halves from r = 1 to 2 (the
    # flow nearly incompressible at this speed)
    radial = gbs.BSCurve2d([[0.0, 1.0], [0.0, 2.0]], [0.0, 0.0, 1.0, 1.0], 1)
    s = passage(radial, lambda s, n: s.setThickness([0.1] * n))
    assert s.converged
    assert s.full_passage_mass_flow == 2.0
    assert all(abs(ph - math.pi / 2) < 1e-9 for ph in s.mesh.PH)
    ni, nj = s.dimensions
    w_in = s.data.W[ni // 2]
    w_out = s.data.W[ni // 2 + ni * (nj - 1)]
    assert abs(w_in / w_out - 2.0) < 0.01
