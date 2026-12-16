#include "yams_doctest.h"
#include <meridionalapi.h>
#include "rotor37_case.h"
#include "propeller_case.h"
#include "centrifugal_case.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <stdexcept>
#include <tuple>
#include <string>
#include <vector>
#include <limits>
#include <numbers>

namespace
{
    using yams::api::Curve2d;

    Curve2d straight(double z1, double r1, double z2, double r2)
    {
        return Curve2d{{{z1, r1}, {z2, r2}}, {0., 0., 1., 1.}, 1};
    }

    // Annulus with one rotor in DIRECT mode
    yams::api::Problem annulus_rotor()
    {
        constexpr double deg = std::numbers::pi / 180.;
        yams::api::Problem pb;
        pb.hub = straight(0., 0.5, 1., 0.5);
        pb.shroud = straight(0., 1.0, 1., 1.0);
        pb.rows.push_back({
            .name = "R1",
            .z_le = 0.4,
            .z_te = 0.6,
            .rpm = 500.,
            .blade_count = 20,
            .metal_angle = [deg](double m, double) { return ((1 - m) * -50. + m * -20.) * deg; },
        });
        pb.inlet.vm_mean = 30.;
        pb.inlet.Tt = [](double l) { return 288.15 + 10. * l; };
        pb.options.n_stations = 41;
        return pb;
    }
}

TEST_CASE("meridionalapi.rotor")
{
    auto pb = annulus_rotor();
    size_t calls{};
    auto res = yams::api::solve(pb, [&calls](size_t, double, double) { calls++; return true; });

    REQUIRE(res.status == yams::api::Status::Converged);
    REQUIRE(res.iterations > 0);
    REQUIRE(calls == res.iterations);
    REQUIRE(res.rows.size() == 1);

    const auto &g = *res.solver_case.gi->g;
    const auto [i_le, i_te] = res.rows[0];
    const size_t nj = g.nCols();
    REQUIRE(nj == pb.options.n_streams);
    for (size_t j = 0; j < nj; j++)
    {
        // edges on computing stations
        REQUIRE(g(i_le, j).x == doctest::Approx(0.4));
        REQUIRE(g(i_te, j).x == doctest::Approx(0.6));
        // flow leaves at the metal angle, rothalpy conserved, positive work
        REQUIRE(g(i_te, j).bet == doctest::Approx(-20. * std::numbers::pi / 180.));
        REQUIRE(g(i_te, j).I == doctest::Approx(g(i_le - 1, j).I).epsilon(1e-12));
        REQUIRE(g(i_te, j).H > g(i_le - 1, j).H);
    }
    // the inlet values are the totals, given at the initial (evenly spread) stream lines
    for (size_t j = 0; j < nj; j++)
    {
        const double l = double(j) / (nj - 1);
        REQUIRE(g(0, j).Tt == doctest::Approx(288.15 + 10. * l));
        REQUIRE(g(0, j).Pt == doctest::Approx(1.01325e5));
    }
}

TEST_CASE("meridionalapi.cancel")
{
    auto res = yams::api::solve(annulus_rotor(), [](size_t it, double, double) { return it < 3; });
    REQUIRE(res.status == yams::api::Status::Cancelled);
    REQUIRE(res.iterations == 3);
}

TEST_CASE("meridionalapi.cancel_on_converged_iteration")
{
    // a progress returning false at the very iteration that converges: the run
    // did converge, its status says so, not Cancelled
    const auto pb = annulus_rotor();
    const double tol = pb.options.tol_rel_pos;
    size_t calls = 0;
    auto res = yams::api::solve(pb, [&calls, tol](size_t, double, double r_moy)
                                {
                                    ++calls;
                                    return !(r_moy < tol);
                                });
    CHECK(res.status == yams::api::Status::Converged);
    CHECK(res.iterations == calls);
    CHECK(res.iterations < pb.options.max_geom);
    CHECK_FALSE(res.solver_case.cancelled);
}

TEST_CASE("meridionalapi.small_mass_flow")
{
    // The rotor annulus scaled down a thousand times (its blade speeds kept): its
    // mass flow is a millionth, 8.5e-5 kg/s, and its stream lines must lie where
    // the full size's do, relative to the span. The relocation's Newton used to
    // stop on an absolute residual of 1e-5 kg/s, 12 % of that mass flow: the
    // stream lines were 8.9e-5 of the span off.
    auto scaled = [](double s)
    {
        auto pb = annulus_rotor();
        pb.hub = straight(0., 0.5 * s, s, 0.5 * s);
        pb.shroud = straight(0., s, s, s);
        pb.rows[0].z_le *= s;
        pb.rows[0].z_te *= s;
        pb.rows[0].rpm /= s;
        return pb;
    };
    const auto full = yams::api::solve(scaled(1.));
    const auto small = yams::api::solve(scaled(1e-3));
    REQUIRE(full.status == yams::api::Status::Converged);
    REQUIRE(small.status == yams::api::Status::Converged);
    CHECK(small.solver_case.inlet.Mf == doctest::Approx(1e-6 * full.solver_case.inlet.Mf).epsilon(1e-9));
    const auto &gf = *full.solver_case.gi->g, &gs = *small.solver_case.gi->g;
    double off = 0.;
    for (size_t i = 0; i < gf.nRows(); i++)
        for (size_t j = 0; j < gf.nCols(); j++)
            off = std::max(off, std::abs(gs(i, j).y / 1e-3 - gf(i, j).y) / 0.5);
    CAPTURE(off);
    CHECK(off < 1e-5);
}

TEST_CASE("meridionalapi.inlet_vm_mean")
{
    // vm_mean is the inlet's mean meridional velocity: the mass flow at the
    // static density there (it was the density at Vm = 0, 10 % more mass flow
    // and a mean Vm of 171 m/s at 150), the given totals kept, with and without
    // swirl
    for (double vm : {50., 150.})
        for (double vu : {0., 100.})
        {
            CAPTURE(vm);
            CAPTURE(vu);
            yams::api::Problem pb;
            pb.hub = straight(0., 0.5, 1., 0.5);
            pb.shroud = straight(0., 1.0, 1., 1.0);
            pb.inlet.vm_mean = vm;
            pb.inlet.Vu = [vu](double) { return vu; };
            pb.options.n_stations = 11;
            const auto sc = yams::api::make_case(pb);
            // the mass flow: rho_s vm_mean over the annulus
            const double cp = pb.gas.cp, R = pb.gas.R, ga = pb.gas.gamma();
            const double Tt = 288.15, Pt = 1.01325e5;
            const double Ts = Tt - (vm * vm + vu * vu) / (2. * cp), Ps = Pt * std::pow(Ts / Tt, ga / (ga - 1.));
            CHECK(sc.inlet.Mf == doctest::Approx(Ps / R / Ts * vm * std::numbers::pi * 0.75).epsilon(1e-6));
            if (vm == 50. && vu == 100.)
                continue; // does not converge, with or without this (uniform swirl at a low Vm)
            const auto res = yams::api::solve(pb);
            REQUIRE(res.status == yams::api::Status::Converged);
            const auto &g = *res.solver_case.gi->g;
            const size_t nj = g.nCols();
            // the inlet's mean Vm over its area, and its totals
            double vm_r = 0., r = 0.;
            for (size_t j = 1; j < nj; j++)
            {
                const double dl = g(0, j).l - g(0, j - 1).l;
                vm_r += 0.5 * (g(0, j).Vm * g(0, j).y + g(0, j - 1).Vm * g(0, j - 1).y) * dl;
                r += 0.5 * (g(0, j).y + g(0, j - 1).y) * dl;
            }
            // with swirl, Vm is not uniform (radial equilibrium) nor the density
            // with it: 150.42 at 150 (it was 172.47)
            CHECK(vm_r / r == doctest::Approx(vm).epsilon(vu > 0. ? 5e-3 : 1e-4));
            // the totals given (Pt 1 Pa over with swirl, as before)
            for (size_t j = 0; j < nj; j++)
            {
                CHECK(g(0, j).Tt == doctest::Approx(Tt).epsilon(1e-9));
                CHECK(g(0, j).Pt == doctest::Approx(Pt).epsilon(2e-5));
            }
        }
    // the velocity takes all the total enthalpy: refused, said so
    yams::api::Problem pb;
    pb.hub = straight(0., 0.5, 1., 0.5);
    pb.shroud = straight(0., 1.0, 1., 1.0);
    pb.inlet.vm_mean = 600.;
    pb.inlet.Vu = [](double) { return 500.; };
    try
    {
        yams::api::make_case(pb);
        FAIL("Ts <= 0 accepted");
    }
    catch (const std::invalid_argument &e)
    {
        const std::string m = e.what();
        CAPTURE(m);
        CHECK(m.find("inlet static temperature") != std::string::npos);
        CHECK(m.find("is not positive") != std::string::npos);
        CHECK(m.find("lower vm_mean") != std::string::npos);
    }
    pb.inlet.vm_mean = 10.;
    pb.inlet.Vu = [](double) { return 800.; }; // the swirl alone
    CHECK_THROWS_AS(yams::api::make_case(pb), std::invalid_argument);
    pb.inlet.mass_flow = 10.;
    try
    {
        yams::api::make_case(pb);
        FAIL("Ts <= 0 accepted");
    }
    catch (const std::invalid_argument &e)
    {
        // the mass flow's Vm is not known yet: only the swirl to lower
        const std::string m = e.what();
        CAPTURE(m);
        CHECK(m.find("lower the swirl") != std::string::npos);
        CHECK(m.find("lower vm_mean") == std::string::npos);
    }

    // vm_mean past Mach 1 at the inlet (absolute; the mass flux peaks at the
    // meridional Mach number 1, a margin with swirl): its mass flow would be that of a lower,
    // subsonic velocity (the mass flux rho Vm decreases past it), refused
    pb.inlet.mass_flow.reset();
    for (auto [vm, vu, refused] : {std::tuple{300., 0., false}, {300., 100., true}, {400., 0., true}, {760., 0., true}})
    {
        CAPTURE(vm);
        CAPTURE(vu);
        pb.inlet.vm_mean = vm;
        pb.inlet.Vu = [vu](double) { return vu; };
        if (!refused)
        {
            CHECK_NOTHROW(yams::api::make_case(pb));
            continue;
        }
        try
        {
            yams::api::make_case(pb);
            FAIL("vm_mean past Mach 1 accepted");
        }
        catch (const std::invalid_argument &e)
        {
            const std::string m = e.what();
            CAPTURE(m);
            CHECK(m.find("reaches the speed of sound") != std::string::npos);
            CHECK(m.find("lower, subsonic velocity") != std::string::npos);
        }
    }
    // the same velocity as a mass flow is the solver's to hold (Choked)
    pb.inlet.mass_flow = 100.;
    CHECK_NOTHROW(yams::api::make_case(pb));
}

TEST_CASE("meridionalapi.invalid_problems")
{
    auto pb = annulus_rotor();
    pb.rows[0].z_te = 0.3; // trailing edge before leading edge
    REQUIRE_THROWS_AS(yams::api::make_case(pb), std::invalid_argument);

    pb = annulus_rotor();
    pb.rows[0].z_le = -0.1; // outside the channel
    REQUIRE_THROWS_AS(yams::api::make_case(pb), std::invalid_argument);

    pb = annulus_rotor();
    pb.rows[0].metal_angle = nullptr;
    REQUIRE_THROWS_AS(yams::api::make_case(pb), std::invalid_argument);

    pb = annulus_rotor();
    pb.hub = straight(1., 0.5, 0., 0.5); // z decreasing along the hub
    REQUIRE_THROWS_AS(yams::api::make_case(pb), std::invalid_argument);
}

TEST_CASE("meridionalapi.stations_on_hard_positions")
{
    // Bounds for which z_in + (z_out - z_in) * n / n rounds one ulp above z_out:
    // the outlet station must be z_out itself, not outside the channel.
    yams::api::Problem pb;
    pb.hub = straight(0.12, 0.5, 1.43, 0.5);
    pb.shroud = straight(0.12, 1.0, 1.43, 1.0);
    pb.options.n_stations = 21;
    auto sc = yams::api::make_case(pb);
    const auto &g = *sc.gi->g;
    REQUIRE(g.nRows() == 21);
    REQUIRE(g(0, 0).x == 0.12);
    REQUIRE(g(g.nRows() - 1, 0).x == 1.43);

    // row edges are exactly on their stations
    std::vector<yams::api::RowStations> rows;
    sc = yams::api::make_case(annulus_rotor(), &rows);
    REQUIRE((*sc.gi->g)(rows[0].i_le, 0).x == 0.4);
    REQUIRE((*sc.gi->g)(rows[0].i_te, 0).x == 0.6);
}

TEST_CASE("meridionalapi.empty_grid")
{
    // an empty grid is an explicit error, not a division by zero
    REQUIRE_THROWS_AS(yams::make_grid_info<double>(yams::MeridionalGrid<double>{}), std::invalid_argument);
    REQUIRE_THROWS_AS(
        yams::make_solver_case<double>(yams::MeridionalGrid<double>{}, std::vector<yams::BladeInfo<double>>{}),
        std::invalid_argument);
}

namespace
{
    // Distance from (z, r) to the polyline of the curve sampled at n + 1 points.
    double distance_to(const Curve2d &c, double z, double r, size_t n = 2000)
    {
        auto [u1, u2] = c.bounds();
        double d = std::numeric_limits<double>::max();
        auto a = c(u1);
        for (size_t k = 1; k <= n; k++)
        {
            auto b = c(u1 + (u2 - u1) * k / n);
            const double ex = b[0] - a[0], ey = b[1] - a[1], l2 = ex * ex + ey * ey;
            const double t = l2 > 0. ? std::clamp(((z - a[0]) * ex + (r - a[1]) * ey) / l2, 0., 1.) : 0.;
            d = std::min(d, std::hypot(a[0] + t * ex - z, a[1] + t * ey - r));
            a = b;
        }
        return d;
    }

    // The rotor with curved edges: a bowed leading edge, a leaning trailing edge.
    yams::api::Problem annulus_rotor_traces()
    {
        auto pb = annulus_rotor();
        pb.rows[0].le_trace = Curve2d{{{0.38, 0.5}, {0.34, 0.75}, {0.42, 1.0}}, {0., 0., 0., 1., 1., 1.}, 2};
        pb.rows[0].te_trace = straight(0.58, 0.5, 0.64, 1.0);
        pb.options.n_stations = 41;
        return pb;
    }
}

TEST_CASE("meridionalapi.edge_traces")
{
    const auto pb = annulus_rotor_traces();
    std::vector<yams::api::RowStations> rows;
    {
        // The edges' stations follow their traces, their ends on the walls; the
        // stations in between blend them.
        auto sc = yams::api::make_case(pb, &rows);
        const auto &g = *sc.gi->g;
        const size_t nj = g.nCols();
        const auto [i_le, i_te] = rows[0];
        REQUIRE(g(i_le, 0).x == doctest::Approx(0.38));
        REQUIRE(g(i_le, 0).y == doctest::Approx(0.5));
        REQUIRE(g(i_le, nj - 1).x == doctest::Approx(0.42));
        REQUIRE(g(i_le, nj - 1).y == doctest::Approx(1.0));
        for (size_t j = 0; j < nj; j++)
        {
            REQUIRE(distance_to(*pb.rows[0].le_trace, g(i_le, j).x, g(i_le, j).y) < 1e-4);
            REQUIRE(distance_to(*pb.rows[0].te_trace, g(i_te, j).x, g(i_te, j).y) < 1e-4);
            for (size_t i = 1; i < g.nRows(); i++)
                REQUIRE(g(i, j).x > g(i - 1, j).x);
        }
        // the bow: the middle of the leading edge upstream of its ends
        REQUIRE(g(i_le, nj / 2).x < 0.38);
        // the inlet and outlet stay at constant z
        for (size_t j = 0; j < nj; j++)
        {
            REQUIRE(g(0, j).x == 0.);
            REQUIRE(g(g.nRows() - 1, j).x == 1.);
        }
    }

    // A trace given from shroud to hub: the same grid.
    {
        auto pb2 = pb;
        auto poles = pb2.rows[0].le_trace->poles();
        std::reverse(poles.begin(), poles.end());
        pb2.rows[0].le_trace = Curve2d{poles, {0., 0., 0., 1., 1., 1.}, 2};
        auto a = yams::api::make_case(pb);
        auto b = yams::api::make_case(pb2);
        const auto &ga = *a.gi->g, &gb = *b.gi->g;
        for (size_t i = 0; i < ga.nRows(); i++)
            for (size_t j = 0; j < ga.nCols(); j++)
            {
                REQUIRE(gb(i, j).x == doctest::Approx(ga(i, j).x));
                REQUIRE(gb(i, j).y == doctest::Approx(ga(i, j).y));
            }
    }

    // Solved: the stream lines move along the stations, which keep their shape; the
    // flow leaves at the metal angle, rothalpy conserved.
    {
        auto res = yams::api::solve(pb);
        REQUIRE(res.status == yams::api::Status::Converged);
        const auto &g = *res.solver_case.gi->g;
        const auto [i_le, i_te] = res.rows[0];
        for (size_t j = 0; j < g.nCols(); j++)
        {
            // as close as before solving: the stations keep their shapes
            REQUIRE(distance_to(*pb.rows[0].le_trace, g(i_le, j).x, g(i_le, j).y) < 1e-4);
            REQUIRE(distance_to(*pb.rows[0].te_trace, g(i_te, j).x, g(i_te, j).y) < 1e-6);
            REQUIRE(g(i_te, j).bet == doctest::Approx(-20. * std::numbers::pi / 180.));
            REQUIRE(g(i_te, j).I == doctest::Approx(g(i_le - 1, j).I).epsilon(1e-12));
        }
    }

    // Edges that cross: refused.
    {
        auto bad = pb;
        bad.rows[0].te_trace = straight(0.6, 0.5, 0.36, 1.0);
        REQUIRE_THROWS_AS(yams::api::make_case(bad), std::invalid_argument);
    }
}

TEST_CASE("meridionalapi.edge_traces_off_the_walls")
{
    // The same edges, their traces going beyond the walls or stopping short of them
    // (a tip gap): the stations are the same, on the part between hub and shroud.
    const auto pb = annulus_rotor_traces();
    const auto ref = yams::api::make_case(pb);
    const auto &g_ref = *ref.gi->g;
    // the trailing edge's line: z = 0.58 + 0.12 (r - 0.5)
    auto te = [](double r1, double r2) { return straight(0.58 + 0.12 * (r1 - 0.5), r1, 0.58 + 0.12 * (r2 - 0.5), r2); };
    for (const auto &trace : {te(0.4, 1.1), te(0.52, 0.97), te(1.1, 0.52)})
    {
        auto pb2 = pb;
        pb2.rows[0].te_trace = trace;
        const auto sc = yams::api::make_case(pb2);
        const auto &g = *sc.gi->g;
        REQUIRE(g.nRows() == g_ref.nRows());
        for (size_t i = 0; i < g.nRows(); i++)
            for (size_t j = 0; j < g.nCols(); j++)
            {
                REQUIRE(g(i, j).x == doctest::Approx(g_ref(i, j).x).epsilon(1e-9));
                REQUIRE(g(i, j).y == doctest::Approx(g_ref(i, j).y).epsilon(1e-9));
            }
    }

    // a trace that is not across the channel
    auto bad = pb;
    bad.rows[0].te_trace = straight(0.58, 1.2, 0.64, 1.5);
    REQUIRE_THROWS_AS(yams::api::make_case(bad), std::invalid_argument);
}

TEST_CASE("meridionalapi.edge_trace_and_constant_z")
{
    // A row with one edge along its trace and the other at constant z
    auto pb = annulus_rotor_traces();
    pb.rows[0].te_trace.reset();
    std::vector<yams::api::RowStations> rows;
    const auto sc = yams::api::make_case(pb, &rows);
    const auto &g = *sc.gi->g;
    for (size_t j = 0; j < g.nCols(); j++)
    {
        REQUIRE(distance_to(*pb.rows[0].le_trace, g(rows[0].i_le, j).x, g(rows[0].i_le, j).y) < 1e-4);
        REQUIRE(g(rows[0].i_te, j).x == 0.6);
    }
}

TEST_CASE("meridionalapi.stations_inside_the_channel")
{
    // A hub with a bump and a leading edge leaning back over it: the line between the
    // trace's ends goes through the hub downstream of the bump. The station is the
    // part of the trace from the shroud down to the hub, and every station stays
    // between the walls.
    auto pb = annulus_rotor();
    pb.hub = Curve2d{{{0., 0.5}, {0.5, 0.9}, {1., 0.5}}, {0., 0., 0., 1., 1., 1.}, 2};
    pb.rows[0].le_trace = straight(0.9, 0.572, 0.1, 1.0);
    // a test of the cut only: the trace and the stations next to it lie almost along
    // the hub flow (cos(phi + gamma) down to 0.085), which the default threshold refuses
    pb.options.min_crossing_cos = 0.05;
    pb.rows[0].z_te = 0.95;
    std::vector<yams::api::RowStations> rows;
    const auto sc = yams::api::make_case(pb, &rows);
    const auto &g = *sc.gi->g;
    const yams::api::detail::Wall hub{pb.hub, "hub"};
    REQUIRE(g(rows[0].i_le, 0).x < 0.8); // cut where the trace first meets the hub
    for (size_t i = 0; i < g.nRows(); i++)
        for (size_t j = 1; j < g.nCols(); j++)
        {
            REQUIRE(g(i, j).y > hub.r(g(i, j).x));
            REQUIRE(g(i, j).y <= 1.0);
        }
}

namespace
{
    // A vaneless radial diffuser, width b from r1 to r2, the flow going outwards:
    // the hub at z = b, the shroud at z = 0 (on the left of the hub going downstream).
    yams::api::Problem radial_diffuser(double b = 0.02, double r1 = 0.1, double r2 = 0.2)
    {
        yams::api::Problem pb;
        pb.hub = straight(b, r1, b, r2);
        pb.shroud = straight(0., r1, 0., r2);
        pb.inlet.vm_mean = 50.;
        pb.inlet.Vu = [](double) { return 100.; };
        pb.options.n_stations = 31;
        return pb;
    }
}

TEST_CASE("meridionalapi.stations_by_feet")
{
    // The annulus with its inlet and outlet given by their feet at the walls' ends:
    // the walls followed by their arc lengths, proportional to z on these straight
    // walls, give the grid and the solution of the stations by z.
    const auto pb_z = annulus_rotor();
    auto pb_feet = pb_z;
    pb_feet.inlet_station = yams::api::Station{.hub = 0., .shroud = 0.};
    pb_feet.outlet_station = yams::api::Station{.hub = 1., .shroud = 1.};
    {
        const auto a = yams::api::make_case(pb_z), b = yams::api::make_case(pb_feet);
        const auto &ga = *a.gi->g, &gb = *b.gi->g;
        REQUIRE(ga.nRows() == gb.nRows());
        for (size_t i = 0; i < ga.nRows(); i++)
            for (size_t j = 0; j < ga.nCols(); j++)
            {
                REQUIRE(gb(i, j).x == doctest::Approx(ga(i, j).x).epsilon(1e-12));
                REQUIRE(gb(i, j).y == doctest::Approx(ga(i, j).y).epsilon(1e-12));
            }
        const auto ra = yams::api::solve(pb_z), rb = yams::api::solve(pb_feet);
        REQUIRE(rb.status == yams::api::Status::Converged);
        const auto &sa = *ra.solver_case.gi->g, &sb = *rb.solver_case.gi->g;
        for (size_t k = 0; k < sa.size(); k++)
        {
            REQUIRE((sb.begin() + k)->Vm == doctest::Approx((sa.begin() + k)->Vm).epsilon(1e-6));
            REQUIRE((sb.begin() + k)->Vu == doctest::Approx((sa.begin() + k)->Vu).epsilon(1e-6));
        }
    }

    // A mixed channel (cones), the inlet and outlet leaning: their ends at the feet,
    // the walls' points at those normalised parameters.
    {
        yams::api::Problem pb;
        pb.hub = straight(0., 0.5, 1., 0.8);
        pb.shroud = straight(0., 1.0, 1., 1.1);
        pb.inlet_station = yams::api::Station{.hub = 0.1, .shroud = 0.2};
        pb.outlet_station = yams::api::Station{.hub = 0.9, .shroud = 0.7};
        pb.options.n_stations = 21;
        const auto sc = yams::api::make_case(pb);
        const auto &g = *sc.gi->g;
        const size_t ni = g.nRows(), nj = g.nCols();
        REQUIRE(g(0, 0).x == doctest::Approx(0.1));
        REQUIRE(g(0, 0).y == doctest::Approx(0.53));
        REQUIRE(g(0, nj - 1).x == doctest::Approx(0.2));
        REQUIRE(g(0, nj - 1).y == doctest::Approx(1.02));
        REQUIRE(g(ni - 1, 0).x == doctest::Approx(0.9));
        REQUIRE(g(ni - 1, nj - 1).x == doctest::Approx(0.7));
        // the stations in between: their feet evenly spread along each wall
        for (size_t i = 1; i < ni; i++)
        {
            REQUIRE(g(i, 0).x - g(i - 1, 0).x == doctest::Approx(0.8 / (ni - 1)));
            REQUIRE(g(i, nj - 1).x - g(i - 1, nj - 1).x == doctest::Approx(0.5 / (ni - 1)));
        }
        REQUIRE(yams::api::solve(pb).status == yams::api::Status::Converged);
    }

    // A station given by its shape: the part of the curve between the walls.
    {
        auto pb = pb_feet;
        pb.outlet_station = yams::api::Station{.shape = straight(0.9, 0.4, 0.95, 1.2)};
        const auto sc = yams::api::make_case(pb);
        const auto &g = *sc.gi->g;
        const size_t ni = g.nRows(), nj = g.nCols();
        REQUIRE(g(ni - 1, 0).x == doctest::Approx(0.9 + 0.05 * 0.1 / 0.8));
        REQUIRE(g(ni - 1, 0).y == doctest::Approx(0.5));
        REQUIRE(g(ni - 1, nj - 1).x == doctest::Approx(0.9 + 0.05 * 0.6 / 0.8));
        REQUIRE(g(ni - 1, nj - 1).y == doctest::Approx(1.0));
    }
}

TEST_CASE("meridionalapi.stations_by_feet_refused")
{
    auto pb = annulus_rotor();
    pb.inlet_station = yams::api::Station{.hub = 0., .shroud = 0.};
    REQUIRE_NOTHROW(yams::api::make_case(pb));

    // a foot outside [0, 1]
    auto bad = pb;
    bad.outlet_station = yams::api::Station{.hub = 1.2, .shroud = 1.};
    REQUIRE_THROWS_AS(yams::api::make_case(bad), std::invalid_argument);
    // the outlet upstream of the row's trailing edge (z = 0.6)
    bad = pb;
    bad.outlet_station = yams::api::Station{.hub = 0.5, .shroud = 0.5};
    REQUIRE_THROWS_AS(yams::api::make_case(bad), std::invalid_argument);
    // the inlet's feet crossing the row's leading edge on one wall
    bad = pb;
    bad.inlet_station = yams::api::Station{.hub = 0., .shroud = 0.5};
    REQUIRE_THROWS_AS(yams::api::make_case(bad), std::invalid_argument);
    // the hub going the other way
    bad = pb;
    bad.hub = straight(1., 0.5, 0., 0.5);
    REQUIRE_THROWS_AS(yams::api::make_case(bad), std::invalid_argument);
    // the shroud on the right of the hub (the walls swapped)
    bad = pb;
    std::swap(bad.hub, bad.shroud);
    REQUIRE_THROWS_AS(yams::api::make_case(bad), std::invalid_argument);
    // a radial channel whose shroud is at larger z: on the right of the hub, the
    // flow going outwards
    bad = pb;
    bad.rows.clear();
    bad.hub = straight(0., 0.1, 0., 0.2);
    bad.shroud = straight(0.02, 0.1, 0.02, 0.2);
    REQUIRE_THROWS_AS(yams::api::make_case(bad), std::invalid_argument);
}

TEST_CASE("meridionalapi.constant_z_edge_along_the_arc_length")
{
    // Walls followed by their arc lengths: a row edge without a trace is the
    // station of constant z, which each wall must reach once.
    yams::api::Problem pb;
    pb.hub = Curve2d{{{0., 0.5}, {0.5, 0.7}, {1., 0.5}}, {0., 0., 0., 1., 1., 1.}, 2};
    pb.shroud = straight(0., 1.0, 1., 1.0);
    pb.outlet_station = yams::api::Station{.hub = 1., .shroud = 1.};
    pb.rows.push_back({.name = "R1", .z_le = 0.3, .z_te = 0.45, .rpm = 500., .blade_count = 20,
                       .metal_angle = [](double m, double) { return -0.8 + 0.4 * m; }});
    std::vector<yams::api::RowStations> rows;
    const auto sc = yams::api::make_case(pb, &rows);
    const auto &g = *sc.gi->g;
    for (size_t j = 0; j < g.nCols(); j++)
    {
        REQUIRE(g(rows[0].i_le, j).x == doctest::Approx(0.3).epsilon(1e-12));
        REQUIRE(g(rows[0].i_te, j).x == doctest::Approx(0.45).epsilon(1e-12));
    }
    // a z the shroud comes back to: refused (walls bent back past the radial)
    auto bad = pb;
    bad.hub = Curve2d{{{0., 0.5}, {1., 0.5}, {0.8, 1.5}}, {0., 0., 0.5, 1., 1.}, 1};
    bad.shroud = Curve2d{{{0., 0.7}, {0.8, 0.7}, {0.6, 1.5}}, {0., 0., 0.5, 1., 1.}, 1};
    bad.rows[0].z_le = 0.75;
    bad.rows[0].z_te = 0.78;
    REQUIRE_THROWS_AS(yams::api::make_case(bad), std::invalid_argument);
    // ... but not where both walls reach it once
    bad.rows[0].z_le = 0.3;
    bad.rows[0].z_te = 0.5;
    REQUIRE_NOTHROW(yams::api::make_case(bad));
}

TEST_CASE("meridionalapi.radial_diffuser")
{
    // A vaneless radial diffuser: the stations are the segments between the walls'
    // points of equal radius (axial), the flow crosses them radially. With no
    // curvature, the radial equilibrium along the axial stations is uniform; the mass
    // flow and the angular momentum are conserved: rho Vm r and r Vu constant.
    auto pb = radial_diffuser();
    for (bool compressible : {false, true})
    {
        CAPTURE(compressible);
        pb.options.compressible = compressible;
        const auto res = yams::api::solve(pb);
        REQUIRE(res.status == yams::api::Status::Converged);
        const auto &g = *res.solver_case.gi->g;
        const size_t ni = g.nRows(), nj = g.nCols();
        REQUIRE(ni == 31);
        const auto &in = g(0, nj / 2);
        for (size_t i = 0; i < ni; i++)
            for (size_t j = 0; j < nj; j++)
            {
                const auto &p = g(i, j);
                // axial stations at radii evenly spread, from the hub (z = b) to the shroud
                REQUIRE(p.y == doctest::Approx(0.1 + 0.1 * i / (ni - 1)));
                // the stream lines evenly spread (to the solver's tolerance on positions)
                REQUIRE(std::abs(p.x - 0.02 * (1. - double(j) / (nj - 1))) < 1e-4 * 0.02);
                REQUIRE(p.rho * p.Vm * p.y == doctest::Approx(in.rho * in.Vm * in.y).epsilon(1e-3));
                REQUIRE(p.Vu * p.y == doctest::Approx(10.).epsilon(1e-9));
                REQUIRE(p.Tt == doctest::Approx(in.Tt).epsilon(1e-9));
                REQUIRE(p.Pt == doctest::Approx(in.Pt).epsilon(1e-6));
            }
        if (!compressible)
            for (size_t i = 0; i < ni; i++)
                REQUIRE(g(i, nj / 2).Vm == doctest::Approx(50. * 0.1 / g(i, nj / 2).y).epsilon(1e-9));
    }
}

TEST_CASE("meridionalapi.centrifugal_stations")
{
    // Turbo Blade Forge's centrifugal impeller and its vaneless diffuser: the walls
    // turn from axial to radial, z constant along the radial part. The trailing edge
    // trace is axial, at R2, z decreasing from the hub to the shroud; the inlet and the
    // outlet are between the walls' ends.
    using yams::tests::centrifugal_r2;
    using yams::tests::centrifugal_r3;
    const auto pb = yams::tests::centrifugal_problem();
    std::vector<yams::api::RowStations> rows;
    const auto sc = yams::api::make_case(pb, &rows);
    const auto &g = *sc.gi->g;
    const size_t ni = g.nRows(), nj = g.nCols();
    const auto [i_le, i_te] = rows[0];
    for (size_t j = 0; j < nj; j++)
    {
        const double t = double(j) / (nj - 1);
        REQUIRE(g(0, j).x == doctest::Approx(-0.0165));
        REQUIRE(g(i_le, j).x == doctest::Approx(0.).scale(1.));
        REQUIRE(g(i_le, j).y == doctest::Approx(0.012 + t * 0.021));
        REQUIRE(g(i_te, j).y == doctest::Approx(centrifugal_r2));
        REQUIRE(g(i_te, j).x == doctest::Approx(0.035 - t * 0.005));
        REQUIRE(g(ni - 1, j).y == doctest::Approx(centrifugal_r3));
        // in the diffuser, axial stations at radii going up
        for (size_t i = i_te + 1; i < ni; i++)
        {
            REQUIRE(g(i, j).x == doctest::Approx(0.035 - t * 0.005));
            REQUIRE(g(i, j).y > g(i - 1, j).y);
        }
    }
    // the stations between the blade's edges leave the hub and the shroud evenly
    // spread along them: each one's feet further along both walls
    for (size_t i = 1; i < ni; i++)
    {
        const auto step = [&](size_t j) { return std::hypot(g(i, j).x - g(i - 1, j).x, g(i, j).y - g(i - 1, j).y); };
        REQUIRE(step(0) > 0.);
        REQUIRE(step(nj - 1) > 0.);
    }

    // The trace given from the shroud to the hub, or leaning and going beyond the
    // walls: the station's part between them.
    {
        auto pb2 = pb;
        pb2.rows[0].te_trace = yams::api::Curve2d{{{0.030, centrifugal_r2}, {0.035, centrifugal_r2}}, {0., 0., 1., 1.}, 1};
        const auto sc2 = yams::api::make_case(pb2);
        const auto &g2 = *sc2.gi->g;
        for (size_t i = 0; i < ni; i++)
            for (size_t j = 0; j < nj; j++)
            {
                REQUIRE(g2(i, j).x == doctest::Approx(g(i, j).x));
                REQUIRE(g2(i, j).y == doctest::Approx(g(i, j).y));
            }
        pb2.rows[0].te_trace = yams::api::Curve2d{{{0.036, 0.049}, {0.029, 0.052}}, {0., 0., 1., 1.}, 1};
        std::vector<yams::api::RowStations> rows2;
        const auto sc3 = yams::api::make_case(pb2, &rows2);
        const auto &g3 = *sc3.gi->g;
        const size_t i3 = rows2[0].i_te;
        // on the trace: r = 0.049 + 3 / 7 (0.036 - z)
        for (size_t j = 0; j < nj; j++)
            REQUIRE(g3(i3, j).y == doctest::Approx(0.049 + 3. / 7. * (0.036 - g3(i3, j).x)));
        REQUIRE(g3(i3, 0).x == doctest::Approx(0.035));
        REQUIRE(g3(i3, nj - 1).x == doctest::Approx(0.030));
    }

    // The trailing edge at the outlet's z, without its trace: the hub is at that z
    // all along its radial part, a station of constant z is not one there.
    {
        auto bad = pb;
        bad.rows[0].te_trace.reset();
        bad.rows[0].z_te = 0.035;
        REQUIRE_THROWS_AS(yams::api::make_case(bad), std::invalid_argument);
    }
}

TEST_CASE("meridionalapi.centrifugal")
{
    // The centrifugal impeller and its vaneless diffuser solved: the radial
    // equilibrium along stations axial in the radial part (gamma = -90 deg), slanted
    // in the bend.
    using yams::tests::centrifugal_r2;
    constexpr double deg = std::numbers::pi / 180.;

    // The flow conserved along each stream line where no blade works on it: total
    // temperature, pressure, angular momentum (between stations i1 and i2)
    auto conserved = [](const yams::MeridionalGrid<double> &g, size_t i1, size_t i2)
    {
        for (size_t i = i1 + 1; i <= i2; i++)
            for (size_t j = 0; j < g.nCols(); j++)
            {
                REQUIRE(g(i, j).Tt == doctest::Approx(g(i1, j).Tt).epsilon(1e-9));
                REQUIRE(g(i, j).Pt == doctest::Approx(g(i1, j).Pt).epsilon(1e-6));
                REQUIRE(g(i, j).y * g(i, j).Vu == doctest::Approx(g(i1, j).y * g(i1, j).Vu).epsilon(1e-6));
            }
    };

    // The channel without the blades: the bend from axial to radial turns the flow
    // about the shroud (its centre of curvature on the shroud's side), faster along
    // the shroud than along the hub; in the radial diffuser, with no curvature, a
    // source flow: rho Vm r the same along both, the station's feet at different
    // radii (Vm alike along them only when the meridional gradient was left out).
    {
        auto pb = yams::tests::centrifugal_problem();
        pb.rows.clear();
        pb.inlet.Vu = [](double) { return 20.; };
        const auto res = yams::api::solve(pb);
        REQUIRE(res.status == yams::api::Status::Converged);
        REQUIRE(res.mass_flow_error < 1e-3);
        const auto &g = *res.solver_case.gi->g;
        const size_t ni = g.nRows(), nj = g.nCols();
        conserved(g, 0, ni - 1);
        for (size_t i = 0; i < ni; i++)
        {
            CAPTURE(i);
            // in the bend: the stations whose foot on the hub is at r = 0.015 to 0.035
            if (g(i, 0).y > 0.015 && g(i, 0).y < 0.035)
                REQUIRE(g(i, nj - 1).Vm > 1.4 * g(i, 0).Vm);
            // in the diffuser, from 0.055
            if (g(i, 0).y > 0.055)
            {
                const auto &h = g(i, 0), &s = g(i, nj - 1);
                REQUIRE(s.rho * s.Vm * s.y == doctest::Approx(h.rho * h.Vm * h.y).epsilon(0.005));
            }
        }
    }

    // The impeller: at its design speed, incompressible; at half its speed,
    // compressible. The flow leaves the blades at their metal angle with the work of
    // Euler (rothalpy conserved), conserved through the diffuser.
    for (auto [rpm, vm, compressible] : {std::tuple{80000., 85., false}, std::tuple{40000., 45., true}})
    {
        CAPTURE(rpm);
        auto pb = yams::tests::centrifugal_problem();
        pb.rows[0].rpm = rpm;
        pb.inlet.vm_mean = vm;
        pb.options.compressible = compressible;
        const auto res = yams::api::solve(pb);
        CAPTURE(res.divergence);
        REQUIRE(res.status == yams::api::Status::Converged);
        REQUIRE(res.mass_flow_error < 1e-3);
        const auto &g = *res.solver_case.gi->g;
        const size_t ni = g.nRows(), nj = g.nCols();
        const auto [i_le, i_te] = res.rows[0];
        const double omega = rpm * std::numbers::pi / 30.;
        for (size_t j = 0; j < nj; j++)
        {
            const auto &in = g(i_le - 1, j), &out = g(i_te, j);
            REQUIRE(out.y == doctest::Approx(centrifugal_r2));
            REQUIRE(out.bet == doctest::Approx(-30. * deg).epsilon(1e-6));
            REQUIRE(out.I == doctest::Approx(in.I).epsilon(1e-12));
            // Euler's work: H2 - H1 = omega (r2 Vu2 - r1 Vu1), backswept: Vu2 < U2
            REQUIRE(out.H - in.H == doctest::Approx(omega * (out.y * out.Vu - in.y * in.Vu)).epsilon(1e-9));
            REQUIRE(out.Vu > 0.);
            REQUIRE(out.Vu < omega * out.y);
        }
        conserved(g, i_te, ni - 1);
    }
}

TEST_CASE("meridionalapi.station_spacing")
{
    // 21 stations on a channel of length 1 and span 0.5: 0.05 / 0.5
    auto pb = annulus_rotor();
    pb.options.n_stations = 21;
    pb.options.max_geom = 1;
    REQUIRE(yams::api::solve(pb).station_spacing == doctest::Approx(0.1));
}

TEST_CASE("parallel.par_for")
{
    // every call is made, and the failure of the lowest index is the one rethrown
    std::vector<int> calls(8, 0);
    auto f = [&calls](size_t i)
    {
        calls[i]++;
        if (i == 5 || i == 2)
            throw std::runtime_error(std::to_string(i));
    };
    REQUIRE_THROWS_WITH_AS(yams::detail::par_for(calls.size(), f), "2", std::runtime_error);
    REQUIRE(calls == std::vector<int>(8, 1));
    REQUIRE_NOTHROW(yams::detail::par_for(0, f));
}

TEST_CASE("meridionalapi.diverged")
{
    // Stations much closer than the span, with a fixed relaxation: the stream
    // lines become unstable and cross. The run ends as diverged, with the reason,
    // rather than by an exception from the solver's middle, and gives the grid of
    // its last complete iteration.
    auto pb = annulus_rotor();
    pb.options.n_stations = 121;
    pb.options.local_relaxation = false;
    const auto res = yams::api::solve(pb);
    REQUIRE(res.status == yams::api::Status::Diverged);
    REQUIRE(res.solver_case.diverged);
    REQUIRE_FALSE(res.solver_case.converged);
    REQUIRE(res.divergence.find("cross") != std::string::npos);
    REQUIRE(res.iterations > 0);
    REQUIRE(res.iterations < pb.options.max_geom);
    REQUIRE(res.residual_max.size() == res.iterations);
    for (double r : res.residual_max)
        REQUIRE(std::isfinite(r));

    const auto &g = *res.solver_case.gi->g;
    for (size_t i = 0; i < g.nRows(); i++)
        for (size_t j = 1; j < g.nCols(); j++)
        {
            // the stream lines in order from hub to shroud
            REQUIRE(g(i, j).y > g(i, j - 1).y);
            // the abscissas are those of these positions
            const double dl = std::hypot(g(i, j).x - g(i, j - 1).x, g(i, j).y - g(i, j - 1).y);
            REQUIRE(g(i, j).l - g(i, j - 1).l == doctest::Approx(dl).epsilon(1e-9));
        }

    // the same case solves again from scratch: the status is this run's
    auto pb2 = annulus_rotor();
    pb2.options.n_stations = 21;
    REQUIRE(yams::api::solve(pb2).status == yams::api::Status::Converged);
}

TEST_CASE("meridionalapi.diverged_mass_flow")
{
    // Turbo Blade Forge's propeller, its metal angles in Turbo Blade Forge's sign,
    // opposite to yams' (propeller_case.h): the row must turn the flow from -79 deg
    // to +83 deg at the tip, an unphysical input. The static temperature goes to
    // zero and a station's mass flow is no longer finite (after some thousands of
    // iterations), or the stream lines cross first: which one depends on the
    // rounding (compiler, optimizations). Either way the run ends as diverged, with
    // the reason, rather than by the exception of an interpolation of these values
    // ("singular collocation system"). The test balance_massflow_not_finite below
    // is the one that covers the mass flow path itself.
    for (size_t n_stations : {31, 15})
    {
        CAPTURE(n_stations);
        auto pb = yams::tests::propeller_problem();
        pb.options.n_stations = n_stations;
        yams::api::Result res;
        REQUIRE_NOTHROW(res = yams::api::solve(pb));
        CAPTURE(res.divergence);
        REQUIRE(res.status == yams::api::Status::Diverged);
        REQUIRE((res.divergence.find("mass flow") != std::string::npos ||
                 res.divergence.find("cross") != std::string::npos));
        REQUIRE(res.iterations > 0);
        REQUIRE(res.iterations < pb.options.max_geom);
        // the grid of the last complete iteration: positions finite, in order
        const auto &g = *res.solver_case.gi->g;
        for (size_t i = 0; i < g.nRows(); i++)
            for (size_t j = 1; j < g.nCols(); j++)
            {
                REQUIRE(std::isfinite(g(i, j).x));
                REQUIRE(g(i, j).y > g(i, j - 1).y);
            }
    }
}

TEST_CASE("meridionalapi.balance_massflow_not_finite")
{
    // A station whose mass flow is not finite, or not positive, cannot be
    // balanced: a divergence (the run ends on it), not the interpolation's error.
    auto sc = yams::api::make_case(annulus_rotor());
    auto &g = *sc.gi->g;
    const size_t nj = g.nCols();
    auto set_q = [&](double scale)
    {
        for (size_t i = 0; i < g.nRows(); i++)
            for (size_t j = 0; j < nj; j++)
                g(i, j).q = double(j) / (nj - 1);
        for (size_t j = 0; j < nj; j++)
            g(3, j).q *= scale;
    };
    for (double scale : {std::numeric_limits<double>::quiet_NaN(), 0., -1., std::numeric_limits<double>::infinity()})
    {
        CAPTURE(scale);
        set_q(scale);
        REQUIRE_THROWS_AS(yams::balance_massflow(sc, 3), yams::SolverDivergence);
    }
    // one inner value not finite
    set_q(1.);
    g(3, nj / 2).q = std::numeric_limits<double>::quiet_NaN();
    REQUIRE_THROWS_AS(yams::balance_massflow(sc, 3), yams::SolverDivergence);
}

TEST_CASE("meridionalapi.local_relaxation")
{
    // Stations at 0.0125 of the span: a fixed relaxation of 0.05 diverges, the
    // relaxation at each station from its aspect ratio converges, close to the
    // solution of a coarser grid (within its discretisation error). With the
    // most stable curvature, for the fewest iterations.
    auto pb = annulus_rotor();
    pb.options.n_stations = 81;
    pb.options.curvature = yams::CurvatureMethod::DoubleDifferentiation;
    pb.options.local_relaxation = false;
    // unstable: the stream lines cross or keep oscillating, whichever comes first
    REQUIRE(yams::api::solve(pb).status != yams::api::Status::Converged);

    pb.options.local_relaxation = true;
    const auto fine = yams::api::solve(pb);
    REQUIRE(fine.status == yams::api::Status::Converged);
    pb.options.n_stations = 41;
    const auto coarse = yams::api::solve(pb);
    REQUIRE(coarse.status == yams::api::Status::Converged);
    // fewer iterations on the coarser grid: its stations need less relaxation
    REQUIRE(coarse.iterations < fine.iterations);

    // same flow at the outlet, on each stream line
    const auto &gf = *fine.solver_case.gi->g, &gc = *coarse.solver_case.gi->g;
    const size_t nj = gf.nCols();
    for (size_t j = 0; j < nj; j++)
    {
        const auto &pf = gf(gf.nRows() - 1, j), &pc = gc(gc.nRows() - 1, j);
        CHECK(pf.y == doctest::Approx(pc.y).epsilon(2e-3));
        // at the hub, Vm differs by 0.8 to 1.5 % between the two grids depending on
        // where each run stops converging (as much before vm_mean's mass flow took
        // the static density): 2 %
        CHECK(pf.Vm == doctest::Approx(pc.Vm).epsilon(2e-2));
        CHECK(pf.Tt == doctest::Approx(pc.Tt).epsilon(1e-4));
    }

    // the factor of a station: Wilkinson's optimum from its spacing and Mach number
    auto gi = *fine.solver_case.gi;
    const size_t i = gf.nRows() / 2;
    double dm = std::numeric_limits<double>::max(), Mm2 = 0.;
    for (size_t j = 0; j < nj; j++)
    {
        const auto &gp = gf(i, j);
        dm = std::min({dm, gp.m - gf(i - 1, j).m, gf(i + 1, j).m - gp.m});
        Mm2 += gp.Vm * gp.Vm / (gp.ga * gi.R * gp.Ts) / nj;
    }
    const double A = gf(i, nj - 1).l / dm;
    // the curvature method's constant, by default
    const double B = yams::api::default_relax_constant(yams::CurvatureMethod::DoubleDifferentiation);
    REQUIRE(gi.RF_B == B);
    REQUIRE(Mm2 < gi.RF_Mm2_max);
    CHECK(yams::station_relaxation(gi, i) == doctest::Approx(1. / (1. + (1. - Mm2) * A * A / B)));
    // the Mach number limited, a fixed factor when not local
    gi.RF_Mm2_max = Mm2 / 2;
    CHECK(yams::station_relaxation(gi, i) == doctest::Approx(1. / (1. + (1. - Mm2 / 2) * A * A / B)));
    // no Mach number effect for a constant density
    gi.rho_cst = true;
    CHECK(yams::station_relaxation(gi, i) == doctest::Approx(1. / (1. + A * A / B)));
    gi.rho_cst = false;
    // a constant or a Mach limit that make no factor are refused
    gi.RF_B = 0.;
    CHECK_THROWS_AS(yams::station_relaxation(gi, i), std::invalid_argument);
    gi.RF_B = B;
    gi.RF_Mm2_max = 1.;
    CHECK_THROWS_AS(yams::station_relaxation(gi, i), std::invalid_argument);
    gi.RF_Mm2_max = 0.6;
    pb.options.relax_constant = -1.;
    CHECK_THROWS_AS(yams::api::make_case(pb), std::invalid_argument);
    pb.options.relax_constant.reset();
    pb.options.relax_mach2_max = 1.;
    CHECK_THROWS_AS(yams::api::make_case(pb), std::invalid_argument);
    // two stations that touch on a stream line: no factor, said as a divergence
    // rather than the fixed factor (on a copy of the grid)
    gi.g = std::make_shared<yams::MeridionalGrid<double>>(gf);
    (*gi.g)(i, 0).m = (*gi.g)(i - 1, 0).m;
    CHECK_THROWS_AS(yams::station_relaxation(gi, i), yams::SolverDivergence);
    gi.RF_local = false;
    CHECK(yams::station_relaxation(gi, i) == gi.RF);
    gi.RF_local = true;

    // inside a blade row whose flow angle is imposed: A^2 times the mean of
    // cos^2(beta) over the station
    gi.g = fine.solver_case.gi->g;
    double c2 = 0.;
    for (size_t j = 0; j < nj; j++)
        c2 += std::cos(gf(i, j).bet) * std::cos(gf(i, j).bet) / nj;
    gi.RF_Mm2_max = 0.6;
    CHECK(yams::station_relaxation(gi, i, true) == doctest::Approx(1. / (1. + (1. - Mm2) * c2 * A * A / B)));
}

TEST_CASE("meridionalapi.station_curvature_spacing")
{
    // The geometric mean of the distances to the neighbouring stations, the
    // smallest along the stream lines; the one distance at the ends
    yams::MeridionalGrid<double> g(4, 2);
    const std::array<std::array<double, 2>, 4> m{{{0., 0.}, {1., 1.}, {1.1, 1.2}, {3., 3.}}};
    for (size_t i = 0; i < 4; i++)
        for (size_t j = 0; j < 2; j++)
            g(i, j).m = m[i][j];
    CHECK(yams::station_curvature_spacing(g, 0) == doctest::Approx(1.));
    CHECK(yams::station_curvature_spacing(g, 1) == doctest::Approx(std::sqrt(1. * 0.1)));
    CHECK(yams::station_curvature_spacing(g, 2) == doctest::Approx(std::sqrt(0.1 * 1.9)));
    CHECK(yams::station_curvature_spacing(g, 3) == doctest::Approx(1.8));
    // the smaller distance alone for station_min_spacing
    CHECK(yams::station_min_spacing(g, 1) == doctest::Approx(0.1));
    // touching stations: no spacing
    g(2, 0).m = 1.;
    CHECK(yams::station_curvature_spacing(g, 1) == 0.);
}

TEST_CASE("meridionalapi.propeller_stations")
{
    // Turbo Blade Forge's propeller, angles in yams' sign: a thin blade (0.013 m
    // at the tip for a span of 0.4 m) whose close stations, at a flow angle of
    // 57 to 83 deg, took Wilkinson's factor at their smallest spacing: 2415
    // iterations at 15 stations, not converged in 3000 at 31 (9379) nor in 12000
    // at 61. The blade's stations see the curvature cos^2(beta) times less (the
    // main gain), its edges the geometric mean of their spacings: about 400, 1400
    // and 5800, beyond the case's max_geom of 3000 at 61 stations (take at least
    // 6000 there).
    for (auto [n, max_it] : {std::pair{15, 600}, std::pair{31, 2000}, std::pair{61, 7000}})
    {
        CAPTURE(n);
        auto pb = yams::tests::propeller_problem_yams_sign();
        pb.options.n_stations = size_t(n);
        pb.options.max_geom = 8000;
        // (an axial channel: Auto takes no meridional gradient's terms; forced on,
        // they make the propeller diverge from its leading edge's close stations at
        // 51 stations and more, doc/design/meridional-gradient.md, 6)
        const auto res = yams::api::solve(pb);
        CHECK_FALSE(res.solver_case.use_meridional_grad);
        CAPTURE(res.divergence);
        REQUIRE(res.status == yams::api::Status::Converged);
        CHECK(res.iterations < size_t(max_it));
        CHECK(res.mass_flow_error < 1e-3);
    }
}

TEST_CASE("meridionalapi.local_relaxation_incompressible")
{
    // a constant density at a high velocity converges on the fine grid (the
    // factor then has no Mach number term: checked in local_relaxation)
    auto pb = annulus_rotor();
    pb.options.n_stations = 81;
    pb.options.curvature = yams::CurvatureMethod::DoubleDifferentiation;
    pb.options.compressible = false;
    pb.inlet.vm_mean = 200.;
    const auto res = yams::api::solve(pb);
    REQUIRE(res.status == yams::api::Status::Converged);
}

namespace
{
    // The largest zigzag of the stream lines' slope from one station to the next:
    // half the jump of its change where that change alternates in sign.
    double zigzag(const yams::MeridionalGrid<double> &g)
    {
        double worst = 0.;
        for (size_t j = 1; j + 1 < g.nCols(); j++)
            for (size_t i = 1; i + 2 < g.nRows(); i++)
            {
                auto slope = [&](size_t k) { return (g(k + 1, j).y - g(k, j).y) / (g(k + 1, j).x - g(k, j).x); };
                const double d1 = slope(i) - slope(i - 1), d2 = slope(i + 1) - slope(i);
                if (d1 * d2 < 0.)
                    worst = std::max(worst, std::abs(d1 - d2) / 2);
            }
        return worst;
    }
}

TEST_CASE("meridionalapi.curvature_methods")
{
    using yams::CurvatureMethod;
    // On a circle of radius R, all methods give 1 / R, positive turning
    // counterclockwise in (z, r); on a zigzag from one station to the next, the
    // double differentiation sees no curvature at all, the others do.
    const double R = 2.;
    const size_t ni = 21, nj = 3;
    std::vector<std::array<double, 2>> arc, zig;
    for (size_t j = 0; j < nj; j++)
        for (size_t i = 0; i < ni; i++)
        {
            const double t = 0.5 * static_cast<double>(i) / (ni - 1), rr = R + 0.1 * j;
            arc.push_back({rr * std::sin(t), 3. - rr * std::cos(t)});
            zig.push_back({0.05 * i, 1. + 0.1 * j + (i % 2 ? 0.002 : -0.002)});
        }
    for (auto m : {CurvatureMethod::DoubleDifferentiation, CurvatureMethod::Blended, CurvatureMethod::ThreePoint})
    {
        auto g = yams::make_meridional_grid<double>(arc, ni, nj);
        auto g_metrics = yams::Grid2dMetrics<double>{ni, nj};
        yams::compute_grid_metrics(g, g_metrics, yams::fm, yams::fl, m);
        for (size_t i = 1; i + 1 < ni; i++)
            CHECK(g(i, 0).cur == doctest::Approx(1. / R).epsilon(1e-3));

        auto z = yams::make_meridional_grid<double>(zig, ni, nj);
        yams::compute_grid_metrics(z, g_metrics, yams::fm, yams::fl, m);
        const double k = std::abs(z(ni / 2, 1).cur);
        if (m == CurvatureMethod::DoubleDifferentiation)
            CHECK(k < 1e-9);
        else
            CHECK(k > 1.);
    }
    // the less stable the method, the smaller its relaxation constant
    CHECK(yams::api::default_relax_constant(CurvatureMethod::Blended) <
          yams::api::default_relax_constant(CurvatureMethod::DoubleDifferentiation));
    CHECK(yams::api::default_relax_constant(CurvatureMethod::ThreePoint) <
          yams::api::default_relax_constant(CurvatureMethod::Blended));
}

TEST_CASE("meridionalapi.curvature_waves")
{
    // The rotor's leading edge leaves a zigzag on the stream lines with the
    // double differentiation; the default (Blended) curvature damps it, for the
    // same flow, the case taking its method's relaxation constant. (Without the
    // meridional gradient's terms, which Auto leaves out on this axial channel:
    // forced on, the double differentiation's zigzag enters the stream tubes'
    // areas, 1.3 % on Vm at the hub at 41 stations.)
    auto pb = annulus_rotor_traces();
    pb.options.curvature = yams::CurvatureMethod::DoubleDifferentiation;
    const auto dd = yams::api::solve(pb);
    REQUIRE(dd.status == yams::api::Status::Converged);
    CHECK_FALSE(dd.solver_case.use_meridional_grad);
    pb.options.curvature = yams::api::Options{}.curvature;
    REQUIRE(pb.options.curvature == yams::CurvatureMethod::Blended);
    const auto bl = yams::api::solve(pb);
    REQUIRE(bl.status == yams::api::Status::Converged);
    CHECK(bl.solver_case.gi->curvature == yams::CurvatureMethod::Blended);
    // with the default share of the three-point curvature and its constant
    CHECK(bl.solver_case.gi->curvature_blend == pb.options.curvature_blend);
    CHECK(bl.solver_case.gi->RF_B ==
          doctest::Approx(yams::api::default_relax_constant(yams::CurvatureMethod::Blended, pb.options.curvature_blend)));

    const auto &gd = *dd.solver_case.gi->g, &gb = *bl.solver_case.gi->g;
    CHECK(zigzag(gb) < zigzag(gd) / 3);
    for (size_t j = 0; j < gd.nCols(); j++)
    {
        const auto &pd = gd(gd.nRows() - 1, j), &pb_ = gb(gb.nRows() - 1, j);
        CHECK(pb_.Tt == doctest::Approx(pd.Tt).epsilon(1e-4));
        CHECK(pb_.Vm == doctest::Approx(pd.Vm).epsilon(1e-2));
    }
}

TEST_CASE("meridionalapi.curvature_three_point")
{
    // The three-point curvature in a whole run: the least stable method, with
    // its own relaxation constant, converges to the same flow with less zigzag
    // than the double differentiation.
    auto pb = annulus_rotor_traces();
    pb.options.curvature = yams::CurvatureMethod::DoubleDifferentiation;
    const auto dd = yams::api::solve(pb);
    REQUIRE(dd.status == yams::api::Status::Converged);
    CHECK_FALSE(dd.solver_case.use_meridional_grad);
    pb.options.curvature = yams::CurvatureMethod::ThreePoint;
    const auto tp = yams::api::solve(pb);
    REQUIRE(tp.status == yams::api::Status::Converged);
    CHECK(tp.solver_case.gi->RF_B == doctest::Approx(3.));
    const auto &gd = *dd.solver_case.gi->g, &gt = *tp.solver_case.gi->g;
    CHECK(zigzag(gt) < zigzag(gd) / 3);
    for (size_t j = 0; j < gd.nCols(); j++)
    {
        const auto &pd = gd(gd.nRows() - 1, j), &pt = gt(gt.nRows() - 1, j);
        CHECK(pt.Tt == doctest::Approx(pd.Tt).epsilon(1e-4));
        CHECK(pt.Vm == doctest::Approx(pd.Vm).epsilon(1e-2));
    }
}

namespace
{
    constexpr bool close_to(double a, double b) { return (a > b ? a - b : b - a) < 1e-12; }
    using yams::CurvatureMethod;
    // the stability limits and default constants are known at compile time
    static_assert(close_to(yams::max_relax_constant(CurvatureMethod::DoubleDifferentiation), 19.2));
    static_assert(close_to(yams::max_relax_constant(CurvatureMethod::Blended), 9.6));
    static_assert(close_to(yams::max_relax_constant(CurvatureMethod::Blended, 0.2), 15.36));
    static_assert(close_to(yams::max_relax_constant(CurvatureMethod::ThreePoint), 4.8));
    static_assert(close_to(yams::default_relax_constant(CurvatureMethod::Blended, 0.2), 9.6));
    // the share is deduced from the grid: a float grid takes a double literal
    static_assert(requires(yams::MeridionalGrid<float> &g) {
        yams::compute_curvature(g, true, CurvatureMethod::Blended, 0.2);
    });
}

TEST_CASE("meridionalapi.curvature_ends_and_limits")
{
    using yams::CurvatureMethod;
    // A zigzag from one station to the next: at the first and last stations the
    // three-point curvature is the one of the station next to them, not three
    // times it as a linear extrapolation would give.
    const size_t ni = 21, nj = 3;
    std::vector<std::array<double, 2>> zig;
    for (size_t j = 0; j < nj; j++)
        for (size_t i = 0; i < ni; i++)
            zig.push_back({0.05 * i, 1. + 0.1 * j + (i % 2 ? 0.002 : -0.002)});
    auto z = yams::make_meridional_grid<double>(zig, ni, nj);
    auto g_metrics = yams::Grid2dMetrics<double>{ni, nj};
    yams::compute_grid_metrics(z, g_metrics, yams::fm, yams::fl, CurvatureMethod::ThreePoint);
    CHECK(z(0, 1).cur == doctest::Approx(z(1, 1).cur));
    CHECK(z(ni - 1, 1).cur == doctest::Approx(z(ni - 2, 1).cur));

    // two points that coincide: no curvature, not a value that is not finite
    yams::MeridionalGridPoint<double> a, b, c;
    a.x = 0., a.y = 1., b = a, c.x = 1., c.y = 1.;
    CHECK(yams::three_point_curvature(a, b, c) == 0.);

    // the constants of the methods; for Blended they follow the share of the
    // three-point curvature, from the double differentiation's to the three-point's
    CHECK(yams::max_relax_constant(CurvatureMethod::Blended) == doctest::Approx(9.6));
    CHECK(yams::default_relax_constant(CurvatureMethod::DoubleDifferentiation) == doctest::Approx(12.));
    CHECK(yams::default_relax_constant(CurvatureMethod::Blended) == doctest::Approx(6.));
    CHECK(yams::default_relax_constant(CurvatureMethod::ThreePoint) == doctest::Approx(3.));
    CHECK(yams::max_relax_constant(CurvatureMethod::Blended, 0.) == doctest::Approx(19.2));
    CHECK(yams::max_relax_constant(CurvatureMethod::Blended, 0.2) == doctest::Approx(15.36));
    CHECK(yams::max_relax_constant(CurvatureMethod::Blended, 0.75) == doctest::Approx(6.4));
    CHECK(yams::max_relax_constant(CurvatureMethod::Blended, 1.) == doctest::Approx(4.8));
    CHECK(yams::default_relax_constant(CurvatureMethod::Blended, 0.2) == doctest::Approx(9.6));
    // the share is for Blended only
    CHECK(yams::max_relax_constant(CurvatureMethod::DoubleDifferentiation, 0.9) == doctest::Approx(19.2));
    CHECK(yams::max_relax_constant(CurvatureMethod::ThreePoint, 0.1) == doctest::Approx(4.8));

    // a relaxation constant above the method's stability limit is refused: 16
    // suits the double differentiation, not the default curvature (Blended with
    // a share of 0.2, limit 15.36); 12 does, but not with a share of 0.5
    auto pb = annulus_rotor();
    pb.options.relax_constant = 16.;
    CHECK_THROWS_AS(yams::api::make_case(pb), std::invalid_argument);
    pb.options.curvature = CurvatureMethod::DoubleDifferentiation;
    CHECK_NOTHROW(yams::api::make_case(pb));
    pb.options.curvature = CurvatureMethod::Blended;
    pb.options.relax_constant = 12.;
    CHECK_NOTHROW(yams::api::make_case(pb));
    pb.options.curvature_blend = 0.5;
    CHECK_THROWS_AS(yams::api::make_case(pb), std::invalid_argument);
    // a share outside [0, 1] is refused, by the API and by the functions it is
    // given to (GridInfo::curvature_blend reaches them unchecked from Python)
    pb.options.relax_constant.reset();
    pb.options.curvature_blend = 1.5;
    CHECK_THROWS_AS(yams::api::make_case(pb), std::invalid_argument);
    CHECK_THROWS_AS(yams::max_relax_constant(CurvatureMethod::Blended, 1.5), std::invalid_argument);
    CHECK_THROWS_AS(yams::max_relax_constant(CurvatureMethod::Blended, std::nan("")), std::invalid_argument);
    CHECK_THROWS_AS(yams::max_relax_constant(CurvatureMethod::Blended, -0.1), std::invalid_argument);
    {
        auto g = yams::make_meridional_grid<double>(zig, ni, nj);
        CHECK_THROWS_AS(yams::compute_grid_metrics(g, g_metrics, yams::fm, yams::fl, CurvatureMethod::Blended, 1.5),
                        std::invalid_argument);
    }
    // the share is not read for the other methods
    CHECK_NOTHROW(yams::max_relax_constant(CurvatureMethod::ThreePoint, 1.5));

    // Blended with a share of 0 is the double differentiation, of 1 the three-point
    auto curvature = [&](CurvatureMethod m, double blend)
    {
        auto g = yams::make_meridional_grid<double>(zig, ni, nj);
        yams::compute_grid_metrics(g, g_metrics, yams::fm, yams::fl, m, blend);
        return g(ni / 2, 1).cur;
    };
    CHECK(curvature(CurvatureMethod::Blended, 0.) == doctest::Approx(curvature(CurvatureMethod::DoubleDifferentiation, 0.5)));
    CHECK(curvature(CurvatureMethod::Blended, 1.) == doctest::Approx(curvature(CurvatureMethod::ThreePoint, 0.5)));
    CHECK(curvature(CurvatureMethod::Blended, 0.2) == doctest::Approx(0.2 * curvature(CurvatureMethod::ThreePoint, 0.5)));
}

TEST_CASE("meridionalapi.rotor37")
{
    using yams::CurvatureMethod;
    // NASA Rotor 37 with the defaults: 31 stations, near its design mass flow
    // (mean inlet Vm 150 m/s). The default curvature costs few more iterations
    // than the double differentiation and divides its waves by 3 (Auto leaves the
    // meridional gradient's terms out on Rotor 37; forced on, they damp the double
    // differentiation's waves the most, 0.61 to 0.41, the default's 0.19 to 0.18:
    // by 2 then).
    auto pb = yams::tests::rotor37();
    const auto res = yams::api::solve(pb);
    REQUIRE(res.status == yams::api::Status::Converged);
    CHECK_FALSE(res.solver_case.use_meridional_grad);
    CHECK(res.sonic_points == 0);
    CHECK(res.solver_case.gi->curvature == CurvatureMethod::Blended);
    CHECK(res.solver_case.gi->RF_B == doctest::Approx(9.6));
    // 110 iterations with clang on arm64 (143 before the blade rows' relaxation
    // took their flow angle into account)
    CHECK(res.iterations < 125);

    pb.options.curvature = CurvatureMethod::DoubleDifferentiation;
    const auto dd = yams::api::solve(pb);
    REQUIRE(dd.status == yams::api::Status::Converged);
    // 84 iterations: where the relaxation sets the pace, the iterations go as the
    // inverse of the relaxation constant, 12 for the double differentiation
    // against 9.6, a ratio of 1.25 to begin with
    CHECK(res.iterations < 1.35 * dd.iterations);
    const auto &g = *res.solver_case.gi->g, &gd = *dd.solver_case.gi->g;
    CHECK(zigzag(g) < zigzag(gd) / 3);
    // the same flow at the outlet
    for (size_t j = 0; j < g.nCols(); j++)
    {
        const auto &p = g(g.nRows() - 1, j), &pd = gd(gd.nRows() - 1, j);
        CHECK(p.Tt == doctest::Approx(pd.Tt).epsilon(2e-3));
        CHECK(p.Vm == doctest::Approx(pd.Vm).epsilon(2e-2));
    }
}

TEST_CASE("meridionalapi.rotor37_high_flow")
{
    // A fifth more mass flow (mean inlet Vm 227 m/s, 24.3 kg/s: vm_mean 180 when
    // its mass flow took the density at Vm = 0; 180 is now 21.1), beyond the choke of the
    // rotor: the solver holds Vm at the sonic limit at some points. The stream
    // lines settle because the density follows the flow from the first
    // iteration, and the run says the flow is choked, not converged.
    auto pb = yams::tests::rotor37(227.);
    const auto res = yams::api::solve(pb);
    REQUIRE(res.status == yams::api::Status::Choked);
    CHECK(res.sonic_points > 0);
    CHECK(std::string(yams::api::to_string(res.status)) == "choked");
    CHECK(res.iterations < 200);

    // With the density held until the mean displacement is under 1e-2 of the
    // span (the solver's default, GridInfo::rho_update_residual), and the mean
    // of both curvatures, the displacement stalls at 2e-2: the density never
    // follows, and the run does not converge.
    pb.options.curvature_blend = 0.5;
    pb.options.max_geom = 400;
    auto sc = yams::api::make_case(pb);
    sc.gi->rho_update_residual = 1e-2;
    yams::curvature_solver(sc);
    CHECK_FALSE(sc.converged);
    CHECK(sc.log.delta_pos_moy.back() > 1e-2);
}

namespace
{
    // The channel of Turbo Blade Forge's demo flowpath (Flowpath::makeDemo) and
    // its rotor, whose metal angle (0.5 to -0.5 rad) is far off its inlet flow
    // at 5000 rpm: the lower the mass flow, the more work for it, until stream
    // tubes along the shroud stagnate.
    yams::api::Problem tbf_demo(double vm_mean)
    {
        yams::api::Problem pb;
        pb.hub = Curve2d{{{0., 0.3}, {0.7, 0.32}, {1.4, 0.36}, {2., 0.4}}, {0., 0., 0., 0., 1., 1., 1., 1.}, 3};
        pb.shroud = Curve2d{{{0., 0.7}, {0.7, 0.66}, {1.4, 0.62}, {2., 0.58}}, {0., 0., 0., 0., 1., 1., 1., 1.}, 3};
        pb.rows.push_back({
            .name = "Rotor 1",
            .z_le = 0.5,
            .z_te = 1.5,
            .rpm = 5000.,
            .blade_count = 12,
            .metal_angle = [](double m, double) { return 0.5 - m; },
        });
        pb.inlet.vm_mean = vm_mean;
        pb.options.n_stations = 41;
        pb.options.tol_rel_pos = 1e-4;
        return pb;
    }
}

namespace
{
    // Result::floor_regions against vm_floor: in the order of the stations, the
    // points summing to floor_points, each in [i_first, i_last] x [j_first, j_last]
    // and in the box, the share of slow area in [0, 1], the effective spread in a
    // duct only
    void check_floor_regions(const yams::api::Result &res)
    {
        const auto &g = *res.solver_case.gi->g;
        const auto &floor = res.solver_case.gi->vm_floor;
        const size_t nj = g.nCols();
        size_t n = 0, after = 0;
        for (const auto &fr : res.floor_regions)
        {
            CAPTURE(fr.place);
            CHECK(fr.i_first >= after);
            CHECK(fr.i_first <= fr.i_last);
            CHECK(fr.j_first <= fr.j_last);
            CHECK(fr.j_last < nj);
            size_t inside = 0;
            std::array<bool, 4> reached{}; // box_min (z, r), box_max (z, r)
            for (size_t i = fr.i_first; i <= fr.i_last; i++)
                for (size_t j = 0; j < nj; j++)
                    if (floor[i * nj + j] == 1)
                    {
                        inside++;
                        CHECK(j >= fr.j_first);
                        CHECK(j <= fr.j_last);
                        for (size_t c = 0; c < 2; c++)
                        {
                            const double x = c == 0 ? g(i, j).x : g(i, j).y;
                            CHECK(x >= fr.box_min[c]);
                            CHECK(x <= fr.box_max[c]);
                            reached[c] = reached[c] || x == fr.box_min[c];
                            reached[2 + c] = reached[2 + c] || x == fr.box_max[c];
                        }
                    }
            CHECK(inside == fr.points);
            CHECK(fr.points > 0);
            // each bound of the box is a floor point's coordinate
            CHECK(std::ranges::all_of(reached, std::identity{}));
            CHECK(fr.low_vm_area_share >= 0.);
            CHECK(fr.low_vm_area_share <= 1.);
            // first and last are floor points, so in the box
            for (size_t c = 0; c < 2; c++)
            {
                CHECK(fr.box_min[c] <= fr.first[c]);
                CHECK(fr.first[c] <= fr.box_max[c]);
                CHECK(fr.box_min[c] <= fr.last[c]);
                CHECK(fr.last[c] <= fr.box_max[c]);
            }
            CHECK(fr.mean_kinetic > 0.);
            CHECK(fr.effective_spread.has_value() == !fr.row.has_value());
            CHECK(fr.place.starts_with(fr.row ? "in blade row " : "between "));
            n += fr.points;
            after = fr.i_last + 1;
        }
        CHECK(n == res.floor_points);
    }
}

TEST_CASE("meridionalapi.flow_reversal")
{
    // Enough mass flow for the work: a valid flow
    auto res = yams::api::solve(tbf_demo(80.));
    CHECK(res.status == yams::api::Status::Converged);
    CHECK(res.floor_points == 0);
    CHECK(res.sonic_points == 0);
    CHECK(res.floor_regions.empty());

    // Less: the stream lines settle, but stream tubes along the shroud
    // stagnate in the rotor and downstream of it (10 points at 50 m/s; 35 m/s,
    // 26 points, is too close to 30 m/s, which does not converge)
    res = yams::api::solve(tbf_demo(50.));
    CHECK(res.status == yams::api::Status::FlowReversal);
    CHECK(res.floor_points > 0);
    CHECK(std::string(yams::api::to_string(res.status)) == "flow reversal");
    // none upstream of the rotor
    const auto &floor = res.solver_case.gi->vm_floor;
    const size_t nj = res.solver_case.gi->g->nCols();
    REQUIRE(floor.size() == res.solver_case.gi->g->size());
    CHECK(std::count(floor.begin(), floor.begin() + res.rows[0].i_le * nj, 1) == 0);
    // where: three runs of stations, in the rotor along the shroud, in the rotor
    // along the hub towards its trailing edge, and after it along the hub
    const auto &regions = res.floor_regions;
    check_floor_regions(res);
    REQUIRE(regions.size() == 3);
    CHECK(regions[0].row == 0);
    CHECK(regions[0].place == "in blade row Rotor 1");
    CHECK(regions[0].j_first == nj - 1);
    CHECK(regions[0].j_last == nj - 1);
    CHECK(regions[1].row == 0);
    CHECK(regions[1].j_first == 0);
    CHECK(regions[1].j_last == 0);
    CHECK(regions[1].i_first > regions[0].i_last);
    CHECK(!regions[2].row);
    CHECK(regions[2].place == "between the trailing edge of blade row Rotor 1 and the outlet station");
    CHECK(regions[2].i_first == res.rows[0].i_te + 1);
    CHECK(regions[2].i_last == regions[2].i_first);
    CHECK(regions[2].j_last == 0);
    // the slow zones, Vm under half the station's mean: a quarter of the area in
    // the rotor along the shroud, about 15 % along the hub, in and after it
    CHECK(regions[0].low_vm_area_share == doctest::Approx(0.258).epsilon(0.01));
    CHECK(regions[1].low_vm_area_share == doctest::Approx(0.152).epsilon(0.01));
    CHECK(regions[2].low_vm_area_share == doctest::Approx(0.148).epsilon(0.01));
    // the box: the shroud run's 4 points (stations 11 to 14), z from 0.55 to 0.7
    CHECK(regions[0].box_min[0] == doctest::Approx(0.55));
    CHECK(regions[0].box_max[0] == doctest::Approx(0.7));
    CHECK(regions[0].box_min[1] < regions[0].box_max[1]);
    // after the rotor, the effective total enthalpy's spread: H's, 49 kJ/kg, less the
    // swirl's int (Vu / r) d(r Vu), about 43 kJ/kg, over the mean Vm^2 / 2. None in
    // the rotor, where the blade force enters the balance.
    REQUIRE(regions[2].effective_spread);
    CHECK(*regions[2].effective_spread == doctest::Approx(5878.).epsilon(0.01));
    CHECK(regions[2].mean_kinetic == doctest::Approx(3010.).epsilon(0.01));
    CHECK(*regions[2].effective_spread > regions[2].mean_kinetic);
    CHECK(!regions[0].effective_spread);
    CHECK(!regions[1].effective_spread);
    // the warning says the same, from the same regions
    REQUIRE(!res.warnings.empty());
    const std::string where = res.warnings.back();
    CAPTURE(where);
    CHECK(where.starts_with(std::to_string(res.floor_points) + " points where the radial equilibrium gives no positive Vm"));
    CHECK(where.find("in blade row Rotor 1, stream line 10 (shroud), (z, r) = ") != std::string::npos);
    CHECK(where.find(std::format("between the trailing edge of blade row Rotor 1 and the outlet station, stream line 0 (hub), "
                                 "(z, r) = ({:.4g}, {:.4g}), Vm below 50 % of its mean on {:.0f} % of the area (across station "
                                 "{}: effective total enthalpy spread, H - int (Vu / r) d(r Vu), {:.0f} J/kg, mean Vm^2 / 2 "
                                 "{:.0f} J/kg)",
                                 regions[2].first[0], regions[2].first[1], 100. * regions[2].low_vm_area_share,
                                 regions[2].i_first, *regions[2].effective_spread,
                                 regions[2].mean_kinetic)) != std::string::npos);
    CHECK(where.find("effective") == where.rfind("effective")); // only after the rotor
    CHECK(yams::api::floor_warning({}, nj).empty());

    // Less still: along the hub too, towards the trailing edge, a run of its own
    res = yams::api::solve(tbf_demo(40.));
    CHECK(res.status == yams::api::Status::FlowReversal);
    REQUIRE(!res.warnings.empty());
    CAPTURE(res.warnings.back());
    CHECK(res.warnings.back().find("in blade row Rotor 1, stream line 10 (shroud)") != std::string::npos);
    CHECK(res.warnings.back().find("in blade row Rotor 1, stream line 0 (hub)") != std::string::npos);
    check_floor_regions(res);
    // the run along the hub in the rotor, towards its trailing edge
    CHECK(std::ranges::any_of(res.floor_regions, [&res](const auto &fr)
                              { return fr.row == 0 && fr.j_last == 0 && fr.i_last == res.rows[0].i_te; }));

    // NASA Rotor 37 at its design mass flow: no floor
    res = yams::api::solve(yams::tests::rotor37(150.));
    CHECK(res.status == yams::api::Status::Converged);
    CHECK(res.floor_points == 0);
    CHECK(res.floor_regions.empty());
}

TEST_CASE("meridionalapi.floor_regions_stream_lines")
{
    // FloorRegion::low_vm_area_share, the share of the area where Vm is under half
    // the station's mean, does not depend on the stream lines from the default 11:
    // on the demo channel at 50 m/s, the rotor's runs along the shroud and the hub
    // give 0.207, 0.242, 0.258, 0.252, 0.248 and 0.103, 0.134, 0.152, 0.161, 0.161
    // at 6, 8, 11, 16, 21 stream lines (the neighbours' tubes of 55f92ee gave 0.36,
    // 0.24, 0.16 of the area at 6, 11, 21)
    std::vector<double> shroud, hub;
    for (size_t n : {11, 16, 21})
    {
        auto pb = tbf_demo(50.);
        pb.options.n_streams = n;
        const auto res = yams::api::solve(pb);
        CAPTURE(n);
        CHECK(res.status == yams::api::Status::FlowReversal);
        check_floor_regions(res);
        for (const auto &fr : res.floor_regions)
            if (fr.row == 0 && fr.j_first == n - 1)
                shroud.push_back(fr.low_vm_area_share);
            else if (fr.row == 0 && fr.j_last == 0)
                hub.push_back(fr.low_vm_area_share);
    }
    REQUIRE(shroud.size() == 3);
    REQUIRE(hub.size() == 3);
    const auto [s_min, s_max] = std::ranges::minmax(shroud);
    const auto [h_min, h_max] = std::ranges::minmax(hub);
    CHECK(s_max - s_min < 0.02);
    CHECK(h_max - h_min < 0.02);
}

TEST_CASE("meridionalapi.choked_before_flow_reversal")
{
    // The channel contracted downstream of the rotor (hub from 0.4 to 0.52 m at
    // the outlet): at 58 m/s the stream tubes along the shroud stagnate in the
    // rotor and the outlet chokes (sonic points and floor points from 50 to
    // 66 m/s). Choked, not FlowReversal: more mass flow,
    // FlowReversal's remedy, would choke it more (Turbo Blade Forge's
    // ko_impeller_1 from 115 m/s, its impeller choked, 30 % of its mass flow
    // missing, said FlowReversal). The floor points are still counted and placed.
    auto pb = tbf_demo(58.);
    pb.hub = Curve2d{{{0., 0.3}, {0.7, 0.32}, {1.4, 0.36}, {2., 0.52}}, {0., 0., 0., 0., 1., 1., 1., 1.}, 3};
    const auto res = yams::api::solve(pb);
    CHECK(res.status == yams::api::Status::Choked);
    CHECK(res.sonic_points > 0);
    CHECK(res.mass_flow_error > 1e-2);
    CHECK(res.floor_points > 0);
    REQUIRE(!res.warnings.empty());
    CAPTURE(res.warnings.back());
    CHECK(res.warnings.back().find("in blade row Rotor 1") != std::string::npos);
    check_floor_regions(res);

    // the same channel at 35 m/s carries its mass flow: FlowReversal, the stream
    // tubes along the hub stagnating downstream of the rotor too (from 30 to
    // 40 m/s at least)
    pb.inlet.vm_mean = 35.;
    const auto slow = yams::api::solve(pb);
    CHECK(slow.status == yams::api::Status::FlowReversal);
    REQUIRE(!slow.warnings.empty());
    CAPTURE(slow.warnings.back());
    CHECK(slow.warnings.back().find("between the trailing edge of blade row Rotor 1 and the outlet station, stream line 0 (hub)") !=
          std::string::npos);
    check_floor_regions(slow);
}

TEST_CASE("meridionalapi.mass_flow")
{
    // The inlet given by its mass flow: the run by the mean Vm's mass flow gives back
    // the same flow (NASA Rotor 37).
    auto pb = yams::tests::rotor37(150.);
    const auto by_vm = yams::api::solve(pb);
    REQUIRE(by_vm.status == yams::api::Status::Converged);
    const double mf = by_vm.solver_case.inlet.Mf;

    pb.inlet.mass_flow = mf;
    pb.inlet.vm_mean = 1.; // not used
    const auto by_mf = yams::api::solve(pb);
    REQUIRE(by_mf.status == yams::api::Status::Converged);
    CHECK(by_mf.solver_case.inlet.Mf == doctest::Approx(mf));
    const auto &g = *by_vm.solver_case.gi->g, &h = *by_mf.solver_case.gi->g;
    REQUIRE(g.nRows() == h.nRows());
    for (size_t i = 0; i < g.nRows(); i++)
        for (size_t j = 0; j < g.nCols(); j++)
        {
            CHECK(h(i, j).Vm == doctest::Approx(g(i, j).Vm).epsilon(2e-3));
            CHECK(h(i, j).Pt == doctest::Approx(g(i, j).Pt).epsilon(1e-4));
            CHECK(h(i, j).y == doctest::Approx(g(i, j).y).epsilon(1e-4));
        }
    // vm_mean 150 m/s is 18.37 kg/s at the inlet's static density (20.29 when it
    // took the density at Vm = 0); 118 iterations either way, with clang on arm64
    CHECK(mf == doctest::Approx(18.373).epsilon(1e-3));
    CHECK(by_mf.mass_flow_error < 1e-3);
    CHECK(by_mf.iterations <= by_vm.iterations + 5);

    // the design point's mass flow, 20.19 kg/s (NASA TP-1659): 139 iterations
    pb.inlet.mass_flow = 20.19;
    const auto design = yams::api::solve(pb);
    REQUIRE(design.status == yams::api::Status::Converged);
    CHECK(design.solver_case.inlet.Mf == 20.19);

    pb.inlet.mass_flow = 0.;
    CHECK_THROWS_AS(yams::api::solve(pb), std::invalid_argument);
    pb.inlet.mass_flow = std::numeric_limits<double>::quiet_NaN();
    CHECK_THROWS_AS(yams::api::solve(pb), std::invalid_argument);
    pb.inlet.mass_flow = std::numeric_limits<double>::infinity();
    CHECK_THROWS_AS(yams::api::solve(pb), std::invalid_argument);

    // beyond the rotor's choke (about 21 kg/s): 25 kg/s settles, its stations short
    // of the mass flow by 7.6 % and Vm at the speed of sound; 30 kg/s makes the
    // stream lines meet. Neither is a valid flow, and neither throws.
    pb.inlet.mass_flow = 25.;
    const auto over = yams::api::solve(pb);
    CHECK(over.status == yams::api::Status::Choked);
    CHECK(over.mass_flow_error > 1e-2);
    pb.inlet.mass_flow = 30.;
    yams::api::Result beyond; // not "far": a macro of the Windows headers
    CHECK_NOTHROW(beyond = yams::api::solve(pb));
    CHECK(beyond.status != yams::api::Status::Converged);
}

TEST_CASE("meridionalapi.inlet_swirl")
{
    // With inlet swirl, the inlet's totals are the given ones
    auto pb = yams::tests::rotor37(150.);
    pb.inlet.Vu = [](double) { return 50.; };
    pb.options.max_geom = 1; // the inlet station is set before the first iteration
    const auto res = yams::api::solve(pb);
    const auto &g = *res.solver_case.gi->g;
    for (size_t j = 0; j < g.nCols(); j++)
    {
        CHECK(g(0, j).Tt == doctest::Approx(288.15));
        CHECK(g(0, j).Pt == doctest::Approx(101325.));
    }
}

TEST_CASE("meridionalapi.crossing_cos")
{
    // A leading edge trace lying along the flow of a long annulus: the flow crosses it
    // at cos(phi + gamma) = 0.5 / hypot(1.8, 0.5) = 0.27, under the default 0.3.
    auto pb = annulus_rotor();
    pb.hub = straight(0., 0.5, 3., 0.5);
    pb.shroud = straight(0., 1.0, 3., 1.0);
    pb.rows[0].le_trace = straight(0.5, 0.5, 2.3, 1.0);
    pb.rows[0].z_te = 2.6;
    try
    {
        yams::api::make_case(pb);
        FAIL("an edge along the flow accepted");
    }
    catch (const std::invalid_argument &e)
    {
        // the row edge named, the point located
        const std::string m = e.what();
        CAPTURE(m);
        CHECK(m.find("min_crossing_cos") != std::string::npos);
        // (the first refused: a station in between, leaning as the edge after it)
        CHECK(m.find("the leading edge of blade row R1") != std::string::npos);
        CHECK(m.find("(z, r) = (") != std::string::npos);
    }
    // accepted with a lower threshold
    pb.options.min_crossing_cos = 0.2;
    REQUIRE_NOTHROW(yams::api::make_case(pb));
    // a threshold outside ]0, 1[
    pb.options.min_crossing_cos = 0.;
    REQUIRE_THROWS_AS(yams::api::make_case(pb), std::invalid_argument);
    pb.options.min_crossing_cos = 1.;
    REQUIRE_THROWS_AS(yams::api::make_case(pb), std::invalid_argument);

    // the centrifugal impeller's bend passes, well above the threshold
    const auto sc = yams::api::make_case(yams::tests::centrifugal_problem());
    double c_min = 1.;
    for (const auto &p : *sc.gi->g)
        c_min = std::min(c_min, p.cgp);
    CHECK(c_min > 0.5);
}

TEST_CASE("meridionalapi.default_inlet_leaving_the_channel")
{
    // The default inlet station is the segment between the walls' starts. The hub
    // rises steeply from its start, above that segment: refused, with the advice to
    // give the inlet by its feet.
    yams::api::Problem pb;
    pb.hub = Curve2d{{{0., 0.5}, {0.2, 1.2}, {1., 0.5}}, {0., 0., 0., 1., 1., 1.}, 2};
    pb.shroud = straight(0.5, 1.0, 1.5, 1.0);
    pb.outlet_station = yams::api::Station{.hub = 1., .shroud = 1.};
    pb.inlet.vm_mean = 30.;
    // (z increases along both walls: by the arc lengths on request)
    pb.options.station_spacing = yams::api::StationSpacing::ArcLength;
    try
    {
        yams::api::make_case(pb);
        FAIL("a default inlet outside the channel accepted");
    }
    catch (const std::invalid_argument &e)
    {
        CHECK(std::string{e.what()}.find("default inlet station") != std::string::npos);
    }
}

TEST_CASE("meridionalapi.return_channel_curvature")
{
    // A U-bend on concentric arcs (centre (0, 1)): out radially, back along -z, then
    // in radially. phi goes from 90 to 270 deg, through 180 where atan2 jumps: it stays
    // continuous along the stream lines and the curvature is 1 / R on the walls.
    constexpr double pi = std::numbers::pi;
    auto arc = [pi](double R)
    {
        const size_t n = 61;
        std::vector<std::array<double, 2>> pts(n);
        std::vector<double> u(n);
        for (size_t k = 0; k < n; k++)
        {
            u[k] = double(k) / (n - 1);
            const double th = pi * u[k];
            pts[k] = {R * std::cos(th), 1. + R * std::sin(th)};
        }
        return gbs::interpolate(pts, u, 3);
    };
    yams::api::Problem pb;
    pb.hub = arc(0.4);    // the outer arc: the shroud is on the left going downstream
    pb.shroud = arc(0.2);
    pb.inlet.vm_mean = 30.;
    pb.options.n_stations = 61;
    const auto sc = yams::api::make_case(pb);
    const auto &g = *sc.gi->g;
    const size_t ni = g.nRows(), nj = g.nCols();
    for (size_t j = 0; j < nj; j++)
    {
        CHECK(g(0, j).phi == doctest::Approx(pi / 2).epsilon(1e-2));
        CHECK(g(ni - 1, j).phi == doctest::Approx(3 * pi / 2).epsilon(1e-2));
        for (size_t i = 1; i < ni; i++)
            REQUIRE(g(i, j).phi > g(i - 1, j).phi);
    }
    for (size_t i = 2; i + 2 < ni; i++)
    {
        CAPTURE(i);
        CHECK(g(i, 0).cur == doctest::Approx(1. / 0.4).epsilon(2e-2));
        CHECK(g(i, nj - 1).cur == doctest::Approx(1. / 0.2).epsilon(2e-2));
        for (size_t j = 0; j < nj; j++)
            REQUIRE(std::abs(g(i, j).cgp - 1.) < 1e-3);
    }
    // the inlet and the outlet are on one line (r = 1) without overlapping: they do
    // not cross
    using yams::api::detail::segments_cross;
    CHECK_FALSE(segments_cross({0.4, 1.}, {0.2, 1.}, {-0.4, 1.}, {-0.2, 1.}));
    CHECK(segments_cross({0.4, 1.}, {0.2, 1.}, {0.3, 1.}, {-0.2, 1.}));
    CHECK(segments_cross({0.4, 1.}, {0.2, 1.}, {0.2, 1.}, {-0.2, 1.}));
}

TEST_CASE("meridionalapi.slip")
{
    // The centrifugal impeller at its design speed with slip at the trailing edge:
    // Vu2 = sigma U2 + Vm2 tan(kappa2), a given factor or Wiesner's (Z = 12, then
    // 12 + 12 splitters), and less work than without slip.
    using yams::tests::centrifugal_r2;
    auto solve = [](std::optional<yams::api::Slip> slip, size_t splitters)
    {
        auto pb = yams::tests::centrifugal_problem();
        pb.rows[0].rpm = 80000.;
        pb.inlet.vm_mean = 85.;
        pb.options.compressible = false;
        pb.rows[0].slip = slip;
        pb.rows[0].splitter_count = splitters;
        auto res = yams::api::solve(pb);
        CAPTURE(res.divergence);
        REQUIRE(res.status == yams::api::Status::Converged);
        REQUIRE(res.mass_flow_error < 1e-3);
        return res;
    };
    const double omega = 80000. * std::numbers::pi / 30.;
    // the work on each stream line, from the leading to the trailing edge
    auto work = [](const yams::api::Result &res)
    {
        const auto &g = *res.solver_case.gi->g;
        const auto [i_le, i_te] = res.rows[0];
        std::vector<double> w;
        for (size_t j = 0; j < g.nCols(); j++)
            w.push_back(g(i_te, j).H - g(i_le - 1, j).H);
        return w;
    };
    // sigma on each stream line from the solution: (Vu2 - Vm2 tan(kappa2)) / U2
    auto sigma = [omega](const yams::api::Result &res)
    {
        const auto &g = *res.solver_case.gi->g;
        const auto i_te = res.rows[0].i_te;
        std::vector<double> s;
        for (size_t j = 0; j < g.nCols(); j++)
        {
            const auto &p = g(i_te, j);
            s.push_back((p.Vu - p.Vm * std::tan(p.k)) / (omega * p.y));
        }
        return s;
    };

    const auto none = solve(std::nullopt, 0);
    for (double s : sigma(none))
        CHECK(s == doctest::Approx(1.).epsilon(1e-9));

    // a given factor, varying along the span
    const auto given = solve(yams::api::Slip{[](double l) { return 0.85 + 0.05 * l; }}, 0);
    {
        const auto &g = *given.solver_case.gi->g;
        const auto s = sigma(given);
        for (size_t j = 0; j < g.nCols(); j++)
        {
            const double l = g(given.rows[0].i_te, j).l / g(given.rows[0].i_te, g.nCols() - 1).l;
            CHECK(s[j] == doctest::Approx(0.85 + 0.05 * l).epsilon(1e-4));
        }
    }

    // Wiesner's, one radius ratio for the impeller: the root mean squares of the
    // edges' radii at the walls
    const auto wiesner = solve(yams::api::Slip{}, 0);
    const auto wiesner_split = solve(yams::api::Slip{}, 12);
    const auto w0 = work(none), w1 = work(wiesner), w2 = work(wiesner_split);
    const auto s1 = sigma(wiesner), s2 = sigma(wiesner_split);
    for (const auto *res : {&none, &given, &wiesner, &wiesner_split})
    {
        const auto &g = *res->solver_case.gi->g;
        const size_t nj = g.nCols();
        const auto [i_le, i_te] = res->rows[0];
        auto rms = [&g, nj](size_t i) { return std::sqrt(0.5 * (g(i, 0).y * g(i, 0).y + g(i, nj - 1).y * g(i, nj - 1).y)); };
        const double r1 = rms(i_le), r2 = rms(i_te);
        REQUIRE(r2 == doctest::Approx(centrifugal_r2));
        for (size_t j = 0; j < nj; j++)
        {
            CAPTURE(j);
            const auto &in = g(i_le - 1, j), &out = g(i_te, j);
            REQUIRE(out.y == doctest::Approx(centrifugal_r2));
            // Euler's work on each stream line (rothalpy conserved)
            CHECK(out.H - in.H == doctest::Approx(omega * (out.y * out.Vu - in.y * in.Vu)).epsilon(1e-9));
            CHECK(out.I == doctest::Approx(in.I).epsilon(1e-12));
            if (res == &wiesner)
                CHECK(s1[j] == doctest::Approx(yams::api::wiesner_slip(std::abs(out.k), 12., r1, r2)).epsilon(1e-4));
            if (res == &wiesner_split)
                CHECK(s2[j] == doctest::Approx(yams::api::wiesner_slip(std::abs(out.k), 24., r1, r2)).epsilon(1e-4));
        }
    }
    for (size_t j = 0; j < s1.size(); j++)
    {
        CAPTURE(j);
        // about 0.85 for 12 blades backswept at 30 deg
        CHECK(s1[j] > 0.8);
        CHECK(s1[j] < 0.9);
        // more blades, less slip: work(Z = 12) < work(Z = 24) < work(no slip)
        CHECK(s2[j] > s1[j]);
        CHECK(w1[j] < w2[j]);
        CHECK(w2[j] < w0[j]);
    }
}

TEST_CASE("meridionalapi.slip_compressible_design_point")
{
    // At the design point, compressible, the impeller without slip ends with points
    // at the Vm floor in the bend, at the hub (FlowReversal). With Wiesner's slip
    // taken from the leading edge (Linear) it works less all along and converges,
    // Vu2 = sigma U2 + Vm2 tan(kappa2) at the trailing edge. With the slip setting in
    // near the trailing edge (the default), the row is as loaded as without slip up
    // to there and the hub's floor points remain, in the middle of the row.
    auto pb = yams::tests::centrifugal_problem();
    pb.rows[0].rpm = 80000.;
    pb.inlet.vm_mean = 85.;
    pb.options.compressible = true;
    REQUIRE(yams::api::solve(pb).status == yams::api::Status::FlowReversal);
    pb.rows[0].slip = yams::api::Slip{};
    {
        const auto late = yams::api::solve(pb);
        CHECK(late.status == yams::api::Status::FlowReversal);
        REQUIRE(late.floor_regions.size() == 1);
        const auto &region = late.floor_regions[0];
        CHECK(region.j_last == 0);
        CHECK(region.i_first > late.rows[0].i_le);
        CHECK(region.i_last < late.rows[0].i_te);
        CHECK(late.floor_points < 12); // 9
        // the trailing edge's slip all the same
        const auto &gl = *late.solver_case.gi->g;
        const size_t j = gl.nCols() / 2, i = late.rows[0].i_te;
        auto rms_l = [&gl](size_t k) { return std::sqrt(0.5 * (gl(k, 0).y * gl(k, 0).y + gl(k, gl.nCols() - 1).y * gl(k, gl.nCols() - 1).y)); };
        const double sigma = yams::api::wiesner_slip(std::abs(gl(i, j).k), 12., rms_l(late.rows[0].i_le), rms_l(i));
        CHECK(gl(i, j).Vu == doctest::Approx(sigma * 80000. * std::numbers::pi / 30. * gl(i, j).y + gl(i, j).Vm * std::tan(gl(i, j).k)).epsilon(1e-4));
    }
    pb.rows[0].slip = yams::api::Slip{.distribution = yams::api::SlipDistribution::Linear};
    const auto res = yams::api::solve(pb);
    REQUIRE(res.status == yams::api::Status::Converged);
    const auto &g = *res.solver_case.gi->g;
    const size_t nj = g.nCols();
    const auto [i_le, i_te] = res.rows[0];
    auto rms = [&g, nj](size_t i) { return std::sqrt(0.5 * (g(i, 0).y * g(i, 0).y + g(i, nj - 1).y * g(i, nj - 1).y)); };
    const double omega = 80000. * std::numbers::pi / 30.;
    for (size_t j = 0; j < nj; j++)
    {
        const auto &p = g(i_te, j);
        const double sigma = yams::api::wiesner_slip(std::abs(p.k), 12., rms(i_le), rms(i_te));
        CHECK(p.Vu == doctest::Approx(sigma * omega * p.y + p.Vm * std::tan(p.k)).epsilon(1e-4));
    }
}

TEST_CASE("meridionalapi.slip_domain")
{
    // Wiesner's model is for centrifugal impellers (r2 > r1): refused on an axial
    // rotor, whose slip factor must be given; sigma stays in [0, 1].
    auto pb = annulus_rotor();
    pb.rows[0].slip = yams::api::Slip{};
    try
    {
        yams::api::make_case(pb);
        FAIL("Wiesner's slip accepted on an axial rotor");
    }
    catch (const std::invalid_argument &e)
    {
        CHECK(std::string{e.what()}.find("not centrifugal") != std::string::npos);
    }
    pb.rows[0].slip = yams::api::Slip{[](double) { return 0.95; }};
    REQUIRE(yams::api::solve(pb).status == yams::api::Status::Converged);
    // a given factor outside [0, 1]
    pb.rows[0].slip = yams::api::Slip{[](double l) { return 0.9 + 0.2 * l; }};
    REQUIRE_THROWS_AS(yams::api::make_case(pb), std::invalid_argument);

    using yams::api::wiesner_slip;
    REQUIRE_THROWS_AS(wiesner_slip(0.5, 12., 0.05, 0.05), std::invalid_argument); // axial
    REQUIRE_THROWS_AS(wiesner_slip(0.5, 12., 0.06, 0.05), std::invalid_argument); // centripetal
    REQUIRE_THROWS_AS(wiesner_slip(0.5, 0., 0.02, 0.05), std::invalid_argument);
    constexpr double pi = std::numbers::pi;
    for (double kappa : {0., 0.5, 1., 1.4, pi / 2, 1.6})
        for (double z : {1., 3., 12., 40.})
            for (double ratio : {0.1, 0.5, 0.8, 0.95, 0.999})
            {
                const double s = wiesner_slip(kappa, z, ratio * 0.05, 0.05);
                CHECK(s >= 0.);
                CHECK(s <= 1.);
            }
    // radial blades (kappa2 = 0), 12 of them, no correction at r1 / r2 = 0.4
    CHECK(wiesner_slip(0., 12., 0.02, 0.05) == doctest::Approx(1. - 1. / std::pow(12., 0.7)));
}

namespace
{
    /// The radial diffuser with its inlet and outlet given by feet shifted by shift
    /// times the walls' length: the exact flow is a source flow, rho Vm r constant.
    /// Returns the largest relative error on rho Vm r, the least cos(phi + gamma).
    std::pair<double, double> oblique_diffuser_error(const yams::api::Result &res)
    {
        const auto &g = *res.solver_case.gi->g;
        double mean = 0., c = 1.;
        for (const auto &p : g)
        {
            mean += p.rho * p.Vm * p.y / double(g.nRows() * g.nCols());
            c = std::min(c, p.cgp);
        }
        double err = 0.;
        for (const auto &p : g)
            err = std::max(err, std::abs(p.rho * p.Vm * p.y / mean - 1.));
        return {err, c};
    }

    yams::api::Problem oblique_diffuser(double shift, size_t n_stations)
    {
        auto pb = radial_diffuser();
        pb.inlet.Vu = [](double) { return 0.; };
        pb.inlet_station = yams::api::Station{.hub = shift, .shroud = 0.};
        pb.outlet_station = yams::api::Station{.hub = 1., .shroud = 1. - shift};
        pb.options.n_stations = n_stations;
        return pb;
    }
}

TEST_CASE("meridionalapi.radial_diffuser_oblique_stations")
{
    // The radial diffuser with its inlet and outlet stations inclined at 26.6 and 45
    // deg (feet shifted by 10 % and 20 % of the walls' length). With the meridional
    // gradient along the stations, rho Vm r within 0.1 % at 21 stations (0.04 % and
    // 0.10 %); without, Vm stays nearly even along them: 4.9 % and 9.4 % off
    // (doc/design/meridional-gradient.md).
    for (auto [shift, c_min, err_max, err_off] : {std::tuple{0., 1., 1e-4, 1e-3}, std::tuple{0.1, 0.894, 6e-4, 0.055},
                                                  std::tuple{0.2, 0.707, 1.3e-3, 0.10}})
    {
        CAPTURE(shift);
        auto pb = oblique_diffuser(shift, 21);
        const auto res = yams::api::solve(pb);
        REQUIRE(res.status == yams::api::Status::Converged);
        const auto [err, c] = oblique_diffuser_error(res);
        CHECK(c == doctest::Approx(c_min).epsilon(1e-3));
        CHECK(err < err_max);
        // over 0.5: no warning
        CHECK(res.warnings.empty());

        // without the meridional gradient: the API's results before it, warned
        // under 0.9
        // (Auto takes them where the stations are oblique)
        CHECK(res.solver_case.use_meridional_grad == (shift > 0.));
        pb.options.meridional_gradient = yams::api::MeridionalGradient::Off;
        const auto off = yams::api::solve(pb);
        REQUIRE(off.status == yams::api::Status::Converged);
        const auto [err0, c0] = oblique_diffuser_error(off);
        CHECK(err0 < err_off);
        if (shift > 0.)
        {
            CHECK(err0 > 0.8 * err_off);
            REQUIRE(off.warnings.size() == 1u);
            CHECK(off.warnings[0].find("meridional_gradient") != std::string::npos);
            // On is not offered as a remedy without the risk it carries
            CHECK(off.warnings[0].find("can diverge in a blade row with close stations") != std::string::npos);
        }
        else
            CHECK(off.warnings.empty());
    }
}

TEST_CASE("meridionalapi.radial_diffuser_oblique_refinement")
{
    // The error on rho Vm r goes as the stations' spacing: about halved from 21 to
    // 41 stations and from 41 to 81 (4.1e-4, 1.9e-4, 1.1e-4 at 26.6 deg; 9.8e-4,
    // 5.7e-4, 3.1e-4 at 45 deg).
    for (double shift : {0.1, 0.2})
    {
        CAPTURE(shift);
        std::vector<double> errors;
        for (size_t n : {21u, 41u, 81u})
        {
            const auto res = yams::api::solve(oblique_diffuser(shift, n));
            REQUIRE(res.status == yams::api::Status::Converged);
            errors.push_back(oblique_diffuser_error(res).first);
        }
        CAPTURE(errors);
        CHECK(errors[1] < 0.7 * errors[0]);
        CHECK(errors[2] < 0.7 * errors[1]);
    }
}

TEST_CASE("meridionalapi.radial_diffuser_very_oblique_stations")
{
    // At cos(phi + gamma) = 0.45 the run converges, rho Vm r within 0.3 %, warned
    // under 0.5: the iterations slow down there.
    const auto res = yams::api::solve(oblique_diffuser(0.4, 31));
    REQUIRE(res.status == yams::api::Status::Converged);
    const auto [err, c] = oblique_diffuser_error(res);
    CHECK(c == doctest::Approx(0.447).epsilon(1e-3));
    CHECK(err < 3e-3);
    REQUIRE(res.warnings.size() == 1u);
    CHECK(res.warnings[0].find("slow down") != std::string::npos);
}

TEST_CASE("meridionalapi.derivative_3")
{
    // The derivative of the parabola through three uneven points, at each of them:
    // exact on a parabola, one-sided at the ends.
    const std::array<double, 3> x{0.1, 0.25, 0.7};
    auto f = [](double t) { return 3. * t * t - 2. * t + 1.; };
    const std::array<double, 3> v{f(x[0]), f(x[1]), f(x[2])};
    for (size_t k = 0; k < 3; k++)
        CHECK(yams::detail::derivative_3(x, v, k) == doctest::Approx(6. * x[k] - 2.));
}

TEST_CASE("meridionalapi.meridional_gradient_terms")
{
    // The terms of the radial equilibrium in the meridional gradients, one at a time
    // on a single point, against doc/design/meridional-gradient.md.
    using yams::MeridionalGrid;
    MeridionalGrid<double> g(1, 1);
    const double sgp = 0.5, bet = 0.6, Vm = 100., r = 0.2, cb2 = std::cos(bet) * std::cos(bet);
    auto point = [&]
    {
        yams::MeridionalGridPoint<double> p;
        p.sgp = sgp;
        p.cgp = std::sqrt(1. - sgp * sgp);
        p.bet = bet;
        p.Vm = Vm;
        p.y = r;
        p.Ts = 300.;
        return p;
    };
    auto F = [&g] { return yams::F(g, g, 0, 0, 0., 0.); };
    auto K = [&g] { return yams::K(g, g, 0, 0, 0., 0.); };
    // nothing along the stream lines: nothing
    g(0, 0) = point();
    CHECK(F() == doctest::Approx(0.));
    // the flow's own gradient, sin(phi + gamma) d(Vm^2 / 2)/dm, whatever beta: in a
    // row the blade force's share in dVm/dm makes up cos^2(beta)
    g(0, 0).dlnVm_dm = 3.;
    CHECK(F() == doctest::Approx(sgp * Vm * Vm * 3.));
    g(0, 0).Vu = 0.;
    CHECK(K() == doctest::Approx(sgp * Vm * Vm * 3.));
    // the blade force's meridional component: none along a log spiral in a vaned
    // diffuser (r tan(beta) constant, no rotation), cos^2(beta) sin(phi + gamma)
    // tan(beta) Vm^2 / r d(r tan(beta))/dm otherwise
    g(0, 0) = point();
    g(0, 0).drtb_dm = 0.;
    CHECK(F() == doctest::Approx(0.));
    g(0, 0).drtb_dm = 2.;
    CHECK(F() == doctest::Approx(cb2 * sgp * std::tan(bet) * Vm * Vm / r * 2.));
    // and the rotation's, through d(omega r^2)/dm
    g(0, 0) = point();
    g(0, 0).domgr2_dm = 50.;
    CHECK(F() == doctest::Approx(cb2 * sgp * std::tan(bet) * Vm / r * 50.));
    // the losses: T ds/dm along -W, cos^2(beta) sin(phi + gamma) T ds/dm in a row
    // (the blade's force taking the tangential component), the same in a duct with
    // beta the flow's angle
    g(0, 0) = point();
    g(0, 0).ds_dm = 2.;
    CHECK(F() == doctest::Approx(cb2 * sgp * 300. * 2.));
    g(0, 0).Vu = Vm * std::tan(bet);
    CHECK(K() == doctest::Approx(cb2 * sgp * 300. * 2.));
}

TEST_CASE("meridionalapi.c_of_z_flat_wall")
{
    // A wall at exactly one z (a radial wall of degree 1): it reaches that z all
    // along, refused; a wall reaching z once, at a sample or between two
    using yams::api::detail::Wall;
    using yams::api::detail::WallCoord;
    const auto flat = straight(0.02, 0.1, 0.02, 0.2);
    const Wall w{flat, "hub", WallCoord::ArcLength};
    CHECK_THROWS_AS(w.c_of_z(0.02), std::invalid_argument);
    CHECK_THROWS_AS(w.c_of_z(0.03), std::invalid_argument);
    const auto slope = straight(0., 0.1, 1., 0.2);
    const Wall s{slope, "hub", WallCoord::ArcLength};
    CHECK(s.c_of_z(0.) == doctest::Approx(0.).scale(1.));
    CHECK(s.c_of_z(1.) == doctest::Approx(s.length()));
    CHECK(s.c_of_z(0.3) == doctest::Approx(0.3 * s.length()));
    // a bend that comes back to z = 1 at its end, having stayed there: refused
    const Curve2d bent{{{0., 0.5}, {1., 0.5}, {1., 0.8}}, {0., 0., 0.5, 1., 1.}, 1};
    const Wall b{bent, "hub", WallCoord::ArcLength};
    CHECK_THROWS_AS(b.c_of_z(1.), std::invalid_argument);
    CHECK(b.c_of_z(0.5) == doctest::Approx(0.5));
}

TEST_CASE("meridionalapi.qiu_slip")
{
    using namespace yams::api;
    const auto deg = std::numbers::pi / 180.;
    // Without blade turning: the radial term, sigma = 1 - F pi cos(b) / Z, with
    // F = 1 - 2 sin(pi/Z) sin(pi/Z + b) cos(b) - t2 / (s2 cos b). The paper's values
    // for Eckardt's rotors, 20 blades (4.1): F = 0.86 for rotor O, radial, and 0.72
    // for rotor A, 30 deg of backsweep, both with a thickness of 9 % of the pitch
    // (the paper does not give it: the one that makes rotor O's value, rotor A's
    // then following; without the appendix's factor 2, 0.78 for rotor A)
    const double r2 = 0.2, pitch = 2. * std::numbers::pi * r2 / 20.;
    auto shape = [r2](double b, double z, double t2)
    { return (1. - qiu_slip(b, z, 1., r2, 0.2, 0., t2)) * z / (std::numbers::pi * std::cos(b)); };
    CHECK(shape(0., 20., 0.09 * pitch) == doctest::Approx(0.86).epsilon(2e-3));
    CHECK(shape(30. * deg, 20., 0.09 * pitch) == doctest::Approx(0.72).epsilon(1e-2));
    // thin blades, radial: F = cos(2 pi / Z)
    CHECK(qiu_slip(0., 8., 1., 0.078, 0.186, 0.) == doctest::Approx(1. - std::cos(std::numbers::pi / 4.) * std::numbers::pi / 8.).epsilon(1e-12));
    // few blades and much backsweep: F held at 0, no slip left
    CHECK(qiu_slip(45. * deg, 2., 1., 0.1, 0.2, 0., 0.01) == 1.);
    // axial (sin gamma = 0), no turning: no slip
    CHECK(qiu_slip(30. * deg, 12., 0., 0.05, 0.3, 0.) == 1.);
    // a backsweep growing towards the trailing edge (turning < 0) raises sigma, the
    // more so at high flow; one that lessens lowers it
    const double s0 = qiu_slip(30. * deg, 12., 1., 0.05, 0.3, 0.);
    CHECK(qiu_slip(30. * deg, 12., 1., 0.05, 0.3, -10.) > s0 + 0.01);
    CHECK(qiu_slip(30. * deg, 12., 1., 0.05, 0.6, -10.) > qiu_slip(30. * deg, 12., 1., 0.05, 0.3, -10.) + 0.01);
    CHECK(qiu_slip(30. * deg, 12., 1., 0.05, 0.3, 10.) < s0 - 0.01);
    // more blades, less slip; held in [0, 1]
    CHECK(qiu_slip(30. * deg, 24., 1., 0.05, 0.3, 0.) > s0 + 0.05);
    CHECK(qiu_slip(30. * deg, 12., 1., 0.05, 0.6, -1000.) == 1.);
    CHECK(qiu_slip(30. * deg, 12., 1., 0.05, 0.6, 1000.) == 0.);
    CHECK_THROWS_AS(qiu_slip(0., 0., 1., 0.05, 0.3, 0.), std::invalid_argument);

    // The centrifugal impeller (12 blades, 30 deg of backsweep lessening towards the
    // trailing edge), incompressible: sigma per stream line, from the trailing
    // edge's own flow, falling as the flow rises (Wiesner: 0.837 at every flow)
    std::vector<double> sigma_mid;
    for (double vm : {85., 110.})
    {
        CAPTURE(vm);
        auto pb = yams::tests::centrifugal_problem();
        pb.rows[0].rpm = 80000.;
        pb.inlet.vm_mean = vm;
        pb.options.compressible = false;
        pb.rows[0].slip = Slip{.model = SlipModel::Qiu};
        const auto res = solve(pb);
        REQUIRE(res.status == Status::Converged);
        CHECK(res.warnings.empty());
        const auto &g = *res.solver_case.gi->g;
        const auto [i_le, i_te] = res.rows[0];
        for (size_t j = 0; j < g.nCols(); j++)
        {
            CAPTURE(j);
            const auto &te = g(i_te, j), &b = g(i_te - 1, j);
            const double u = te.y * te.omg, dm = te.m - b.m;
            const double sigma = qiu_slip(-te.k, 12., (te.y - b.y) / dm, te.y, te.Vm / u, (te.k - b.k) / dm);
            CHECK(te.Vu == doctest::Approx(sigma * u + te.Vm * std::tan(te.k)).epsilon(1e-4));
            CHECK(sigma > 0.7);
            CHECK(sigma < 0.9);
            if (j == g.nCols() / 2)
                sigma_mid.push_back(sigma);
        }
    }
    // 0.818 and 0.810 (0.834 to 0.807 from hub to shroud at 85 m/s)
    CHECK(sigma_mid[1] < sigma_mid[0] - 0.005);

    // the mirrored impeller: the same slip
    {
        auto pb = yams::tests::centrifugal_problem();
        pb.rows[0].rpm = -80000.;
        pb.inlet.vm_mean = 85.;
        pb.options.compressible = false;
        pb.rows[0].metal_angle = [k = pb.rows[0].metal_angle](double m, double l) { return -k(m, l); };
        pb.rows[0].slip = Slip{.model = SlipModel::Qiu};
        const auto res = solve(pb);
        REQUIRE(res.status == Status::Converged);
        const auto &g = *res.solver_case.gi->g;
        const auto &te = g(res.rows[0].i_te, g.nCols() / 2);
        CHECK((te.Vu - te.Vm * std::tan(te.k)) / (te.y * te.omg) == doctest::Approx(sigma_mid[0]).epsilon(1e-3));
    }

    // a row that does not rotate: refused
    {
        auto pb = yams::tests::centrifugal_problem();
        pb.rows[0].rpm = 0.;
        pb.rows[0].slip = Slip{.model = SlipModel::Qiu};
        CHECK_THROWS_AS(make_case(pb), std::invalid_argument);
    }
}

// Aungier's slip (Centrifugal Compressors, 2000, eq. 4-7 to 4-10): Wiesner's with
// the stream line's slope and his own radius ratio correction
TEST_CASE("meridionalapi.aungier_slip")
{
    using namespace yams::api;
    const auto deg = std::numbers::pi / 180.;
    // under the limiting radius ratio and radial: Wiesner's value
    CHECK(aungier_slip(30. * deg, 12., 1., 0.5, 1.) == doctest::Approx(1. - std::sqrt(std::cos(30. * deg)) / std::pow(12., 0.7)).epsilon(1e-12));
    CHECK(aungier_slip(30. * deg, 12., 1., 0.5, 1.) == doctest::Approx(wiesner_slip(30. * deg, 12., 0.5, 1.)).epsilon(1e-12));
    // over it, the book's equations worked by hand: eps_lim = 0.663 at 30 deg of
    // backsweep and 12 blades (Wiesner's: 0.555), the exponent sqrt(60 / 10)
    CHECK(aungier_slip(30. * deg, 12., 1., 0.7, 1.) == doctest::Approx(0.8328315).epsilon(1e-6));
    CHECK(aungier_slip(30. * deg, 12., 1., 0.8, 1.) == doctest::Approx(0.7443155).epsilon(1e-6));
    CHECK(aungier_slip(30. * deg, 12., 1., 0.8, 1.) > wiesner_slip(30. * deg, 12., 0.8, 1.) + 0.04);
    // radial blades: Wiesner's exponent, 3, from another limit
    CHECK(aungier_slip(0., 12., 1., 0.8, 1.) == doctest::Approx(0.6897985).epsilon(1e-6));
    // sigma under sigma*: corrected from r1 / r2 = 0 (3 blades, 60 deg)
    CHECK(aungier_slip(60. * deg, 3., 1., 0.3, 1.) == doctest::Approx(0.6722821).epsilon(1e-6));
    // a mixed flow exit: the slip in proportion of the slope's sine, and the limit
    // further; an axial one, none
    CHECK(1. - aungier_slip(30. * deg, 12., 0.5, 0.5, 1.) == doctest::Approx(0.5 * (1. - aungier_slip(30. * deg, 12., 1., 0.5, 1.))).epsilon(1e-12));
    CHECK(aungier_slip(30. * deg, 12., 0.5, 0.8, 1.) == doctest::Approx(0.9182837).epsilon(1e-6));
    CHECK(aungier_slip(30. * deg, 12., 0., 0.8, 1.) == 1.);
    // in [0, 1] and decreasing with the radius ratio
    for (double kappa : {0., 0.5, 1., 1.5, 1.5707})
        for (double z : {1., 3., 12., 40.})
            for (double slope : {0.2, 1.})
            {
                double last = 1.;
                for (double ratio = 0.05; ratio < 1.; ratio += 0.05)
                {
                    const double sg = aungier_slip(kappa, z, slope, ratio, 1.);
                    CHECK(sg >= 0.);
                    CHECK(sg <= last + 1e-12);
                    last = sg;
                }
            }
    CHECK_THROWS_AS(aungier_slip(0.5, 12., 1., 0.05, 0.05), std::invalid_argument);
    CHECK_THROWS_AS(aungier_slip(0.5, 0., 1., 0.02, 0.05), std::invalid_argument);

    // The centrifugal impeller in DIRECT mode: sigma per stream line, with the
    // slope of the flow's stream line at the trailing edge. Its exit is radial
    // (slope over 0.999) and its radius ratio under both limits: 0.8366 to 0.8367
    // against Wiesner's 0.8366, the wiring more than the model
    auto pb = yams::tests::centrifugal_problem();
    pb.rows[0].rpm = 80000.;
    pb.inlet.vm_mean = 85.;
    pb.options.compressible = false;
    pb.rows[0].slip = Slip{.model = SlipModel::Aungier};
    const auto res = solve(pb);
    REQUIRE(res.status == Status::Converged);
    const auto &g = *res.solver_case.gi->g;
    const size_t nj = g.nCols();
    const auto [i_le, i_te] = res.rows[0];
    auto rms = [&g, nj](size_t i) { return std::sqrt(0.5 * (g(i, 0).y * g(i, 0).y + g(i, nj - 1).y * g(i, nj - 1).y)); };
    for (size_t j = 0; j < nj; j++)
    {
        CAPTURE(j);
        const auto &te = g(i_te, j), &b = g(i_te - 1, j);
        const double sigma = aungier_slip(std::abs(te.k), 12., (te.y - b.y) / (te.m - b.m), rms(i_le), rms(i_te));
        CHECK(te.Vu == doctest::Approx(sigma * te.y * te.omg + te.Vm * std::tan(te.k)).epsilon(1e-4));
        // never more slip than Wiesner's
        CHECK(sigma >= wiesner_slip(std::abs(te.k), 12., rms(i_le), rms(i_te)) - 1e-12);
        CHECK(sigma < 0.95);
    }
    // not centrifugal: refused as Wiesner's
    {
        auto axial = annulus_rotor();
        axial.rows[0].slip = Slip{.model = SlipModel::Aungier};
        CHECK_THROWS_AS(make_case(axial), std::invalid_argument);
    }
}

TEST_CASE("meridionalapi.incidence_blending")
{
    // Casey and Robinson's inlet blending factor: (1 - x)^3 over one blade pitch of
    // meridional length from the leading edge, half of the row at most. A grid of
    // axial stream lines at r = 1, a row from m = 0 to 1.
    {
        const size_t ni = 21, nj = 3;
        yams::MeridionalGrid<double> g(ni, nj);
        for (size_t i = 0; i < ni; i++)
            for (size_t j = 0; j < nj; j++)
            {
                g(i, j).x = double(i) / (ni - 1);
                g(i, j).y = 1.;
                g(i, j).m = g(i, j).x;
            }
        const int i2 = int(ni - 1);
        CHECK(yams::incidence_weight(g, 0, 0, i2, 1, 0.2) == 1.);
        CHECK(yams::incidence_weight(g, 2, 0, i2, 1, 0.2) == doctest::Approx(0.125)); // x = 0.5
        CHECK(yams::incidence_weight(g, 4, 0, i2, 1, 0.2) == doctest::Approx(0.).epsilon(1e-12));
        CHECK(yams::incidence_weight(g, 10, 0, i2, 1, 0.2) == 0.);
        // widely spaced blades: half of the row
        CHECK(yams::incidence_weight(g, 5, 0, i2, 1, 2.) == doctest::Approx(0.125));
        CHECK(yams::incidence_weight(g, 10, 0, i2, 1, 2.) == doctest::Approx(0.).epsilon(1e-12));
        // without pitch: none past the leading edge
        CHECK(yams::incidence_weight(g, 0, 0, i2, 1, 0.) == 1.);
        CHECK(yams::incidence_weight(g, 1, 0, i2, 1, 0.) == 0.);
    }

    // Rotor 37, 5 to 17 deg of incidence: with the blending the flow keeps a share
    // of it over the first stations of the row, and the row does the same work
    auto solve = [](bool blending)
    {
        auto pb = yams::tests::rotor37();
        pb.options.incidence_blending = blending;
        auto res = yams::api::solve(pb);
        REQUIRE(res.status == yams::api::Status::Converged);
        return res;
    };
    const auto off = solve(false), on = solve(true);
    CHECK(off.solver_case.bld_info_lst[0].incidence_pitch == 0.);
    const double pitch = 2. * std::numbers::pi / 36.;
    CHECK(on.solver_case.bld_info_lst[0].incidence_pitch == doctest::Approx(pitch));
    // 116 iterations against 118
    CHECK(on.iterations <= off.iterations + 5);
    const auto &g = *on.solver_case.gi->g, &g0 = *off.solver_case.gi->g;
    const auto [i_le, i_te] = on.rows[0];
    const auto deg = std::numbers::pi / 180.;
    for (size_t j = 0; j < g.nCols(); j++)
    {
        CAPTURE(j);
        const double incidence = g(i_le, j).bet - g(i_le, j).k;
        CHECK(std::abs(incidence) > 4. * deg);
        for (size_t i = i_le + 1; i <= i_te; i++)
        {
            const double w = yams::incidence_weight(g, int(i), int(i_le), int(i_te), int(j), pitch);
            // (within the convergence: the metal angle is the moved stream line's)
            CHECK(g(i, j).bet - g(i, j).k == doctest::Approx(w * incidence).epsilon(1e-3));
            CHECK(g0(i, j).bet == doctest::Approx(g0(i, j).k).epsilon(1e-4));
        }
        // a third of the incidence left at the first station after the leading edge
        // at mid span (3.3 of 9.5 deg), none by the trailing edge
        CHECK(yams::incidence_weight(g, int(i_le + 1), int(i_le), int(i_te), int(j), pitch) > 0.1);
        CHECK(g(i_te, j).H - g(i_le - 1, j).H == doctest::Approx(g0(i_te, j).H - g0(i_le - 1, j).H).epsilon(1e-3));
    }
}

TEST_CASE("meridionalapi.slip_distribution")
{
    using yams::api::SlipDistribution;
    // Stanitz and Prian's eq. 13 on a radial stream surface (sin(alpha) = 1): the
    // flow is guided up to r_x = r_2 exp(-0.71 dtheta), then the slip sets in as a
    // parabola of the radius. A grid of radial stream lines, r from 1 to 2.
    {
        const size_t ni = 41, nj = 3;
        yams::MeridionalGrid<double> g(ni, nj);
        for (size_t i = 0; i < ni; i++)
            for (size_t j = 0; j < nj; j++)
            {
                g(i, j).x = 0.1 * j;
                g(i, j).y = 1. + double(i) / (ni - 1);
                g(i, j).m = g(i, j).y - 1.;
            }
        const double pitch = 2. * std::numbers::pi / 12.;
        const double r_x = 2. * std::exp(-0.71 * pitch);
        CHECK(r_x == doctest::Approx(1.379).epsilon(1e-3));
        for (size_t i = 0; i < ni; i++)
        {
            const double r = g(i, 1).y;
            const double w = yams::slip_weight(g, int(i), 0, int(ni - 1), 1, pitch, SlipDistribution::StanitzPrian);
            const double t = (r - r_x) / (2. - r_x);
            // (the integral of dm / r by trapezes over the stations: r_x within 1e-4)
            CHECK(w == doctest::Approx(t > 0. ? t * t : 0.).epsilon(1e-3));
            // without pitch: linear from the leading edge
            CHECK(yams::slip_weight(g, int(i), 0, int(ni - 1), 1, 0., SlipDistribution::StanitzPrian) == doctest::Approx(r - 1.));
            CHECK(yams::slip_weight(g, int(i), 0, int(ni - 1), 1, pitch, SlipDistribution::Linear) == doctest::Approx(r - 1.));
            // Casey and Robinson: the last pitch of meridional length, r2 pitch =
            // 1.047 here, half of the row at most: from r = 1.5, as a cube
            const double x = (r - 1.5) / 0.5;
            CHECK(yams::slip_weight(g, int(i), 0, int(ni - 1), 1, pitch, SlipDistribution::CaseyRobinson) ==
                  doctest::Approx(x > 0. ? x * x * x : 0.).epsilon(1e-9));
        }
        // 60 blades: the last r2 pitch = 0.209 of the length
        CHECK(yams::slip_weight(g, 36, 0, int(ni - 1), 1, 2. * std::numbers::pi / 60., SlipDistribution::CaseyRobinson) ==
              doctest::Approx(std::pow((1.9 - (2. - 0.20944)) / 0.20944, 3)).epsilon(1e-4));
        // few blades: from the leading edge (r_x would be 0.48)
        CHECK(yams::slip_weight(g, 20, 0, int(ni - 1), 1, 2., SlipDistribution::StanitzPrian) == doctest::Approx(0.25));
        // on a cylinder: the last 0.71 pitch of the row's length (0.71 * 0.2 here)
        for (size_t i = 0; i < ni; i++)
            g(i, 1).y = 1.;
        CHECK(yams::slip_weight(g, 32, 0, int(ni - 1), 1, 0.2, SlipDistribution::StanitzPrian) == 0.);
        CHECK(yams::slip_weight(g, int(ni - 1), 0, int(ni - 1), 1, 0.2, SlipDistribution::StanitzPrian) == 1.);
        CHECK(yams::slip_weight(g, 38, 0, int(ni - 1), 1, 0.2, SlipDistribution::StanitzPrian) == doctest::Approx(std::pow((0.95 - (1. - 0.142)) / 0.142, 2)));
    }

    // The centrifugal impeller, incompressible, Wiesner's slip: the same exit with
    // both distributions; with Stanitz and Prian's the flow follows the blade over
    // the first part of the row, where it does more work than with the linear one.
    auto solve = [](SlipDistribution d)
    {
        auto pb = yams::tests::centrifugal_problem();
        pb.rows[0].rpm = 80000.;
        pb.inlet.vm_mean = 85.;
        pb.options.compressible = false;
        pb.rows[0].slip = yams::api::Slip{.distribution = d};
        auto res = yams::api::solve(pb);
        REQUIRE(res.status == yams::api::Status::Converged);
        return res;
    };
    const auto lin = solve(SlipDistribution::Linear), sp = solve(SlipDistribution::StanitzPrian);
    CHECK(lin.solver_case.bld_info_lst[0].slip_pitch == 0.);
    CHECK(sp.solver_case.bld_info_lst[0].slip_pitch == doctest::Approx(2. * std::numbers::pi / 12.));
    const auto &g = *sp.solver_case.gi->g, &gl = *lin.solver_case.gi->g;
    const size_t nj = g.nCols();
    const auto [i_le, i_te] = sp.rows[0];
    const double pitch = 2. * std::numbers::pi / 12.;
    size_t guided = 0;
    for (size_t j = 0; j < nj; j++)
    {
        CAPTURE(j);
        // the exit: the slip factor's (Vu2 = sigma U2 + Vm2 tan(k2)), the same work
        CHECK(g(i_te, j).bet - g(i_te, j).k == doctest::Approx(gl(i_te, j).bet - gl(i_te, j).k).epsilon(2e-2));
        CHECK(g(i_te, j).H - g(i_le - 1, j).H == doctest::Approx(gl(i_te, j).H - gl(i_le - 1, j).H).epsilon(1e-2));
        double sum = 0.;
        for (size_t i = i_te; i > i_le; i--)
        {
            // the integral of dm / r from station i - 1 to the trailing edge
            sum += (g(i, j).m - g(i - 1, j).m) * 0.5 * (1. / g(i, j).y + 1. / g(i - 1, j).y);
            if (sum > 0.71 * pitch && i - 1 > i_le)
            {
                // guided: the blade's angle, and more work done than with the
                // slip taken from the leading edge
                CHECK(g(i - 1, j).bet == doctest::Approx(g(i - 1, j).k).epsilon(1e-4));
                CHECK(std::abs(gl(i - 1, j).bet) > std::abs(gl(i - 1, j).k));
                guided++;
            }
            // (backswept, the slip takes the flow further back: bet < k < 0; equal,
            // within the convergence, at a station just where the slip sets in)
            else if (i - 1 > i_le)
                CHECK(g(i - 1, j).bet < g(i - 1, j).k + 1e-6);
        }
    }
    // most of the row is guided: 236 of its 352 points
    CHECK(guided > nj * (i_te - i_le) / 2);

    // the designed row: the metal angle undoes Stanitz and Prian's slip too
    {
        auto pb = yams::tests::centrifugal_problem();
        pb.rows[0].rpm = 80000.;
        pb.inlet.vm_mean = 85.;
        pb.options.compressible = false;
        pb.rows[0].metal_angle = nullptr;
        pb.rows[0].design = yams::api::Design{.work_coefficient = [](double l) { return 0.7 - 0.05 * l; }};
        pb.rows[0].slip = yams::api::Slip{.distribution = SlipDistribution::StanitzPrian};
        const auto res = yams::api::solve(pb);
        REQUIRE(res.status == yams::api::Status::Converged);
        auto direct = pb;
        direct.rows[0].design.reset();
        direct.rows[0].metal_angle = res.metal_angles[0];
        const auto res_d = yams::api::solve(direct);
        REQUIRE(res_d.status == yams::api::Status::Converged);
        const auto &gd = *res_d.solver_case.gi->g, &gr = *res.solver_case.gi->g;
        for (size_t j = 0; j < nj; j++)
            CHECK(gd(i_te, j).H - gd(i_le - 1, j).H == doctest::Approx(gr(i_te, j).H - gr(i_le - 1, j).H).epsilon(2e-3));
    }
}

TEST_CASE("meridionalapi.splitter_length")
{
    // A splitter counts in the slip's blade count for its length's share of a full
    // blade: Z = 12 + 12 * 0.5 = 18, between no splitter and splitters as blades.
    yams::api::BladeRow row;
    row.name = "impeller";
    row.blade_count = 12;
    CHECK(yams::api::effective_blade_count(row) == 12.);
    row.splitter_length = 0.; // not read without splitters
    CHECK(yams::api::effective_blade_count(row) == 12.);
    row.splitter_count = 12;
    row.splitter_length = 1.;
    CHECK(yams::api::effective_blade_count(row) == 24.);
    row.splitter_length = 0.5;
    CHECK(yams::api::effective_blade_count(row) == 18.);
    for (double bad : {0., -0.5, 1.5, std::numeric_limits<double>::quiet_NaN()})
    {
        row.splitter_length = bad;
        CHECK_THROWS_AS(yams::api::effective_blade_count(row), std::invalid_argument);
    }

    auto solve = [](size_t splitters, double length)
    {
        auto pb = yams::tests::centrifugal_problem();
        pb.rows[0].rpm = 80000.;
        pb.inlet.vm_mean = 85.;
        pb.options.compressible = false;
        pb.rows[0].slip = yams::api::Slip{};
        pb.rows[0].splitter_count = splitters;
        pb.rows[0].splitter_length = length;
        auto res = yams::api::solve(pb);
        REQUIRE(res.status == yams::api::Status::Converged);
        return res;
    };
    const double omega = 80000. * std::numbers::pi / 30.;
    const auto none = solve(0, 1.), half = solve(12, 0.5), full = solve(12, 1.);
    const auto &g = *half.solver_case.gi->g, &g0 = *none.solver_case.gi->g, &g1 = *full.solver_case.gi->g;
    const size_t nj = g.nCols();
    const auto [i_le, i_te] = half.rows[0];
    auto rms = [&g, nj](size_t i) { return std::sqrt(0.5 * (g(i, 0).y * g(i, 0).y + g(i, nj - 1).y * g(i, nj - 1).y)); };
    const double r1 = rms(i_le), r2 = rms(i_te);
    for (size_t j = 0; j < nj; j++)
    {
        CAPTURE(j);
        const auto &p = g(i_te, j);
        const double sigma = (p.Vu - p.Vm * std::tan(p.k)) / (omega * p.y);
        CHECK(sigma == doctest::Approx(yams::api::wiesner_slip(std::abs(p.k), 18., r1, r2)).epsilon(1e-4));
        // the work is between that of no splitter and that of splitters as blades
        auto work = [j](const auto &grid, const auto &res) { return grid(res.rows[0].i_te, j).H - grid(res.rows[0].i_le - 1, j).H; };
        CHECK(work(g, half) > work(g0, none));
        CHECK(work(g, half) < work(g1, full));
    }

    // refused by make_case, with or without slip
    auto pb = yams::tests::centrifugal_problem();
    pb.rows[0].splitter_count = 12;
    pb.rows[0].splitter_length = 1.2;
    CHECK_THROWS_AS(yams::api::make_case(pb), std::invalid_argument);
}

TEST_CASE("meridionalapi.wiesner_by_hand")
{
    // Radial blades (kappa2 = 0), Z = 12, r1 / r2 = 0.8, over eps = exp(-8.16 / 12):
    // sigma_W = 1 - 1 / 12^0.7 = 0.824380, eps = 0.506617,
    // x = (0.8 - eps) / (1 - eps) = 0.594635, sigma = sigma_W (1 - x^3) = 0.651048
    CHECK(yams::api::wiesner_slip(0., 12., 0.04, 0.05) == doctest::Approx(0.6510479).epsilon(1e-6));
    // under eps, no correction
    CHECK(yams::api::wiesner_slip(0., 12., 0.025, 0.05) == doctest::Approx(0.8243802).epsilon(1e-6));
}

TEST_CASE("meridionalapi.wiesner_warning")
{
    // A rotor in a channel that rises a little: r1 / r2 = 0.98, Wiesner's slip
    // outside the impellers it was fitted on, warned. Run to convergence: the
    // slip's angle depends on the trailing edge's Vm, which diverged before it
    // was held for each iteration (SolverCase::slip_vm).
    auto pb = annulus_rotor();
    pb.hub = straight(0., 0.5, 1., 0.6);
    pb.shroud = straight(0., 1.0, 1., 1.1);
    pb.inlet_station = yams::api::Station{.hub = 0., .shroud = 0.};
    pb.rows[0].slip = yams::api::Slip{};
    // (only Wiesner's warning is counted: whether the stations are crossed under
    // 0.9 depends on how they are spread)
    auto wiesner = [](const yams::api::Result &r)
    { return std::ranges::count_if(r.warnings, [](const std::string &w) { return w.find("Wiesner") != std::string::npos; }); };
    const auto res = yams::api::solve(pb);
    CAPTURE(res.divergence);
    REQUIRE(res.status == yams::api::Status::Converged);
    CHECK(wiesner(res) == 1);
    // Wiesner's sigma is 0.17 here (r1 / r2 = 0.98): the stations downstream of
    // the trailing edge solved their Vm by a secant whose slope was noise, and the
    // run converged or diverged by chance, within 0.5 % of mass flow or from one
    // number of stations to the next (it diverged at 39 and 47 stations, at -3,
    // -2 and +5 % of mass flow, with clang -O3, -O0 or -ffp-contract=off, and on
    // Windows): converged now, a station the secant leaves unsolved solved again,
    // safeguarded (compute_vm_distribution)
    const double mf = res.solver_case.inlet.Mf;
    for (size_t ns : {39, 47})
    {
        CAPTURE(ns);
        auto p = pb;
        p.options.n_stations = ns;
        const auto r = yams::api::solve(p);
        CAPTURE(r.divergence);
        CHECK(r.status == yams::api::Status::Converged);
    }
    for (double k : {-3., -2., 5.})
    {
        CAPTURE(k);
        auto p = pb;
        p.inlet.mass_flow = mf * (1. + k / 100.);
        const auto r = yams::api::solve(p);
        CAPTURE(r.divergence);
        CHECK(r.status == yams::api::Status::Converged);
    }
    // a given factor: no warning
    pb.rows[0].slip = yams::api::Slip{[](double) { return 0.9; }};
    const auto given = yams::api::solve(pb);
    REQUIRE(given.status == yams::api::Status::Converged);
    CHECK(wiesner(given) == 0);
}

TEST_CASE("meridionalapi.slip_axial_rotor")
{
    // An axial rotor with a slip factor given, its hub rising, its casing flat or
    // rising: they diverged with the slip's trailing edge Vm read live (it moved
    // with that station's own mass flow balance), and with the old relaxation at a
    // relaxation constant of 12. Converged, with less work for less slip.
    for (double sigma : {0.95, 0.9})
        for (bool casing_up : {false, true})
        {
            CAPTURE(sigma);
            CAPTURE(casing_up);
            auto pb = annulus_rotor();
            pb.hub = straight(0., 0.5, 1., 0.6);
            if (casing_up)
                pb.shroud = straight(0., 1.0, 1., 1.1);
            const auto none = yams::api::solve(pb);
            REQUIRE(none.status == yams::api::Status::Converged);
            pb.rows[0].slip = yams::api::Slip{[sigma](double) { return sigma; }};
            for (double b : {9.6, 12.})
            {
                CAPTURE(b);
                pb.options.relax_constant = b;
                const auto res = yams::api::solve(pb);
                CAPTURE(res.divergence);
                REQUIRE(res.status == yams::api::Status::Converged);
                CHECK(res.iterations < 500u);
                const auto &g = *res.solver_case.gi->g, &gn = *none.solver_case.gi->g;
                const size_t te = res.rows[0].i_te, jm = g.nCols() / 2;
                CHECK(g(te, jm).Vu < gn(none.rows[0].i_te, jm).Vu);
                CHECK(g(te, jm).Vu > 0.);
            }
        }
}

TEST_CASE("meridionalapi.centrifugal_refinement")
{
    // The centrifugal channel without blades, 31, 61 and 121 stations, the same
    // inlet and outlet stations. At the inlet, which sees the bend's curvature
    // downstream, the flow converges with the grid at first order (0.29 % between
    // 31 and 61 stations, 0.14 % between 61 and 121). At the outlet, in the radial
    // diffuser without curvature, it is the same on every grid (3e-5 apart, the
    // noise of the mass flow's integration).
    std::vector<yams::api::Result> res;
    for (size_t n : {31u, 61u, 121u})
    {
        auto pb = yams::tests::centrifugal_problem();
        pb.rows.clear();
        pb.inlet.Vu = [](double) { return 20.; };
        pb.options.n_stations = n;
        pb.options.tol_rel_pos = 1e-8; // the differences between grids above the solver's
        pb.options.max_geom = 20000;
        res.push_back(yams::api::solve(pb));
        CAPTURE(n);
        REQUIRE(res.back().status == yams::api::Status::Converged);
    }
    // the largest relative difference of Vm and of the stream lines' z at a station
    auto diff = [](const yams::api::Result &a, const yams::api::Result &b, bool outlet)
    {
        const auto &ga = *a.solver_case.gi->g, &gb = *b.solver_case.gi->g;
        const size_t ia = outlet ? ga.nRows() - 1 : 0, ib = outlet ? gb.nRows() - 1 : 0, nj = ga.nCols();
        const double span = std::hypot(ga(ia, 0).x - ga(ia, nj - 1).x, ga(ia, 0).y - ga(ia, nj - 1).y);
        double d = 0.;
        for (size_t j = 0; j < nj; j++)
        {
            d = std::max(d, std::abs(ga(ia, j).Vm / gb(ib, j).Vm - 1.));
            d = std::max(d, std::hypot(ga(ia, j).x - gb(ib, j).x, ga(ia, j).y - gb(ib, j).y) / span);
        }
        return d;
    };
    const double d1 = diff(res[0], res[1], false), d2 = diff(res[1], res[2], false);
    CHECK(d1 < 5e-3);
    CHECK(d2 < 0.6 * d1);
    CHECK(diff(res[0], res[1], true) < 1e-4);
    CHECK(diff(res[1], res[2], true) < 1e-4);
}

TEST_CASE("meridionalapi.trailing_edge_on_the_outlet")
{
    // Turbo Blade Forge's centrifugal template as it is, its casings ending at R2 on
    // the trailing edge: the edge's station is the outlet, the last of the grid.
    auto pb = yams::tests::centrifugal_problem(false);
    std::vector<yams::api::RowStations> rows;
    const auto sc = yams::api::make_case(pb, &rows);
    const auto &g = *sc.gi->g;
    const size_t ni = g.nRows(), nj = g.nCols();
    CHECK(ni == pb.options.n_stations);
    CHECK(rows[0].i_te == ni - 1);
    for (size_t j = 0; j < nj; j++)
        CHECK(g(ni - 1, j).y == doctest::Approx(yams::tests::centrifugal_r2));
    CHECK(g(ni - 1, 0).x == doctest::Approx(0.035));
    CHECK(g(ni - 1, nj - 1).x == doctest::Approx(0.030));

    // With Wiesner's slip taken from the leading edge it converges; the flow leaves
    // the impeller as with the casings prolonged (Vu within 1 % at mid span: 299.1
    // against 300.6 m/s). (With the default distribution, the slip near the trailing
    // edge, the hub has floor points in the middle of the row, FlowReversal, as
    // slip_compressible_design_point.)
    pb.rows[0].slip = yams::api::Slip{};
    CHECK(yams::api::solve(pb).status == yams::api::Status::FlowReversal);
    pb.rows[0].slip = yams::api::Slip{.distribution = yams::api::SlipDistribution::Linear};
    const auto res = yams::api::solve(pb);
    REQUIRE(res.status == yams::api::Status::Converged);
    CHECK(res.mass_flow_error < 1e-3);
    auto pp = yams::tests::centrifugal_problem();
    pp.rows[0].slip = yams::api::Slip{.distribution = yams::api::SlipDistribution::Linear};
    const auto prolonged = yams::api::solve(pp);
    REQUIRE(prolonged.status == yams::api::Status::Converged);
    const auto &gp = *prolonged.solver_case.gi->g;
    const auto &gr = *res.solver_case.gi->g;
    CHECK(gr(ni - 1, nj / 2).Vu == doctest::Approx(gp(prolonged.rows[0].i_te, nj / 2).Vu).epsilon(0.01));

    // An outlet given elsewhere: refused, the edge and the remedy named
    pb.outlet_station = yams::api::Station{.hub = 0.9, .shroud = 0.9};
    try
    {
        yams::api::make_case(pb);
        FAIL("an outlet given before the trailing edge on the end of the channel was accepted");
    }
    catch (const std::invalid_argument &e)
    {
        const std::string m = e.what();
        CHECK(m.find("trailing edge of blade row Impeller") != std::string::npos);
        CHECK(m.find("outlet station") != std::string::npos);
    }
    // the same feet as the edge's: one station
    pb.outlet_station = yams::api::Station{.hub = 1., .shroud = 1.};
    CHECK(yams::api::make_case(pb).gi->g->nRows() == ni);
}

TEST_CASE("meridionalapi.trailing_edge_near_the_outlet")
{
    // The template's trailing edge trace moved by 2e-7 m (4e-5 of the outlet's
    // length, a trace from a numerical intersection): on the end of the channel
    // still (within 1e-4 of the outlet's length)
    const double r2 = yams::tests::centrifugal_r2;
    auto moved = [r2](double d)
    {
        auto pb = yams::tests::centrifugal_problem(false);
        pb.rows[0].te_trace = Curve2d{{{0.035, r2 - d}, {0.030, r2 - d}}, {0., 0., 1., 1.}, 1};
        return pb;
    };
    for (double d : {2e-7, -2e-7})
    {
        CAPTURE(d);
        std::vector<yams::api::RowStations> rows;
        const auto sc = yams::api::make_case(moved(d), &rows);
        CHECK(rows[0].i_te == sc.gi->g->nRows() - 1);
    }
    // Further inside (1e-5 m): out of order with the outlet, the edge named with
    // the remedy
    try
    {
        yams::api::make_case(moved(1e-5));
        FAIL("a trailing edge just before the outlet was accepted");
    }
    catch (const std::invalid_argument &e)
    {
        const std::string m = e.what();
        CHECK(m.find("the trailing edge of blade row Impeller is not upstream of the outlet station") != std::string::npos);
        CHECK(m.find("extend the channel downstream") != std::string::npos);
    }
    // Feet {1, 1} given with a shape: the shape on the walls' ends, the outlet
    auto pb = yams::tests::centrifugal_problem(false);
    pb.rows[0].te = yams::api::Station{.hub = 1., .shroud = 1., .shape = pb.rows[0].te_trace};
    pb.rows[0].te_trace.reset();
    std::vector<yams::api::RowStations> rows;
    const auto sc = yams::api::make_case(pb, &rows);
    CHECK(rows[0].i_te == sc.gi->g->nRows() - 1);
}

TEST_CASE("meridionalapi.leading_edge_on_the_inlet")
{
    // The solver takes its inlet conditions on the first station: a leading edge
    // there is refused, the row named, the remedy given.
    auto pb = annulus_rotor();
    pb.rows[0].le_trace = straight(0., 0.5, 0., 1.0);
    try
    {
        yams::api::make_case(pb);
        FAIL("a leading edge on the inlet was accepted");
    }
    catch (const std::invalid_argument &e)
    {
        const std::string m = e.what();
        CHECK(m.find("leading edge of blade row R1") != std::string::npos);
        CHECK(m.find("extend the channel upstream") != std::string::npos);
    }
    // A trace that does not cross the channel: its row and edge named
    pb.rows[0].le_trace = straight(0.4, 1.2, 0.5, 1.5);
    try
    {
        yams::api::make_case(pb);
        FAIL("a trace outside the channel was accepted");
    }
    catch (const std::invalid_argument &e)
    {
        CHECK(std::string{e.what()}.find("blade row R1's leading edge: ") != std::string::npos);
    }
}

TEST_CASE("meridionalapi.edges_by_feet")
{
    // A row's edges by their feet: the stations of the straight traces between the
    // same points (the walls' parameters are their z here).
    auto pb = annulus_rotor();
    pb.rows[0].le = yams::api::Station{.hub = 0.38, .shroud = 0.42};
    pb.rows[0].te = yams::api::Station{.hub = 0.58, .shroud = 0.64};
    auto pt = annulus_rotor();
    pt.rows[0].le_trace = straight(0.38, 0.5, 0.42, 1.0);
    pt.rows[0].te_trace = straight(0.58, 0.5, 0.64, 1.0);
    std::vector<yams::api::RowStations> rf, rt;
    const auto sf = yams::api::make_case(pb, &rf), st = yams::api::make_case(pt, &rt);
    const auto &gf = *sf.gi->g, &gt = *st.gi->g;
    REQUIRE(gf.nRows() == gt.nRows());
    CHECK(rf[0].i_le == rt[0].i_le);
    CHECK(rf[0].i_te == rt[0].i_te);
    for (size_t i = 0; i < gf.nRows(); i++)
        for (size_t j = 0; j < gf.nCols(); j++)
        {
            CHECK(gf(i, j).x == doctest::Approx(gt(i, j).x).epsilon(1e-9));
            CHECK(gf(i, j).y == doctest::Approx(gt(i, j).y).epsilon(1e-9));
        }

    // both a trace and feet: refused
    pb.rows[0].le_trace = pt.rows[0].le_trace;
    try
    {
        yams::api::make_case(pb);
        FAIL("an edge given both by its trace and its feet was accepted");
    }
    catch (const std::invalid_argument &e)
    {
        CHECK(std::string{e.what()}.find("blade row R1's leading edge: given both") != std::string::npos);
    }

    // The centrifugal template not prolonged, its trailing edge by its feet on the
    // walls' ends: the outlet, as its trace
    auto pc = yams::tests::centrifugal_problem(false);
    const auto by_trace = yams::api::make_case(pc);
    pc.rows[0].te_trace.reset();
    pc.rows[0].te = yams::api::Station{.hub = 1., .shroud = 1.};
    std::vector<yams::api::RowStations> rc;
    const auto by_feet = yams::api::make_case(pc, &rc);
    const auto &ga = *by_trace.gi->g, &gb = *by_feet.gi->g;
    REQUIRE(ga.nRows() == gb.nRows());
    CHECK(rc[0].i_te == gb.nRows() - 1);
    for (size_t i = 0; i < ga.nRows(); i++)
        for (size_t j = 0; j < ga.nCols(); j++)
        {
            CHECK(gb(i, j).x == doctest::Approx(ga(i, j).x).epsilon(1e-9));
            CHECK(gb(i, j).y == doctest::Approx(ga(i, j).y).epsilon(1e-9));
        }
}

TEST_CASE("meridionalapi.station_spacing_modes")
{
    // Rotor 37 with its inlet and outlet given by their feet at the walls' starts
    // and ends: spread by z as without them (StationSpacing::Auto), the same run to
    // the bit; by the arc lengths on request, a different grid.
    auto pb = yams::tests::rotor37();
    const auto ref = yams::api::solve(pb);
    REQUIRE(ref.status == yams::api::Status::Converged);
    auto pf = pb;
    pf.inlet_station = yams::api::Station{.hub = 0., .shroud = 0.};
    pf.outlet_station = yams::api::Station{.hub = 1., .shroud = 1.};
    const auto feet = yams::api::solve(pf);
    REQUIRE(feet.status == yams::api::Status::Converged);
    CHECK(feet.iterations == ref.iterations);
    const auto &ga = *ref.solver_case.gi->g, &gb = *feet.solver_case.gi->g;
    REQUIRE(ga.nRows() == gb.nRows());
    bool same = true;
    for (size_t i = 0; i < ga.nRows(); i++)
        for (size_t j = 0; j < ga.nCols(); j++)
            same = same && ga(i, j).x == gb(i, j).x && ga(i, j).y == gb(i, j).y && ga(i, j).Vm == gb(i, j).Vm;
    CHECK(same);

    pf.options.station_spacing = yams::api::StationSpacing::ArcLength;
    const auto arc = yams::api::make_case(pf);
    const auto &gc = *arc.gi->g;
    double moved = 0.;
    for (size_t i = 0; i < gc.nRows(); i++)
        moved = std::max(moved, std::abs(gc(i, 0).x - ga(i, 0).x));
    CHECK(moved > 0.);

    // by z on walls along which z does not increase: refused
    auto pr = radial_diffuser();
    pr.options.station_spacing = yams::api::StationSpacing::Z;
    CHECK_THROWS_AS(yams::api::make_case(pr), std::invalid_argument);
}

TEST_CASE("meridionalapi.wiesner_centrifugal_only")
{
    // The radius ratio of Wiesner's model: under 1 on the centrifugal impeller, 1
    // on an axial rotor of a cylindrical channel
    const auto pc = yams::tests::centrifugal_problem();
    const double ratio = yams::api::row_radius_ratio(pc, 0);
    CHECK(ratio > 0.3);
    CHECK(ratio < 0.7);
    auto pa = annulus_rotor();
    CHECK(yams::api::row_radius_ratio(pa, 0) == doctest::Approx(1.));
    CHECK_THROWS_AS(yams::api::row_radius_ratio(pa, 1), std::invalid_argument);

    // Wiesner on the axial rotor: refused, unless only where centrifugal, the row
    // then with no slip (the same run as without), warned
    const auto none = yams::api::solve(pa);
    REQUIRE(none.status == yams::api::Status::Converged);
    pa.rows[0].slip = yams::api::Slip{};
    CHECK_THROWS_AS(yams::api::make_case(pa), std::invalid_argument);
    pa.rows[0].slip->centrifugal_only = true;
    const auto res = yams::api::solve(pa);
    REQUIRE(res.status == yams::api::Status::Converged);
    CHECK(res.iterations == none.iterations);
    const auto &g = *res.solver_case.gi->g, &gn = *none.solver_case.gi->g;
    for (size_t j = 0; j < g.nCols(); j++)
        CHECK(g(g.nRows() - 1, j).Vu == gn(gn.nRows() - 1, j).Vu);
    REQUIRE(res.warnings.size() == 1u);
    CHECK(res.warnings[0].find("blade row R1: not centrifugal") != std::string::npos);

    // An axial rotor whose hub rises (0.5 to 0.6): r1 / r2 = 0.992, where Wiesner's
    // correction takes sigma to about 0 (Vu reversed at the trailing edge, no
    // work). Not clearly centrifugal: no slip, the run of the rotor without it,
    // warned
    {
        auto pr = annulus_rotor();
        pr.hub = straight(0., 0.5, 1., 0.6);
        const double ratio = yams::api::row_radius_ratio(pr, 0);
        CHECK(ratio > yams::api::wiesner_ratio_warning);
        CHECK(ratio < 1.);
        const auto ref = yams::api::solve(pr);
        REQUIRE(ref.status == yams::api::Status::Converged);
        pr.rows[0].slip = yams::api::Slip{.centrifugal_only = true};
        const auto rr = yams::api::solve(pr);
        REQUIRE(rr.status == yams::api::Status::Converged);
        CHECK(rr.iterations == ref.iterations);
        const auto &ga = *rr.solver_case.gi->g, &gb = *ref.solver_case.gi->g;
        for (size_t j = 0; j < ga.nCols(); j++)
        {
            CHECK(ga(rr.rows[0].i_te, j).Vu == gb(ref.rows[0].i_te, j).Vu);
            CHECK(ga(rr.rows[0].i_te, j).Vu > 0.);
        }
        REQUIRE(rr.warnings.size() == 1u);
        CHECK(rr.warnings[0].find("blade row R1: not centrifugal") != std::string::npos);
    }

    // on the centrifugal impeller, centrifugal_only changes nothing
    auto p1 = yams::tests::centrifugal_problem(), p2 = p1;
    p1.rows[0].slip = yams::api::Slip{};
    p2.rows[0].slip = yams::api::Slip{.centrifugal_only = true};
    const auto r1 = yams::api::solve(p1), r2 = yams::api::solve(p2);
    CHECK(r1.iterations == r2.iterations);
    const auto &g1 = *r1.solver_case.gi->g, &g2 = *r2.solver_case.gi->g;
    CHECK(g1(r1.rows[0].i_te, 5).Vu == g2(r2.rows[0].i_te, 5).Vu);
}

TEST_CASE("meridionalapi.solver_refuses_leading_edge_on_first_station")
{
    // The leading edge's station takes its rothalpy and r Vu from the station
    // upstream: a SolverCase built without the API with i1 = 0 is refused, not read
    // out of the grid
    auto sc = yams::api::make_case(annulus_rotor());
    sc.bld_info_lst[0].i1 = 0;
    CHECK_THROWS_AS(yams::curvature_solver(sc), std::invalid_argument);
}

namespace
{
    // Turbo Blade Forge's propeller with a hub cone, from r0 at the inlet to 0.1
    // (a fan's or propeller's spinner): its stations crossed under 0.9 near the
    // cone, Auto takes the meridional gradient's terms.
    yams::api::Problem propeller_hub_cone(double r0, size_t n_stations)
    {
        auto pb = yams::tests::propeller_problem_yams_sign();
        pb.hub = Curve2d{{{-0.125, r0}, {-0.07, 0.1}, {0.04, 0.1}, {0.125, 0.1}}, {0., 0., 0., 0., 1., 1., 1., 1.}, 3};
        pb.options.n_stations = n_stations;
        pb.options.max_geom = 8000;
        return pb;
    }
}

TEST_CASE("meridionalapi.meridional_gradient_auto_hub_cone")
{
    // An axial channel with a hub cone: Auto takes the terms (its initial grid at
    // cos(phi + gamma) 0.74), and converges with them at 31 stations (2700
    // iterations, 3024 without).
    const auto res = yams::api::solve(propeller_hub_cone(0.05, 31));
    CAPTURE(res.divergence);
    REQUIRE(res.status == yams::api::Status::Converged);
    CHECK(res.solver_case.use_meridional_grad);
    CHECK(res.mass_flow_error < 1e-3);
    CHECK(res.warnings.empty());
}

TEST_CASE("meridionalapi.meridional_gradient_auto_rerun")
{
    // With the cone from 0.07, at 61 stations, the terms make the propeller
    // diverge from its leading edge's close stations (doc/design/meridional-
    // gradient.md, 6; at 234 iterations with clang -O3, -O0 and
    // -ffp-contract=off alike; at 51 stations it ranged from 596 to 2257 with the
    // build): Auto runs it again without them, warned, here stopped at max_geom.
    // The second run is Off's to the bit: the initial state is made again. On
    // returns the divergence as it is.
    constexpr size_t max_geom = 500;
    auto pb = propeller_hub_cone(0.07, 61);
    pb.options.max_geom = max_geom;
    std::vector<size_t> its;
    const auto res = yams::api::solve(pb, [&its](size_t it, double, double) { its.push_back(it); return true; });
    CAPTURE(res.divergence);
    CHECK(res.status == yams::api::Status::NotConverged);
    CHECK(res.iterations == max_geom);
    CHECK_FALSE(res.solver_case.use_meridional_grad);
    REQUIRE_FALSE(res.warnings.empty());
    CHECK(res.warnings[0].find("diverged with the meridional gradient's terms") != std::string::npos);
    CHECK(res.warnings[0].find("run again without them") != std::string::npos);
    // the progress counts on through the second run: never back
    REQUIRE(its.size() > max_geom);
    CHECK(std::ranges::is_sorted(its));
    CHECK(its.back() > max_geom);

    auto po = pb;
    po.options.meridional_gradient = yams::api::MeridionalGradient::Off;
    const auto off = yams::api::solve(po);
    CHECK(off.status == yams::api::Status::NotConverged);
    const auto &g = *res.solver_case.gi->g, &go = *off.solver_case.gi->g;
    REQUIRE(g.nRows() == go.nRows());
    bool same = true;
    for (size_t i = 0; i < g.nRows(); i++)
        for (size_t j = 0; j < g.nCols(); j++)
            same = same && g(i, j).x == go(i, j).x && g(i, j).y == go(i, j).y && g(i, j).Vm == go(i, j).Vm;
    CHECK(same);

    pb.options.meridional_gradient = yams::api::MeridionalGradient::On;
    const auto on = yams::api::solve(pb);
    CHECK(on.status == yams::api::Status::Diverged);
    CHECK(on.solver_case.use_meridional_grad);
    for (const auto &w : on.warnings)
        CHECK(w.find("run again without them") == std::string::npos);
}

TEST_CASE("meridionalapi.meridional_gradient_auto_rerun_callback")
{
    // The rerun of meridional_gradient_auto_rerun, said by solve's Rerun callback:
    // once, between the first run's last Progress call and the second run's first,
    // with the first run's iterations, its divergence and the second run's max_geom.
    using yams::api::RerunInfo;
    constexpr size_t max_geom = 500;
    auto pb = propeller_hub_cone(0.07, 61);
    pb.options.max_geom = max_geom;
    std::vector<size_t> its; // Progress's iterations; 0 marks on_rerun
    std::vector<RerunInfo> reruns;
    const auto res = yams::api::solve(
        pb, [&its](size_t it, double, double) { its.push_back(it); return true; },
        [&its, &reruns](const RerunInfo &r) { its.push_back(0); reruns.push_back(r); });
    CAPTURE(res.divergence);
    CHECK(res.status == yams::api::Status::NotConverged);
    REQUIRE(reruns.size() == 1u);
    const auto &r = reruns[0];
    CHECK(r.first_status == yams::api::Status::Diverged);
    CHECK_FALSE(r.divergence.empty());
    CHECK(r.max_iterations == max_geom);
    CHECK(res.warnings[0].find(r.divergence) != std::string::npos);
    // n_first is the number of Progress calls before the rerun, the last one's
    // iteration, and the second run starts at n_first + 1
    const auto mark = std::ranges::find(its, 0u);
    REQUIRE(mark != its.end());
    const auto n_before = static_cast<size_t>(mark - its.begin());
    CHECK(r.first_iterations == n_before);
    REQUIRE(n_before > 0u);
    CHECK(its[n_before - 1] == r.first_iterations);
    REQUIRE(its.size() > n_before + 1);
    CHECK(its[n_before + 1] == r.first_iterations + 1);
    // the second run has its own iterations, Progress's minus first_iterations
    CHECK(its.back() - r.first_iterations == res.iterations);
    CHECK(its.size() == n_before + 1 + res.iterations);

    // Progress cancels the second run as the first one
    const auto cancelled = yams::api::solve(
        pb, [&r](size_t it, double, double) { return it < r.first_iterations + 10; }, {});
    CHECK(cancelled.status == yams::api::Status::Cancelled);
    CHECK_FALSE(cancelled.solver_case.use_meridional_grad);
}

TEST_CASE("meridionalapi.meridional_gradient_rerun_callback_not_called")
{
    // Never called without a rerun: Auto converging with the terms (the oblique
    // diffuser), On diverging, Off.
    size_t n = 0;
    const yams::api::Rerun count = [&n](const yams::api::RerunInfo &) { ++n; };
    const yams::api::Progress go = [](size_t, double, double) { return true; };

    const auto auto_ok = yams::api::solve(oblique_diffuser(0.2, 21), go, count);
    CHECK(auto_ok.status == yams::api::Status::Converged);
    CHECK(auto_ok.solver_case.use_meridional_grad);
    CHECK(n == 0u);

    auto pb = propeller_hub_cone(0.07, 61);
    pb.options.max_geom = 500;
    pb.options.meridional_gradient = yams::api::MeridionalGradient::On;
    const auto on = yams::api::solve(pb, go, count);
    CHECK(on.status == yams::api::Status::Diverged);
    CHECK(n == 0u);

    pb.options.meridional_gradient = yams::api::MeridionalGradient::Off;
    const auto off = yams::api::solve(pb, go, count);
    CHECK(off.status == yams::api::Status::NotConverged);
    CHECK(n == 0u);
}

namespace
{
    // The annulus rotor on a hub tilted by dr, at ns stations relaxed alike
    // (local_relaxation off), the terms taken in Auto (warn_crossing_cos raised
    // over the tilt's cos): with min_crossing_cos close to 1, the first stream
    // lines' relocations cross a station under it, in Auto as in Off.
    yams::api::Problem annulus_crossing(double dr, size_t ns, double min_crossing_cos)
    {
        auto pb = annulus_rotor();
        pb.hub = straight(0., 0.5, 1., 0.5 + dr);
        pb.options.n_stations = ns;
        pb.options.local_relaxation = false;
        pb.options.warn_crossing_cos = 0.99999;
        pb.options.min_crossing_cos = min_crossing_cos;
        pb.options.max_geom = 60;
        return pb;
    }

    // Auto's first run stopped by the stations' crossing check, the rerun
    // cancelled by Progress at its first iteration: the first run's last
    // relocation logs a residual without a Progress call, first_iterations counts
    // the calls, and the rerun's iterations follow without a gap.
    void check_rerun_after_crossing(const yams::api::Problem &pb)
    {
        std::vector<size_t> its; // 0 marks on_rerun
        std::vector<yams::api::RerunInfo> reruns;
        const auto res = yams::api::solve(
            pb,
            [&its, &reruns](size_t it, double, double)
            {
                its.push_back(it);
                return reruns.empty(); // cancels the rerun at its first iteration
            },
            [&its, &reruns](const yams::api::RerunInfo &r) { its.push_back(0); reruns.push_back(r); });
        REQUIRE(reruns.size() == 1u);
        const auto &r = reruns[0];
        CAPTURE(r.divergence);
        CHECK(r.divergence.find("min_crossing_cos") != std::string::npos);
        const auto n_before = static_cast<size_t>(std::ranges::find(its, 0u) - its.begin());
        CHECK(r.first_iterations == n_before);
        REQUIRE(n_before > 0u);
        for (size_t k = 0; k < n_before; k++)
            CHECK(its[k] == k + 1);
        REQUIRE(its.size() == n_before + 2);
        CHECK(its.back() == r.first_iterations + 1);
        CHECK(res.status == yams::api::Status::Cancelled);
        CHECK_FALSE(res.solver_case.use_meridional_grad);
        CHECK(its.back() - r.first_iterations == res.iterations);
        CHECK(res.warnings[0].find(std::format("after {} iterations", n_before)) != std::string::npos);
    }
}

TEST_CASE("meridionalapi.meridional_gradient_rerun_callback_crossing")
{
    // The crossing check stops Auto's first run in its first iterations (under 10),
    // far from where rounding could move it: checked on 100 neighbouring tilts
    // (0.005 to 0.05), station counts (71 to 121) and thresholds (0.9 to 0.99),
    // built with -O0 and -ffp-contract=off too. Three of them here.
    for (auto [dr, ns, mc] : {std::tuple{0.01, size_t{81}, 0.95}, std::tuple{0.02, size_t{101}, 0.97},
                              std::tuple{0.005, size_t{121}, 0.99}})
    {
        CAPTURE(dr);
        CAPTURE(ns);
        CAPTURE(mc);
        check_rerun_after_crossing(annulus_crossing(dr, ns, mc));
    }
}


namespace
{
    // A crossover: a vaneless radial channel of width b out from r1 to R, a 180 deg
    // bend about the hub (inner radius ri, the shroud's ri + b, concentric), and back
    // in from R to r2. The walls' straight parts have the same lengths, the bend's
    // differ: pi ri on the hub, pi (ri + b) on the shroud.
    Curve2d crossover_wall(double z0, double rho, double zc, double r1, double R, double r2)
    {
        constexpr double pi = std::numbers::pi;
        std::vector<std::array<double, 2>> pts;
        const size_t n_line = 40, n_arc = 60;
        for (size_t k = 0; k < n_line; k++)
            pts.push_back({z0, r1 + (R - r1) * k / n_line});
        for (size_t k = 0; k < n_arc; k++)
        {
            const double th = pi * (1. - double(k) / n_arc);
            pts.push_back({zc + rho * std::cos(th), R + rho * std::sin(th)});
        }
        for (size_t k = 0; k <= n_line; k++)
            pts.push_back({zc + rho, R - (R - r2) * k / n_line});
        // parameter: the arc length
        std::vector<double> u(pts.size(), 0.);
        for (size_t k = 1; k < pts.size(); k++)
            u[k] = u[k - 1] + std::hypot(pts[k][0] - pts[k - 1][0], pts[k][1] - pts[k - 1][1]);
        for (auto &x : u)
            x /= u.back();
        return gbs::interpolate(pts, u, 3);
    }

    yams::api::Problem crossover(double b = 0.005, double ri = 0.006, double r1 = 0.05, double R = 0.1, double r2 = 0.06)
    {
        yams::api::Problem pb;
        const double zc = b + ri; // the bend's centre
        pb.hub = crossover_wall(b, ri, zc, r1, R, r2);
        pb.shroud = crossover_wall(0., ri + b, zc, r1, R, r2);
        pb.inlet.vm_mean = 30.;
        pb.inlet.Vu = [](double) { return 60.; };
        pb.options.n_stations = 31;
        return pb;
    }

    double least_crossing_cos(const yams::SolverCase<double> &sc)
    {
        double c = 2.;
        for (const auto &gp : *sc.gi->g)
            c = std::min(c, gp.cgp);
        return c;
    }
}

TEST_CASE("meridionalapi.crossover_stations")
{
    // A crossover whose return leg is shorter than the outgoing one: the stations
    // spread along each wall's arc length pair feet that drift apart along the
    // bend, the hub's being shorter, until a station lies along the flow (cos 0.07):
    // refused, the station between the inlet and the outlet located. Spread
    // StationSpacing::Normal, each crosses both walls at the same angle (cos > 0.99
    // here) and the flow converges.
    auto pb = crossover(0.005, 0.004, 0.05, 0.1, 0.09);
    try
    {
        yams::api::make_case(pb);
        FAIL("a station along the flow accepted");
    }
    catch (const std::invalid_argument &e)
    {
        const std::string m = e.what();
        CAPTURE(m);
        CHECK(m.find("between the inlet station and the outlet station") != std::string::npos);
        CHECK(m.find("(z, r) = (") != std::string::npos);
        CHECK(m.find("StationSpacing::Normal") != std::string::npos);
    }
    auto arc = pb;
    arc.options.min_crossing_cos = 1e-6;
    const auto sa = yams::api::make_case(arc);
    CHECK(least_crossing_cos(sa) < 0.1);

    pb.options.station_spacing = yams::api::StationSpacing::Normal;
    const auto sn = yams::api::make_case(pb);
    CHECK(least_crossing_cos(sn) > 0.99);
    // the inlet and the outlet where they are
    const auto &ga = *sa.gi->g, &gn = *sn.gi->g;
    REQUIRE(ga.nRows() == gn.nRows());
    const size_t ni = gn.nRows(), nj = gn.nCols();
    for (size_t i : {size_t{0}, ni - 1})
        for (size_t j = 0; j < nj; j++)
        {
            CHECK(gn(i, j).x == ga(i, j).x);
            CHECK(gn(i, j).y == ga(i, j).y);
        }
    const auto res = yams::api::solve(pb);
    CAPTURE(res.divergence);
    REQUIRE(res.status == yams::api::Status::Converged);
    CHECK(res.mass_flow_error < 1e-3);
}

TEST_CASE("meridionalapi.crossover_stations_row")
{
    // The crossover with a vaned diffuser in its outgoing leg (edges by their
    // feet): StationSpacing::Normal keeps the row's edges where ArcLength puts
    // them, and moves the stations in between only.
    auto pb = crossover(0.005, 0.004, 0.05, 0.1, 0.09);
    pb.rows.push_back({.name = "S1", .rpm = 0., .blade_count = 17,
                       .metal_angle = [](double m, double) { return (60. - 30. * m) * std::numbers::pi / 180.; },
                       .le = yams::api::Station{.hub = 0.05, .shroud = 0.05},
                       .te = yams::api::Station{.hub = 0.2, .shroud = 0.2}});
    auto arc = pb;
    arc.options.min_crossing_cos = 1e-6;
    std::vector<yams::api::RowStations> ra, rn;
    const auto sa = yams::api::make_case(arc, &ra);
    pb.options.station_spacing = yams::api::StationSpacing::Normal;
    const auto sn = yams::api::make_case(pb, &rn);
    REQUIRE(ra.size() == 1u);
    REQUIRE(rn.size() == 1u);
    CHECK(ra[0].i_le == rn[0].i_le);
    CHECK(ra[0].i_te == rn[0].i_te);
    const auto &ga = *sa.gi->g, &gn = *sn.gi->g;
    REQUIRE(ga.nRows() == gn.nRows());
    bool hard_same = true, moved = false;
    for (size_t i = 0; i < gn.nRows(); i++)
    {
        const bool hard = i == 0 || i == ra[0].i_le || i == ra[0].i_te || i + 1 == gn.nRows();
        for (size_t j = 0; j < gn.nCols(); j++)
        {
            const bool same = gn(i, j).x == ga(i, j).x && gn(i, j).y == ga(i, j).y;
            if (hard)
                hard_same = hard_same && same;
            else
                moved = moved || !same;
        }
    }
    CHECK(hard_same);
    CHECK(moved);
    // past the trailing edge (its feet at the same parameter on walls of
    // different lengths: it leans, cos 0.85, and so do the stations next to it,
    // over 3 of its chords) the stations cross the flow, through the bend
    double c_bend = 2.;
    for (size_t i = rn[0].i_te + 6; i < gn.nRows(); i++)
        for (size_t j = 0; j < gn.nCols(); j++)
            c_bend = std::min(c_bend, gn(i, j).cgp);
    CHECK(c_bend > 0.99);
    CHECK(least_crossing_cos(sa) < 0.1);
    // the stations' feet downstream along each wall, by their arc lengths
    const yams::api::detail::Wall hub{pb.hub, "hub", yams::api::detail::WallCoord::ArcLength},
        shroud{pb.shroud, "shroud", yams::api::detail::WallCoord::ArcLength};
    const size_t nj = gn.nCols();
    for (size_t i = 1; i < gn.nRows(); i++)
    {
        CAPTURE(i);
        CHECK(hub.c_of_point({gn(i, 0).x, gn(i, 0).y}) > hub.c_of_point({gn(i - 1, 0).x, gn(i - 1, 0).y}));
        CHECK(shroud.c_of_point({gn(i, nj - 1).x, gn(i, nj - 1).y}) > shroud.c_of_point({gn(i - 1, nj - 1).x, gn(i - 1, nj - 1).y}));
    }
}

namespace
{
    // An axial-to-radial bend of sharp corners (degree 1 walls), width w: the hub
    // along r = r0 to z = L + w, then up; the shroud along r = r0 + w to z = L,
    // then up (its corner, the inner one).
    yams::api::Problem sharp_elbow(double w = 0.05, double r0 = 0.1, double L = 0.1, double R = 0.3)
    {
        yams::api::Problem pb;
        pb.hub = Curve2d{{{0., r0}, {L + w, r0}, {L + w, R}}, {0., 0., 0.5, 1., 1.}, 1};
        pb.shroud = Curve2d{{{0., r0 + w}, {L, r0 + w}, {L, R}}, {0., 0., 0.5, 1., 1.}, 1};
        pb.inlet.vm_mean = 30.;
        pb.options.n_stations = 31;
        return pb;
    }
}

TEST_CASE("meridionalapi.sharp_elbow_normal_stations")
{
    // An axial-to-radial bend of sharp corners: around the shroud's inner corner the
    // walls' tangents do not face each other, StationSpacing::Normal's stations fan
    // out of the corner, and more stations do worse (cos 0.85 at 11, 0.30 at 31,
    // refused at 61; not strictly: 0.38 at 41). The refusal names the fan and its
    // remedies; ArcLength takes it (cos 0.66).
    auto pb = sharp_elbow();
    pb.options.station_spacing = yams::api::StationSpacing::ArcLength;
    CHECK(least_crossing_cos(yams::api::make_case(pb)) > 0.6);
    pb.options.station_spacing = yams::api::StationSpacing::Normal;
    pb.options.n_stations = 11;
    CHECK(least_crossing_cos(yams::api::make_case(pb)) > 0.8);
    // at 31, under the threshold lowered (0.30 against ArcLength's 0.66)
    pb.options.n_stations = 31;
    pb.options.min_crossing_cos = 0.05;
    CHECK(least_crossing_cos(yams::api::make_case(pb)) < 0.35);
    pb.options.min_crossing_cos = 0.3;
    // refused at 61
    {
        pb.options.n_stations = 61;
        try
        {
            yams::api::make_case(pb);
            FAIL("a station fanning out of the corner accepted");
        }
        catch (const std::invalid_argument &e)
        {
            const std::string m = e.what();
            CAPTURE(m);
            CHECK(m.find("between the inlet station and the outlet station") != std::string::npos);
            CHECK(m.find("(z, r) = (") != std::string::npos);
            CHECK(m.find("fanning out of a sharp corner") != std::string::npos);
            CHECK(m.find("round the wall, or take StationSpacing::ArcLength") != std::string::npos);
            CHECK(m.find("too few stations") == std::string::npos);
        }
    }
    // a crossover of width 30 mm about a hub of radius 0.5 mm: a station of the
    // fan leaves the channel, said so
    auto tight = crossover(0.03, 0.0005, 0.05, 0.1, 0.06);
    tight.options.station_spacing = yams::api::StationSpacing::Normal;
    try
    {
        yams::api::make_case(tight);
        FAIL("a station out of the channel accepted");
    }
    catch (const std::invalid_argument &e)
    {
        const std::string m = e.what();
        CAPTURE(m);
        CHECK(m.find("between the inlet station and the outlet station, leaves the channel") != std::string::npos);
        CHECK(m.find("fanning out of a sharp corner") != std::string::npos);
        CHECK(m.find("an edge") == std::string::npos);
    }
}
