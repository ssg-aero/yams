#include "yams_doctest.h"
#include <meridionalapi.h>
#include "centrifugal_case.h"
#include "propeller_case.h"
#include "rotor37_case.h"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <functional>
#include <string>
#include <utility>
#include <vector>

namespace
{
    /// How many points of the two grids are not the same, to the last bit
    size_t differences(const yams::MeridionalGrid<double> &a, const yams::MeridionalGrid<double> &b)
    {
        // (no padding: iB, an int, is followed by 4 bytes that are compared apart)
        using P = yams::MeridionalGridPoint<double>;
        size_t n = 0;
        for (size_t i = 0; i < a.nRows(); i++)
            for (size_t j = 0; j < a.nCols(); j++)
            {
                const P &p = a(i, j), &q = b(i, j);
                n += p.iB != q.iB || std::memcmp(&p.x, &q.x, offsetof(P, iB)) != 0 ||
                     std::memcmp(&p.k, &q.k, sizeof(P) - offsetof(P, k)) != 0;
            }
        return n;
    }
}

TEST_CASE("kernels.cached_is_reference")
{
    // SolverKernels::Cached computes the same operations on the same values as
    // Reference, fewer times: the same iterations, the same grid to the last
    // bit, the runs taken to their end (converged, with a flow reversal,
    // diverged; the designed rows turned to their direct mode). The paths of
    // the stations' march they take: free flow, a row in direct mode and
    // designed by its work coefficient or its outlet angle, a slip, a loss
    // coefficient, the meridional gradient's terms, an incompressible flow.
    // Not taken: a row designed by its absolute outlet angle (DESIGN_ALPHA_OUT,
    // which the API does not give and Cached leaves as it is), the models of a
    // plugin, several rows.
    using yams::api::Problem;
    using yams::api::Status;
    struct Case
    {
        std::string name;
        Status status; // of the run at its end
        std::function<Problem()> make;
    };
    std::vector<Case> cases{
        {"rotor 37", Status::Converged, [] { return yams::tests::rotor37(); }},
        {"rotor 37, loss and swirl", Status::Converged, []
         {
             auto pb = yams::tests::rotor37();
             pb.inlet.Vu = [](double l) { return 20. + 10. * l; };
             pb.rows[0].loss = yams::api::Loss{[](double l) { return 0.05 + 0.05 * l; }};
             return pb;
         }},
        {"rotor 37, incompressible", Status::Converged, []
         {
             auto pb = yams::tests::rotor37(60.);
             pb.options.compressible = false;
             return pb;
         }},
        {"rotor 37, designed by its work coefficient", Status::Converged, []
         {
             auto pb = yams::tests::rotor37();
             yams::api::Design design;
             design.work_coefficient = [](double) { return 0.3; };
             pb.rows[0].design = design;
             return pb;
         }},
        {"rotor 37, designed by its outlet angle", Status::Converged, []
         {
             auto pb = yams::tests::rotor37();
             yams::api::Design design;
             design.beta_out = [](double l) { return -0.4 - 0.3 * l; };
             pb.rows[0].design = design;
             return pb;
         }},
        {"centrifugal, slip and loss", Status::Converged, []
         {
             auto pb = yams::tests::centrifugal_problem();
             pb.rows[0].slip = yams::api::Slip{[](double) { return 0.85; }};
             pb.rows[0].loss = yams::api::Loss{[](double) { return 0.1; }};
             return pb;
         }},
        {"centrifugal", Status::FlowReversal, [] { return yams::tests::centrifugal_problem(); }},
        {"propeller", Status::Converged, [] { return yams::tests::propeller_problem_yams_sign(); }},
        {"propeller, diverging", Status::Diverged, [] { return yams::tests::propeller_problem(); }},
    };
    for (const auto &[name, status, make] : cases)
    {
        CAPTURE(name);
        auto pb = make();
        const auto reference = yams::api::solve(pb);
        pb.options.kernels = yams::SolverKernels::Cached;
        const auto cached = yams::api::solve(pb);
        REQUIRE(reference.status == status);
        REQUIRE(cached.status == reference.status);
        REQUIRE(cached.iterations == reference.iterations);
        REQUIRE(cached.residual_max == reference.residual_max);
        REQUIRE(cached.warnings == reference.warnings);
        REQUIRE(differences(*cached.solver_case.gi->g, *reference.solver_case.gi->g) == 0);
    }
}

TEST_CASE("kernels.cached_totals_on_a_new_station")
{
    // A point's gamma is its default until its station's gas state is computed
    // once: the first evaluation of a station's mass flow computes the total
    // pressure with it, then sets it from cp. Cached must not keep those
    // totals for the evaluation's end, as it does when gamma has not moved
    // (compute_gas_properties's return): the state after one evaluation of
    // every station of a new case is Reference's. In a row designed by its work
    // coefficient: there Cached keeps the totals (the swirl is not set again
    // after the integration) and the total temperature changes, so that gamma
    // weighs in the total pressure.
    auto evaluated = [](yams::SolverKernels kernels)
    {
        auto pb = yams::tests::rotor37();
        yams::api::Design design;
        design.work_coefficient = [](double) { return 0.3; };
        pb.rows[0].design = design;
        pb.options.kernels = kernels;
        auto sc = yams::api::make_case(pb);
        yams::apply_bc(sc);
        yams::apply_mf(sc);
        yams::apply_blade_info(sc);
        yams::apply_rotation_speeds(sc);
        const auto &g = *sc.gi->g;
        for (size_t i = 1; i < g.nRows(); i++)
            yams::eq_massflow(150., sc, static_cast<int>(i), true);
        return sc;
    };
    const auto reference = evaluated(yams::SolverKernels::Reference);
    const auto cached = evaluated(yams::SolverKernels::Cached);
    // (the case does have a gamma that is not the points' default)
    const auto &g = *reference.gi->g;
    REQUIRE(g(g.nRows() - 1, 0).ga != yams::MeridionalGridPoint<double>{}.ga);
    REQUIRE(std::isfinite(g(g.nRows() - 1, 0).Pt));
    REQUIRE(differences(*cached.gi->g, g) == 0);
}
