#pragma once
// The centrifugal impeller template of Turbo Blade Forge (its default spec, 5
// sections, no splitter) as a yams::api::Problem, its casings prolonged by a
// vaneless diffuser of the impeller's exit width up to R3 = 1.5 R2 (lengths in m):
//
// - hub, shroud: Turbo Blade Forge's casings, an axial inlet turning to radial as a
//   quarter of an ellipse (cubic), each prolonged radially from R2 = 0.05 to R3 =
//   0.075 (three more poles on the same line, a knot of multiplicity 3 at R2);
//   not prolonged (prolonged = false), the template as it is: the casings end at
//   R2, on the trailing edge;
// - the impeller: 12 blades, 80 000 rpm; its leading edge radial at z = 0, its
//   trailing edge axial at R2, from the hub (z = 0.035) to the shroud (z = 0.030);
// - metal angle: linear from the leading edge's to the trailing edge's, and
//   between the five section heights. Turbo Blade Forge gives them positive with a
//   positive rpm; yams' convention (beta = atan2(Wu, Vm), Wu = Vu - omega r) has
//   them negative, the inlet relative flow at beta < 0: they are negated here
//   (backswept trailing edge, beta2 = -30 deg).
//
// The inlet mean meridional velocity, 85 m/s, is the one of the leading edge's
// metal angles (U / tan beta at the hub and the shroud).
#include <meridionalapi.h>

#include <algorithm>
#include <vector>

namespace yams::tests
{
    inline constexpr double centrifugal_r2 = 0.05;
    inline constexpr double centrifugal_r3 = 1.5 * centrifugal_r2;

    inline yams::api::Problem centrifugal_problem(bool prolonged = true)
    {
        using yams::api::Curve2d;
        // a casing from the axial inlet at r1 to the radial exit at (x2, r2), then
        // radial up to r3
        auto casing = [prolonged](double r1, double x2)
        {
            constexpr double inlet = 0.0165, k = 0.55, r2 = centrifugal_r2, r3 = centrifugal_r3;
            const double d = r3 - r2;
            if (!prolonged)
                return Curve2d{{{-inlet, r1}, {-0.5 * inlet, r1}, {0., r1}, {k * x2, r1}, {x2, r2 - k * (r2 - r1)}, {x2, r2}},
                               {0., 0., 0., 0., 1. / 3., 2. / 3., 1., 1., 1., 1.},
                               3};
            return Curve2d{{{-inlet, r1}, {-0.5 * inlet, r1}, {0., r1}, {k * x2, r1}, {x2, r2 - k * (r2 - r1)}, {x2, r2},
                            {x2, r2 + d / 3.}, {x2, r2 + 2. * d / 3.}, {x2, r3}},
                           {0., 0., 0., 0., 1. / 3., 2. / 3., 1., 1., 1., 2., 2., 2., 2.},
                           3};
        };
        const std::vector<double> heights{0., 0.25, 0.5, 0.75, 1.};
        const std::vector<double> k_le{-0.86817028408988983, -1.0384526988479779, -1.1465960547358753,
                                       -1.2197820639501213, -1.2720869508520307};
        const std::vector<double> k_te{-0.52359822104397868, -0.52359816243748292, -0.52359834489976032,
                                       -0.52359863885303537, -0.52359877517805686};
        yams::api::Problem pb;
        pb.hub = casing(0.012, 0.035);
        pb.shroud = casing(0.033, 0.030);
        pb.rows.push_back({
            .name = "Impeller",
            .rpm = 80000.,
            .blade_count = 12,
            .metal_angle = [heights, k_le, k_te](double m, double l)
            {
                l = std::clamp(l, 0., 1.);
                const size_t k = std::upper_bound(heights.begin() + 1, heights.end() - 1, l) - heights.begin();
                const double w = (l - heights[k - 1]) / (heights[k] - heights[k - 1]);
                auto at = [&](const std::vector<double> &v) { return (1 - w) * v[k - 1] + w * v[k]; };
                return (1 - m) * at(k_le) + m * at(k_te);
            },
            .le_trace = Curve2d{{{0., 0.012}, {0., 0.033}}, {0., 0., 1., 1.}, 1},
            .te_trace = Curve2d{{{0.035, centrifugal_r2}, {0.030, centrifugal_r2}}, {0., 0., 1., 1.}, 1},
        });
        pb.inlet.vm_mean = 85.;
        pb.gas.R = 287.04;
        pb.gas.cp = 1004.5;
        pb.options.n_streams = 11;
        pb.options.n_stations = 61;
        pb.options.max_geom = 3000;
        pb.options.tol_rel_pos = 1e-5;
        return pb;
    }
}
