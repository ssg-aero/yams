#pragma once
// The propeller template of Turbo Blade Forge, its default spec (1 m diameter,
// hub ratio 0.2, 2 flat-plate blades, 3000 rpm), as a yams::api::Problem: the
// channel, the metal angles and the edge traces that Turbo Blade Forge gives
// to yams, with its default operating point (lengths in m). The metal angles are
// those of Turbo Blade Forge's former template, of the opposite sign to yams'
// convention (beta = atan2(Wu, Vm), Wu = Vu - omega r: with a positive rpm and no
// inlet swirl the relative inlet flow is at beta < 0, these angles are positive).
// Turbo Blade Forge has since taken yams' convention (its PR 86): the case stays
// as one of robustness.
//
// - hub, shroud: cylinders, cubic curves from z = -0.125 to 0.125;
// - metal angle: linear between the nine section heights, 1.1e-6 rad more at
//   the trailing edge than at the leading edge;
// - edge traces: cubic curves through the edges' points on the sections, by
//   their chord length (the trailing edge mirrors the leading edge in z).
//
// With these angles of the wrong sign the row must turn the flow from -79 deg to
// +83 deg at the tip: the run becomes unphysical (static temperatures going to
// zero) and diverges. A robustness case: an unphysical input must end as
// Status::Diverged, not by an exception. (The angles negated, or the rpm, the case
// does not diverge: propeller_problem_yams_sign.)
#include <meridionalapi.h>
#include <gbs/bscinterp.h>

#include <algorithm>
#include <vector>

namespace yams::tests
{
    inline yams::api::Problem propeller_problem()
    {
        using yams::api::Curve2d;
        auto cylinder = [](double r)
        {
            return Curve2d{{{-0.125, r}, {-0.125 / 3., r}, {0.125 / 3., r}, {0.125, r}}, {0., 0., 0., 0., 1., 1., 1., 1.}, 3};
        };
        auto edge = [](const gbs::points_vector<double, 2> &q) { return gbs::interpolate(q, 3, gbs::KnotsCalcMode::CHORD_LENGTH); };
        const gbs::points_vector<double, 2> le{
            {-0.026851463607315718, 0.1}, {-0.019534152684438477, 0.15}, {-0.015165723552667654, 0.2},
            {-0.012338626186116475, 0.25}, {-0.010379206519288364, 0.3}, {-0.0089477567049919271, 0.35},
            {-0.0078588362738795103, 0.4}, {-0.00700381287458407, 0.45}, {-0.0063152143217072298, 0.5}};
        gbs::points_vector<double, 2> te;
        for (const auto &p : le)
            te.push_back({-p[0], p[1]});
        const std::vector<double> heights{0., 0.125, 0.25, 0.375, 0.5, 0.625, 0.75, 0.875, 1.};
        const std::vector<double> k_le{1.0038836660422936, 1.1694216690041652, 1.2626260998673227,
                                       1.321446811972131, 1.3616905271595718, 1.390870832202832,
                                       1.4129639806951486, 1.4302567398707167, 1.4441526333949268};
        yams::api::Problem pb;
        pb.hub = cylinder(0.1);
        pb.shroud = cylinder(0.5);
        pb.rows.push_back({
            .name = "Propeller",
            .rpm = 3000.,
            .blade_count = 2,
            .metal_angle = [heights, k_le](double m, double l)
            {
                l = std::clamp(l, 0., 1.);
                const size_t k = std::upper_bound(heights.begin() + 1, heights.end() - 1, l) - heights.begin();
                const double w = (l - heights[k - 1]) / (heights[k] - heights[k - 1]);
                return (1 - w) * k_le[k - 1] + w * k_le[k] + m * 1.1e-6;
            },
            .le_trace = edge(le),
            .te_trace = edge(te),
        });
        pb.inlet.vm_mean = 30.;
        pb.gas.R = 287.04;
        pb.gas.cp = 1004.5;
        pb.options.n_streams = 11;
        pb.options.n_stations = 31;
        pb.options.max_geom = 3000;
        pb.options.tol_rel_pos = 1e-4;
        return pb;
    }

    /// The same propeller with its metal angles in yams' sign (negated): the
    /// physical case. Its blade, 0.054 m long at the hub and 0.013 m at the tip for
    /// a span of 0.4 m, puts close stations where the flow angle is imposed and
    /// high (57 to 83 deg).
    inline yams::api::Problem propeller_problem_yams_sign()
    {
        auto pb = propeller_problem();
        pb.rows[0].metal_angle = [k = pb.rows[0].metal_angle](double m, double l) { return -k(m, l); };
        return pb;
    }
}
