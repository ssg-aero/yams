#pragma once
// The blade models of a plugin (blademodels.h), for the tests that need them: they
// are skipped when no plugin is loaded (the YAMS_BLADE_MODELS environment
// variable, the path of the plugin's library).
#include "yams_doctest.h"
#include <blademodels.h>
#include <curvaturesolver.h>
#include <cmath>
#include <exception>

namespace yams::tests
{
    inline bool have_blade_models()
    {
        static const bool ok = []
        {
            try
            {
                return yams::blade_models::loaded();
            }
            catch (const std::exception &e)
            {
                MESSAGE(e.what());
                return false;
            }
        }();
        return ok;
    }

    /// The plugin's slip models with the arguments their authors give them: kappa2
    /// the trailing edge's metal angle (rad), z the blade count, r1 and r2 the row's
    /// radii
    inline double wiesner_slip(double kappa2, double z, double r1, double r2)
    {
        yams_slip_input in{};
        in.k2 = kappa2;
        in.sin_gamma = 1.;
        in.r2 = r2;
        in.row_r1 = r1;
        in.row_r2 = r2;
        in.z_effective = in.z_exit = z;
        in.rotation = 1.;
        return yams::blade_models::slip("wiesner").sigma(&in);
    }
    inline double aungier_slip(double kappa2, double z, double sin_slope, double r1, double r2)
    {
        yams_slip_input in{};
        in.k2 = kappa2;
        in.sin_gamma = sin_slope;
        in.r2 = r2;
        in.row_r1 = r1;
        in.row_r2 = r2;
        in.z_effective = in.z_exit = z;
        in.rotation = 1.;
        return yams::blade_models::slip("aungier").sigma(&in);
    }
    /// backsweep positive against the rotation, turning = dbeta/dm
    inline double qiu_slip(double backsweep, double z, double sin_gamma, double r2, double phi2, double turning, double t2 = 0.)
    {
        yams_slip_input in{};
        in.k2 = -backsweep;
        in.dk_dm = turning;
        in.sin_gamma = sin_gamma;
        in.r2 = r2;
        in.phi2 = phi2;
        in.z_effective = in.z_exit = z;
        in.rotation = 1.;
        in.te_thickness = t2;
        return yams::blade_models::slip("qiu").sigma(&in);
    }
    /// The same as BladeInfo::slip_flow takes it, the angles signed with the rotation
    inline auto qiu_slip_flow(double z, double rpm)
    {
        return [z, rot = rpm < 0. ? -1. : 1.](double l, double phi2, double k2, double dk_dm, double sin_gamma, double r2)
        {
            yams_slip_input in{};
            in.l = l;
            in.phi2 = phi2;
            in.k2 = k2;
            in.dk_dm = dk_dm;
            in.sin_gamma = sin_gamma;
            in.r2 = r2;
            in.z_effective = in.z_exit = z;
            in.rotation = rot;
            return yams::blade_models::slip("qiu").sigma(&in);
        };
    }
    /// The plugin's incidence blending on a grid's row
    inline double incidence_weight(const yams::MeridionalGrid<double> &g, int i, int i1, int i2, int j, double pitch)
    {
        return i <= i1 ? 1. : yams::row_weight<double>(yams::blade_models::incidence().weight, g, i, i1, i2, j, pitch);
    }
}

/// At the head of a test case that needs a blade models plugin
#define YAMS_NEEDS_BLADE_MODELS()                                                      \
    if (!yams::tests::have_blade_models())                                             \
    {                                                                                  \
        MESSAGE("skipped: no blade models plugin (YAMS_BLADE_MODELS)");                \
        return;                                                                        \
    }
