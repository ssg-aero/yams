#pragma once
#include <diffop.h>
#include <numbers>
#include <gbs/math.ixx>
// Using Novak and Hearsey 1977
namespace yams
{
    using std::cos;
    using std::sin;
    using std::sqrt;
    using std::tan;

    template <typename T>
    T cap(T a, T a_max_abs)
    {
        return gbs::sgn(a) * std::min( std::abs(a), a_max_abs );
    }
    template <typename T>
    T cap_angle(T a)
    {
        return cap(a, 80 * (std::numbers::pi_v<T> / 180) );
    }

    const double c_r = 287.04;

    inline auto f_sqVmq2 = [](const auto &gp)
    { return 0.5 * gp.Vm * gp.Vm; };

    inline auto f_mf = [](const auto &gp)
    {
        // return gp.Vm * gp.rho * cos(gp.phi + gp.gam) * ( 2 * std::numbers::pi - gp.th_ ) * gp.y; //Schobeiri p. 273 adapted to Novak 1977 angle convention
        return gp.Vm * gp.rho * gp.cgp * ( 2 * std::numbers::pi - gp.th_ ) * gp.y; //Schobeiri p. 273 adapted to Novak 1977 angle convention
    };

    inline auto f_I = [](const auto &gp)
    { return gp.I; };
    inline auto f_H = [](const auto &gp)
    { return gp.H; };
    inline auto f_S_ = [](const auto &gp)
    { return gp.s; };
    inline auto f_rVu = [](const auto &gp)
    { return gp.y * gp.Vu; };
    inline auto f_rTanBeta = [](const auto &gp)
    { return gp.y * tan(gp.bet); };
    inline auto f_l = [](const auto &gp)
    { return gp.l; };
    inline auto f_m = [](const auto &gp)
    { return gp.m; };
    inline auto f_Mm = [](const auto &gp)
    { return gp.Vm / sqrt(gp.ga * c_r * gp.Ts); };
    inline auto f_Vm = [](const auto &gp)
    { return gp.Vm; };
    inline auto f_Wu = [](const auto &gp)
    { return gp.Vu - gp.omg * gp.y; };
    inline auto f_rWu = [](const auto &gp)
    { return f_Wu(gp) * gp.y; };


    inline auto D = [](const auto &g, const auto &g_metrics, size_t i, size_t j, auto d_ksi, auto d_eth)
    {
        const auto &gp = g(i, j);
        auto cb = cos(gp.bet); //TODO check if caching value cos(beta) tan(beta) cos(phi+gam)... improves speed
        auto tb = tan(gp.bet);
        auto ce = cos(gp.eps);
        auto te = tan(gp.eps);
        // auto drtb_dl = D1_O2_dx2(g, g_metrics, i, j, d_ksi, d_eth, f_rTanBeta);
        auto drtb_dl = g(i, j).drTb_dl;

        auto D1 = gp.cgp * gp.cur;
        auto D2 = gp.y > 0. ? -tb / gp.y * drtb_dl : 0.;
        auto D3 = gp.y > 0. ?  te / gp.y * gp.drtb_dm  : 0.;
        return cb * cb * (D1 + D2 + D3);
    };

    inline auto E = [](const auto &gp)
    {
        auto cb = cos(gp.bet); //TODO check if caching value cos(beta) tan(beta) cos(phi+gam)... improves speed
        auto te = tan(gp.eps);
        auto sp = sin(gp.phi);
        auto cg = cos(gp.gam);
        auto tb = tan(gp.bet);
        return 2. * gp.omg * cb * cb * (te * sp - cg * tb);
    };

    inline auto F = [](const auto &g, const auto &g_metrics, size_t i, size_t j, auto d_ksi, auto d_eth)
    {
        const auto &gp = g(i, j);
        auto cb = cos(gp.bet); //TODO check if caching value cos(beta) tan(beta) cos(phi+gam)... improves speed
        auto sb = sin(gp.bet);
        auto te = tan(gp.eps);
        auto ce = cos(gp.eps);
        // auto dI_dl = D1_O2_dx2(g, g_metrics, i, j, d_ksi, d_eth, f_I);
        // auto dS_dl = D1_O2_dx2(g, g_metrics, i, j, d_ksi, d_eth, f_S_);
        auto dI_dl = gp.dI_dl; 
        auto dS_dl = gp.dS_dl;

        auto F1 = cb * cb * (dI_dl - gp.Ts *dS_dl) / ce;
        auto F2 = cb * gp.sgp + te * sb;
        // the losses' force, along -W, T ds/dm cos(beta) strong: with the blade's
        // force normal to W, which takes its tangential component, a meridional
        // force of -T ds/dm (sin^2 + cos^2), multiplied by cos^2(beta) as the rest
        // (cos^4(beta) before: the cos^2(beta) of the duct taken twice)
        auto F3 = cb * gp.Ts * gp.ds_dm;
        // the meridional gradient along an oblique station (SolverCase::
        // use_meridional_grad, 0 without): the flow's own, sin(phi + gamma)
        // d(Vm^2 / 2)/dm, and the blade force's meridional component, normal to W:
        // f_m = -tan(beta) (Vm / r) d(r Vu)/dm, d(r Vu)/dm = r tan(beta) dVm/dm +
        // Vm d(r tan(beta))/dm + d(omega r^2)/dm. Solved for d(Vm^2 / 2)/dl, the
        // first and the part of the second in dVm/dm sum to sin(phi + gamma)
        // d(Vm^2 / 2)/dm (cos^2 + sin^2), the rest is multiplied by cos^2(beta)
        // (doc/design/meridional-gradient.md).
        const auto Vm = gp.Vm;
        auto F4 = (gp.sgp + te * sb * cb) * Vm * Vm * gp.dlnVm_dm;
        auto F5 = gp.y > 0. ? cb * cb * gp.sgp * tan(gp.bet) * Vm / gp.y * (Vm * gp.drtb_dm + gp.domgr2_dm) : 0.;
        return F1 + F2 * F3 + F4 + F5;
    };

    inline auto G = [](const auto &gp)
    {
        return gp.cgp * gp.cur;
    };

    inline auto J = [](const auto &g, const auto &g_metrics, size_t i, size_t j, auto d_ksi, auto d_eth)
    {
        const auto &gp = g(i, j);
        auto te = tan(gp.eps);
        return gp.y > 0. ? te / gp.y * gp.drVu_dm : 0.;
    };

    inline auto K = [](const auto &g, const auto &g_metrics, size_t i, size_t j, auto d_ksi, auto d_eth)
    {
        const auto &gp = g(i, j);
        auto beta = abs(gp.Vm) > 1e-1 ? atan2(gp.Vu, gp.Vm) : std::numbers::pi / 2.;
        // auto beta = abs(gp.Vm) > 1e-4 ? atan2(gp.Vu, gp.Vm) : 0.;
        // assert(abs(beta) < std::numbers::pi / 2.);
        auto cb = cos(beta);
        auto sb = sin(beta);
        auto te = tan(gp.eps);
        auto sgp= gp.sgp;
        
        // -> compute gradients in a separate subroutine for vectorization
        // auto dH_qdl = D1_O2_dx2(g, g_metrics, i, j, d_ksi, d_eth, f_H); 
        // // auto dH_qdl = 0;
        // auto dS_qdl = D1_O2_dx2(g, g_metrics, i, j, d_ksi, d_eth, f_S_);
        // auto drVu_dl= D1_O2_dx2(g, g_metrics, i, j, d_ksi, d_eth, f_rVu);
        auto dH_qdl = gp.dH_dl; 
        auto dS_qdl = gp.dS_dl;
        auto drVu_dl= gp.drVu_dl;

        auto K1 = ( dH_qdl - gp.Ts * dS_qdl );
        auto K2 = gp.y > 0. ?  -gp.Vu / gp.y * drVu_dl : 0.;
        auto K3 = sgp * gp.Vm * gp.Vm * gp.dlnVm_dm; // sin(phi + gamma) d(Vm^2 / 2)/dm
        auto K4 = (cb * sgp + te * sb) * gp.Ts * cb * gp.ds_dm;
        return K1 + K2 + K3 + K4;
    };

    inline auto eq_bet = [](const auto &g, const auto &g_metrics, size_t i, size_t j, auto d_ksi, auto d_eth)
    {
        const auto &gp = g(i, j);
        const auto Vm = gp.Vm;
        return D(g, g_metrics, i, j, d_ksi, d_eth) * Vm * Vm + E(gp) * Vm + F(g, g_metrics, i, j, d_ksi, d_eth);
    };

    inline auto eq_vu = [](const auto &g, const auto &g_metrics, size_t i, size_t j, auto d_ksi, auto d_eth)
    {
        const auto &gp = g(i, j);
        auto Vm = gp.Vm;
        return G(gp) * Vm * Vm + J(g, g_metrics, i, j, d_ksi, d_eth) * Vm + K(g, g_metrics, i, j, d_ksi, d_eth);
    };

    /// eq_vu along a span without blades (MeridionalBladeMode::VANELESS), whose
    /// entropy and angular momentum are set apart: the walls' force does not have
    /// to lie along -V as K's does. Its power is the dissipation and its moment the
    /// change of r Vu, so its meridional component is
    /// -(T ds/dm + (Vu / r) d(r Vu)/dm), in place of K's -cos^2(beta) T ds/dm (the
    /// same for a force along -V). With the meridional gradient's terms only, as
    /// K's (both gradients are 0 without).
    inline auto eq_vu_vaneless = [](const auto &g, const auto &g_metrics, size_t i, size_t j, auto d_ksi, auto d_eth)
    {
        const auto &gp = g(i, j);
        auto beta = abs(gp.Vm) > 1e-1 ? atan2(gp.Vu, gp.Vm) : std::numbers::pi / 2.;
        auto sb = sin(beta);
        auto force = gp.sgp * (sb * sb * gp.Ts * gp.ds_dm + (gp.y > 0. ? gp.Vu / gp.y * gp.drVu_dm : 0.));
        return eq_vu(g, g_metrics, i, j, d_ksi, d_eth) + force;
    };

    // auto eq_vu = [](const auto &g, const auto &g_metrics, size_t i, size_t j, auto d_ksi, auto d_eth)
    // {
    //     const auto &gp = g(i, j);
    //     auto cgp= gp.cgp;
    //     auto sgp= gp.sgp;
    //     auto cg = cos(gp.gam);
    //     auto Vm = gp.Vm;
    //     auto Vu = gp.Vu;
    //     auto Wu = Vu - gp.omg * gp.y;
    //     auto cu = gp.cur;

    //     auto K2 = gp.y > 0. ?  gp.Vu / gp.y * gp.drVu_dl : 0.;

    //     auto beta = abs(gp.Vm) > 1e-1 ? atan2(gp.Vu, gp.Vm) : std::numbers::pi / 2.;
    //     auto cb = cos(beta);

    //     return 
    //         sgp * gp.dsqVm_dm_2 
    //         + cgp * cu * Vm * Vm 
    //         - K2 
    //         + gp.dI_dl 
    //         - gp.Ts * gp.dS_dl 
    //         - 2 * gp.omg * Wu * cg 
    //         + sgp * cb * cb * gp.Ts * gp.ds_dm; 
    // };

}