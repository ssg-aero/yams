#pragma once
#include <format>
#include <eqcurvaturesolver.h>
#include <meridionalsolvercase.h>
#include <gridmetrics.h>
#include <gbs/bscinterp.h>
#include <gbs/bscapprox.h>
#include <meshtools.h>
#include <parallel.h>
#include <simdkernels.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

// const bool use_meridional_grad = false;
// const bool use_meridional_grad = true;
const bool verbose = false;
// const bool verbose = true;

namespace yams
{
    /// The stream lines of a station can no longer be relocated: they cross or
    /// coincide, or their positions are not finite. curvature_solver ends the run
    /// on it, with SolverCase::diverged; any other exception is an error and goes
    /// up to the caller.
    struct SolverDivergence : std::runtime_error
    {
        using std::runtime_error::runtime_error;
    };

    using gbs::operator*;
    using gbs::operator+;
    using gbs::operator-;

    const bool cap_vm_rk2 = false;

    inline auto f_sqV = [](const auto &gp)
    {
        return gp.Vm * gp.Vm + gp.Vu * gp.Vu;
    };

    inline auto f_sqW = [](const auto &gp)
    {
        auto Wu = gp.Vu - gp.omg * gp.y;
        return gp.Vm * gp.Vm + Wu * Wu;
    };

    inline auto f_Tt = [](const auto &gp)
    { 
        return gp.Ts + f_sqV(gp)  / 2. / gp.Cp; 
    };

    template <typename T>
    inline auto newton_solve = [](const auto &crv, auto p, T u0, T u1, T u2, T tol_f = 1.e-3, T tol_u = 1.e-4, size_t it_max = 100, T factor = 1.0)
    {
        auto delta = tol_u * 10., d0 = tol_f * 10.;
        auto u = u0;
        auto count = 0;
        while (fabs(delta) > tol_u && fabs(d0) > tol_f && count < it_max)
        {
            d0 = crv(u) - p;
            auto d1 = crv(u, 1);
            auto d2 = crv(u, 2);
            delta = d1 * d0 / (d2 * d0 + d1 * d1);
            u -= delta * factor;
            u = fmax(u1, fmin(u2, u));
            count++;
        }
        return std::make_tuple(u, delta, count);
    };

    template <typename T, typename _Func>
    void integrate_RK2_vm_sheet(size_t i,  GridInfo<T> &gi, _Func F, int j_beg, int j_end, int j_stp)
    {
        auto &g = *gi.g;
        auto &g_metrics= *gi.g_metrics;
        auto Vmi    = g(i, j_beg - j_stp).Vm;
        // auto sqVm_max_q2 = 3 * Vmi * Vmi / 2.;
        auto sqVm_max_q2 = 9. * Vmi * Vmi / 2.;
        // sqVm_max_q2 = sqVm_max_q2 * sqVm_max_q2 /2;
        auto nj = gi.nj;
        auto l = g(i,nj-1);
        auto Fjcap = 0.3*Vmi*Vmi/2;
        for (int j = j_beg; j != j_end; j+=j_stp)
        {

            auto Vm_prev =  g(i, j - j_stp).Vm;
            const auto &gp = g(i, j);
            const auto &gp_prev = g(i, j - j_stp);

            auto sqVmq2 = f_sqVmq2(gp_prev);
            auto dl = gp.l - gp_prev.l;

            auto Fjm= F(g,g_metrics, i, j - j_stp,gi.d_ksi,gi.d_eth);// assert(Fjm==Fjm);
            // Fjm = std::max<T>(-Fjcap/dl,std::min<T>(Fjcap/dl,Fjm));
            auto sqVmq2_1 = std::fmin(
                sqVm_max_q2, 
                std::fmax(1.0,sqVmq2 + Fjm * dl)
            );
            // the radial equilibrium gives no positive Vm from the previous point:
            // the stream tube stagnates (the step holds Vm at its floor)
            bool floored = sqVmq2 + Fjm * dl <= 0.;
            // auto sqVmq2_1 = std::fmax(0.1,sqVmq2 + Fjm * dl); 
            // auto sqVmq2_1 = sqVmq2 + Fjm * dl;
            g(i, j).Vm = sqrt(2. * sqVmq2_1);
            
            auto Fj = F(g,g_metrics, i, j,gi.d_ksi,gi.d_eth);// assert(Fj==Fj);
            // Fj = std::max<T>(-Fjcap/dl,std::min<T>(Fjcap/dl,Fj));
            auto sqVmq2_2 = std::fmin( 
                sqVm_max_q2, 
                std::fmax(1.0,sqVmq2 + Fj * dl)
            ); 
            floored = floored || sqVmq2 + Fj * dl <= 0.;
            // auto sqVmq2_2 = std::fmax(0.1,sqVmq2 + Fj * dl); 
            // auto sqVmq2_2 = sqVmq2 + Fj * dl; 
            // auto Vm_new = 0.5 * (g(i, j).Vm + sqrt(2. * sqVmq2_2));
            // auto dVm = (Vm_new-Vm_prev)/Vm_prev;
            // g(i, j).Vm = Vm_prev + Vm_prev * cap(dVm,0.3);
            // auto dVm_dl = (Vm_new-Vm_prev)/dl;
            // g(i, j).Vm = Vm_prev + Vm_prev * cap(dVm,0.3)
            // g(i, j).Vm = 0.5 * (g(i, j).Vm + sqrt(2. * sqVmq2_2));

            // g(i, j).Vm = 0.5 * (g(i, j).Vm + sqrt(2. * sqVmq2_2));
            // auto dVm = ( g(i, j).Vm - Vm_prev ) / Vmi;
            // dVm = cap(dVm,0.3);
            // g(i, j).Vm = dVm * Vmi + Vm_prev;

            g(i, j).Vm = 0.5 * (g(i, j).Vm + sqrt(2. * sqVmq2_2));

            g(i, j).Vm = std::min(g(i, j).Vm, std::sqrt(g(i, j).ga * gi.R * g(i, j).Ts));
            if (gi.vm_floor.size() == g.size())
                gi.vm_floor[i * nj + j] = floored;

        }
    }

    template <typename T, typename _Func>
    void integrate_RK2_vm_sheet(T vmi, size_t i, GridInfo<T> &gi, _Func F, bool integrate)
    {
        auto &g = *gi.g;
        // this integration replaces the station's floor flags
        if (gi.vm_floor.size() == g.size())
            std::fill_n(gi.vm_floor.begin() + i * g.nCols(), g.nCols(), 0);

        if(!integrate)
        {
            std::for_each(g.begin(i),g.end(i),[vmi](auto &gp){gp.Vm=vmi;});
            return;
        }

        size_t nj = g.nCols();
        int j_0 = std::round((nj - 1 ) * gi.j_0);
        g(i, j_0).Vm = vmi;
        integrate_RK2_vm_sheet(i,gi,F,j_0+1,nj, 1);
        integrate_RK2_vm_sheet(i,gi,F,j_0-1,-1,-1);
    }

    /**
     * @brief Integrate mass-flow function over span (computation plane)
     * 
     * @tparam Iterator 
     * @param begin 
     * @param end 
     */
    template <typename Iterator>
    void compute_massflow_distribution(Iterator begin, Iterator end)
    {
        std::transform(
            begin,
            std::next(end, -1),
            std::next(begin),
            std::next(begin),
            [](const auto &gp_prev, auto &gp)
            {
                gp.q = (f_mf(gp_prev) + f_mf(gp)) * (gp.l - gp_prev.l) * 0.5 + gp_prev.q;
                return gp;
            });
    }

    /// The mass flow through station i of a state of its points, point(j) giving
    /// that of point j (Vm, rho, ...; the grid's geometry), the blockage KD applied
    template <typename T, typename Point>
    auto compute_massflow(const GridInfo<T> &gi, int i, Point &&point)
    {
        const auto &g = *gi.g;
        auto nj = g.nCols();
        auto ni = g.nRows();
        auto mf = 0.;
        for (auto j = 1; j < nj; j++)
        {
            const auto &gp = point(j);
            const auto &gpp= point(j - 1);
            mf += (f_mf(gp) + f_mf(gpp)) * (gp.l - gpp.l) * 0.5;
        }
        size_t j_mean_line = std::round(nj / 2.);
        auto m_rel = g(i, j_mean_line).m / g(ni-1, j_mean_line).m;
        return mf * (1. - gi.KD(m_rel));
    }

    /// The mass flow through station i of the grid
    template <typename T>
    auto compute_massflow(const GridInfo<T> &gi, int i)
    {
        return compute_massflow(gi, i, [&g = *gi.g, i](size_t j) -> const auto & { return g(i, j); });
    }

    namespace detail
    {
        /// The arrays of a station's points for the kernels of simdkernels.h
        /// (SolverKernels::Simd), of size simd::padded_size(nj), padded with 1
        template <typename T>
        struct GasScratch
        {
            std::vector<T> x, k, pw;                    ///< the totals' powers: x^k
            std::vector<T> Tt, Pt, Vm, Vu, Cp, Ts, Ps;  ///< the static state
            std::vector<T> s;                           ///< the totals' entropy
            std::vector<unsigned char> need;            ///< points whose entropy is to be computed
            /// @param n simd::padded_size(nj), the caller's (it calls the kernels)
            void resize(size_t nj, size_t n)
            {
                // (the values past nj stay the 1 they are made with)
                if (x.size() != n)
                    for (auto *v : {&x, &k, &pw, &Tt, &Pt, &Vm, &Vu, &Cp, &Ts, &Ps, &s})
                        v->assign(n, T(1));
                need.assign(nj, 0);
            }
        };
        template <typename T>
        GasScratch<T> &gas_scratch()
        {
            thread_local GasScratch<T> scratch;
            return scratch;
        }
    }

    /// The gas' state at station i from its velocities: the total conditions
    /// from the station upstream and the work done (`totals`; false keeps
    /// those the points have, for a caller that knows they would come out the
    /// same: neither the station's swirl, nor its points' gamma, nor what is
    /// upstream have changed since they were computed), then the static ones.
    /// @return whether totals computed before the call are out of date: a
    /// point's gamma changed (it weighs in the total pressure), or, with
    /// SolverKernels::Algebraic, a point's entropy, set with the totals, was
    /// made not a number (a static temperature that is not positive)
    template <typename T>
    bool compute_gas_properties(SolverCase<T> &solver_case, int i, bool totals = true)
    {
        auto &gi = *solver_case.gi;
        auto &g = *gi.g;
        auto nj = g.nCols();
        bool ga_changed = false, totals_stale = false;
        // (SolverKernels::Algebraic, Simd) x^k, and the entropy of total conditions
        const bool simd = gi.kernels == SolverKernels::Simd && std::is_same_v<T, double>;
        const bool algebraic = gi.kernels == SolverKernels::Algebraic || gi.kernels == SolverKernels::Simd;
        auto power = [algebraic](T x, T k) { return !algebraic ? std::pow(x, k) : x == T(1) ? T(1) : std::exp(k * std::log(x)); };
        auto entropy = [&gi](const auto &gp) { return gp.Cp * std::log(gp.Tt / gi.Tref) - gi.R * std::log(gp.Pt / gi.Pref); };
        // (Simd) the station's arrays
        auto &c = detail::gas_scratch<T>();
        if (simd)
            c.resize(nj, simd::padded_size(nj));
        // the power of a point's isentropic total pressure: (Simd) computed
        // before the loop for all the station's points
        auto power_at = [&c, &power, simd](size_t j, T x, T k) { return simd ? c.pw[j] : power(x, k); };

        if (i != 0 && totals) // except inlet
        {
            if constexpr (std::is_same_v<T, double>)
                if (simd)
                {
                    // the powers the loop below takes: of the total temperature's
                    // ratio to the point the total pressure is taken from (the
                    // leading edge's past it in a row, else the upstream one)
                    for (auto j = 0; j < nj; j++)
                    {
                        const auto &g1 = g(i - 1, j);
                        const auto &g2 = g(i, j);
                        const T H = g1.H + g2.omg * (g2.y * g2.Vu - g1.y * g1.Vu);
                        const T Tt = g1.Tt + (H - g1.H) / (0.5 * (g1.Cp + g2.Cp));
                        const T ga = 0.5 * (g1.ga + g2.ga);
                        const bool past_le = g2.iB >= 0 && i > solver_case.bld_info_lst[g2.iB].i1;
                        const auto &from = past_le ? g(solver_case.bld_info_lst[g2.iB].i1, j) : g1;
                        c.x[j] = Tt / from.Tt;
                        c.k[j] = ga / (ga - 1);
                    }
                    simd::power(nj, c.x.data(), c.k.data(), c.pw.data());
                }
            // Compute totals values
            for (auto j = 0; j < nj; j++)
            {
                const auto &g1 = g(i - 1, j);
                auto &g2 = g(i, j);

                // Compute enthalpy variation
                g2.H = g1.H + g2.omg * (g2.y * g2.Vu - g1.y * g1.Vu); // So it also works if g1 is not a blade
                g2.I = g2.H - g2.omg * g2.y * g2.Vu;

                g2.Tt = g1.Tt + (g2.H - g1.H) / ( 0.5 * ( g1.Cp + g2.Cp) );
                auto ga = 0.5 * (g1.ga + g2.ga);
                if(g2.iB<0)
                {
                    auto P2is = g1.Pt * power_at(j, g2.Tt / g1.Tt, ga / (ga - 1));
                    g2.Pt = P2is - 0.5 * g1.rho * g1.omg_ * f_sqW(g1);
                }
                else
                {
                    auto i1    = solver_case.bld_info_lst[g2.iB].i1;
                    auto i2    = solver_case.bld_info_lst[g2.iB].i2;
                    if(i>i1) // apply losses
                    {
                        T omg_{};
                        const auto &g_le = g(i1, j);
                        const auto &g_te = g(i2, j);
                        if (solver_case.bld_info_lst[g2.iB].omg_) // losses defined
                        {
                            omg_ = solver_case.bld_info_lst[g2.iB].omg_(g_le.l / g(i1, nj - 1).l);
                            omg_ *= (g2.m - g_le.m) / (g_te.m - g_le.m);
                        }
                        auto P2is = g_le.Pt * power_at(j, g2.Tt / g_le.Tt, ga / (ga - 1));
                        if (const auto &held = solver_case.loss_held; size_t(g2.iB) < held.size() && size_t(j) < held[g2.iB].size())
                        {
                            // A relative total pressure loss taken at the leading
                            // edge (BladeInfo::loss): the same entropy at this
                            // point, whatever its radius. Its share here, linear in m.
                            const T share = held[g2.iB][j] * (g2.m - g_le.m) / (g_te.m - g_le.m);
                            const T ptr = g_le.Ps * power(T(1) + f_sqW(g_le) / (2 * g_le.Cp * g_le.Ts), g_le.ga / (g_le.ga - 1));
                            g2.Pt = P2is * (1 - std::clamp(share * (ptr - g_le.Ps) / ptr, T(0), T(0.95)));
                        }
                        else
                            g2.Pt = P2is - 0.5 * g_le.rho * omg_ * f_sqW(g_le);
                    }
                    else
                    {
                        auto P2is = g1.Pt * power_at(j, g2.Tt / g1.Tt, ga / (ga - 1));
                        g2.Pt = P2is - 0.5 * g1.rho * g1.omg_ * f_sqW(g1);
                    }
                }
                // the entropy is that of the total conditions: the upstream
                // point's when they are its (but the inlet's, which is that of
                // its static conditions as given, and one that is not a number)
                if (algebraic)
                {
                    const bool upstream = i > 1 && g2.Tt == g1.Tt && g2.Pt == g1.Pt && g2.Cp == g1.Cp && g1.s == g1.s;
                    if (upstream)
                        g2.s = g1.s;
                    else if (simd)
                        c.need[j] = 1; // computed below, with the station's others
                    else
                        g2.s = entropy(g2);
                }
            }
            if constexpr (std::is_same_v<T, double>)
                if (simd && std::any_of(c.need.begin(), c.need.end(), [](auto n) { return n != 0; }))
                {
                    for (auto j = 0; j < nj; j++)
                        c.Tt[j] = g(i, j).Tt, c.Pt[j] = g(i, j).Pt, c.Cp[j] = g(i, j).Cp;
                    simd::entropy(nj, c.Tt.data(), c.Pt.data(), c.Cp.data(), gi.Tref, gi.Pref, gi.R, c.s.data());
                    for (auto j = 0; j < nj; j++)
                        if (c.need[j])
                            g(i, j).s = c.s[j];
                }
        }
        if constexpr (std::is_same_v<T, double>)
            if (simd)
            {
                // the static state of the station's points (the loop below takes it)
                for (auto j = 0; j < nj; j++)
                {
                    const auto &gp = g(i, j);
                    c.Tt[j] = gp.Tt, c.Pt[j] = gp.Pt, c.Vm[j] = gp.Vm, c.Vu[j] = gp.Vu, c.Cp[j] = gp.Cp;
                    c.k[j] = gp.ga / (gp.ga - 1);
                }
                simd::static_state(nj, c.Tt.data(), c.Pt.data(), c.Vm.data(), c.Vu.data(), c.Cp.data(), c.k.data(), c.Ts.data(), c.Ps.data());
            }

        // Compute static values
        for (auto j = 0; j < nj; j++)
        {
            auto &gp = g(i, j);
            // TODO use Coolprop
            if (simd)
            {
                gp.Ts = c.Ts[j];
                gp.Ps = c.Ps[j];
            }
            else
            {
                gp.Ts = gp.Tt - f_sqV(gp) / 2. / gp.Cp;
                gp.Ps = gp.Pt * power(gp.Ts / gp.Tt, gp.ga / (gp.ga - 1));
            }
            // gp.rho = gp.rho + 0.01*(gp.Ps / gi.R / gp.Ts-gp.rho);
            // TODO update cp
            const T ga = 1. / (1. - gi.R / gp.Cp);
            ga_changed = ga_changed || ga != gp.ga;
            gp.ga = ga;
            // Compute entropy rise
            // TODO compute elementary entropy rises from different losses and then compute Ps then Pt
            // (Algebraic: the entropy is set with the total conditions above.
            // But at the inlet, where they are given, not computed here, and
            // may have been set with another gamma (apply_bc); and at a point
            // whose static temperature is not positive: its entropy is not a
            // number, as with the other kernels, so that the run stops where
            // theirs does, and its totals are to be computed again)
            if (!algebraic || i == 0)
                gp.s = gp.Cp * std::log(gp.Ts / gi.Tref) - gi.R * std::log(gp.Ps/gi.Pref);
            else if (!(gp.Ts > T(0)))
            {
                gp.s = std::numeric_limits<T>::quiet_NaN();
                totals_stale = true;
            }
        }
        return ga_changed || totals_stale;
    }

    /// The gradients across station i that the radial equilibrium takes.
    /// `tan_beta`: tan(beta) of the station's points when the caller has them
    /// (the same values, computed once), else they are computed here.
    template<typename T>
    void eval_span_grad(SolverCase<T> &solver_case, int i, const T *tan_beta = nullptr)
    {
        auto &gi=*(solver_case.gi);
        auto &g_metrics = *gi.g_metrics;
        auto &g = *gi.g;
        auto nj = gi.nj;
        auto tan_bet = [&g, i, tan_beta](size_t j) { return tan_beta ? tan_beta[j] : tan(g(i, j).bet); };
        int j_0 = std::round((nj - 1 ) * gi.j_0);

        // for (size_t j{}; j < nj; j++)
        // {
        //     // g(i, j).dH_dl  = D1_O2_dx2(g, g_metrics, i, j, gi.d_ksi, gi.d_eth, f_H); 
        //     // g(i, j).dI_dl  = D1_O2_dx2(g, g_metrics, i, j, gi.d_ksi, gi.d_eth, f_I); 
        //     // g(i, j).dS_dl  = D1_O2_dx2(g, g_metrics, i, j, gi.d_ksi, gi.d_eth, f_S_);
        //     // g(i, j).drVu_dl= D1_O2_dx2(g, g_metrics, i, j, gi.d_ksi, gi.d_eth, f_rVu);
        //     // g(i, j).drTb_dl= D1_O2_dx2(g, g_metrics, i, j, gi.d_ksi, gi.d_eth, f_rTanBeta);
        // }
        for (int j{1}; j < nj; j++)
        {
            g(i, j).dH_dl= ( g(i, j).H - g(i, j-1).H ) / ( g(i, j).l - g(i, j-1).l );
            g(i, j).dI_dl= ( g(i, j).I - g(i, j-1).I ) / ( g(i, j).l - g(i, j-1).l );
            g(i, j).dS_dl= ( g(i, j).s - g(i, j-1).s ) / ( g(i, j).l - g(i, j-1).l );
            g(i, j).drVu_dl= ( g(i, j).y * g(i, j).Vu - g(i, j-1).y * g(i, j-1).Vu ) / ( g(i, j).l - g(i, j-1).l );
            g(i, j).drTb_dl= ( g(i, j).y * tan_bet(j) - g(i, j-1).y * tan_bet(j-1) ) / ( g(i, j).l - g(i, j-1).l );
        }
        // for (int j{j_0-1}; j >= 0; j--)
        // {
        size_t j = 0 ; 
            g(i, j).dH_dl= ( g(i, j+1).H - g(i, j).H ) / ( g(i, j+1).l - g(i, j).l );
            g(i, j).dI_dl= ( g(i, j+1).I - g(i, j).I ) / ( g(i, j+1).l - g(i, j).l );
            g(i, j).dS_dl= ( g(i, j+1).s - g(i, j).s ) / ( g(i, j+1).l - g(i, j).l );
            g(i, j).drVu_dl= ( g(i, j+1).y * g(i, j+1).Vu - g(i, j).y * g(i, j).Vu ) / ( g(i, j+1).l - g(i, j).l );
            g(i, j).drTb_dl= ( g(i, j+1).y * tan_bet(j+1) - g(i, j).y * tan_bet(j) ) / ( g(i, j+1).l - g(i, j).l );
        // }
        // if(j_0==0)
        // {

        // }
        // else if
        // g(i, j0).drVu_dl = 0.5 * (  g(i, fmin(j0+1,nj-1)).drVu_dl + g(i, fmax(j0-1,0)).drVu_dl );
        // g(i, j0).drTb_dl = 0.5 * (  g(i, fmin(j0+1,nj-1)).drTb_dl + g(i, fmax(j0-1,0)).drTb_dl );
    }

    namespace detail
    {
        /// What SolverKernels::Cached keeps of a station for one evaluation of
        /// its mass flow (eq_massflow): nothing outlives the evaluation.
        template <typename T>
        struct StationScratch
        {
            /// tan(eps), cos(eps), sin(phi), cos(gamma), tan(beta), cos(beta),
            /// sin(beta) of the station's points (the last six: with eq_bet only)
            std::vector<T> te, ce, sp, cg, tb, cb, sb;
            /// (SolverKernels::Simd) an array of the station's angles, and of
            /// the velocities their flow angle is taken from
            std::vector<T> a, wu, vm;
            /// The points' total conditions are those compute_gas_properties
            /// would give now
            bool totals_fresh = false;
        };
        template <typename T>
        StationScratch<T> &station_scratch()
        {
            thread_local StationScratch<T> scratch;
            return scratch;
        }

        /// eq_vu from a station's StationScratch: the same value, the flow
        /// angle's sine and cosine being computed only where their term (K4,
        /// the entropy's gradient along the stream line) is not null.
        template <typename T>
        struct EqVuCached
        {
            const StationScratch<T> *c;
            bool algebraic = false; ///< the flow angle's sine and cosine from the velocities
            T operator()(const auto &g, const auto &, size_t i, size_t j, auto, auto) const
            {
                const auto &gp = g(i, j);
                const auto Vm = gp.Vm;
                const auto te = c->te[j];
                const auto sgp = gp.sgp;
                auto J_ = gp.y > 0. ? te / gp.y * gp.drVu_dm : 0.;
                auto K1 = (gp.dH_dl - gp.Ts * gp.dS_dl);
                auto K2 = gp.y > 0. ? -gp.Vu / gp.y * gp.drVu_dl : 0.;
                auto K3 = sgp * gp.Vm * gp.Vm * gp.dlnVm_dm;
                T K4 = 0.;
                if (gp.ds_dm != 0. && algebraic && abs(gp.Vm) > 1e-1)
                {
                    const T v = std::sqrt(gp.Vu * gp.Vu + gp.Vm * gp.Vm);
                    const T cb = gp.Vm / v, sb = gp.Vu / v;
                    K4 = (cb * sgp + te * sb) * gp.Ts * cb * gp.ds_dm;
                }
                else if (gp.ds_dm != 0.)
                {
                    auto beta = abs(gp.Vm) > 1e-1 ? atan2(gp.Vu, gp.Vm) : std::numbers::pi / 2.;
                    auto cb = cos(beta);
                    auto sb = sin(beta);
                    K4 = (cb * sgp + te * sb) * gp.Ts * cb * gp.ds_dm;
                }
                return G(gp) * Vm * Vm + J_ * Vm + (K1 + K2 + K3 + K4);
            }
        };

        /// eq_bet from a station's StationScratch: the same value
        template <typename T>
        struct EqBetCached
        {
            const StationScratch<T> *c;
            T operator()(const auto &g, const auto &, size_t i, size_t j, auto, auto) const
            {
                const auto &gp = g(i, j);
                const auto Vm = gp.Vm;
                const auto te = c->te[j], ce = c->ce[j], sp = c->sp[j], cg = c->cg[j];
                const auto tb = c->tb[j], cb = c->cb[j], sb = c->sb[j];
                // D
                auto D1 = gp.cgp * gp.cur;
                auto D2 = gp.y > 0. ? -tb / gp.y * gp.drTb_dl : 0.;
                auto D3 = gp.y > 0. ? te / gp.y * gp.drtb_dm : 0.;
                auto D_ = cb * cb * (D1 + D2 + D3);
                // E
                auto E_ = 2. * gp.omg * cb * cb * (te * sp - cg * tb);
                // F
                auto F1 = cb * cb * (gp.dI_dl - gp.Ts * gp.dS_dl) / ce;
                auto F2 = cb * gp.sgp + te * sb;
                auto F3 = cb * gp.Ts * gp.ds_dm;
                auto F4 = (gp.sgp + te * sb * cb) * Vm * Vm * gp.dlnVm_dm;
                auto F5 = gp.y > 0. ? cb * cb * gp.sgp * tb * Vm / gp.y * (Vm * gp.drtb_dm + gp.domgr2_dm) : 0.;
                return D_ * Vm * Vm + E_ * Vm + (F1 + F2 * F3 + F4 + F5);
            }
        };
    }

    /// What an evaluation of station i's mass flow does once the station's
    /// swirl and beta are set: the gas' state, the gradients across the span,
    /// and Vm integrated from vmi with the radial equilibrium `eq` (eq_vu or
    /// eq_bet). With SolverKernels::Cached the same values come from the
    /// station's angles computed once (GridInfo::kernels).
    /// @return tan(beta) of the station's points when they were computed
    /// (Cached), else null
    template <typename T, typename Eq>
    const T *span_integrate(SolverCase<T> &solver_case, T vmi, int i, Eq eq, bool integrate)
    {
        auto &gi = *solver_case.gi;
        if (gi.kernels == SolverKernels::Reference)
        {
            compute_gas_properties(solver_case, i); // needed for span grad
            eval_span_grad(solver_case, i);
            integrate_RK2_vm_sheet(vmi, i, gi, eq, integrate);
            return nullptr;
        }
        constexpr bool with_beta = std::is_same_v<Eq, std::remove_cv_t<decltype(eq_bet)>>;
        static_assert(with_beta || std::is_same_v<Eq, std::remove_cv_t<decltype(eq_vu)>>, "span_integrate: eq_vu or eq_bet");
        const auto &g = *gi.g;
        const size_t nj = g.nCols();
        auto &c = detail::station_scratch<T>();
        // (whole batches for the kernels of simdkernels.h)
        const size_t n_padded = simd::padded_size(nj);
        c.te.resize(n_padded), c.tb.resize(n_padded);
        if (with_beta)
            c.ce.resize(n_padded), c.sp.resize(n_padded), c.cg.resize(n_padded), c.cb.resize(n_padded), c.sb.resize(n_padded);
        const bool algebraic = gi.kernels == SolverKernels::Algebraic || gi.kernels == SolverKernels::Simd;
        const bool simd = gi.kernels == SolverKernels::Simd && std::is_same_v<T, double>;
        // (Simd) the sines and cosines of the rows' angles, on the station's arrays
        if constexpr (std::is_same_v<T, double>)
            if (simd && with_beta)
            {
                const size_t n = simd::padded_size(nj);
                for (auto *v : {&c.sp, &c.cg, &c.cb, &c.sb, &c.a})
                    if (v->size() != n)
                        v->assign(n, T(1));
                for (size_t j = 0; j < nj; j++)
                    c.a[j] = g(i, j).phi;
                simd::sincos(nj, c.a.data(), c.sp.data(), nullptr);
                for (size_t j = 0; j < nj; j++)
                    c.a[j] = g(i, j).gam;
                simd::sincos(nj, c.a.data(), nullptr, c.cg.data());
                for (size_t j = 0; j < nj; j++)
                    c.a[j] = g(i, j).bet;
                simd::sincos(nj, c.a.data(), c.sb.data(), c.cb.data());
            }
        // (cap_angle's limit: a beta under it was not capped)
        const T beta_cap = 80 * (std::numbers::pi_v<T> / 180);
        for (size_t j = 0; j < nj; j++)
        {
            const auto &gp = g(i, j);
            if (!algebraic)
            {
                c.te[j] = tan(gp.eps);
                c.tb[j] = tan(gp.bet);
                if (with_beta)
                {
                    c.ce[j] = cos(gp.eps);
                    c.sp[j] = sin(gp.phi);
                    c.cg[j] = cos(gp.gam);
                    c.cb[j] = cos(gp.bet);
                    c.sb[j] = sin(gp.bet);
                }
                continue;
            }
            c.te[j] = gp.eps == T(0) ? T(0) : tan(gp.eps);
            if (with_beta)
            {
                c.ce[j] = gp.eps == T(0) ? T(1) : cos(gp.eps);
                if (!simd)
                {
                    c.sp[j] = sin(gp.phi);
                    c.cg[j] = cos(gp.gam);
                    c.cb[j] = cos(gp.bet);
                    c.sb[j] = sin(gp.bet);
                }
                c.tb[j] = c.sb[j] / c.cb[j];
            }
            else
            {
                // with eq_vu, beta is the relative flow angle of the station's
                // swirl and Vm, atan2(Vu - omega r, Vm) (capped at a leading
                // edge in direct mode): its tangent is their ratio
                const T wu = gp.Vu - gp.y * gp.omg;
                c.tb[j] = gp.Vm > T(0) && std::abs(gp.bet) < beta_cap && gp.bet == gp.bet ? wu / gp.Vm : tan(gp.bet);
            }
        }
        // the totals just computed stay good while the swirl is not set again,
        // unless gamma has changed under them
        c.totals_fresh = !compute_gas_properties(solver_case, i);
        eval_span_grad(solver_case, i, c.tb.data());
        if constexpr (with_beta)
            integrate_RK2_vm_sheet(vmi, i, gi, detail::EqBetCached<T>{&c}, integrate);
        else
            integrate_RK2_vm_sheet(vmi, i, gi, detail::EqVuCached<T>{&c, algebraic}, integrate);
        return c.tb.data();
    }

    template <typename T>
    auto eq_massflow_no_blade(T vmi, SolverCase<T> &solver_case, int i, bool integrate) -> void
    {
        auto &gi=*(solver_case.gi);
        auto &g = *gi.g;
        auto nj = g.nCols();
        const bool simd = gi.kernels == SolverKernels::Simd && std::is_same_v<T, double>;
        for (auto j = 0; j < nj; j++)
        {
            if (i > 0)
            {
                g(i, j).Vu = g(i, j).y > 0. ? g(i - 1, j).y * g(i - 1, j).Vu / g(i, j).y : 0.;
            }
            if (!simd)
                g(i, j).bet = atan2(g(i, j).Vu - g(i, j).y * g(i, j).omg , g(i, j).Vm); // <- lag from previous
        }
        if constexpr (std::is_same_v<T, double>)
            if (simd)
            {
                // the same beta, of the station's points together
                auto &c = detail::station_scratch<T>();
                const size_t n = simd::padded_size(nj);
                for (auto *v : {&c.a, &c.wu, &c.vm})
                    if (v->size() != n)
                        v->assign(n, T(1));
                for (auto j = 0; j < nj; j++)
                    c.wu[j] = g(i, j).Vu - g(i, j).y * g(i, j).omg, c.vm[j] = g(i, j).Vm;
                simd::atan2(nj, c.wu.data(), c.vm.data(), c.a.data());
                for (auto j = 0; j < nj; j++)
                    g(i, j).bet = c.a[j];
            }

        span_integrate(solver_case, vmi, i, eq_vu, integrate);
    }

    /// A plugin's weight (RowWeight) at station i of stream line j, in the row of
    /// stations i1 to i2: the stream line's meridional abscissas and radii through
    /// the row are handed over.
    template <typename T>
    T row_weight(const RowWeight &weight, const MeridionalGrid<T> &g, int i, int i1, int i2, int j, T pitch)
    {
        thread_local std::vector<double> m, r;
        const int n = i2 - i1 + 1;
        m.resize(n);
        r.resize(n);
        for (int k = 0; k < n; k++)
        {
            m[k] = g(i1 + k, j).m;
            r[k] = g(i1 + k, j).y;
        }
        return T(weight(m.data(), r.data(), n, i - i1, double(pitch)));
    }

    /// The share of a row's slip angle (BladeInfo::slip) at station i of stream line
    /// j: the row's distribution (BladeInfo::slip_distribution, with the passage's
    /// angular width at the trailing edge, BladeInfo::slip_pitch), from a blade
    /// models plugin; without one, or without pitch, linear from the leading edge,
    /// as the deviation.
    template <typename T>
    T slip_weight(const MeridionalGrid<T> &g, const BladeInfo<T> &bld, int i, int j)
    {
        const int i1 = bld.i1, i2 = bld.i2;
        if (!bld.slip_distribution || !(bld.slip_pitch > 0))
            return (g(i, j).m - g(i1, j).m) / (g(i2, j).m - g(i1, j).m);
        return row_weight(bld.slip_distribution, g, i, i1, i2, j, bld.slip_pitch);
    }

    /// The metal angles a designed row (a design mode) would be given for the
    /// flow of the grid on stream line j, at its stations i1 to i2: the relative
    /// flow's angle less the deviation's and the slip's shares, as
    /// switch_to_direct sets them once the design is solved. A slip model's
    /// (BladeInfo::design_slip) is found with the angle by a few
    /// substitutions (yams::api::design_to_direct finds it exactly, at the end);
    /// a slip model without answer for this flow: no slip.
    template <typename T>
    std::vector<T> designed_metal_angles(const MeridionalGrid<T> &g, const BladeInfo<T> &bld, int j)
    {
        const int i1 = bld.i1, i2 = bld.i2, nj = int(g.nCols());
        auto bet = [&](int i) { return T(std::atan2(g(i, j).Vu - bld.omg * g(i, j).y, g(i, j).Vm)); };
        auto dev = [&](int i) { return bld.dev ? bld.dev(g(i, j).l / g(i, nj - 1).l) : T{}; };
        const auto &te = g(i2, j);
        const T bet1 = bet(i1), bet2 = bet(i2), l2 = te.l / g(i2, nj - 1).l;
        // the trailing edge's metal angle for a sign s of the deviation
        auto trailing_edge = [&](T s)
        {
            const T bet2s = bet2 - s * dev(i2);
            T k2 = bet2s;
            if ((bld.slip || bld.design_slip) && te.Vm > 0.)
            {
                auto with = [&](T sigma) { return T(std::atan(std::tan(bet2s) + (1. - sigma) * te.y * bld.omg / te.Vm)); };
                try
                {
                    if (bld.slip)
                        k2 = with(bld.slip(l2));
                    else
                    {
                        // (the slip factor is found for the flow's angle, without the
                        // deviation, as yams::api::design_to_direct finds it)
                        const auto &b = g(i2 - 1, j);
                        const T dm = te.m - b.m, u2 = std::abs(te.y * bld.omg), w = slip_weight(g, bld, i2 - 1, j);
                        T sigma = 1, ks = bet2;
                        for (int it = 0; it < 8; it++)
                        {
                            const T kb = bet(i2 - 1) - w * (bet2 - ks);
                            sigma = bld.design_slip(l2, u2 > 0 ? te.Vm / u2 : T{}, ks, dm > 0 ? (ks - kb) / dm : T{},
                                                    dm > 0 ? (te.y - b.y) / dm : T{}, te.y);
                            ks = std::atan(std::tan(bet2) + (1. - sigma) * te.y * bld.omg / te.Vm);
                        }
                        k2 = with(sigma);
                    }
                }
                catch (const std::exception &)
                {
                    k2 = bet2s;
                }
                if (!std::isfinite(k2))
                    k2 = bet2s;
            }
            return std::pair{bet2s, k2};
        };
        T s = 1;
        auto [bet2s, k2] = trailing_edge(s);
        if (bld.dev && deviation_sign(bet1, k2) != s)
            if (const auto [bet2s_, k2_] = trailing_edge(-s); deviation_sign(bet1, k2_) == -s)
                s = -s, bet2s = bet2s_, k2 = k2_;
        std::vector<T> k(i2 - i1 + 1);
        const T length = te.m - g(i1, j).m;
        for (int i = i1; i <= i2; i++)
        {
            const T w = length > 0 ? (g(i, j).m - g(i1, j).m) / length : T{};
            k[i - i1] = bet(i) - w * s * dev(i) - slip_weight(g, bld, i, j) * (bet2s - k2);
        }
        return k;
    }

    /// The arrays of a loss model's input (yams_loss_input), kept by the caller
    struct LossArrays
    {
        std::vector<double> m, r, vm, wu, k, b, rho, ts, ps;
    };

    /// What a loss model is given on stream line j of blade row `bld`
    /// (yams_loss_input): the row's own (BladeInfo::loss_base) with the stream
    /// line and its flow on the grid, the leading edge at the walls, the gas and
    /// the mass flow. Its arrays are `a`'s.
    template <typename T>
    yams_loss_input loss_input(const SolverCase<T> &solver_case, const BladeInfo<T> &bld, int j, LossArrays &a)
    {
        const auto &gi = *solver_case.gi;
        const auto &g = *gi.g;
        const int i1 = bld.i1, i2 = bld.i2, n = i2 - i1 + 1, nj = int(g.nCols());
        for (auto *v : {&a.m, &a.r, &a.vm, &a.wu, &a.k, &a.b, &a.rho, &a.ts, &a.ps})
            v->resize(n);
        // a designed row has no metal angle yet: those its design would give it
        // for this flow (at the leading edge, the flow's)
        const bool designed = bld.mode != MeridionalBladeMode::DIRECT;
        const auto designed_k = designed ? designed_metal_angles(g, bld, j) : std::vector<T>{};
        auto metal = [&](const auto &p) { return designed ? double(std::atan2(p.Vu - bld.omg * p.y, p.Vm)) : double(p.k); };
        for (int q = 0; q < n; q++)
        {
            const auto &p = g(i1 + q, j);
            a.m[q] = p.m;
            a.r[q] = p.y;
            a.vm[q] = p.Vm;
            a.wu[q] = p.Vu - bld.omg * p.y;
            a.k[q] = designed ? double(designed_k[q]) : double(p.k);
            a.b[q] = g(i1 + q, nj - 1).l;
            a.rho[q] = p.rho;
            a.ts[q] = p.Ts;
            a.ps[q] = p.Ps;
        }
        yams_loss_input in = bld.loss_base;
        in.n = n;
        in.m = a.m.data(), in.r = a.r.data(), in.vm = a.vm.data(), in.wu = a.wu.data(), in.k = a.k.data();
        in.b = a.b.data(), in.rho = a.rho.data(), in.ts = a.ts.data(), in.ps = a.ps.data();
        in.l = g(i2, j).l / g(i2, nj - 1).l;
        in.omega = bld.omg;
        in.gamma = g(i1, j).ga;
        in.r_gas = gi.R;
        in.mass_flow = solver_case.inlet.Mf;
        const auto &hub = g(i1, 0), &shroud = g(i1, nj - 1);
        in.hub_r1 = hub.y, in.hub_vm1 = hub.Vm, in.hub_wu1 = hub.Vu - bld.omg * hub.y, in.hub_k1 = metal(hub);
        in.shroud_r1 = shroud.y, in.shroud_vm1 = shroud.Vm, in.shroud_wu1 = shroud.Vu - bld.omg * shroud.y, in.shroud_k1 = metal(shroud);
        in.throat_width = in.throat_m = in.throat_area = 0.;
        if (bld.loss_throat_width)
        {
            // the throat on stream line jj: its width, its meridional abscissa,
            // its point of the meridional plane and the stream line's direction there
            struct Throat
            {
                double width, m, x, y, tx, ty;
            };
            auto throat = [&](int jj)
            {
                const double l = g(i2, jj).l / g(i2, nj - 1).l;
                const double share = bld.loss_throat_position ? std::clamp(double(bld.loss_throat_position(l)), 0., 1.) : 0.;
                const double m = g(i1, jj).m + share * (g(i2, jj).m - g(i1, jj).m);
                int i = i1;
                while (i < i2 - 1 && g(i + 1, jj).m < m)
                    i++;
                const auto &p = g(i, jj), &q = g(i + 1, jj);
                const double u = q.m > p.m ? std::clamp((m - p.m) / (q.m - p.m), 0., 1.) : 0.;
                const double dx = q.x - p.x, dy = q.y - p.y, d = std::hypot(dx, dy);
                return Throat{double(bld.loss_throat_width(l)), m, p.x + u * dx, p.y + u * dy, d > 0. ? dx / d : 1., d > 0. ? dy / d : 0.};
            };
            const auto here = throat(j);
            in.throat_width = here.width;
            in.throat_m = here.m;
            // the row's throats: the widths integrated across the stream lines,
            // on the lengths normal to them
            auto a = throat(0);
            for (int jj = 1; jj < nj; jj++)
            {
                const auto b = throat(jj);
                const double dx = b.x - a.x, dy = b.y - a.y, tx = 0.5 * (a.tx + b.tx), ty = 0.5 * (a.ty + b.ty);
                in.throat_area += 0.5 * (a.width + b.width) * std::abs(dx * ty - dy * tx) / std::hypot(tx, ty);
                a = b;
            }
            in.throat_area *= in.z_full;
        }
        return in;
    }

    /// The loss coefficients of the blade rows, held for the iteration that
    /// starts (SolverCase::loss_held): the given ones (BladeInfo::loss), or a
    /// model's of the current flow (BladeInfo::loss_model), under-relaxed.
    template <typename T>
    void hold_losses(SolverCase<T> &solver_case)
    {
        const auto &g = *solver_case.gi->g;
        const size_t nj = g.nCols();
        auto &held = solver_case.loss_held;
        held.resize(solver_case.bld_info_lst.size());
        solver_case.loss_change = T{};
        LossArrays arrays;
        for (size_t b = 0; b < held.size(); b++)
        {
            const auto &bld = solver_case.bld_info_lst[b];
            if (!bld.has_loss())
            {
                held[b].clear();
                continue;
            }
            held[b].resize(nj, T{});
            if (!bld.loss_model)
            {
                for (size_t j = 0; j < nj; j++)
                    held[b][j] = bld.loss(g(bld.i2, j).l / g(bld.i2, nj - 1).l);
                continue;
            }
            auto move = [&](size_t j, size_t to)
            {
                const auto in = loss_input(solver_case, bld, int(j), arrays);
                if (const double w = bld.loss_model(&in); w >= 0. && std::isfinite(w))
                {
                    const T step = solver_case.loss_relaxation * (T(w) - held[b][to]);
                    held[b][to] += step;
                    solver_case.loss_change = std::max(solver_case.loss_change, std::abs(step));
                }
            };
            if (bld.loss_mean_line)
            {
                move(nj / 2, 0);
                std::fill(held[b].begin(), held[b].end(), held[b][0]);
            }
            else
                for (size_t j = 0; j < nj; j++)
                    move(j, j);
        }
    }

    /// The slip factor of blade row `bld` on stream line j, for a trailing edge Vm
    /// of vm2: BladeInfo::slip_flow with the trailing edge's flow coefficient and
    /// the metal angle's slope there (one sided, from the station before), or
    /// BladeInfo::slip.
    template <typename T>
    T slip_factor(const MeridionalGrid<T> &g, const BladeInfo<T> &bld, int j, T vm2)
    {
        const int i2 = bld.i2;
        const auto &te = g(i2, j);
        const T l = te.l / g(i2, g.nCols() - 1).l;
        if (!bld.slip_flow)
            return bld.slip(l);
        const auto &b = g(i2 - 1, j);
        const T dm = te.m - b.m, u2 = std::abs(te.y * te.omg);
        return bld.slip_flow(l, u2 > 0 ? vm2 / u2 : T{}, te.k, dm > 0 ? (te.k - b.k) / dm : T{},
                             dm > 0 ? (te.y - b.y) / dm : T{}, te.y);
    }

    /// The share of a row's incidence (the flow's angle at the leading edge less the
    /// metal's) left in the flow's angle at station i of stream line j: 1 at the
    /// leading edge, then the row's blending (BladeInfo::incidence_blending, with
    /// the passage's angular width at the leading edge, BladeInfo::incidence_pitch),
    /// from a blade models plugin; without one, 0: the flow on the blade from the
    /// first station after the leading edge.
    template <typename T>
    T incidence_weight(const MeridionalGrid<T> &g, const BladeInfo<T> &bld, int i, int j)
    {
        if (i <= bld.i1)
            return 1;
        if (!bld.incidence_blending)
            return 0;
        return row_weight(bld.incidence_blending, g, i, bld.i1, bld.i2, j, bld.incidence_pitch);
    }

    template <typename T>
    auto eq_massflow_blade_direct(T vmi, SolverCase<T> &solver_case, int i, int i1, int i2, bool integrate) -> void
    {
        auto &gi=*(solver_case.gi);
        auto &g = *gi.g;
        auto nj = g.nCols();
        if(i == i1)
        {
            for (auto j = 0; j < nj; j++)
            {
                g(i, j).Vu = g(i, j).y > 0. ? g(i - 1, j).y * g(i - 1, j).Vu / g(i, j).y : 0.;
                g(i, j).bet = cap_angle( atan2(g(i, j).Vu - g(i, j).y * g(i, j).omg, g(i, j).Vm)); // <- lag from previous
            }
            span_integrate(solver_case, vmi, i, eq_vu, integrate);
        }
        else{
            for (auto j = 0; j < nj; j++)
            {
                // apply deviation
                auto iB = g(i, j).iB;
                T dev{};
                const BladeInfo<T> *bld = iB >= 0 ? &solver_case.bld_info_lst[iB] : nullptr;
                // the share of the row from its leading edge, along the stream line
                const T w = (g(i, j).m - g(i1, j).m) / (g(i2, j).m - g(i1, j).m);
                if(bld && bld->dev)
                {
                    // BladeInfo::dev is how much less than the blade the flow is
                    // turned: applied against the camber, whatever the signs of the
                    // angles and of the rotation speed
                    dev = bld->dev(g(i, j).l / g(i, nj - 1).l);
                    dev *= w * deviation_sign(g(i1, j).k, g(i2, j).k);
                }
                g(i, j).bet = g(i, j).k + dev; 
                // slip: the trailing edge's angle for Vu2 = sigma omega r2 + Vm2 tan(k2),
                // with the Vm2 of the previous iteration (exact at convergence), held
                // for the whole iteration (SolverCase::slip_vm): read live, it moved
                // with the trailing edge's own mass flow balance, and the slip's
                // angle at that station chased the Vm it was solving for. Its
                // deviation from k2 taken through the row by slip_weight: near the
                // trailing edge (BladeInfo::slip_distribution) or as the deviation above (the
                // loading inside the row changes, not the exit). Capped at 80 deg as
                // the leading edge's angle: where Vm2 is so low that the cap holds
                // (a stream line at the Vm floor), Vu2 is above sigma U2 + Vm2 tan(k2).
                if (bld && bld->has_slip())
                {
                    const auto &te = g(i2, j);
                    const auto &held = solver_case.slip_vm;
                    const T vm2 = size_t(iB) < held.size() && size_t(j) < held[iB].size() ? held[iB][j] : te.Vm;
                    if (vm2 > 0.)
                    {
                        const T sigma = slip_factor(g, *bld, j, vm2);
                        const T bet2 = cap_angle(atan(tan(te.k) - (1. - sigma) * te.y * te.omg / vm2));
                        g(i, j).bet += slip_weight(g, *bld, i, j) * (bet2 - te.k);
                    }
                }
                // incidence: the leading edge's flow angle against the metal's, fading
                // after it as the row's blending has it (the blade partly transparent there,
                // in place of all the turning to the metal angle at the first station)
                if (bld && bld->incidence_blending)
                    g(i, j).bet += incidence_weight(g, *bld, i, j) * (g(i1, j).bet - g(i1, j).k);
                g(i, j).Vu = g(i, j).Vm * tan(g(i, j).bet) + g(i, j).y * g(i, j).omg;
            }
            const T *tan_beta = span_integrate(solver_case, vmi, i, eq_bet, integrate);
            for (auto j = 0; j < nj; j++)
            {
                g(i, j).Vu = g(i, j).Vm * (tan_beta ? tan_beta[j] : tan(g(i, j).bet)) + g(i, j).y * g(i, j).omg;
            }
            detail::station_scratch<T>().totals_fresh = false; // the swirl has changed
        }
    }

    template <typename T>
    auto eq_massflow_blade_beta_out(T vmi, SolverCase<T> &solver_case, int i, int i1, int i2, const auto &bet_out, bool integrate) -> void
    {
        auto &gi=*(solver_case.gi);
        auto &g = *gi.g;
        auto nj = g.nCols();
        if(i == i1)
        {
            for (auto j = 0; j < nj; j++)
            {
                g(i, j).Vu = g(i, j).y > 0. ? g(i - 1, j).y * g(i - 1, j).Vu / g(i, j).y : 0.;
                g(i, j).bet = atan2(g(i, j).Vu - g(i, j).y * g(i, j).omg, g(i, j).Vm); // <- lag from previous
            }
            span_integrate(solver_case, vmi, i, eq_vu, integrate);
        }
        else
        {
            for (auto j = 0; j < nj; j++)
            {
                auto m_rel_loc = (g(i, j).m - g(i1, j).m) / (g(i2, j   ).m - g(i1, j).m);
                auto l_rel     = (g(i, j).l - g(i , 0).l) / (g(i , nj-1).l - g(i , 0).l);
                auto bet_in  = g(i1, j).bet;
                g(i, j).bet = bet_in *(1.-m_rel_loc) + bet_out(l_rel) * m_rel_loc;
            }
            const T *tan_beta = span_integrate(solver_case, vmi, i, eq_bet, integrate);
            for (auto j = 0; j < nj; j++)
            {
                g(i, j).Vu = g(i, j).Vm * (tan_beta ? tan_beta[j] : tan(g(i, j).bet)) + g(i, j).y * g(i, j).omg; // <- lag from previous
            }
            detail::station_scratch<T>().totals_fresh = false; // the swirl has changed
        }
    }

// Buggy
    template <typename T>
    auto eq_massflow_blade_alpha_out(T vmi, SolverCase<T> &solver_case, int i, int i1, int i2, const auto &alf_out, bool integrate) -> void
    {
        auto &gi=*(solver_case.gi);
        auto &g = *gi.g;
        auto nj = g.nCols();
        if(i == i1)
        {
            for (auto j = 0; j < nj; j++)
            {
                g(i, j).Vu = g(i, j).y > 0. ? g(i - 1, j).y * g(i - 1, j).Vu / g(i, j).y : 0.;
                g(i, j).bet = atan2(g(i, j).Vu - g(i, j).y * g(i, j).omg, g(i, j).Vm); // <- lag from previous
            }
            integrate_RK2_vm_sheet(vmi, i, gi, eq_vu, integrate);
        }
        else
        {
            for (auto j = 0; j < nj; j++)
            {
                auto m_rel_loc = (g(i, j).m - g(i1, j).m) / (g(i2, j   ).m - g(i1, j).m);
                auto l_rel     = (g(i, j).l - g(i , 0).l) / (g(i , nj-1).l - g(i , 0).l);
                auto alpha_in = atan2(g(i1, j).Vu, g(i1, j).Vm);
                auto alpha = alpha_in *(1.-m_rel_loc) + alf_out(l_rel) * m_rel_loc;
                g(i, j).Vu = g(i, j).Vm * tan(alpha);                                  // <- lag from previous
                g(i, j).bet = atan2(g(i, j).Vu - g(i, j).y * g(i, j).omg, g(i, j).Vm); // <- lag from previous
            }
            integrate_RK2_vm_sheet(vmi, i, gi, eq_vu, integrate);
        }
    }

    template <typename T>
    auto eq_massflow_blade_design_psi(T vmi, SolverCase<T> &solver_case, int i, int i1, int i2, const auto &f_psi, bool integrate) -> void
    {
        auto &gi=*(solver_case.gi);
        auto &g = *gi.g;
        auto nj = g.nCols();

        if(i == i1)
        {
            for (auto j = 0; j < nj; j++)
            {
                g(i, j).Vu = g(i, j).y > 0. ? g(i - 1, j).y * g(i - 1, j).Vu / g(i, j).y : 0.;
                g(i, j).bet = atan2(g(i, j).Vu - g(i, j).y * g(i, j).omg, g(i, j).Vm); // <- lag from previous
            }
            span_integrate(solver_case, vmi, i, eq_vu, integrate);
        }
        else
        {
            for (auto j = 0; j < nj; j++)
            {
                auto m_rel_loc = (g(i, j).m - g(i1, j).m) / (g(i2, j   ).m - g(i1, j).m);
                // Vu2 = Vu1 + psi U2 at the trailing edge, r Vu linear along the stream
                // line in between: the work grows evenly through the row at every
                // height. (Vu1 + m psi omega r, the local radius, is the same on an
                // axial row; on a centrifugal one it loads the shroud long before the
                // hub, whose stream tube stagnates in the inducer.)
                const auto &le = g(i1, j), &te = g(i2, j);
                auto l_rel_te  = (te.l - g(i2, 0).l) / (g(i2, nj-1).l - g(i2, 0).l);
                auto rVu_te = te.y * (le.Vu + f_psi(l_rel_te) * te.y * te.omg);
                auto rVu = le.y * le.Vu + m_rel_loc * (rVu_te - le.y * le.Vu);
                g(i, j).Vu = g(i, j).y > 0. ? rVu / g(i, j).y : 0.;
                g(i, j).bet = atan2(g(i, j).Vu - g(i, j).y * g(i, j).omg , g(i, j).Vm); // <- lag from previous
            }
            span_integrate(solver_case, vmi, i, eq_vu, integrate);
            for (auto j = 0; j < nj; j++)
            {
                g(i, j).bet = atan2(g(i, j).Vu - g(i, j).y * g(i, j).omg , g(i, j).Vm); // <- lag from previous
            }
        }
    }
    /**
     * @brief 
     * 
     * @tparam T 
     * @param vmi : initial Vm value for integration, if no integration performed this value is the constant value on comptation plane
     * @param solver_case 
     * @param i : computation plane index
     * @param integrate : activate use contant value for Vm or not
     * @return T : Current massflow crossing computation plane
     */
    template <typename T>
    auto eq_massflow(T vmi, SolverCase<T> &solver_case, int i, bool integrate) -> T
    {
        auto &gi= *solver_case.gi;
        auto &g = *gi.g;
        auto nj = g.nCols();
        // (set by span_integrate with SolverKernels::Cached, for this evaluation only)
        bool &totals_fresh = detail::station_scratch<T>().totals_fresh;
        totals_fresh = false;

        if (g(i, 0).iB == -1)
        {
            eq_massflow_no_blade(vmi, solver_case, i, integrate);
        }
        else
        {
            auto i1 = solver_case.bld_info_lst[g(i, 0).iB].i1;
            auto i2 = solver_case.bld_info_lst[g(i, 0).iB].i2;

            if(solver_case.bld_info_lst[g(i, 0).iB].mode == MeridionalBladeMode::DIRECT)
            {
                eq_massflow_blade_direct(vmi,solver_case, i, i1, i2, integrate);
            }
            else if(solver_case.bld_info_lst[g(i, 0).iB].mode == MeridionalBladeMode::DESIGN_BETA_OUT)
            {
                eq_massflow_blade_beta_out(vmi, solver_case, i, i1, i2, solver_case.bld_info_lst[g(i, 0).iB].beta_out, integrate);
            }
            else if(solver_case.bld_info_lst[g(i, 0).iB].mode == MeridionalBladeMode::DESIGN_ALPHA_OUT)
            {
                eq_massflow_blade_alpha_out(vmi, solver_case, i, i1, i2, solver_case.bld_info_lst[g(i, 0).iB].alpha_out, integrate);
            }
            else if(solver_case.bld_info_lst[g(i, 0).iB].mode == MeridionalBladeMode::DESIGN_PSI)
            {
                eq_massflow_blade_design_psi(vmi, solver_case, i, i1, i2, solver_case.bld_info_lst[g(i, 0).iB].psi, integrate);
            }
        }
        // the static conditions of the Vm just integrated; the total ones too,
        // unless they are known to be as the evaluation computed them
        compute_gas_properties(solver_case, i, !totals_fresh);
        totals_fresh = false;
        return compute_massflow(gi, i);
    }

    template <typename T>
    auto compute_span_curve(const MeridionalGrid<T> &g, int i)
    {
        auto nj = g.nCols();
        std::vector<T> u(nj);
        gbs::points_vector<T, 2> X(nj);
        auto l_tot = g(i, nj - 1).l;
        for (auto j = 0; j < nj; j++)
        {
            const auto &gp = g(i, j);
            X[j][0] = gp.x;
            X[j][1] = gp.y;
            u[j]    = gp.l / l_tot;
            // stream lines crossed, coincident or not finite: said here, before the
            // curve's construction refuses its parameters with its own exception
            if (j > 0 && !(u[j] > u[j - 1]))
                throw SolverDivergence("the stream lines cross or coincide on station " + std::to_string(i));
        }
        size_t p = fmax(fmin(3, nj), 1);
        return std::make_tuple( gbs::interpolate(X, u, 1), u );
        // return std::make_tuple( gbs::approx(X, u, p, true), u );
    }

    // template <typename T, typename _Func>
    // inline auto streamsheet_value_vector(const MeridionalGrid<T> &g, size_t i, _Func f)
    // {
    //     std::vector<T> vec(g.nCols());
    //     std::transform(
    //         GBS_PAR_EXEC
    //         g.begin(i),
    //         g.end(i),
    //         vec.begin(),
    //         [&f](const auto &gp) { return f(gp); });
    //         return vec;
    // }

    // template <typename T, typename _Func>
    // inline auto find_streamsheet_max(const MeridionalGrid<T> &g, size_t i, _Func f)
    // {
    //     auto vec = streamsheet_value_vector(g,i,f);
    //     return *std::max_element(
    //         GBS_PAR_EXEC
    //         vec.begin(),
    //         vec.end());
    // }

    // template <typename T, typename _Func>
    // inline auto find_streamsheet_max(const MeridionalGrid<T> &g, size_t i, size_t stride, _Func f)
    // {
    //     auto vec = streamsheet_value_vector(g,i,stride,f);
    //     return *std::max_element(
    //         GBS_PAR_EXEC
    //         vec.begin(),
    //         vec.end());
    // }

    /// Relaxation of the stream lines' relocation at station i: Wilkinson's
    /// optimum factor (Proc. IMechE 184 Pt 3G, 1969), in Hearsey's axisymmetric
    /// form (AD-A009 273, 1975),
    ///     1 / (1 + (1 - Mm^2) c A^2 / B),
    /// A the aspect ratio of the grid at the station, its span over its spacing
    /// (station_curvature_spacing: the geometric mean of the distances to the
    /// neighbouring stations, the smallest along the stream lines, so one place
    /// where two stations come close slows the whole station), Mm^2 the mean over
    /// the station of its meridional Mach number squared, limited to RF_Mm2_max
    /// and 0 for a constant density, B = RF_B.
    /// c is 1, or with blade_angle (a station inside a blade row whose flow angle
    /// beta is imposed: eq_bet) the mean over the station of cos^2(beta). There,
    /// with Wu = Vm tan(beta), the radial equilibrium holds W^2 = Vm^2 / cos^2(beta):
    /// a curvature error moves Vm cos^2(beta) times as much as in a free flow
    /// (a propeller's blade at 80 deg: 0.03 times).
    /// The correction of a stream line overshoots the more the stations are close
    /// compared with the span: a fixed factor that suits a coarse grid makes a
    /// fine one diverge. gi.RF when not RF_local.
    /// @throw std::invalid_argument unless RF_B > 0 and 0 <= RF_Mm2_max < 1
    /// @throw SolverDivergence if the station touches a neighbour (no spacing)
    template <typename T>
    T station_relaxation(const GridInfo<T> &gi, size_t i, bool blade_angle = false)
    {
        if (!gi.RF_local)
            return gi.RF;
        if (!(gi.RF_B > 0.) || !(gi.RF_Mm2_max >= 0. && gi.RF_Mm2_max < 1.))
            throw std::invalid_argument("yams: the local relaxation needs RF_B > 0 and 0 <= RF_Mm2_max < 1");
        const auto &g = *gi.g;
        const size_t nj = g.nCols();
        const T span = g(i, nj - 1).l;
        // a grid not yet measured (no abscissas): the fixed factor
        if (!(span > 0.))
            return gi.RF;
        T Mm2 = 0.;
        if (!gi.rho_cst) // a constant density has no Mach number effect
        {
            for (size_t j = 0; j < nj; j++)
            {
                const auto &gp = g(i, j);
                Mm2 += gp.Vm * gp.Vm / (gp.ga * gi.R * gp.Ts);
            }
            // not finite (no flow yet): none, the smallest factor
            Mm2 = std::isfinite(Mm2) ? std::clamp(Mm2 / nj, T{0}, gi.RF_Mm2_max) : T{0};
        }
        const T A = span / station_curvature_spacing(g, i);
        T c = 1.;
        if (blade_angle)
        {
            c = 0.;
            for (size_t j = 0; j < nj; j++)
                c += std::cos(g(i, j).bet) * std::cos(g(i, j).bet);
            // not finite (no flow angle yet): none, the smallest factor
            c = std::isfinite(c) ? std::clamp(c / nj, T{0}, T{1}) : T{1};
        }
        const T RF = 1. / (1. + (1. - Mm2) * c * A * A / gi.RF_B);
        // no spacing: the factor would be 0, and a fixed one the largest where the
        // smallest is needed
        if (!(RF > 0.))
            throw SolverDivergence("station " + std::to_string(i) + " touches a neighbouring station on a stream line, or its spacing is not finite");
        return std::min(RF, T{1});
    }

    template <typename T>
    auto balance_massflow(SolverCase<T> &solver_case, int i)
    {
        auto i_ref = solver_case.mf_ref_span;
        if(!solver_case.mf_uniform && i==i_ref)
        {
            return T{};
        }
        auto &gi= *solver_case.gi;
        auto &g = *gi.g;
        auto nj = g.nCols();
        std::vector<T> q(nj);
        auto l_tot = g(i, nj - 1).l;
        // The station's mass flow must be positive and finite to scale it: it is
        // not when the flow has become unphysical (a static temperature or a
        // density gone to zero or below, far too much work from a blade row).
        // Said here, rather than by the curve's construction refusing its values.
        const T q_station = g(i, nj - 1).q;
        if (!(std::isfinite(q_station) && q_station > T{}))
            throw SolverDivergence("the mass flow is not finite or not positive on station " + std::to_string(i));
        for (auto j = 0; j < nj; j++)
        {
            // Use last cumulative mass flow rather than specified to perfectly match and then solve better
            q[j] = g(i, j).q * g(0, nj - 1).q / q_station;
            if (!std::isfinite(q[j]))
                throw SolverDivergence("the mass flow is not finite on station " + std::to_string(i));
        }

        auto [f_X, u] = compute_span_curve(g,i);
        // the station's own curve, if the case gives it: the points stay on it
        const bool fixed_shape = !solver_case.station_curves.empty();
        if (fixed_shape)
            u = solver_case.station_params[i];
        // The points' parameters must increase from hub to shroud (they do not when
        // stream lines have crossed, coincide, or are not finite): said here, rather
        // than by the curve's construction refusing its knots.
        for (size_t j = 1; j < nj; j++)
            if (!(u[j] > u[j - 1]))
                throw SolverDivergence("the stream lines cross or coincide on station " + std::to_string(i));
        auto f_Q = gbs::interpolate(q, u, f_X.degree());

        auto span_geom_residual = 0.;
        // a station inside a blade row whose flow angle is imposed (eq_bet: past the
        // leading edge in DIRECT mode or with an imposed exit angle)
        bool blade_angle = false;
        if (const int iB = g(i, 0).iB; iB >= 0 && size_t(iB) < solver_case.bld_info_lst.size())
        {
            const auto &bld = solver_case.bld_info_lst[iB];
            blade_angle = i > bld.i1 && i <= bld.i2 &&
                          (bld.mode == MeridionalBladeMode::DIRECT || bld.mode == MeridionalBladeMode::DESIGN_BETA_OUT);
        }
        auto RF = station_relaxation(gi, static_cast<size_t>(i), blade_angle);
        // Newton stops on its step in u, relative to the span (tol_newtow_mf_u),
        // or on its residual in mass flow: an absolute tol_newtow_mf_f would leave
        // a small machine's stream lines far off (1e-5 kg/s is 12 % of 8.5e-5), so
        // the residual is also held to the step's accuracy, tol_u times the mass
        // flow (q goes from 0 to Mf as u from 0 to 1): unchanged over 10 kg/s
        auto tol_u = gi.tol_newtow_mf_u;
        auto tol_f = std::min(gi.tol_newtow_mf_f, tol_u * solver_case.inlet.Mf);

        auto count = nj-1;
        auto [u1, u2] = f_Q.bounds();
        for (auto j = 1; j < count; j++)
        {
            auto q  = solver_case.mf_uniform ? (solver_case.inlet.Mf * j) / count : g(i_ref, j).q;
            auto [l, delta, count] = newton_solve<T>(f_Q, q, u[j], u1, u2, tol_f, tol_u);
            
            auto X = fixed_shape ? solver_case.station_curves[i].value(l) : f_X.value(l);
            // fmax below drops a NaN: a point that is not finite would count as not moved
            if (!std::isfinite(X[0]) || !std::isfinite(X[1]))
                throw SolverDivergence("a stream line's position is not finite on station " + std::to_string(i));
            auto dx = g(i, j).x - X[0];
            auto dy = g(i, j).y - X[1];
            if (fixed_shape)
            {
                // relax along the curve, not along the chord to the target
                auto &u_j = solver_case.station_params[i][j];
                u_j += RF * (l - u_j);
                auto P = solver_case.station_curves[i].value(u_j);
                g(i, j).x = P[0];
                g(i, j).y = P[1];
            }
            else
            {
                g(i, j).x += RF * (X[0] - g(i, j).x);
                g(i, j).y += RF * (X[1] - g(i, j).y);
            }
            
            span_geom_residual = fmax(fmax(fabs(dx), fabs(dy)), span_geom_residual);
        }
        if (fixed_shape)
        {
            // crossed by this relocation: refused now, the solver gives back the grid before it
            const auto &u_new = solver_case.station_params[i];
            for (size_t j = 1; j < nj; j++)
                if (!(u_new[j] > u_new[j - 1]))
                    throw SolverDivergence("the stream lines cross or coincide on station " + std::to_string(i));
        }
        return span_geom_residual;
    }

    template <typename T>
    auto compute_vm_distribution(SolverCase<T> &solver_case, T vmi, size_t i, T tol_rel_mf, T eps, bool integrate, T Vmi_max=360.)
    {
        auto mf     = solver_case.mf[i];
        auto err_mf = tol_rel_mf * 10.;
        auto mf_    = 0., mf_pre = 0.; // mf shall allways be strictly positive
        int count   = 0;
        auto max_count = solver_case.gi->vm_distribution_max_count;
        // The secant takes its slope from two evaluations eps apart, but
        // eq_massflow is not a pure function of vmi: each call starts from the
        // station's state the last one left (gas properties, the lagged flow
        // angle). Where that state weighs (downstream of a trailing edge with a
        // large slip, sigma 0.16), the slope can be noise of any sign
        // and size, and the steps flew to the bounds and cycled there for all of
        // max_count: the station kept a fraction of its mass flow, and the run
        // diverged a few iterations later. A station the plain secant leaves
        // unsolved is solved again from its first vmi, safeguarded: the mass flow
        // increases with vmi (subsonic), the values tried bracket the solution (lo
        // carrying less, hi more), and a step whose slope is not positive or that
        // leaves the bracket is replaced by the bracket's midpoint, or, before both
        // ends are known, by vmi scaled by the mass flow's ratio (within a factor
        // 2). A station the plain secant solves keeps its steps, bit for bit.
        const T vmi_first = vmi;
        for (bool safe : {false, true})
        {
            if (safe)
            {
                if (!(err_mf > tol_rel_mf))
                    break;
                vmi = vmi_first;
                err_mf = tol_rel_mf * 10.;
                count = 0;
            }
            T lo{}, hi = std::numeric_limits<T>::infinity();
            while (err_mf > tol_rel_mf && count < max_count)
            {
                if(i==0 && solver_case.inlet.mode == MeridionalBC::INLET_Mf_Tt_Pt_Vu)
                {
                    apply_bc(solver_case);
                }
                mf_pre = eq_massflow(vmi - eps, solver_case, i, integrate);
                mf_ = eq_massflow(vmi, solver_case, i, integrate);
                auto next = vmi - eps * (mf_ - mf) / (mf_ - mf_pre);
                if (safe)
                {
                    if (mf_ < mf)
                        lo = std::max(lo, vmi);
                    else if (mf_ >= mf)
                        hi = std::min(hi, vmi);
                    if (!(mf_ - mf_pre > 0.) || !(next > lo && next < hi))
                    {
                        if (lo > 0. && std::isfinite(hi))
                            next = 0.5 * (lo + hi);
                        else if (mf_ > 0. && std::isfinite(mf_))
                            next = std::clamp(vmi * mf / mf_, 0.5 * vmi, 2. * vmi);
                        else
                            next = 2. * vmi;
                    }
                }
                vmi = fmin(fmax(1e-3,next),Vmi_max); // TODO improve test
                err_mf = fabs(mf_ - mf) / mf;
                count++;
            }
        }
        if (verbose)
        {
            if (count == max_count && err_mf > tol_rel_mf)
            {
                std::cout << "Warning span: " << i << " did not converged after " << count << " err_mf: " << err_mf * 100 << "%" << "vmi:" << vmi <<"m/s" <<  std::endl;
            }
            if (integrate)
            {
                std::cout << " i: " << i << " count: " << count << " err_mf: " << err_mf << std::endl;
            }
        }
    }

    template <typename T>
    auto compute_vm_distribution(SolverCase<T> &solver_case, T tol_rel_mf, T eps, bool integrate, size_t i0)
    {
        auto &gi = *solver_case.gi;
        auto &g = *gi.g;
        // auto &g_metrics = *gi.g_metrics;
        size_t ni = g.nRows();
        size_t nj = g.nCols();
        T vmi{};
        auto j0 = std::round((nj - 1 ) * gi.j_0);
        for (auto i = i0; i < ni; i++)
        {
            if( ( solver_case.inlet.mode != MeridionalBC::INLET_Vm_Ts_Ps_Vu && solver_case.inlet.mode != MeridionalBC::CON )
                    || i != 0 )
            {
                vmi = g(i, j0).Vm;
                auto aj  = std::sqrt( g(i, j0).ga * gi.R * g(i, j0).Ts );
                compute_vm_distribution(solver_case, vmi, i, tol_rel_mf, eps,integrate, aj);
            }
            // compute_gas_properties(solver_case,i);
        }
    }

    template <typename T>
    auto apply_bc(SolverCase<T> &solver_case)
    {
        auto &gi = *solver_case.gi;
        auto &g  = *gi.g;
        const auto &inlet = solver_case.inlet;
        size_t nj = g.nCols();
        auto l_tot = g(0, nj - 1).l;
        auto Pref = gi.Pref;
        auto Tref = gi.Tref;
        if (solver_case.inlet.mode == MeridionalBC::INLET_VmMoy_Ts_Ps_Vu ||
            solver_case.inlet.mode == MeridionalBC::INLET_Mf_Ts_Ps_Vu)
        {
            std::for_each(g.begin(0), g.end(0), [l_tot, Tref, Pref, &inlet, &gi](auto &gp)
                          {
                              auto l_rel = gp.l / l_tot;
                              gp.Vu = inlet.Vu(l_rel);
                              gp.Ts = inlet.Ts(l_rel);
                              gp.Ps = inlet.Ps(l_rel);
                              if(!gi.rho_cst)
                                    gp.rho = gp.Ps / (gi.R) / gp.Ts;
                              gp.Tt = gp.Ts + (gp.Vm * gp.Vm + gp.Vu * gp.Vu) / 2. / gp.Cp;
                            //   gp.Pt = gp.Ps + (gp.Vm * gp.Vm + gp.Vu * gp.Vu) / 2. * gp.rho;
                                gp.Pt = gp.Ps / std::pow(gp.Ts / gp.Tt, gp.ga / (gp.ga - 1));
                              gp.H = gp.Tt * gp.Cp;
                              gp.s = std::log(pow(gp.Ts / Tref, gp.Cp) / std::pow(gp.Ps / Pref, gi.R));
                                                      });
        }
        if(solver_case.inlet.mode == MeridionalBC::INLET_Vm_Ts_Ps_Vu)
        {
           std::for_each(g.begin(0), g.end(0), [l_tot, Tref, Pref, &inlet, &gi](auto &gp)
                          {
                            auto l_rel = gp.l / l_tot;
                            gp.Vm = inlet.Vm(l_rel);
                            gp.Vu = inlet.Vu(l_rel);
                            gp.Ts = inlet.Ts(l_rel);
                            gp.Ps = inlet.Ps(l_rel);
                            if(!gi.rho_cst)
                                gp.rho = gp.Ps / (gi.R) / gp.Ts;
                            gp.Tt = gp.Ts + (gp.Vm * gp.Vm + gp.Vu * gp.Vu) / 2. / gp.Cp;
                            //   gp.Pt = gp.Ps + (gp.Vm * gp.Vm + gp.Vu * gp.Vu) / 2. * gp.rho;
                            gp.Pt = gp.Ps / std::pow(gp.Ts / gp.Tt, gp.ga / (gp.ga - 1));
                            gp.H = gp.Tt * gp.Cp;
                            gp.s = std::log(pow(gp.Ts / Tref, gp.Cp) / std::pow(gp.Ps / Pref, gi.R));
                          });
        }
        if(solver_case.inlet.mode == MeridionalBC::INLET_Mf_Tt_Pt_Vu)
        {
           std::for_each(g.begin(0), g.end(0), [l_tot, Tref, Pref, &inlet, &gi](auto &gp)
                          {
                            auto l_rel = gp.l / l_tot;
                            gp.Vm = inlet.Vm(l_rel);
                            gp.Vu = inlet.Vu(l_rel);
                            gp.Tt = inlet.Tt(l_rel);
                            gp.Pt = inlet.Pt(l_rel);
                            gp.Ts = gp.Tt - (gp.Vm * gp.Vm + gp.Vu * gp.Vu) / 2. / gp.Cp;
                            gp.Ps = gp.Pt / std::pow(gp.Tt / gp.Ts, gp.ga / (gp.ga - 1));
                            if(!gi.rho_cst)
                                gp.rho = gp.Ps / (gi.R) / gp.Ts;
                            gp.H = gp.Tt * gp.Cp;
                            gp.s = std::log(pow(gp.Ts / Tref, gp.Cp) / std::pow(gp.Ps / Pref, gi.R));
                          });
        }
        compute_gas_properties(solver_case,0);
    }

    template <typename T>
    auto apply_mf(SolverCase<T> &solver_case)
    {
        auto &gi = *solver_case.gi;
        auto &g  = *gi.g;
        size_t ni = g.nRows();
        size_t nj = g.nCols();
        if(solver_case.inlet.mode == MeridionalBC::INLET_VmMoy_Ts_Ps_Vu)
        {
            std::for_each(g.begin(0),g.end(0),
                [Vm = solver_case.inlet.Vm_moy](auto &gp)
                {
                    gp.Vm=Vm;
                }
            );
            solver_case.inlet.Mf = compute_massflow(gi, 0);
            // std::cout << "Mass flow set to: " << solver_case.inlet.Mf <<std::endl;
        }
        if(solver_case.inlet.mode == MeridionalBC::INLET_Vm_Ts_Ps_Vu)
        {
            std::for_each(g.begin(0),g.end(0),
                [l_tot = g(0,nj-1).l,&solver_case](auto &gp)
                {
                    gp.Vm=solver_case.inlet.Vm(gp.l / l_tot );
                }
            );
            solver_case.inlet.Mf = compute_massflow(gi, 0);
            // std::cout << "Mass flow set to: " << solver_case.inlet.Mf <<std::endl;
        }
        if(solver_case.inlet.mode == MeridionalBC::CON)
        {
            solver_case.inlet.Mf = compute_massflow(gi, 0);
        }
        solver_case.mf.resize(ni);
        std::fill(solver_case.mf.begin(),solver_case.mf.end(),solver_case.inlet.Mf); // Todo add leakage and reintroduction
    }  

    template <typename T>
    auto init_values(SolverCase<T> &solver_case, T tol_rel_mf, T eps)
    {
        compute_vm_distribution(solver_case, tol_rel_mf, eps, false, 0);
        compute_vm_distribution(solver_case, tol_rel_mf, eps, false, 0);
        auto ni = solver_case.gi->ni;
        auto nj = solver_case.gi->nj;
        auto &gi   = *solver_case.gi;
        auto &g    = *gi.g;
        
        // auto span_range = gbs::make_range<size_t>(0,ni-1);
        // // update density
        // if( !gi.rho_cst  )
        // {
        //     std::for_each(
        //             // GBS_PAR_EXEC
        //             span_range.begin(), span_range.end(),
        //             [&](const auto &i){
        //                 for (size_t j{}; j < nj; j++)
        //                 {
        //                     auto rho = g(i, j).Ps / gi.R / g(i,j).Ts;
        //                     g(i, j).rho = rho;
        //                     // std::cout<<"i: " << i << " rho: " << rho << std::endl;
        //                 }
        //             }
        //     );
        // }
    }

    template <typename T>
    auto apply_rotation_speeds(SolverCase<T> &solver_case)
    {
        auto &gi   = *solver_case.gi;
        auto &g    = *gi.g;
        size_t nj = g.nCols();
        for (const auto &bld_info : solver_case.bld_info_lst)
        {
            auto i1 = bld_info.i1;
            auto i2 = bld_info.i2;
            auto omg= bld_info.omg;
            for (auto i = i1; i <= i2; i++)
            {
                for (auto j = 0; j < nj; j++)
                {
                    g(i, j).omg = omg;
                }
            }
        }
    }

    namespace detail
    {
        /// Derivative at x[1] of the parabola through (x[k], f[k]), k = 0, 1, 2: the
        /// second order derivative on uneven points, one-sided when x[1] is not
        /// between the others.
        template <typename T>
        T derivative_3(const std::array<T, 3> &x, const std::array<T, 3> &f, size_t at)
        {
            T d{};
            for (size_t a = 0; a < 3; a++)
            {
                // the derivative of the Lagrange basis polynomial a at x[at]
                T l{};
                for (size_t b = 0; b < 3; b++)
                {
                    if (b == a)
                        continue;
                    T p = 1. / (x[a] - x[b]);
                    for (size_t c = 0; c < 3; c++)
                        if (c != a && c != b)
                            p *= (x[at] - x[c]) / (x[a] - x[c]);
                    l += p;
                }
                d += f[a] * l;
            }
            return d;
        }

        /// Derivative along stream line j at station i of f(i) over the stations
        /// [i_beg, i_end] (at least two): second order, centred inside, one-sided at
        /// their ends (first order with two stations).
        template <typename T, typename F>
        T derivative_m(const MeridionalGrid<T> &g, size_t i, size_t j, size_t i_beg, size_t i_end, F &&f)
        {
            if (i_end == i_beg + 1)
                return (f(i_end) - f(i_beg)) / (g(i_end, j).m - g(i_beg, j).m);
            const size_t i0 = i == i_beg ? i_beg : i == i_end ? i_end - 2 : i - 1;
            const std::array<T, 3> x{g(i0, j).m, g(i0 + 1, j).m, g(i0 + 2, j).m};
            const std::array<T, 3> v{f(i0), f(i0 + 1), f(i0 + 2)};
            return derivative_3(x, v, i - i0);
        }
    }

    /// The meridional gradients of the radial equilibrium along oblique stations
    /// (SolverCase::use_meridional_grad), at every grid point:
    /// - dlnVm_dm, d(ln Vm)/dm along the stream line, from continuity: the stream
    ///   tube between the stream lines j - 1/2 and j + 1/2 carries a constant mass
    ///   flow, rho Vm cos(phi + gamma) (2 pi - th) r dl/dj (f_mf), so
    ///   d(ln Vm)/dm = -d ln(rho cos(phi + gamma) (2 pi - th) r dl/dj) / dm. It
    ///   depends on the grid (and the density) only, exact once the stream lines
    ///   carry the mass flow: the equilibrium then takes
    ///   sin(phi + gamma) d(Vm^2 / 2)/dm = sin(phi + gamma) dlnVm_dm Vm^2 with the Vm
    ///   it integrates, as the curvature term. (Taken from the previous iteration's
    ///   Vm instead, the term makes the iterations diverge on fine grids: an error
    ///   of wave number k_m along the stream lines comes back multiplied by about
    ///   sin(phi + gamma) k_m / k_l.)
    /// - ds_dm, the entropy's gradient along the stream line;
    /// - drtb_dm, d(r tan(beta))/dm, on the stations of a blade row whose beta is
    ///   imposed, past its leading edge (beta jumps there, from the incoming flow's
    ///   to the blade's); 0 elsewhere;
    /// - domgr2_dm, d(omega r^2)/dm, on the same stations;
    /// - drVu_dm, d(r Vu)/dm.
    /// Second order differences along the stream lines, one-sided at the first and
    /// last stations and at the rows' edges.
    /// @throw SolverDivergence where the stream tube's area is not positive or not
    /// finite
    template <typename T>
    void compute_meridional_gradients(SolverCase<T> &solver_case)
    {
        auto &g = *solver_case.gi->g;
        const size_t ni = g.nRows(), nj = g.nCols();
        if (ni < 2 || nj < 2)
            return;
        // the rows' stations where beta is imposed (eq_bet: past the leading edge,
        // whose beta is the incoming flow's), for d(r tan(beta))/dm; none with only
        // one such station
        std::vector<std::pair<size_t, size_t>> rows;
        for (const auto &b : solver_case.bld_info_lst)
            if (b.i1 >= 0 && b.i2 > b.i1 + 1 && size_t(b.i2) < ni)
                rows.emplace_back(size_t(b.i1 + 1), size_t(b.i2));
        auto row_of = [&rows](size_t i) -> std::optional<std::pair<size_t, size_t>>
        {
            for (const auto &r : rows)
                if (i >= r.first && i <= r.second)
                    return r;
            return std::nullopt;
        };
        detail::par_for(nj, [&](const auto &j)
        {
            // the stream tube's area, its log
            auto ln_area = [&g, j, nj](size_t i)
            {
                const auto &p = g(i, j);
                const size_t ja = j > 0 ? j - 1 : 0, jb = j + 1 < nj ? j + 1 : nj - 1;
                const T dl_dj = (g(i, jb).l - g(i, ja).l) / T(jb - ja);
                const T a = p.rho * p.cgp * (2. * std::numbers::pi_v<T> - p.th_) * p.y * dl_dj;
                if (!(a > 0.) || !std::isfinite(a))
                    throw SolverDivergence("a stream tube's area is not positive on station " + std::to_string(i) + " at stream line " +
                                           std::to_string(j));
                return std::log(a);
            };
            std::vector<T> la(ni);
            for (size_t i = 0; i < ni; i++)
                la[i] = ln_area(i);
            for (size_t i = 0; i < ni; i++)
            {
                auto &p = g(i, j);
                p.dlnVm_dm = -detail::derivative_m<T>(g, i, j, 0, ni - 1, [&la](size_t k) { return la[k]; });
                p.ds_dm = detail::derivative_m<T>(g, i, j, 0, ni - 1, [&g, j](size_t k) { return g(k, j).s; });
                p.drVu_dm = detail::derivative_m<T>(g, i, j, 0, ni - 1, [&g, j](size_t k) { return g(k, j).y * g(k, j).Vu; });
                const auto r = row_of(i);
                p.drtb_dm = r ? detail::derivative_m<T>(g, i, j, r->first, r->second,
                                                        [&g, j](size_t k) { return g(k, j).y * std::tan(g(k, j).bet); })
                              : T{};
                p.domgr2_dm = r ? detail::derivative_m<T>(g, i, j, r->first, r->second,
                                                          [&g, j](size_t k) { return g(k, j).omg * g(k, j).y * g(k, j).y; })
                                : T{};
            }
        });
    }

    template <typename T>
    auto curvature_solver(SolverCase<T> &solver_case)
    {
        // init values
        auto &gi = *solver_case.gi;
        auto &g = *gi.g;
        auto &g_metrics = *gi.g_metrics;
        size_t ni = g.nRows();
        size_t nj = g.nCols();
        if (ni < 3 || nj < 3)
        {
            throw std::length_error("Grid must have dimensions >= 3");
        }
        if (!solver_case.station_curves.empty())
        {
            const auto &params = solver_case.station_params;
            if (solver_case.station_curves.size() != ni || params.size() != ni ||
                std::any_of(params.begin(), params.end(), [nj](const auto &p) { return p.size() != nj; }))
                throw std::invalid_argument("yams: station_curves and station_params must give one curve and nj parameters per station");
        }
        // A blade row's leading edge needs a station upstream: its rothalpy and its
        // r Vu are taken from station i1 - 1 (eq_massflow_blade_direct)
        for (size_t b = 0; b < solver_case.bld_info_lst.size(); b++)
        {
            const auto &bld = solver_case.bld_info_lst[b];
            if (!(bld.i1 >= 1 && bld.i1 < bld.i2 && size_t(bld.i2) < ni))
                throw std::invalid_argument(std::format("yams: blade row {} spans stations {} to {}: its leading edge needs a station "
                                                        "upstream (i1 >= 1), its trailing edge after it, within the {} stations",
                                                        b, bld.i1, bld.i2, ni));
        }
        size_t max_geom=solver_case.max_geom;
        auto eps = solver_case.eps;
        auto tol_rel_mf =solver_case.tol_rel_mf;
        auto tol_pos = solver_case.tol_rel_pos; // delta_pos_array is already relative to the span length
        T vmi;
        int count_geom = 0;
        auto converged = false;
        solver_case.converged = false;
        solver_case.cancelled = false;
        solver_case.diverged = false;
        solver_case.divergence.clear();
        // auto i_0 = 0;
        // solver_case.log.clear();
        T delta_pos_max {};
        T delta_pos {};
        T delta_pos_moy {};
        std::vector<T> delta_pos_array(ni);
        // The stream lines' positions before their relocation, to give back the
        // grid of the last complete iteration when one fails
        std::vector<std::array<T, 2>> saved_xy(ni * nj);
        std::vector<std::vector<T>> saved_params;
        bool relocating = false;
        // the case's curvature method from the first iteration: make_grid_info
        // computes the double differentiation, which is left as the caller gives it
        if (gi.curvature != CurvatureMethod::DoubleDifferentiation)
            compute_curvature(g, true, gi.curvature, gi.curvature_blend);
        // apply boundary conditions
        apply_bc(solver_case);
        // compute spans mass flow
        apply_mf(solver_case);
        // apply blade info
        apply_blade_info(solver_case);
        // innit values
        gi.vm_floor.assign(g.size(), 0);
        init_values(solver_case,tol_rel_mf, eps);
        // apply rotation speeds
        apply_rotation_speeds(solver_case);
        // run computation
        while (!converged && (count_geom < max_geom))
        {
          // An iteration whose stream lines can no longer be relocated (they cross,
          // or their positions or residuals are not finite) ends the run, diverged,
          // on the grid of the last complete iteration. Any other exception is an
          // error and goes up to the caller.
          relocating = false;
          // the slip's trailing edge Vm, held for the iteration
          solver_case.slip_vm.assign(solver_case.bld_info_lst.size(), {});
          for (size_t b = 0; b < solver_case.bld_info_lst.size(); b++)
              if (const auto &bld = solver_case.bld_info_lst[b]; bld.has_slip())
                  for (size_t j = 0; j < nj; j++)
                      solver_case.slip_vm[b].push_back(g(bld.i2, j).Vm);
          // the rows' loss coefficients, held for the iteration
          hold_losses(solver_case);
          try
          {
            // integrate radial eq equation and update gas properties
            // the meridional gradients from the current grid, then Vm along the stations
            if (solver_case.use_meridional_grad)
                compute_meridional_gradients(solver_case);
            compute_vm_distribution(solver_case, tol_rel_mf, eps, true, 0 );
            // compute_vm_distribution2(solver_case, tol_rel_mf, eps, true);
            if( !solver_case.relocate )
            {
                break;
            }
            // update density
            if(!gi.rho_cst && delta_pos_moy < gi.rho_update_residual )
            {
                detail::par_for(ni,
                        [&](const auto &i){
                            for (size_t j{}; j < nj; j++)
                            {
                                g(i, j).rho = g(i, j).Ps / gi.R / g(i,j).Ts;
                                // g(i, j).rho = g(i, j).rho + 0.01 * ( g(i, j).Ps / gi.R / g(i,j).Ts - g(i, j).rho );
                            }
                        }
                );
            }
            // Compute mass flow distribution
           detail::par_for(ni,
                [&](const auto &i){
                    compute_massflow_distribution(g.begin(i), g.end(i));
                    // for (size_t j{}; j < nj; j++)
                    // {
                    //     g(i, j).Vm_pre = g(i, j).Vm;
                    // }
                }
           );
           // relocate streams to balance mass flow
           for (size_t i{}; i < ni; i++)
               for (size_t j{}; j < nj; j++)
                   saved_xy[i * nj + j] = {g(i, j).x, g(i, j).y};
           saved_params = solver_case.station_params;
           relocating = true;
           detail::par_for(ni,
                [&](const auto &i)
                {
                    delta_pos_array[i] = balance_massflow(solver_case, i) / g(i,nj-1).l;
                }
           );
            // // apply boundary conditions if static conditions
            // if(solver_case.inlet.mode != MeridionalBC::INLET_Mf_Tt_Pt_Vu)
            //     apply_bc(solver_case);
            // compute residuals
            delta_pos_moy = std::reduce(
                    GBS_PAR_EXEC
                    delta_pos_array.begin(),delta_pos_array.end()
            ) / delta_pos_array.size();

            delta_pos_max = *std::max_element(
                delta_pos_array.begin(),delta_pos_array.end()
            );
            if (!std::isfinite(delta_pos_moy) || !std::isfinite(delta_pos_max))
                throw SolverDivergence("the stream lines' displacement is not finite");
            relocating = false;
           // update blades info
           apply_blade_info(solver_case);
            // add residuals to logger
            solver_case.log.delta_pos.push_back(delta_pos_array);
            solver_case.log.delta_pos_max.push_back(delta_pos_max);
            solver_case.log.delta_pos_moy.push_back(delta_pos_moy);
            // update metrics
            compute_grid_metrics(g,g_metrics,f_m,f_l,gi.curvature,gi.curvature_blend);// TODO run in // 
            // the flow still crosses every station, on the same side, the stream lines
            // having moved
            for (size_t i{}; i < ni; i++)
                for (size_t j{}; j < nj; j++)
                    if (!(g(i, j).cgp > 0. && g(i, j).cgp >= gi.min_crossing_cos))
                        throw SolverDivergence(std::format("the flow crosses station {} at stream line {} at cos(phi + gamma) = {:.6f}, "
                                                           "under {} (GridInfo::min_crossing_cos)",
                                                           i, j, g(i, j).cgp, gi.min_crossing_cos));
            // update convergence criteria
            // (and the models' loss coefficients have settled)
            converged = delta_pos_moy < tol_pos && solver_case.loss_change <= solver_case.loss_tolerance;
            count_geom++;
          }
          catch (const SolverDivergence &e)
          {
              if (relocating)
              {
                  // some stations have moved, others not: back to the last grid
                  for (size_t i{}; i < ni; i++)
                      for (size_t j{}; j < nj; j++)
                      {
                          g(i, j).x = saved_xy[i * nj + j][0];
                          g(i, j).y = saved_xy[i * nj + j][1];
                      }
                  solver_case.station_params = saved_params;
              }
              solver_case.diverged = true;
              solver_case.divergence = e.what();
              break;
          }
            // the callback sees every iteration, the last too; a stop asked at the
            // iteration that converged leaves the run converged, not cancelled
            if (solver_case.on_iteration && !solver_case.on_iteration(count_geom, delta_pos_max, delta_pos_moy))
            {
                solver_case.cancelled = !converged;
                break;
            }
        }
        solver_case.converged = converged;
    }

}
