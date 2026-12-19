#pragma once
#include "blademodels.h"
#include <string>
#include <datastorage.h>
#include <curvaturemethod.h>
#include <optional>
#include <functional>
#include <gbs/curves>
#include <algorithm>
#include <stdexcept>
#include <utility>
namespace yams
{

    /// How the solver computes what it integrates across a station
    /// (GridInfo::kernels): the results are the same (to the last bit, or but
    /// for the rounding: see each), the time is not.
    enum class SolverKernels
    {
        /// The solver as it was written: the reference the others are measured
        /// against.
        Reference,
        /// Scalar code that computes once per evaluation of a station's mass
        /// flow what Reference computes again at each use: the tangents, sines
        /// and cosines of the points' angles (beta, eps, phi, gamma), which the
        /// integration across the span does not change, the flow angle's where
        /// their term is null (no entropy gradient along the stream line), and
        /// the total conditions when the swirl has not changed since they were
        /// computed. The same operations on the same values: the results are
        /// Reference's to the last bit (a compiler allowed to contract a
        /// product and a sum into one operation, -march=native, may round one
        /// of the two differently).
        Cached,
        /// Cached, and the same quantities written with fewer elementary
        /// functions. The results are no longer Reference's to the last bit:
        /// each rewriting is exact in real numbers and differs by rounding
        /// (about 1e-16 relative per operation).
        /// - The gas: x^k as exp(k log(x)), and 1 where x is 1 (no work between
        ///   two stations); the entropy from the total conditions, which it is
        ///   a function of (cp log(Tt / Tref) - R log(Pt / Pref), gamma /
        ///   (gamma - 1) being cp / R), instead of from the static ones at each
        ///   evaluation, and the upstream point's where the total conditions
        ///   are its.
        /// - The angles: the tangent, sine and cosine of an angle that is the
        ///   atan2 of two velocities, from the velocities; tan(beta) as
        ///   sin(beta) / cos(beta); no function of a null lean angle.
        /// Where the flow is not physical (a static temperature that is not
        /// positive) the entropy is not a number, as Reference's, and the run
        /// stops as Reference's does; the pressure there is not a number either
        /// (Reference's is one when gamma / (gamma - 1) is a whole number). A
        /// run that diverges may not do it at the same iteration.
        Algebraic,
        /// Algebraic, the elementary functions left computed on the arrays of a
        /// station's points (simdkernels.h): the gas' static state, the powers
        /// and the entropy of its total one, the flow angle of the stations
        /// outside the rows, the sines and cosines of beta, phi and gamma in
        /// the rows. Built with YAMS_SIMD (xsimd), several points at a time,
        /// with xsimd's functions: the results are Reference's but for the
        /// rounding, as Algebraic's, and not Algebraic's to the last bit.
        /// Built without, the same loops with the standard library's
        /// functions: Algebraic's results, and about its time.
        Simd,
    };

    template <typename T>
    struct GridInfo{
        std::shared_ptr< MeridionalGrid<T> > g;
        std::shared_ptr< Array2d<Grid2dMetricsPoint<T>> >   g_metrics;
        T d_ksi;
        T d_eth;
        size_t ni;
        size_t nj;
        T j_0 {0.5};
        const char* gas_name;
        bool rho_cst = true;
        T R = 287.04; // perfect gas constant
        T Pref = 1.01325e5;
        T Tref = 288.;
        /// Stream lines relocation relaxation: the fraction of each computed
        /// correction applied per iteration, at every station unless RF_local.
        T RF = 0.01;
        /// Relaxation at each station from its grid aspect ratio and Mach number
        /// (station_relaxation), in place of RF: the stability analysis of
        /// Wilkinson (1969) as applied to axisymmetric flow by Hearsey (1975).
        bool RF_local = false;
        /// Its constant: 8 from the analysis, 6 (Hearsey's default) for a margin.
        /// It is not set from curvature: use default_relax_constant(curvature,
        /// curvature_blend), and stay under max_relax_constant(curvature,
        /// curvature_blend) (6 is too large for ThreePoint).
        T RF_B = 6.;
        /// Its meridional Mach number squared is limited to this, keeping some
        /// relaxation in transonic flow (Hearsey's XMMAX).
        T RF_Mm2_max = 0.6;
        /// Stream lines' curvature (compute_curvature). The less stable the
        /// method, the smaller RF_B it needs: default_relax_constant.
        CurvatureMethod curvature = CurvatureMethod::DoubleDifferentiation;
        /// The share of ThreePoint in the Blended curvature, in [0, 1]: 0 is
        /// DoubleDifferentiation, 1 is ThreePoint. A small share already removes
        /// most of the zigzag, for few more iterations (NASA Rotor 37, 31
        /// stations: zigzag 0.61, 0.19, 0.12 and 126, 143, 225 iterations for 0,
        /// 0.2 and 0.5, each with its default_relax_constant).
        T curvature_blend = 0.5;
        /// The density follows the flow (Ps / (R Ts)) only once the mean
        /// displacement of the stream lines is under this, relative to the span.
        /// A run whose displacement stalls above it never updates its density
        /// and never converges (a flow near choke downstream of a rotor): the
        /// largest value (std::numeric_limits<T>::max()) updates it at every
        /// iteration, which also saves about a tenth of the iterations.
        T rho_update_residual = 1e-2;
        /// Stream lines' relocation, Newton on a station's cumulated mass flow q(u),
        /// u the relative span: it stops on its step in u under tol_newtow_mf_u, or
        /// on its residual under tol_newtow_mf_f (kg/s), held to tol_newtow_mf_u
        /// times the mass flow for a small one
        T tol_newtow_mf_f = 1e-5;
        T tol_newtow_mf_u = 1e-6;
        size_t vm_distribution_max_count =200;
        /// Points (i, j at i * nj + j) where, in the last integration of the
        /// meridional velocity across their station, the radial equilibrium
        /// stepped from the previous point gave no positive Vm (Vm^2 / 2 <= 0), the
        /// step holding it at its floor: a stream tube that stagnates or would flow
        /// back. The point's final Vm is positive but small, an artefact of that
        /// floor (5 to 19 m/s against 105 to 154 m/s on Turbo Blade Forge's demo at
        /// 50 and 35 m/s). Sized by curvature_solver; left empty, not filled.
        std::vector<unsigned char> vm_floor;
        std::function<T(T)> KD = [](T m_rel){return T{};};
        /// The least cos(phi + gamma) the flow may cross a station at, checked at
        /// every iteration once the stream lines have moved (SolverDivergence under
        /// it; at 0, only a flow along or back across a station is stopped)
        T min_crossing_cos = 0.;
        /// How the stations' kernels are computed: the results do not depend on
        /// it but for the rounding (SolverKernels)
        SolverKernels kernels = SolverKernels::Reference;
    };

    enum class MeridionalBladeMode
    {
        DESIGN_BETA_OUT,
        DESIGN_ALPHA_OUT,
        DESIGN_PSI,
        DIRECT
    };

    /// A weight along a blade row's stream line, as a blade models plugin gives it
    /// (blademodels.h, yams_weight_model): weight(m, r, n, i, pitch), m and r the
    /// meridional abscissas and radii of the n points from the leading edge to the
    /// trailing edge, i the point, pitch the angular width of the passage.
    using RowWeight = std::function<double(const double *, const double *, int, int, double)>;

    template <typename T>
    struct BladeInfo{
        std::string name;
        int i1 = -1;
        int is = -1; 
        int i2 = -1;
        T omg  = 0.;
        T Ksh  = 1.;
        size_t z_{2};
        std::function<T(T)> omg_;
        /// Deviation at the trailing edge (rad), against the relative span, in DIRECT
        /// mode: how much less than the blade the flow is turned (positive: less
        /// turning, negative: more), whatever the signs of the metal angles and of the
        /// rotation speed (deviation_sign). It grows linearly from the leading edge.
        /// Set by the solver from a deviation model with compute_dev.
        std::function<T(T)> dev;
        std::function<T(T)> mu;
        MeridionalBladeMode mode = MeridionalBladeMode::DIRECT;
        std::function<T(T)> beta_out;
        std::function<T(T)> alpha_out;
        std::function<T(T)> psi;
        std::function<T(T,T)> k;
        std::function<T(T,T)> tb;
        std::function<T(T,T)> eps;
        /// (for compute_dev's deviation model: the stagger against the relative span, in
        /// degrees, where the other angles here are in rad; the mean of the edges'
        /// metal angles when not given)
        std::function<T(T)> gauge;
        std::function<T(T)> max_cam_pos;
        std::function<T(T)> max_thickness;
        /// The deviation is computed by a model of a blade models plugin
        /// (blademodels.h), in DIRECT mode: deviation_model, or the plugins' default
        /// one when it is not given.
        bool compute_dev{false};
        /// The deviation model of compute_dev: the deviation at the trailing edge
        /// (deg) of a cascade section (yams::blade_models::deviation(name).deviation)
        std::function<double(const yams_deviation_input *)> deviation_model;
        /// Slip factor sigma(l) in [0, 1] at the trailing edge (DIRECT mode), l the
        /// relative span: Vu2 = sigma omega r2 + Vm2 tan(k2). None: no slip.
        std::function<T(T)> slip;
        /// A slip factor that depends on the flow, in place of `slip` when given:
        /// sigma(l, phi2, k2, dk/dm, sin gamma, r2), l as for `slip`, phi2 = Vm2 /
        /// |U2| the trailing edge's flow coefficient (Vm2 held for the iteration,
        /// SolverCase::slip_vm), k2 the metal angle there (rad), dk/dm its slope
        /// along the stream line (rad/m), sin gamma = dr/dm there and r2 its radius
        /// (slip_factor). The slip models of a blade models plugin that follow the
        /// flow (yams::api::make_case sets it from them).
        std::function<T(T, T, T, T, T, T)> slip_flow;
        /// For a designed row (a design mode), whose slip model cannot be asked
        /// before its metal angle is found (switch_to_direct): the model, with
        /// slip_flow's arguments. It takes no part in the design's flow; it tells
        /// what the blades will be while the design is solved (designed_metal_angles).
        std::function<T(T, T, T, T, T, T)> design_slip;
        bool has_slip() const { return bool(slip) || bool(slip_flow); }
        /// The row's loss coefficient against the relative span l, as a blade
        /// models plugin defines it (blademodels.h, yams_loss_model::loss): the
        /// loss of total pressure relative to the row, taken at the leading edge's
        /// state, over the leading edge's relative total pressure less its static
        /// pressure. It sets in linearly along the row. Given, in place of omg_
        /// (whose loss is taken off the absolute total pressure, over rho W^2 / 2
        /// at the leading edge).
        std::function<T(T)> loss;
        /// A loss model of a blade models plugin, in place of `loss` when given
        /// (yams::blade_models::loss(name).loss): the same coefficient, from the
        /// stream line's flow through the row (loss_input), asked as each
        /// iteration starts and held for it (SolverCase::loss_held).
        std::function<double(const yams_loss_input *)> loss_model;
        /// What loss_model is given that the flow does not tell (the blade counts,
        /// thicknesses, clearance, roughness, throat, viscosity): loss_input
        /// fills the rest
        yams_loss_input loss_base{};
        /// loss_model is a mean line model (YAMS_LOSS_MEAN_LINE): asked on the
        /// middle stream line, its coefficient is taken on all
        bool loss_mean_line{false};
        /// The throat for loss_model, when known: its width (the smallest
        /// distance between two neighbouring blades on the stream surface, m)
        /// and its place along the row (share of the stream line's meridional
        /// length in the row; not given: the leading edge), against the
        /// relative span l
        std::function<T(T)> loss_throat_width, loss_throat_position;
        bool has_loss() const { return bool(loss) || bool(loss_model); }
        /// How the slip sets in along the row (slip_weight): the share of the
        /// trailing edge's slip angle at each point, from a blade models plugin
        /// (yams::blade_models::slip_distribution(name).weight). None, or without
        /// slip_pitch: the slip angle grows linearly from the leading edge.
        RowWeight slip_distribution;
        /// The angular width of the passage between blades at the trailing edge, rad
        /// (2 pi over the blades there, splitters included), for slip_distribution
        T slip_pitch{};
        /// How the incidence fades after the leading edge, in DIRECT mode
        /// (incidence_weight): the share of the leading edge's incidence left at
        /// each point, from a blade models plugin
        /// (yams::blade_models::incidence(name).weight). None: the flow takes the
        /// metal angle from the first station after the leading edge.
        RowWeight incidence_blending;
        /// The angular width of the passage between blades at the leading edge, rad
        /// (2 pi over the blades there), for incidence_blending
        T incidence_pitch{};
    };

    enum class MeridionalBC
    {
        INLET_Mf_Tt_Pt_Vu,
        INLET_Mf_Ts_Ps_Vu,
        INLET_VmMoy_Ts_Ps_Vu,
        INLET_Vm_Ts_Ps_Vu,
        CON,
    };

    template <typename T>
    struct InletBC{
        MeridionalBC mode = MeridionalBC::INLET_VmMoy_Ts_Ps_Vu;
        std::function<T(T)> Ps = [](auto l_rel){return 1.01325e5;};
        std::function<T(T)> Ts = [](auto l_rel){return 300.;};
        std::function<T(T)> Vm = [](auto l_rel){return 30.;};
        std::function<T(T)> Vu = [](auto l_rel){return 0.;};
        std::function<T(T)> Pt = [](auto l_rel){return 1.01325e5;};
        std::function<T(T)> Tt = [](auto l_rel){return 300.;};
        T Mf =1.;
        T Vm_moy = 30.;
    };

    template <typename T>
    struct SolverLog
    {
        std::vector<T> delta_pos_max;
        std::vector<T> delta_pos_moy;
        std::vector<std::vector<T>> delta_pos;
        void clear(){delta_pos.clear(),delta_pos_max.clear();delta_pos_moy.clear();}
    };

    // enum class MassFlowDistrib
    template <typename T>
    struct 
    SolverCase
    {
        std::shared_ptr< GridInfo<T> > gi;
        std::vector<BladeInfo<T>> bld_info_lst;
        InletBC<T> inlet;
        std::vector<T> mf;
        SolverLog<T> log;
        size_t max_geom = 200;
        T eps = T{1}/std::pow<T>(2,10);
        T tol_rel_mf = 1e-4;
        T tol_rel_pos = 1e-5;
        bool relocate = true;
        size_t mf_ref_span = 0;
        bool mf_uniform = false;
        bool use_meridional_grad=false;
        /// Called after each geometric iteration with (iteration, delta_pos_max, delta_pos_moy);
        /// returning false stops the computation (cancelled = true, unless that
        /// iteration converged).
        std::function<bool(size_t, T, T)> on_iteration;
        /// Set by curvature_solver: stream lines positions converged within tol_rel_pos
        bool converged = false;
        /// Set by curvature_solver: stopped by on_iteration before converging
        bool cancelled = false;
        /// Set by curvature_solver: the stream lines could no longer be relocated
        /// (they cross or coincide on a station, or their positions or residuals are
        /// not finite). The run ends there, on the grid of its last complete iteration.
        bool diverged = false;
        /// Why, when diverged
        std::string divergence;
        /// Shapes of the computing stations, one curve per station from hub to shroud.
        /// When given, the stream lines move along these curves, which the stations
        /// then keep exactly; station_params[i][j] is the parameter of the grid point
        /// (i, j) on its curve, updated by the solver. When empty, they move along the
        /// broken line through the current points of each station (a curved station
        /// then loses its shape as the stream lines move).
        std::vector<gbs::BSCurve<T, 2>> station_curves;
        std::vector<std::vector<T>> station_params;
        /// The trailing edge's Vm of each blade row with a slip (BladeInfo::slip),
        /// per stream line, as the iteration starts: the slip's angle takes it for
        /// the whole iteration. Set by curvature_solver.
        std::vector<std::vector<T>> slip_vm;
        /// The loss coefficient of each blade row with a loss (BladeInfo::loss,
        /// loss_model), per stream line, held for the iteration: a model's moves
        /// towards what it gives of the last iteration's flow by loss_relaxation,
        /// from 0, and stays where the model has no answer (not a number). Empty
        /// for a row without. Set by curvature_solver.
        std::vector<std::vector<T>> loss_held;
        /// The share of a loss model's new coefficient taken at each iteration
        T loss_relaxation = 0.5;
        /// The largest move of a model's loss coefficient as the last iteration
        /// started (hold_losses), and the move under which the run may be said
        /// converged
        T loss_change = 0.;
        T loss_tolerance = 1e-4;
    };


    /// The sign a deviation (BladeInfo::dev, positive: less turning) is added to the
    /// metal angle with, on a stream line of metal angles k1 at the leading edge and
    /// k2 at the trailing edge: that of k1 - k2, the flow leaving between the blade's
    /// outlet direction and its inlet one (a compressor's |beta2| is over |k2|, a
    /// turbine's under). Without camber (under 1e-9 rad), the sign of k2, as for a
    /// compressor; 1 for an uncambered blade along the meridional direction.
    template <typename T>
    T deviation_sign(T k1, T k2)
    {
        const T camber = k1 - k2, tol = 1e-9;
        if (camber > tol)
            return 1;
        if (camber < -tol)
            return -1;
        return k2 < 0 ? -1 : 1;
    }

}