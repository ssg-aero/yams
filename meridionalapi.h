#pragma once
/**
 * @file meridionalapi.h
 * @brief High level entry point of the meridional curvature solver, without VTK.
 *
 * Builds the meridional grid of a channel from its hub and shroud curves, its inlet
 * and outlet stations and the blade rows leading / trailing edges, runs the solver
 * and returns a status. Meant for applications (e.g. Turbo Blade Forge) that own the
 * geometry and run the solver in a worker thread.
 *
 * The channel may be axial, mixed or radial (Problem): the walls are followed from
 * the inlet to the outlet along their arc lengths, z constant or decreasing along
 * them; a channel of z increasing along both walls keeps the stations by z it always
 * had. The computing stations of the blade rows edges follow the edges' meridional
 * traces when they are given (BladeRow::le_trace / te_trace), else they are lines of
 * constant z; the inlet and outlet stations are given by their feet on the walls
 * (Station), or are the defaults of Problem; the stations in between blend their two
 * neighbouring edges' (or the inlet's, the outlet's). The stations keep their shapes
 * while the solver moves the stream lines along them (SolverCase::station_curves).
 *
 * Blade rows are in DIRECT mode (BladeRow::metal_angle imposed), or designed
 * (BladeRow::design: the work or the exit flow angle imposed, solve giving the metal
 * angle that does it with the row's slip).
 *
 * Limits:
 * - no deviation model.
 */
#include <curvaturesolver.h>
#include <solvercasetools.h>
#include <gas/gasModel.h>
#include <gbs/bscurve.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <functional>
#include <limits>
#include <numbers>
#include <optional>
#include <span>
#include <ranges>
#include <stdexcept>
#include <string>
#include <vector>

namespace yams::api
{
    using Curve2d = gbs::BSCurve<double, 2>;

    /// A row is taken as clearly centrifugal up to this r1 / r2 (row_radius_ratio):
    /// Slip::centrifugal_only keeps the slip model to such rows. (Over it a model
    /// of centrifugal impellers is far from what it was fitted on: the row does
    /// almost no work, but the run converges, radial-channel.md 2.8; it is the
    /// model's to say, yams_slip_model::warning.)
    inline constexpr double centrifugal_ratio_limit = 0.9;

    /// The slip at a row's trailing edge (an impeller's flow leaving under its metal
    /// angle): Vu2 = sigma U2 + Vm2 tan(kappa2), with U2 = omega r2 and kappa2 the
    /// metal angle at the trailing edge (BladeInfo::slip has the solver's side).
    ///
    /// yams carries no slip model: sigma is given (`factor`), or comes from a model
    /// of a blade models plugin (blademodels.h: yams::blade_models::load, or the
    /// YAMS_BLADE_MODELS environment variable), and so does a slip that sets in
    /// otherwise than linearly along the row.
    struct Slip
    {
        /// sigma(l) in [0, 1], l in [0, 1] from hub to shroud; when not given,
        /// the slip model `model`
        std::function<double(double)> factor;
        /// The model only on a clearly centrifugal row, r1 / r2 at most
        /// centrifugal_ratio_limit (0.9, row_radius_ratio); on any other row no
        /// slip, and solve warns (Result::warnings). For a caller passing the same
        /// slip to all its rows: an axial rotor whose hub rises has r1 / r2 just
        /// under 1, where a model of centrifugal impellers takes sigma to about 0
        /// and the rotor would do no work. False: the model on every row it takes
        /// (one of centrifugal impellers: r1 < r2, warned over 0.9, make_case
        /// refusing the others).
        bool centrifugal_only{false};
        /// How the slip sets in along the row, the name of a slip distribution
        /// (yams::blade_models::slip_distribution_names). "linear", yams' own: the
        /// slip angle grows linearly from the leading edge, which unloads the whole
        /// row. Empty, the default: the plugins' default one, which sets the slip
        /// in near the trailing edge, or "linear" when no plugin is loaded. The
        /// exit is the same, the loading inside the row is not: the row is as
        /// loaded as without slip up to where it sets in (Turbo Blade Forge's
        /// centrifugal template at its design point, compressible, has points at
        /// the Vm floor at the hub in the middle of the row, Status::FlowReversal,
        /// without slip and with a slip near the trailing edge, none with
        /// "linear").
        std::string distribution{};
        /// The name of the slip model that gives sigma when `factor` is not given
        /// (yams::blade_models::slip_names); empty: the plugins' default one.
        /// make_case refuses a row without `factor` when there is no such model.
        std::string model{};
        /// The blades' thickness at the trailing edge, m, for the models that take
        /// it (yams_slip_input::te_thickness)
        double trailing_edge_thickness{0.};
    };

    /// The loss of a blade row (BladeRow::loss). yams carries no loss model: the
    /// coefficient is given (`coefficient`), or comes from a model of a blade
    /// models plugin (blademodels.h), which is given the stream lines through the
    /// row with their flow and what follows here of the blades.
    ///
    /// The coefficient is the one blademodels.h defines (yams_loss_model::loss):
    /// the loss of total pressure relative to the row, taken at the leading edge's
    /// state, over the leading edge's relative total pressure less its static
    /// pressure; the entropy it makes sets in linearly along the row. A model's
    /// is asked as each iteration starts, from the third (SolverCase::loss_start),
    /// of the flow of the iteration before, and moves by half towards it
    /// (SolverCase::loss_relaxation), no further at a time than a tenth of the
    /// leading edge's relative total pressure (SolverCase::loss_step).
    struct Loss
    {
        /// The coefficient against the relative span l in [0, 1], 0 or more: when
        /// given, no model is asked
        std::function<double(double l)> coefficient;
        /// The name of the loss model when `coefficient` is not given
        /// (yams::blade_models::loss_names); empty: the plugins' default one.
        /// make_case refuses a row without `coefficient` when there is no such
        /// model, a model of rotors on a row that does not rotate, a model of
        /// centrifugal impellers on a row whose radius does not grow.
        std::string model{};
        /// For the models that take them (yams_loss_input), 0 when not known:
        double tip_clearance{0.};          ///< gap between the blades and the wall they do not hold to, m (0: shrouded)
        double roughness{0.};              ///< of the walls and blades, arithmetic average (Ra), m
        double leading_edge_thickness{0.}; ///< m
        double trailing_edge_thickness{0.};///< m
        double max_thickness{0.};          ///< m
        double max_camber_position{0.};    ///< over the chord
        double shape_factor{0.};           ///< the profile family's
        double viscosity{1.81e-5};         ///< the gas' dynamic viscosity, Pa s
        /// The throat's width against the relative span l in [0, 1], m: the
        /// smallest distance between two neighbouring blades on the stream
        /// surface at that span, a true length. Empty: not known. A model is
        /// given the width on its stream line and the area of the row's
        /// throats, blade_count times the width integrated across the stream
        /// lines (yams_loss_input).
        std::function<double(double l)> throat_width;
        /// Where the throat is along the row against the relative span, as a
        /// share of the stream line's meridional length in the row, 0 the
        /// leading edge to 1 the trailing edge. Empty: at the leading edge.
        std::function<double(double l)> throat_position;
        /// For a row without blades (BladeRow::vaneless), with `coefficient` (0
        /// for a span that takes angular momentum alone; refused without it):
        /// what the span leaves of the angular momentum against the relative
        /// span l, r Vu at its end over r Vu at its start on the stream line, in
        /// [0, 1]; what is taken sets in linearly along the span. Empty: all of
        /// it is left. A model gives it with the coefficient.
        std::function<double(double l)> swirl;
    };

    /// What a blade row is designed for (BladeRow::design), in place of its metal
    /// angle: one of the two, against the relative span l in [0, 1] from hub to shroud.
    /// The solver finds the flow that does it; once converged, solve gives the metal
    /// angle that makes that flow in DIRECT mode with the row's slip (design_to_direct),
    /// the row being then in DIRECT mode in Result::solver_case.
    struct Design
    {
        /// Work coefficient psi(l) of a rotor: Vu2 = Vu1 + psi U2, U2 = omega r2 at the
        /// trailing edge, psi taken at the trailing edge's relative span l, and r Vu
        /// growing linearly along the stream line through the row
        /// (MeridionalBladeMode::DESIGN_PSI)
        std::function<double(double)> work_coefficient;
        /// Relative flow angle at the trailing edge, rad (yams' convention, as
        /// BladeRow::metal_angle), reached linearly from the leading edge's
        /// (MeridionalBladeMode::DESIGN_BETA_OUT)
        std::function<double(double)> beta_out;
    };

    /// Blade row: its edges at constant z, or along their meridional traces
    /// A computing station across the channel: the segment between its feet on the
    /// walls, or a curve.
    struct Station
    {
        /// Foot on the hub: the hub's parameter normalised to [0, 1] over its
        /// bounds (0 at its start, the inlet; Turbo Blade Forge's StationFeet, the
        /// HUB_SHR_SPANS of tbs)
        double hub{};
        double shroud{};  ///< foot on the shroud: its parameter normalised to [0, 1]
        /// The station's shape, a (z, r) curve across the channel (either way): when
        /// given, the station is its part between the walls, cut or prolonged there as
        /// an edge trace (BladeRow::le_trace), and the feet are not used.
        std::optional<Curve2d> shape;
    };

    struct BladeRow
    {
        std::string name;
        double z_le{};          ///< leading edge axial position (without le_trace)
        double z_te{};          ///< trailing edge axial position (without te_trace)
        double rpm{};           ///< rotation speed, 0 for a stator
        size_t blade_count{2};
        /// Metal angle (rad, yams convention: beta = atan2(Wu, Vm), Wu = Vu - omega r),
        /// m in [0, 1] from leading to trailing edge, l in [0, 1] from hub to shroud.
        std::function<double(double m, double l)> metal_angle;
        /// Meridional traces of the edges, (z, r) curves from hub to shroud (either
        /// way). When given, the edge's computing station follows the part of the
        /// trace between the hub and the shroud, and z_le / z_te are not used. A trace
        /// going beyond a wall is cut there; one stopping short of it (a tip gap) is
        /// prolonged along its end's tangent. The last row's trailing edge may lie on
        /// the end of the channel, both its ends on the walls' ends within 1e-4 of the
        /// outlet's length (a single impeller, its trailing edge at the channel's
        /// exit): its station is then the outlet, with no outlet station given or one
        /// of the same feet. A leading edge on the start of the channel is refused
        /// (the inlet conditions are taken on the first station).
        std::optional<Curve2d> le_trace;
        std::optional<Curve2d> te_trace;
        // (the fields below came after the others: kept last, for designated
        // initializers written for the earlier ones)
        std::optional<Slip> slip;  ///< none: the flow leaves at the metal angle
        /// Splitter blades (an equivalent blade: the same camber, between the full
        /// blades): they count in the slip model's blade count (effective_blade_count,
        /// with splitter_length), and nowhere else (their thickness takes no area)
        size_t splitter_count{};
        /// The edges by their feet on the walls (or a shape), when their traces are
        /// not given: the leading edge's station is le's, the trailing edge's te's
        /// (Problem::inlet_station's convention), and z_le / z_te are not used. The
        /// fallback of a radial row whose traces are unusable: its edges' stations
        /// between the points where they meet the walls. With a trace too: refused.
        std::optional<Station> le;
        std::optional<Station> te;
        /// The splitters' meridional length over the full blades', in ]0, 1]: a
        /// splitter counts for that share of a blade in the slip model's blade count
        /// (effective_blade_count). 1, the default: as a full blade.
        double splitter_length{1.};
        /// The row is designed (Design) and metal_angle is not read: solve gives the
        /// metal angle (Result::metal_angles).
        std::optional<Design> design;
        std::optional<Loss> loss;  ///< none: no loss in the row
        /// The blockage at the row's leading and trailing edges: the share of the
        /// station's area that carries no flow (the end walls' boundary layers,
        /// the wakes), in [0, 1[. The stations carry the mass flow through the
        /// rest: the meridional velocity is that of the flowing area. Given, not
        /// computed: yams has no model of it. An edge without a value is not a
        /// place where the blockage is given: a station's blockage is linear, in
        /// the meridional length of the middle stream line of the grid before the
        /// calculation, between the two places around it where it is given
        /// (Inlet::blockage, always given, and the edges with a value), and that
        /// of the last place behind it. With the inlet's alone: that one everywhere.
        std::optional<double> blockage_le;
        std::optional<double> blockage_te;
        /// A span of the channel without blades, between its two edges (a
        /// vaneless diffuser, a bend): the flow is not guided there, and
        /// metal_angle, blade_count, splitter_count, slip and design are not
        /// read (a slip or a design is refused, and a rotation speed). The
        /// angular momentum is kept along the stream lines but for what `loss`
        /// takes of it: with Loss::coefficient, Loss::swirl; with a model, one
        /// of the plugin's models of such spans
        /// (yams::blade_models::vaneless_names, blademodels.h's
        /// yams_vaneless_model), which gives both and is given of Loss the
        /// roughness and the viscosity. Without `loss`: as if there were no row.
        bool vaneless{false};
    };

    /// The blade count of a row for its slip model (yams_slip_input::z_effective):
    /// Z = blade_count + splitter_count * splitter_length, a splitter counting for
    /// its length's share of a full blade.
    /// @throw std::invalid_argument for splitters whose splitter_length is not in ]0, 1]
    inline double effective_blade_count(const BladeRow &row)
    {
        if (row.splitter_count == 0)
            return double(row.blade_count);
        if (!(row.splitter_length > 0. && row.splitter_length <= 1.))
            throw std::invalid_argument("yams: blade row " + row.name + "'s splitter_length is not in ]0, 1]");
        return double(row.blade_count) + double(row.splitter_count) * row.splitter_length;
    }

    namespace detail
    {
        /// A plugin's slip factor, checked: in [0, 1]
        /// @throw std::invalid_argument outside the model's domain
        inline double slip_sigma(const blade_models::SlipModel &model, const yams_slip_input &in, const std::string &row)
        {
            const double sigma = model.sigma(&in);
            if (!(sigma >= 0. && sigma <= 1.))
                throw std::invalid_argument("yams: blade row " + row + " is outside the domain of the slip model '" + model.name + "'");
            return sigma;
        }

        /// What a slip model says of its inputs on a row's stream lines
        /// (SlipModel::warn), as one warning: its sentence when it is the same on
        /// all of them, else the first stream line's that has one and on how many
        /// it has one. Empty when it has none.
        /// `inputs`: the stream lines asked, each with its index; n_lines, the row's.
        /// (`kind`: "slip", "loss")
        template <typename Model, typename Input>
        std::string model_warning(std::string_view kind, const Model &model, const std::vector<std::pair<size_t, Input>> &inputs, size_t n_lines,
                                  const std::string &row)
        {
            std::string first;
            size_t n = 0, j_first = 0;
            bool same = true;
            for (const auto &[j, in] : inputs)
                if (auto text = model.warn(in); !text.empty())
                {
                    if (n++ == 0)
                        first = std::move(text), j_first = j;
                    else
                        same = same && text == first;
                }
            if (n == 0)
                return {};
            if (same && n == n_lines)
                return std::format("blade row {}, {} model '{}': {}", row, kind, model.name, first);
            return std::format("blade row {}, {} model '{}', {} of {} stream line(s), stream line {}: {}", row, kind, model.name, n, n_lines, j_first,
                               first);
        }
        inline std::string slip_warning(const blade_models::SlipModel &model, const std::vector<std::pair<size_t, yams_slip_input>> &inputs,
                                        size_t n_lines, const std::string &row)
        {
            return model_warning("slip", model, inputs, n_lines, row);
        }

        /// The radius of a row's edge, for its radius ratio: the root mean square
        /// of the radii at the walls of the grid's station i (the radius of the
        /// edge's mean area). One definition for make_case, design_to_direct and
        /// the result's warnings.
        template <typename Grid>
        double edge_radius(const Grid &g, size_t i)
        {
            const size_t nj = g.nCols();
            return std::sqrt(0.5 * (g(i, 0).y * g(i, 0).y + g(i, nj - 1).y * g(i, nj - 1).y));
        }

        /// What a slip model is given that does not change along a run
        inline yams_slip_input slip_input(const BladeRow &row, double r1, double r2)
        {
            yams_slip_input in{};
            in.sin_gamma = 1.;
            in.r2 = r2;
            in.row_r1 = r1;
            in.row_r2 = r2;
            in.z_effective = effective_blade_count(row);
            in.z_exit = double(row.blade_count + row.splitter_count);
            in.rotation = row.rpm < 0. ? -1. : row.rpm > 0. ? 1. : 0.;
            in.te_thickness = row.slip ? row.slip->trailing_edge_thickness : 0.;
            return in;
        }
    }

    /// Inlet conditions as functions of the relative span l in [0, 1] (hub to shroud).
    /// The inlet mean meridional velocity sets the mass flow; Tt and Pt are the
    /// inlet total temperature and pressure. The profiles are applied to the
    /// initial stream lines (evenly spread from hub to shroud), then each stream
    /// line keeps its values when the solver moves it.
    struct Inlet
    {
        /// The mass flow from a mean meridional velocity, m/s: vm_mean across the inlet
        /// station at its static density there, Ts = Tt - (vm_mean^2 + Vu^2) / (2 cp),
        /// Ps = Pt (Ts / Tt)^(gamma / (gamma - 1)). The inlet's mean Vm is then
        /// vm_mean without swirl; with swirl, Vm is not uniform (radial equilibrium)
        /// nor the density with it, and the mean Vm is higher: +0.3 to 0.5 % at
        /// Vu = 100 m/s, +4.3 % at 200 m/s (annulus r 0.5 to 1 m, vm_mean 100 to
        /// 150 m/s; up to +7 % in runs at lower vm_mean that do not converge).
        /// (Before, the density at Vm = 0: about 10 % more mass flow at 150 m/s.)
        /// Refused where the inlet velocity sqrt(vm_mean^2 + Vu^2) reaches the speed
        /// of sound a = sqrt(gamma R Ts), or Ts is not positive. The mass flux rho Vm
        /// peaks at Vm = a, the meridional Mach number 1: past it the mass flow would
        /// be that of a lower, subsonic velocity. Refusing from the absolute Mach
        /// number 1 is a margin with swirl.
        double vm_mean{30.};
        /// The mass flow itself, kg/s, all the annulus: when set, vm_mean is not used
        /// (a design point is given by its mass flow)
        std::optional<double> mass_flow;
        std::function<double(double)> Tt = [](double) { return 288.15; };
        std::function<double(double)> Pt = [](double) { return 1.01325e5; };
        std::function<double(double)> Vu = [](double) { return 0.; };
        /// The blockage of the inlet station (BladeRow::blockage_le), in [0, 1[.
        /// The mass flow from vm_mean is then that of the flowing area:
        /// 1 - blockage of the station's.
        double blockage{0.};
    };

    /// Perfect gas: R, cp (gamma follows) and the entropy origin, shared with the
    /// blade-to-blade solver.
    using Gas = PerfectGas<double>;

    /// How the stations are spread along the walls (Options::station_spacing).
    enum class StationSpacing
    {
        /// By z when z increases along both walls (given inlet or outlet stations
        /// or not), else by the arc lengths
        Auto,
        /// By z: inlet and outlet of constant z at the walls' common z range by
        /// default, stations in between spread along z. Needs z increasing along both
        /// walls.
        Z,
        /// By the walls' arc lengths: inlet and outlet between the walls' ends by
        /// default, stations in between spread along their mean arc length. Any
        /// channel. Take it for a centrifugal impeller whose walls end radial with z
        /// still increasing (Auto would spread its stations by z, crowding them where
        /// the walls turn radial): on Turbo Blade Forge's template not prolonged,
        /// with a slip model and the default options, the least cos(phi + gamma)
        /// 0.88 instead of 0.70, 262 iterations instead of 458.
        ArcLength,
        /// As ArcLength, the stations in between paired across the channel so that
        /// each crosses the hub and the shroud at the same angle (in a bend of
        /// concentric walls, along the radii), the hard stations (inlet, row
        /// edges, outlet) where they are. Take it for a bend whose walls have
        /// different lengths, such as a crossover's 180 deg: ArcLength there pairs
        /// feet that drift apart along the bend, stations nearly along the flow
        /// (doc/design/radial-channel.md). Not for a sharp corner of a wall, or a
        /// bend tight against the channel's width (an inner radius small against
        /// it, an axial-to-radial elbow without a fillet): the walls' tangents do
        /// not face each other there, the stations fan out of the inner corner, and
        /// the flow crosses them worse than ArcLength's, the more stations the
        /// worse (make_case says so). For a crossover or a 180 deg return, Normal;
        /// else try it, and ArcLength if make_case refuses it.
        Normal,
    };

    /// The radial equilibrium's terms in the meridional gradient of Vm along oblique
    /// stations (Options::meridional_gradient).
    enum class MeridionalGradient
    {
        /// On when the initial grid has a station crossed under
        /// Options::warn_crossing_cos (0.9): a radial or bent channel, oblique
        /// edges, a hub cone. Off otherwise: an axial channel's results unchanged,
        /// bit for bit, including what the terms would change there (Rotor 37's
        /// total pressure ratio +0.3 %, doc/design/meridional-gradient.md, 4.2).
        /// A run that diverges with the terms is run again without them, from the
        /// same initial state: the result is the second run's, warned
        /// (Result::warnings).
        Auto,
        /// Always, a divergence returned as it is. The terms can make a blade row
        /// with close stations diverge (doc/design/meridional-gradient.md, 6).
        On,
        Off,  ///< never: the stations taken as normal to the stream lines
    };

    struct Options
    {
        size_t n_streams{11};       ///< stream lines from hub to shroud (>= 3)
        /// Indicative number of computing stations from inlet to outlet. The closer
        /// the stations compared with the span, the smaller the relaxation they need
        /// and the more iterations: see local_relaxation, Result::station_spacing.
        size_t n_stations{61};
        size_t max_geom{2000};      ///< maximal number of stream lines relocations
        /// Stream lines relocation relaxation at each station from its aspect ratio
        /// (span over spacing) and meridional Mach number, the optimum of
        /// Wilkinson's stability analysis (GridInfo::RF_local, station_relaxation):
        /// it keeps the solver stable as the stations get closer, its iterations
        /// growing as the aspect ratio squared. When false, relax_factor at every station, which
        /// diverges once the stations are too close for it.
        bool local_relaxation{true};
        /// Its constant (GridInfo::RF_B), > 0; by default the curvature method's
        /// (default_relax_constant(curvature, curvature_blend): 9.6 with the default
        /// curvature). At most max_relax_constant(curvature, curvature_blend), the
        /// method's stability limit (Wilkinson's 96 / (5 |k_min|): 19.2 for
        /// DoubleDifferentiation, 15.36 for the default Blended, 4.8 for ThreePoint):
        /// a constant set for one method is refused with a less stable one.
        std::optional<double> relax_constant;
        /// Its meridional Mach number squared limit (GridInfo::RF_Mm2_max), in [0, 1[.
        /// Not used when not compressible.
        double relax_mach2_max{0.6};
        double relax_factor{0.05};  ///< relaxation at every station, when not local_relaxation
        double tol_rel_pos{1e-5};   ///< convergence on stream lines positions, relative to the span
        bool compressible{true};
        /// Stream lines' curvature (GridInfo::curvature). Blended by default:
        /// DoubleDifferentiation leaves waves on the stream lines downstream of a
        /// leading edge (NASA Rotor 37), which Blended damps; ThreePoint damps them
        /// most, for about 4 times the iterations.
        CurvatureMethod curvature{CurvatureMethod::Blended};
        /// The share of ThreePoint in Blended (GridInfo::curvature_blend), in [0, 1].
        /// 0.2 divides the waves of NASA Rotor 37 by 3 (31 stations) to 8 (81) for
        /// about a tenth more iterations than DoubleDifferentiation; 0.5 by 5 to 11,
        /// for nearly twice the iterations.
        double curvature_blend{0.2};
        /// The flow must cross the computing stations: cos(phi + gamma), the
        /// meridional velocity's component normal to the station, at least this on
        /// the initial grid (0.3: stations at most 72.5 deg off the normal to the
        /// stream lines), else make_case refuses the case, naming the station (a
        /// hard one: the inlet, a row's edge, the outlet; or the two hard stations a
        /// station in between lies between) and the point's (z, r). Below it the mass flow and
        /// the stream lines' relocation are ill-conditioned: a radial diffuser no
        /// longer converges in 2000 iterations at 0.37 at 61 stations, with or
        /// without meridional_gradient.
        double min_crossing_cos{0.3};
        /// Under this cos(phi + gamma) on the initial grid, MeridionalGradient::Auto
        /// takes the meridional gradient's terms. Without them, a warning under it
        /// on the solution's grid (Result::warnings): Vm r about 5 % off there on a
        /// radial diffuser.
        double warn_crossing_cos{0.9};
        /// How the stations are spread along the walls (StationSpacing): by z by
        /// default when z increases along both walls, whether the inlet and outlet
        /// stations are given or not, else by the walls' arc lengths. Normal for a
        /// bend whose walls have different lengths.
        StationSpacing station_spacing{StationSpacing::Auto};
        /// The radial equilibrium's terms in the meridional gradient of Vm along
        /// oblique stations (SolverCase::use_meridional_grad,
        /// compute_meridional_gradients; doc/design/meridional-gradient.md). Without
        /// them the stations are taken as normal to the stream lines: negligible in
        /// an axial channel, Vm changing little along the stream lines, wrong where
        /// Vm falls as 1 / r: on a radial diffuser, Vm r off by 4.9 % at
        /// cos(phi + gamma) = 0.894 and by 9.4 % at 0.707 (0.04 % and 0.10 % with
        /// them, at 21 stations). Auto by default: on only for a channel whose
        /// initial grid is crossed under warn_crossing_cos, an axial channel's
        /// results the same as without them, bit for bit; a run diverging with them
        /// run again without (MeridionalGradient::Auto). Result::solver_case
        /// .use_meridional_grad says whether the result has them.
        MeridionalGradient meridional_gradient{MeridionalGradient::Auto};
        /// With the meridional gradient's terms, a warning under this
        /// cos(phi + gamma) on the solution's grid (Result::warnings): the
        /// iterations slow down (a radial diffuser at 0.45 takes 512 iterations at
        /// 61 stations against 52 at 0.89) and stop converging towards 0.37, the
        /// flow staying right where the run converges (Vm r within 0.2 % on that
        /// diffuser at 0.45).
        double warn_crossing_cos_with_gradient{0.5};
        /// The incidence of each blade row fades after its leading edge as an
        /// incidence blending of a blade models plugin has it (blademodels.h,
        /// incidence_weight), the passage 2 pi / blade_count wide: its name
        /// (yams::blade_models::incidence_names), or "default" for the plugins'
        /// default one. Empty, the default: the flow takes the metal angle at the
        /// first station after the leading edge, all the incidence turned there
        /// whatever the stations' spacing.
        std::string incidence_blending{};
    };

    using yams::default_relax_constant;
    using yams::max_relax_constant;

    /**
     * The channel, its blade rows and conditions.
     *
     * The hub and the shroud are (z, r) curves from the inlet (the start of their
     * parameter) to the outlet, the shroud on the left of the hub going downstream
     * (above it in an axial channel, at smaller z in the radial part of a centrifugal
     * impeller). The blade rows are given in order from the inlet to the outlet.
     *
     * When z increases along both walls, the stations are placed by z
     * (Options::station_spacing, Auto), as the API always did: inlet and outlet of
     * constant z at the walls' common z range unless given, stations in between
     * spread along z. Otherwise (a radial channel, z constant or decreasing along the
     * walls), or with StationSpacing::ArcLength, they are placed along the walls' arc
     * lengths: inlet and outlet by default between the walls' ends, stations in
     * between spread along the mean arc length of the walls; a row edge without a
     * trace or feet (z_le, z_te) is then the station of constant z, which each wall
     * must reach once. ArcLength puts the feet of a station in between at the same
     * fraction of each wall's arc length between the hard stations around it: in a
     * bend whose walls have different lengths (a crossover's 180 deg), the feet drift
     * apart until the station lies along the flow, and make_case refuses it. With
     * StationSpacing::Normal, the stations in between cross both walls at the same
     * angle (the radii of a bend of concentric walls), a hard station's lean fading
     * over three of its chords; the hard stations are the same as ArcLength's. At a
     * sharp corner or a bend tight against the width, Normal's stations fan out of
     * the inner corner and can do worse than ArcLength's.
     *
     * Oblique stations: the radial equilibrium along a station that is not normal to
     * the stream lines takes the meridional gradient of Vm, from the stream tubes'
     * areas, and the blade force's meridional component (Options::
     * meridional_gradient, doc/design/meridional-gradient.md): on a radial diffuser,
     * Vm r within 0.1 % along stations at cos(phi + gamma) = 0.707, the error going
     * as the stations' spacing. They are taken by default (MeridionalGradient::Auto)
     * when the initial grid has a station crossed under Options::warn_crossing_cos,
     * not in an axial channel. The iterations slow down on very oblique stations:
     * solve warns under Options::warn_crossing_cos_with_gradient (Result::warnings),
     * make_case refuses under Options::min_crossing_cos.
     */
    struct Problem
    {
        Curve2d hub;      ///< (z, r) curve
        Curve2d shroud;   ///< (z, r) curve
        std::vector<BladeRow> rows;
        Inlet inlet;
        Gas gas;
        Options options;
        // last: a positional aggregate initialisation of the fields before still compiles
        std::optional<Station> inlet_station;   ///< the inlet station (by default, see above)
        std::optional<Station> outlet_station;  ///< the outlet station (by default, see above)
    };

    enum class Status
    {
        Converged,     ///< stream lines positions within tol_rel_pos
        NotConverged,  ///< max_geom reached
        Cancelled,     ///< stopped by the progress callback before converging (a stop asked at the iteration that converges leaves it Converged)
        Diverged,      ///< non finite values in the solution, or stream lines that could no longer be relocated (Result::divergence)
        /// stream lines positions within tol_rel_pos, but Vm held at the sonic
        /// limit at some points (Result::sonic_points), or stations that do not
        /// carry the mass flow (Result::mass_flow_error): the mass flow is beyond
        /// the choke of the channel, the solution is not a valid flow. With sonic
        /// points, before FlowReversal: a choked run may have points at the Vm
        /// floor too (Result::floor_points), and more mass flow, FlowReversal's
        /// remedy, would only choke it more (Turbo Blade Forge's ko_impeller_1 from
        /// 115 m/s). A mass flow error alone comes after FlowReversal: at a loose
        /// tol_rel_pos it can be the stations' mass flows not settled yet.
        Choked,
        /// stream lines positions within tol_rel_pos, no point at the sonic limit,
        /// but the radial equilibrium gives no positive Vm at some points
        /// (Result::floor_points, where: Result::warnings): stream tubes stagnate
        /// or would flow back (blades far off their inlet flow, too much work for
        /// the mass flow, or a stream tube of less effective total enthalpy than
        /// the others, H - int (Vu / r) d(r Vu): a row's work spread from hub to
        /// shroud carried without mixing, in a duct whose meridional kinetic energy
        /// falls below that spread:
        /// doc/design/radial-channel.md, 7), the solution is not a valid flow
        FlowReversal,
    };

    inline const char *to_string(Status status)
    {
        switch (status)
        {
        case Status::Converged: return "converged";
        case Status::NotConverged: return "not converged";
        case Status::Cancelled: return "cancelled";
        case Status::Diverged: return "diverged";
        case Status::Choked: return "choked";
        case Status::FlowReversal: return "flow reversal";
        }
        return "unknown";
    }

    /// Computing stations of a blade row edges
    struct RowStations
    {
        size_t i_le{};
        size_t i_te{};
    };

    /// A run of stations with points at the Vm floor in one place of the channel
    /// (Result::floor_regions): a blade row, its edges included, or the duct between
    /// two of its hard stations (inlet, row edges, outlet).
    struct FloorRegion
    {
        size_t i_first{};  ///< its first station
        size_t i_last{};   ///< its last station
        size_t j_first{};  ///< its lowest stream line with a floor point (0 at the hub)
        size_t j_last{};   ///< its highest (n_streams - 1 at the shroud)
        size_t points{};   ///< its points at the floor
        std::array<double, 2> first{};  ///< (z, r) of its first floor point, by station then stream line
        std::array<double, 2> last{};   ///< (z, r) of its last
        /// the box of all its floor points, (z, r) at its lower corner and at its
        /// upper one: the zone to show (first and last do not bound it)
        std::array<double, 2> box_min{};
        std::array<double, 2> box_max{};
        /// its blade row (an index in Problem::rows and Result::rows), none in a duct
        std::optional<size_t> row;
        /// its place in words: "in blade row R", or "between the trailing edge of
        /// blade row R and the outlet station" (the hard stations around it)
        std::string place;
        /// The share of a station's area 2 pi int r dl where Vm is below
        /// low_vm_fraction (half) of its area averaged Vm, Vm and r linear between the
        /// stream lines, the largest over its stations (low_vm_area_share): in
        /// [0, 1], the size of the slow zone, converged with the stream lines from
        /// the default 11 (within about 0.023 from 11 to 31 stream lines, about
        /// +0.01 from 41 to 61 stations). It counts the whole station, the floor
        /// points' zone and any other slow part. On Turbo Blade Forge's
        /// ko_impeller_1 at 100 m/s: 0.45 in its bend, 0.16 at its outlet.
        double low_vm_area_share{};
        /// Across its first station, by the trapezoidal rule: the mass averaged
        /// Vm^2 / 2, J/kg, and in a duct the spread of the effective total enthalpy
        /// H - int (Vu / r) d(r Vu) from the hub, J/kg. Without curvature nor losses
        /// d(Vm^2 / 2) = dH - (Vu / r) d(r Vu) across a station: a spread over the
        /// mean Vm^2 / 2 is a stream tube's lack of energy, a row's work spread
        /// carried without the spanwise mixing the solver has not, that makes its
        /// Vm^2 < 0 (doc/design/radial-channel.md, 7). None in a blade row, where
        /// the blade force enters the balance.
        double mean_kinetic{};
        std::optional<double> effective_spread;
    };

    struct Result
    {
        Status status{Status::NotConverged};
        /// The iterations of the run whose result this is: after a run again
        /// without the meridional gradient's terms (MeridionalGradient::Auto), the
        /// second run's only (the first's are in Result::warnings).
        size_t iterations{};
        /// Smallest spacing of a station on the initial grid, relative to the span
        /// there: the geometric mean of its distances to the stations before and
        /// after it, the smallest along the stream lines (station_curvature_spacing;
        /// on evenly spread stations, their distance; the smallest distance between
        /// two stations too unless the finest block has a single interval, the
        /// geometric mean being then larger). With a fixed relaxation
        /// (relax_factor 0.05), below about 0.04 to 0.05 the stream lines oscillate
        /// and the solver does not converge (an annulus rotor converges at 0.05 with
        /// 21 and 31 stations, not with 41, never at 0.04 or below); with
        /// local_relaxation it converges, in a number of iterations growing as its
        /// inverse squared.
        double station_spacing{};
        /// why, when the stream lines could no longer be relocated. After
        /// Status::Diverged, solver_case's grid positions are those of the last
        /// complete iteration (restored), but its fields (Vm, Ps, Ts, q...) are those
        /// of the iteration that failed, possibly not finite.
        std::string divergence;
        /// Grid points where the solver holds Vm at the sonic limit (meridional
        /// Mach number 1): Status::Choked when the run converges with any.
        size_t sonic_points{};
        /// Grid points where the radial equilibrium gives no positive Vm, the
        /// integration holding it at its floor in a step (GridInfo::vm_floor; the
        /// final Vm there is small but positive): Status::FlowReversal when the
        /// run converges with any and no sonic point. Where they are:
        /// floor_regions (and Result::warnings, from the same computation); each
        /// one: solver_case.gi->vm_floor[i * n_streams + j].
        size_t floor_points{};
        /// The runs of stations with floor points, in the order of the stations
        /// (FloorRegion), whatever the status; empty without floor points. Their
        /// points sum to floor_points.
        std::vector<FloorRegion> floor_regions;
        /// The largest relative difference between a station's mass flow and the
        /// inlet's (solver_case.inlet.Mf): above 1e-3 (ten times the solver's
        /// tolerance), a run that converged is Status::Choked, the stations do not
        /// carry the mass flow (one given beyond what the channel passes), and no
        /// point at the floor (else FlowReversal)
        double mass_flow_error{};
        std::vector<double> residual_max;   ///< per iteration, relative to the span
        std::vector<double> residual_mean;
        std::vector<RowStations> rows;
        SolverCase<double> solver_case;     ///< solved case: solver_case.gi->g(i, j), i station, j stream line
        /// The metal angle of each blade row, k(m, l) as BladeRow::metal_angle (rad, m
        /// in [0, 1] from leading to trailing edge, l in [0, 1] from hub to shroud):
        /// the given one, or for a designed row (BladeRow::design) the one that makes
        /// the design's flow with the row's slip (design_to_direct), to give back as
        /// the metal_angle of a row without design. Empty for a designed row whose
        /// run did not converge.
        std::vector<std::function<double(double m, double l)>> metal_angles;
        /// What makes a result less accurate without making it wrong, one sentence
        /// each, to show as they are; empty for none. The status does not change.
        /// - stations crossed under Options::warn_crossing_cos without the meridional
        ///   gradient's terms (Vm off), under warn_crossing_cos_with_gradient with
        ///   them (slow iterations): how many points, the least value and where;
        /// - what a row's slip model says of the solved flow at its trailing
        ///   edge (yams_slip_model::warning: its sentence, or when it differs
        ///   along the span the first stream line's that has one, and on how
        ///   many), for a run without a field that is not a number;
        /// - a slip model with Slip::centrifugal_only on a row whose r1 / r2 is
        ///   over centrifugal_ratio_limit: no slip there;
        /// - what a row's loss model says of the solved flow through the row
        ///   (yams_loss_model::warning, as the slip model's), and a loss model
        ///   that has no answer for the solved flow (not a number: the
        ///   coefficient stays where the iterations left it), for a run without
        ///   a field that is not a number;
        /// - the same of the model of a row without blades
        ///   (yams_vaneless_model::warning);
        /// - a run diverged with the meridional gradient's terms in
        ///   MeridionalGradient::Auto, run again without them (this result);
        /// - points at the Vm floor (Result::floor_points), whatever the status:
        ///   where they are, by runs of stations in one place of the channel (in
        ///   a blade row, or between two of its hard stations), with their
        ///   stream lines, their (z, r), and across the first station of the run
        ///   its mean Vm^2 / 2 and, outside the blade rows, the spread of the
        ///   effective total enthalpy H - int (Vu / r) d(r Vu): the first four of
        ///   Result::floor_regions, in words (floor_warning).
        std::vector<std::string> warnings;
        /// The loss coefficient of each blade row on each stream line
        /// (loss_coefficients[row][stream line], Loss' definition) as the last
        /// iteration took it; empty for a row without loss (BladeRow::loss).
        std::vector<std::vector<double>> loss_coefficients;
        /// What each row without blades (BladeRow::vaneless) leaves of the
        /// angular momentum on each stream line (swirl_left[row][stream line],
        /// Loss::swirl's definition) as the last iteration took it; empty for a
        /// blade row, and for a span without a model or a given Loss::swirl.
        std::vector<std::vector<double>> swirl_left;
    };

    /// Progress callback (iteration, residual max, residual mean); return false to
    /// cancel, in either run. The iteration counts on through a run again without
    /// the meridional gradient's terms (MeridionalGradient::Auto): the second run's
    /// first is the first run's last plus one, so a progress bar does not go back,
    /// and can go past Options::max_geom (each run has max_geom iterations at most).
    /// To show the second run as such, give solve a Rerun callback too: it says when
    /// the second run starts, and from which iteration (RerunInfo).
    using Progress = std::function<bool(size_t, double, double)>;

    /// Why and from where MeridionalGradient::Auto runs a problem again without the
    /// meridional gradient's terms (Rerun).
    struct RerunInfo
    {
        /// iterations of the first run, the number of Progress calls before the
        /// second run: the second run's own iteration is Progress's minus this one
        size_t first_iterations{};
        /// the first run's status: always Diverged (a rerun follows a divergence
        /// only), kept to say why should another cause come
        Status first_status{Status::Diverged};
        /// why the first run diverged, as Result::divergence says it, or
        /// "values not finite"
        std::string divergence;
        size_t max_iterations{}; ///< the second run's Options::max_geom
    };

    /// Called once, just before MeridionalGradient::Auto runs a problem again
    /// without the meridional gradient's terms, after the first run's last Progress
    /// call and before the second run's first one, from the same thread; never
    /// called otherwise (On, Off, or Auto without a divergence). A progress bar
    /// starts over from there: value Progress's iteration - first_iterations, out of
    /// max_iterations, with a label such as "run again without the meridional
    /// gradient's terms". Cancel the second run with Progress. An exception thrown
    /// by the callback goes up to solve's caller, without the second run.
    using Rerun = std::function<void(const RerunInfo &)>;

    namespace detail
    {
        using Vec2 = std::array<double, 2>;

        inline double cross(const Vec2 &a, const Vec2 &b) { return a[0] * b[1] - a[1] * b[0]; }
        inline Vec2 minus(const Vec2 &a, const Vec2 &b) { return {a[0] - b[0], a[1] - b[1]}; }

        /// How a wall is followed from the inlet to the outlet.
        enum class WallCoord
        {
            /// By z, z increasing along the wall: the channels the API took before
            /// the stations by their feet, whose grids are kept as they were
            Z,
            /// By the arc length from the wall's start: any channel, axial, mixed or
            /// radial, z constant or decreasing along the walls
            ArcLength,
        };

        /// Whether z increases along a (z, r) curve (checked at 64 intervals).
        inline bool z_increasing(const Curve2d &crv)
        {
            auto [u1, u2] = crv.bounds();
            const size_t n_check = 64;
            double z_prev = crv(u1)[0];
            for (size_t k = 1; k <= n_check; k++)
            {
                const double z_k = crv(u1 + (u2 - u1) * k / n_check)[0];
                if (!(z_k > z_prev))
                    return false;
                z_prev = z_k;
            }
            return true;
        }

        /**
         * @brief A wall of the channel (the hub or the shroud): a (z, r) curve from the
         * inlet (the start of its parameter) to the outlet, followed by a coordinate c,
         * z or its arc length (WallCoord).
         *
         * The side of a point: positive on the left of the wall going downstream (above
         * a wall of increasing z), the side of the shroud for the hub.
         */
        class Wall
        {
            const Curve2d &crv_;
            const char *name_;
            WallCoord mode_;
            double u1_{}, u2_{}, z1_{}, z2_{};
            // samples of the curve: parameters, arc lengths (by their chords), points
            std::vector<double> u_, s_;
            std::vector<Vec2> p_;

            Vec2 eval(double u) const
            {
                auto p = crv_(u);
                return {p[0], p[1]};
            }
            /// The parameter of the point of the curve nearest to p, and whether it
            /// is past one of its ends (the nearest point is the end, p beyond it).
            std::pair<double, int> project(const Vec2 &p) const
            {
                const auto nearest = std::ranges::min_element(
                    p_, {}, [&p](const Vec2 &q) { return (q[0] - p[0]) * (q[0] - p[0]) + (q[1] - p[1]) * (q[1] - p[1]); });
                const size_t k_min = static_cast<size_t>(nearest - p_.begin());
                double a = u_[k_min > 0 ? k_min - 1 : 0], b = u_[std::min(k_min + 1, u_.size() - 1)];
                auto dist2 = [&](double u)
                {
                    const auto q = eval(u);
                    return (q[0] - p[0]) * (q[0] - p[0]) + (q[1] - p[1]) * (q[1] - p[1]);
                };
                // golden section on the distance about the nearest sample
                const double g = 0.5 * (std::sqrt(5.) - 1.);
                double c = b - g * (b - a), d = a + g * (b - a), fc = dist2(c), fd = dist2(d);
                for (int it = 0; it < 80 && (b - a) > 1e-15 * (u2_ - u1_); it++)
                {
                    if (fc < fd)
                    {
                        b = d;
                        d = c;
                        fd = fc;
                        c = b - g * (b - a);
                        fc = dist2(c);
                    }
                    else
                    {
                        a = c;
                        c = d;
                        fc = fd;
                        d = a + g * (b - a);
                        fd = dist2(d);
                    }
                }
                const double u = 0.5 * (a + b);
                const int end = u <= u1_ + 1e-12 * (u2_ - u1_) ? -1 : u >= u2_ - 1e-12 * (u2_ - u1_) ? 1 : 0;
                return {u, end};
            }
            /// The unit tangent of the curve at u, downstream.
            Vec2 tangent(double u) const
            {
                auto d = crv_(u, 1);
                const double n = std::hypot(d[0], d[1]);
                if (!(n > 0.))
                {
                    // a stationary point: the chord over a small interval
                    const double h = 1e-6 * (u2_ - u1_);
                    const auto a = eval(std::max(u1_, u - h)), b = eval(std::min(u2_, u + h));
                    const double l = std::hypot(b[0] - a[0], b[1] - a[1]);
                    return {(b[0] - a[0]) / l, (b[1] - a[1]) / l};
                }
                return {d[0] / n, d[1] / n};
            }
            double s_of_u(double u) const
            {
                if (u <= u_.front())
                    return 0.;
                if (u >= u_.back())
                    return s_.back();
                const size_t k = std::upper_bound(u_.begin(), u_.end(), u) - u_.begin();
                const double w = (u - u_[k - 1]) / (u_[k] - u_[k - 1]);
                return s_[k - 1] + w * (s_[k] - s_[k - 1]);
            }
            double u_of_s(double s) const
            {
                if (s <= 0.)
                    return u1_;
                if (s >= s_.back())
                    return u2_;
                const size_t k = std::upper_bound(s_.begin(), s_.end(), s) - s_.begin();
                const double w = (s - s_[k - 1]) / (s_[k] - s_[k - 1]);
                return u_[k - 1] + w * (u_[k] - u_[k - 1]);
            }
            /// The parameter of the point at axial position z, z increasing.
            double u_of_z(double z) const
            {
                double a = u1_, b = u2_;
                for (int it = 0; it < 200 && (b - a) > 1e-14 * (u2_ - u1_); it++)
                {
                    double c = 0.5 * (a + b);
                    (crv_(c)[0] < z ? a : b) = c;
                }
                return 0.5 * (a + b);
            }

        public:
            static constexpr size_t n_samples = 1024;

            /// @throw std::invalid_argument for WallCoord::Z if z does not increase
            /// along the curve, for WallCoord::ArcLength if the curve stops (a point
            /// where it does not move)
            Wall(const Curve2d &crv, const char *name, WallCoord mode = WallCoord::Z)
                : crv_{crv}, name_{name}, mode_{mode}
            {
                auto [u1, u2] = crv.bounds();
                u1_ = u1;
                u2_ = u2;
                if (mode == WallCoord::Z && !z_increasing(crv))
                    throw std::invalid_argument(std::string("yams: the ") + name + " z must increase along the curve (axial or mixed flow channel)");
                z1_ = crv(u1)[0];
                z2_ = crv(u2)[0];
                u_.resize(n_samples + 1);
                s_.resize(n_samples + 1);
                p_.resize(n_samples + 1);
                for (size_t k = 0; k <= n_samples; k++)
                {
                    u_[k] = k == n_samples ? u2 : u1 + (u2 - u1) * k / n_samples;
                    p_[k] = eval(u_[k]);
                    s_[k] = k == 0 ? 0. : s_[k - 1] + std::hypot(p_[k][0] - p_[k - 1][0], p_[k][1] - p_[k - 1][1]);
                    if (k > 0 && !(s_[k] > s_[k - 1]))
                        throw std::invalid_argument(std::string("yams: the ") + name + " curve stops along its parameter (a point where it does not move)");
                }
            }
            WallCoord mode() const { return mode_; }
            const char *name() const { return name_; }
            double z_begin() const { return z1_; }
            double z_end() const { return z2_; }
            /// The arc length of the wall (by its chords).
            double length() const { return s_.back(); }
            /// The coordinate of the wall's start and end.
            double c_begin() const { return mode_ == WallCoord::Z ? z1_ : 0.; }
            double c_end() const { return mode_ == WallCoord::Z ? z2_ : s_.back(); }

            /// The point of the wall at axial position z, z increasing along it.
            /// @throw std::invalid_argument if z is outside the wall
            Vec2 at(double z) const
            {
                if (!(z >= z1_ && z <= z2_))
                    throw std::invalid_argument(std::string("yams: z = ") + std::to_string(z) + " is outside the " + name_);
                return eval(u_of_z(z));
            }
            /// The radius of the wall at z, at its nearest end's for a z outside it
            /// (z increasing along the wall).
            double r(double z) const { return at(std::clamp(z, z1_, z2_))[1]; }

            /// The point of the wall at coordinate c. For WallCoord::Z, z is c itself.
            /// @throw std::invalid_argument if c is outside the wall
            Vec2 point(double c) const
            {
                if (mode_ == WallCoord::Z)
                    return {c, at(c)[1]};
                if (!(c >= -1e-12 * s_.back() && c <= s_.back() * (1. + 1e-12)))
                    throw std::invalid_argument(std::string("yams: a station's foot is outside the ") + name_);
                return eval(u_of_s(c));
            }
            /// The coordinate of the point of normalised parameter t in [0, 1].
            /// @throw std::invalid_argument if t is outside [0, 1]
            double c_of_param(double t) const
            {
                if (!(t >= 0. && t <= 1.))
                    throw std::invalid_argument(std::string("yams: a station's foot on the ") + name_ + " is not in [0, 1]");
                const double u = t == 1. ? u2_ : u1_ + t * (u2_ - u1_);
                return mode_ == WallCoord::Z ? crv_(u)[0] : s_of_u(u);
            }
            /// The coordinate of the point of the wall nearest to p.
            double c_of_point(const Vec2 &p) const
            {
                if (mode_ == WallCoord::Z)
                    return std::clamp(p[0], z1_, z2_);
                return s_of_u(project(p).first);
            }
            /// The coordinate of the wall where it reaches z.
            /// @throw std::invalid_argument if the wall does not reach z, or reaches it
            /// more than once (a z the wall comes back to)
            double c_of_z(double z) const
            {
                if (mode_ == WallCoord::Z)
                {
                    if (!(z >= z1_ && z <= z2_))
                        throw std::invalid_argument(std::string("yams: z = ") + std::to_string(z) + " is outside the " + name_);
                    return z;
                }
                // the places the wall reaches z: a sample exactly at z, or an interval
                // whose ends are on either side of it
                std::optional<size_t> k_touch, k_cross;
                size_t contacts = 0;
                for (size_t k = 0; k < p_.size(); k++)
                {
                    if (p_[k][0] == z)
                    {
                        contacts++;
                        k_touch = k;
                    }
                    if (k > 0)
                    {
                        const double a = p_[k - 1][0] - z, b = p_[k][0] - z;
                        if ((a < 0. && b > 0.) || (a > 0. && b < 0.))
                        {
                            contacts++;
                            k_cross = k;
                        }
                    }
                }
                if (contacts > 1)
                    throw std::invalid_argument(std::string("yams: the ") + name_ + " reaches z = " + std::to_string(z) +
                                                " more than once: give the station by its feet or its trace");
                if (k_touch)
                    return s_[*k_touch];
                if (!k_cross)
                    throw std::invalid_argument(std::string("yams: z = ") + std::to_string(z) + " is outside the " + name_);
                double a = u_[*k_cross - 1], b = u_[*k_cross];
                const bool up = p_[*k_cross][0] > p_[*k_cross - 1][0];
                for (int it = 0; it < 200 && (b - a) > 1e-15 * (u2_ - u1_); it++)
                {
                    const double c = 0.5 * (a + b);
                    ((crv_(c)[0] < z) == up ? a : b) = c;
                }
                return s_of_u(0.5 * (a + b));
            }
            /// Signed distance of p to the wall, positive on its left (downstream); past
            /// its ends, to the line of the end's tangent. For WallCoord::Z, r - r(z)
            /// (the radius of the nearest end beyond them).
            double side(const Vec2 &p) const
            {
                if (mode_ == WallCoord::Z)
                    return p[1] - r(p[0]);
                const auto [u, end] = project(p);
                const auto f = eval(u);
                return cross(tangent(u), minus(p, f));
            }
            /// The wall's polyline (its samples, from its start).
            const std::vector<Vec2> &polyline() const { return p_; }
        };

        /// A computing station: its ends on the hub and the shroud at coordinates
        /// c_hub and c_shroud (Wall), its points (span fractions t_k = k / (n - 1))
        /// the chord's between them plus dev[k], the station's departure from its
        /// chord (none for a straight station).
        struct StationShape
        {
            double c_hub{};
            double c_shroud{};
            std::vector<Vec2> dev;
        };

        inline StationShape straight_station(double c_hub, double c_shroud, size_t n)
        {
            return {c_hub, c_shroud, std::vector<Vec2>(n, Vec2{0., 0.})};
        }

        /// The station of constant z.
        inline StationShape constant_z(const Wall &hub, const Wall &shroud, double z, size_t n)
        {
            return straight_station(hub.c_of_z(z), shroud.c_of_z(z), n);
        }

        /// The point where the segment a -> b leaves a region: inside(a), not inside(b).
        template <typename Inside>
        inline Vec2 crossing(Vec2 a, Vec2 b, const Inside &inside)
        {
            for (int it = 0; it < 60; it++)
            {
                const Vec2 c{0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])};
                (inside(c) ? a : b) = c;
            }
            return {0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])};
        }

        /// The station of a curve across the channel (an edge trace): the part of the
        /// curve between the hub and the shroud, sampled at n points evenly spread
        /// along its length from the hub. A curve going beyond a wall is cut there; one
        /// stopping short of a wall (a tip gap) is prolonged along its end's tangent,
        /// by its own length at most.
        /// @throw std::invalid_argument if the curve does not cross the channel
        inline StationShape trace_station(const Curve2d &trace, const Wall &hub, const Wall &shroud, size_t n)
        {
            auto [u1, u2] = trace.bounds();
            const size_t n_trace = 400;
            std::vector<Vec2> pts(n_trace + 1);
            double length = 0.;
            for (size_t k = 0; k <= n_trace; k++)
            {
                auto p = trace(u1 + (u2 - u1) * k / n_trace);
                pts[k] = {p[0], p[1]};
                if (k > 0)
                    length += std::hypot(pts[k][0] - pts[k - 1][0], pts[k][1] - pts[k - 1][1]);
            }
            if (!(length > 0.))
                throw std::invalid_argument("yams: an edge trace has no length");
            // From the hub to the shroud: by its ends' positions across the channel,
            // from their sides of the walls (not their radii: the walls' radii differ
            // from one end's z to the other's, and a radial channel has none across)
            auto across = [&](const Vec2 &p)
            {
                const double d_hub = hub.side(p), d_shroud = -shroud.side(p);
                return d_hub / (d_hub + d_shroud);
            };
            if (across(pts.front()) > across(pts.back()))
                std::reverse(pts.begin(), pts.end());

            // Prolonged at both ends, then cut at the walls
            auto prolonged = [length](const Vec2 &end, const Vec2 &before) -> Vec2
            {
                const double d = std::hypot(end[0] - before[0], end[1] - before[1]);
                if (!(d > 0.))
                    return end;
                return {end[0] + (end[0] - before[0]) * length / d, end[1] + (end[1] - before[1]) * length / d};
            };
            std::vector<Vec2> q;
            q.reserve(pts.size() + 2);
            q.push_back(prolonged(pts.front(), pts[1]));
            q.insert(q.end(), pts.begin(), pts.end());
            q.push_back(prolonged(pts.back(), pts[n_trace - 1]));
            auto above_hub = [&](const Vec2 &p) { return hub.side(p) > 0.; };
            auto below_shroud = [&](const Vec2 &p) { return shroud.side(p) < 0.; };
            const size_t mid = q.size() / 2;
            if (!(above_hub(q[mid]) && below_shroud(q[mid])))
                throw std::invalid_argument("yams: an edge trace must cross the channel from the hub to the shroud");
            size_t k_hub = mid, k_shroud = mid;
            while (k_hub > 0 && above_hub(q[k_hub - 1]))
                k_hub--;
            while (k_shroud + 1 < q.size() && below_shroud(q[k_shroud + 1]))
                k_shroud++;
            if (k_hub == 0 || k_shroud + 1 == q.size())
                throw std::invalid_argument("yams: an edge trace does not reach the hub or the shroud");
            std::vector<Vec2> cut;
            cut.reserve(k_shroud - k_hub + 3);
            cut.push_back(crossing(q[k_hub], q[k_hub - 1], above_hub));
            cut.insert(cut.end(), q.begin() + k_hub, q.begin() + k_shroud + 1);
            cut.push_back(crossing(q[k_shroud], q[k_shroud + 1], below_shroud));

            // Evenly spread along the length
            const size_t n_cut = cut.size() - 1;
            std::vector<double> len(n_cut + 1, 0.);
            for (size_t k = 1; k <= n_cut; k++)
                len[k] = len[k - 1] + std::hypot(cut[k][0] - cut[k - 1][0], cut[k][1] - cut[k - 1][1]);
            if (!(len[n_cut] > 0.))
                throw std::invalid_argument("yams: an edge trace has no length between the hub and the shroud");
            std::vector<Vec2> e(n);
            size_t k = 0;
            for (size_t j = 0; j < n; j++)
            {
                const double s = len[n_cut] * j / (n - 1);
                while (k + 1 < n_cut && len[k + 1] < s)
                    k++;
                const double dl = len[k + 1] - len[k];
                const double w = dl > 0. ? std::clamp((s - len[k]) / dl, 0., 1.) : 0.;
                e[j] = {cut[k][0] + w * (cut[k + 1][0] - cut[k][0]), cut[k][1] + w * (cut[k + 1][1] - cut[k][1])};
            }
            // The ends on the walls, along them: the walls' points nearest to the
            // cuts (for WallCoord::Z, the cuts' z)
            if (hub.mode() == WallCoord::ArcLength)
            {
                e.front() = hub.point(hub.c_of_point(e.front()));
                e.back() = shroud.point(shroud.c_of_point(e.back()));
            }
            StationShape st{hub.c_of_point(e.front()), shroud.c_of_point(e.back()), std::vector<Vec2>(n)};
            for (size_t j = 0; j < n; j++)
            {
                const double t = double(j) / (n - 1);
                for (int c = 0; c < 2; c++)
                    st.dev[j][c] = e[j][c] - (e.front()[c] + t * (e.back()[c] - e.front()[c]));
            }
            return st;
        }

        /// An edge trace's ends are on the walls' ends within this fraction of the
        /// distance between the walls' ends (5e-7 m on Turbo Blade Forge's
        /// centrifugal template: a trace from a numerical intersection is there).
        inline constexpr double end_station_tolerance = 1e-4;

        /// The station of an edge trace lying on the walls' starts (at_end false: the
        /// inlet) or ends (at_end true: the outlet): both its ends there, within
        /// end_station_tolerance of the distance between them, its points sampled evenly along its length
        /// from the hub. None if its ends are elsewhere.
        inline std::optional<StationShape> end_station(const Curve2d &trace, const Wall &hub, const Wall &shroud, bool at_end,
                                                       size_t n)
        {
            const double c_hub = at_end ? hub.c_end() : hub.c_begin(), c_shroud = at_end ? shroud.c_end() : shroud.c_begin();
            const Vec2 h = hub.point(c_hub), sh = shroud.point(c_shroud);
            const double tol = end_station_tolerance * std::hypot(sh[0] - h[0], sh[1] - h[1]);
            auto [u1, u2] = trace.bounds();
            const auto a = trace(u1), b = trace(u2);
            auto is_near = [tol](const auto &p, const Vec2 &q) { return std::hypot(p[0] - q[0], p[1] - q[1]) <= tol; };
            const bool forward = is_near(a, h) && is_near(b, sh), backward = is_near(b, h) && is_near(a, sh);
            if (!forward && !backward)
                return std::nullopt;
            // the trace from the hub, its length
            const size_t n_trace = 400;
            std::vector<Vec2> pts(n_trace + 1);
            std::vector<double> len(n_trace + 1, 0.);
            for (size_t k = 0; k <= n_trace; k++)
            {
                const double u = forward ? u1 + (u2 - u1) * k / n_trace : u2 - (u2 - u1) * k / n_trace;
                const auto p = trace(u);
                pts[k] = {p[0], p[1]};
                if (k > 0)
                    len[k] = len[k - 1] + std::hypot(pts[k][0] - pts[k - 1][0], pts[k][1] - pts[k - 1][1]);
            }
            pts.front() = h;
            pts.back() = sh;
            StationShape st{c_hub, c_shroud, std::vector<Vec2>(n)};
            size_t k = 0;
            for (size_t j = 0; j < n; j++)
            {
                const double s = len[n_trace] * j / (n - 1), t = double(j) / (n - 1);
                while (k + 1 < n_trace && len[k + 1] < s)
                    k++;
                const double dl = len[k + 1] - len[k];
                const double w = dl > 0. ? std::clamp((s - len[k]) / dl, 0., 1.) : 0.;
                for (int c = 0; c < 2; c++)
                    st.dev[j][c] = pts[k][c] + w * (pts[k + 1][c] - pts[k][c]) - (h[c] + t * (sh[c] - h[c]));
            }
            return st;
        }

        /// The station a fraction s of the way from a to b.
        inline StationShape blend(const StationShape &a, const StationShape &b, double s)
        {
            StationShape st{(1 - s) * a.c_hub + s * b.c_hub, (1 - s) * a.c_shroud + s * b.c_shroud, a.dev};
            for (size_t j = 0; j < st.dev.size(); j++)
                for (int c = 0; c < 2; c++)
                    st.dev[j][c] = (1 - s) * a.dev[j][c] + s * b.dev[j][c];
            return st;
        }

        /// StationSpacing::Normal: how far a hard station's lean reaches the stations
        /// in between, in its chord's lengths along the mean coordinate.
        inline constexpr double normal_fade_widths = 3.;

        /// The feet of a station across the channel, by their coordinates (Wall).
        struct Feet
        {
            double c_hub{};
            double c_shroud{};
        };

        /// Pairs of feet across the channel whose chords cross the hub and the shroud
        /// at the same angle (normal to the bisector of the walls' tangents: in a bend
        /// of concentric walls, the radii), held as the offset d = c_shroud - c_hub
        /// along the mean coordinate m = (c_hub + c_shroud) / 2 (StationSpacing::
        /// Normal). Walls followed by their arc lengths.
        ///
        /// Around a sharp corner of a wall, or a bend tight against the channel's width
        /// (an inner radius small against it), the walls' tangents no longer face each
        /// other: no pairs there, and the stations fan out of the inner corner, each
        /// wall advancing by min_advance at least. The flow can then cross them worse
        /// than ArcLength's, the more stations the worse: fans(m) says where.
        class FootPairing
        {
            std::vector<double> m_, d_;
            std::vector<std::array<double, 2>> fans_; // intervals of m

        public:
            /// The least advance of a wall's foot, relative to the mean coordinate's.
            static constexpr double min_advance = 0.25;
            /// The walls go the same way where their tangents are within 70 deg (cos):
            /// pairs are sought there only.
            static constexpr double same_way_cos = 0.35;
            /// A stretch of the mean coordinate without pairs, relative to the channel's
            /// mean length, beyond which it is a fan.
            static constexpr double fan_gap = 0.01;

            FootPairing(const Wall &hub, const Wall &shroud)
            {
                // the walls' samples, their arc lengths and unit tangents
                struct Samples
                {
                    std::vector<Vec2> p, t;
                    std::vector<double> c;
                };
                auto samples = [](const Wall &w)
                {
                    Samples s{w.polyline(), {}, {}};
                    const size_t n = s.p.size();
                    s.c.assign(n, 0.);
                    s.t.resize(n);
                    for (size_t k = 1; k < n; k++)
                        s.c[k] = s.c[k - 1] + std::hypot(s.p[k][0] - s.p[k - 1][0], s.p[k][1] - s.p[k - 1][1]);
                    for (size_t k = 0; k < n; k++)
                    {
                        const auto d = minus(s.p[std::min(k + 1, n - 1)], s.p[k > 0 ? k - 1 : 0]);
                        const double l = std::hypot(d[0], d[1]);
                        s.t[k] = {d[0] / l, d[1] / l};
                    }
                    return s;
                };
                const auto h = samples(hub), s = samples(shroud);
                // The other wall's foot of a point p of tangent tp: where the chord's
                // projection on the tangents' sum changes sign, the walls going the same
                // way, the shortest chord. sign: 1 for a point of the hub (the
                // projection grows along the shroud), -1 for the shroud.
                auto foot = [](const Vec2 &p, const Vec2 &tp, const Samples &o, double sign) -> std::optional<double>
                {
                    std::optional<double> c;
                    double best = std::numeric_limits<double>::infinity();
                    auto g = [&](size_t l)
                    {
                        const auto ch = minus(o.p[l], p);
                        return sign * (ch[0] * (tp[0] + o.t[l][0]) + ch[1] * (tp[1] + o.t[l][1]));
                    };
                    auto same_way = [&](size_t l) { return tp[0] * o.t[l][0] + tp[1] * o.t[l][1] > same_way_cos; };
                    double g0 = g(0);
                    for (size_t l = 1; l < o.p.size(); l++)
                    {
                        const double g1 = g(l);
                        if (same_way(l - 1) && same_way(l) && g0 < 0. && g1 >= 0.)
                        {
                            const double w = -g0 / (g1 - g0);
                            const Vec2 q{std::lerp(o.p[l - 1][0], o.p[l][0], w), std::lerp(o.p[l - 1][1], o.p[l][1], w)};
                            const double len = std::hypot(q[0] - p[0], q[1] - p[1]);
                            if (len < best)
                            {
                                best = len;
                                c = std::lerp(o.c[l - 1], o.c[l], w);
                            }
                        }
                        g0 = g1;
                    }
                    return c;
                };
                std::vector<Feet> pairs;
                for (size_t k = 0; k < h.p.size(); k++)
                    if (const auto c = foot(h.p[k], h.t[k], s, 1.))
                        pairs.push_back({h.c[k], *c});
                for (size_t l = 0; l < s.p.size(); l++)
                    if (const auto c = foot(s.p[l], s.t[l], h, -1.))
                        pairs.push_back({*c, s.c[l]});
                std::ranges::sort(pairs, {}, [](const Feet &f) { return f.c_hub + f.c_shroud; });
                // the feet going downstream along both walls only
                Feet last{-std::numeric_limits<double>::infinity(), -std::numeric_limits<double>::infinity()};
                for (const auto &f : pairs)
                    if (f.c_hub > last.c_hub && f.c_shroud > last.c_shroud)
                    {
                        m_.push_back(0.5 * (f.c_hub + f.c_shroud));
                        d_.push_back(f.c_shroud - f.c_hub);
                        last = f;
                    }
                if (m_.empty())
                    throw std::invalid_argument("yams: no stations crossing the hub and the shroud at the same angle "
                                                "(StationSpacing::Normal): the walls do not face each other");
                // Each wall advancing by min_advance of the mean coordinate's advance
                // at least: at a sharp corner of a wall, the stations would fan out of
                // the corner, their feet there gathered on one point. The fans: where
                // that holds them, or where there are no pairs.
                const double slope = 2. * (1. - min_advance), gap = fan_gap * 0.5 * (hub.length() + shroud.length());
                for (size_t k = 1; k < m_.size(); k++)
                {
                    const double dm = m_[k] - m_[k - 1], held = std::clamp(d_[k], d_[k - 1] - slope * dm, d_[k - 1] + slope * dm);
                    if (held != d_[k] || dm > gap)
                    {
                        if (!fans_.empty() && fans_.back()[1] >= m_[k - 1])
                            fans_.back()[1] = m_[k];
                        else
                            fans_.push_back({m_[k - 1], m_[k]});
                    }
                    d_[k] = held;
                }
            }
            /// The offset c_shroud - c_hub of the pair of mean coordinate m, the nearest
            /// pair's beyond them.
            double offset(double m) const
            {
                if (m <= m_.front())
                    return d_.front();
                if (m >= m_.back())
                    return d_.back();
                const size_t k = std::ranges::upper_bound(m_, m) - m_.begin();
                return std::lerp(d_[k - 1], d_[k], (m - m_[k - 1]) / (m_[k] - m_[k - 1]));
            }
            /// Whether a station of mean coordinate m is in a fan (a sharp corner, a
            /// tight bend), or next to one: within the fan's length of it.
            bool fans(double m) const
            {
                return std::ranges::any_of(fans_, [m](const auto &f) { const double l = f[1] - f[0]; return m >= f[0] - l && m <= f[1] + l; });
            }
        };

        /// The points of a station on the channel.
        inline std::vector<Vec2> station_points(const Wall &hub, const Wall &shroud, const StationShape &st)
        {
            const Vec2 h = hub.point(st.c_hub), s = shroud.point(st.c_shroud);
            if (hub.mode() == WallCoord::Z && !(s[1] > h[1]))
                throw std::invalid_argument(
                    "yams: a station's foot on the shroud is not above its foot on the hub, the walls followed by z "
                    "(Options::station_spacing Auto or Z): the shroud must be above the hub; where a wall turns radial, "
                    "a foot given by its parameter moves fast in r there: put the station on the walls' ends exactly, "
                    "or take StationSpacing::ArcLength");
            const size_t n = st.dev.size();
            std::vector<Vec2> pts(n);
            for (size_t j = 0; j < n; j++)
            {
                const double t = double(j) / (n - 1);
                for (int c = 0; c < 2; c++)
                    pts[j][c] = h[c] + t * (s[c] - h[c]) + st.dev[j][c];
            }
            return pts;
        }

        /// Whether the segments [a, b] and [c, d] cross (touching counts).
        inline bool segments_cross(const Vec2 &a, const Vec2 &b, const Vec2 &c, const Vec2 &d)
        {
            const double d1 = cross(minus(b, a), minus(c, a)), d2 = cross(minus(b, a), minus(d, a));
            const double d3 = cross(minus(d, c), minus(a, c)), d4 = cross(minus(d, c), minus(b, c));
            if (d1 == 0. && d2 == 0.)
            {
                // on one line: they cross where their intervals along it overlap
                const Vec2 u = minus(b, a);
                auto t = [&](const Vec2 &p) { return u[0] * (p[0] - a[0]) + u[1] * (p[1] - a[1]); };
                const double tc = t(c), td = t(d), uu = u[0] * u[0] + u[1] * u[1];
                return std::max(tc, td) >= 0. && std::min(tc, td) <= uu;
            }
            return ((d1 <= 0. && d2 >= 0.) || (d1 >= 0. && d2 <= 0.)) && ((d3 <= 0. && d4 >= 0.) || (d3 >= 0. && d4 <= 0.));
        }

        /// Whether two stations' polylines cross, their ends on the walls left out
        /// (they are compared along the walls).
        inline bool stations_cross(const std::vector<Vec2> &a, const std::vector<Vec2> &b)
        {
            for (size_t k = 0; k + 1 < a.size(); k++)
                for (size_t l = 0; l + 1 < b.size(); l++)
                {
                    // the segments at the walls: from their second point
                    if ((k == 0 && l == 0) || (k + 2 == a.size() && l + 2 == b.size()))
                        continue;
                    if (segments_cross(a[k], a[k + 1], b[l], b[l + 1]))
                        return true;
                }
            return false;
        }

        /// The hub and the shroud must face each other, the shroud on the left of the
        /// hub going downstream and the hub on the right of the shroud.
        /// @throw std::invalid_argument otherwise
        inline void check_orientation(const Wall &hub, const Wall &shroud)
        {
            for (double t : {0., 0.25, 0.5, 0.75, 1.})
            {
                const auto ph = hub.point(hub.c_begin() + t * (hub.c_end() - hub.c_begin()));
                const auto ps = shroud.point(shroud.c_begin() + t * (shroud.c_end() - shroud.c_begin()));
                if (!(hub.side(ps) > 0. && shroud.side(ph) < 0.))
                    throw std::invalid_argument("yams: the hub and the shroud must go the same way, from the inlet to the "
                                                "outlet, the shroud on the left of the hub going downstream (above it in "
                                                "an axial channel)");
            }
        }

        /// Station counts per block between the hard coordinates, at least 2 intervals each.
        inline std::vector<size_t> block_intervals(const std::vector<double> &c_hard, size_t n_stations)
        {
            const size_t n_blocks = c_hard.size() - 1;
            const double length = c_hard.back() - c_hard.front();
            size_t n_intervals = std::max(n_stations, 2 * n_blocks + 1) - 1;
            std::vector<size_t> counts(n_blocks);
            for (size_t b = 0; b < n_blocks; b++)
                counts[b] = std::max<size_t>(2, std::lround(n_intervals * (c_hard[b + 1] - c_hard[b]) / length));
            return counts;
        }
    }

    /**
     * @brief Build the solver case of a problem.
     *
     * @param rows_stations if not null, receives the stations of each row edges
     * @throw std::invalid_argument for an inconsistent problem (rows order, z outside the channel...)
     */
    inline SolverCase<double> make_case(const Problem &pb, std::vector<RowStations> *rows_stations = nullptr)
    {
        const auto &opt = pb.options;
        if (opt.n_streams < 3)
            throw std::invalid_argument("yams: at least 3 stream lines are needed");
        if (!(opt.curvature_blend >= 0. && opt.curvature_blend <= 1.))
            throw std::invalid_argument("yams: curvature_blend must be between 0 and 1");
        const double relax_max = max_relax_constant(opt.curvature, opt.curvature_blend);
        const double relax_constant = opt.relax_constant.value_or(default_relax_constant(opt.curvature, opt.curvature_blend));
        if (opt.local_relaxation &&
            (!(relax_constant > 0.) || !(opt.relax_mach2_max >= 0. && opt.relax_mach2_max < 1.)))
            throw std::invalid_argument("yams: the local relaxation needs relax_constant > 0 and 0 <= relax_mach2_max < 1");
        if (opt.local_relaxation && relax_constant > relax_max)
            throw std::invalid_argument("yams: relax_constant " + std::to_string(relax_constant) +
                                        " is above the stability limit of the curvature method, " +
                                        std::to_string(relax_max) +
                                        " (leave it unset for the method's default)");

        const size_t nj = opt.n_streams;
        // The stations' shapes are held on more points than there are stream lines
        // (about a hundred intervals): the grid points are every n_sub-th of them.
        const size_t n_sub = (100 + nj - 2) / (nj - 1);
        const size_t n_shape = (nj - 1) * n_sub + 1;
        // The walls followed by z, as the API always did, for a channel of z
        // increasing along both walls (StationSpacing::Auto, whether its inlet and
        // outlet are given or not); else by their arc lengths.
        const bool z_up = detail::z_increasing(pb.hub) && detail::z_increasing(pb.shroud);
        if (opt.station_spacing == StationSpacing::Z && !z_up)
            throw std::invalid_argument("yams: stations spread by z (StationSpacing::Z) need z increasing along both walls");
        const bool by_z = (opt.station_spacing == StationSpacing::Auto || opt.station_spacing == StationSpacing::Z) && z_up;
        const auto coord = by_z ? detail::WallCoord::Z : detail::WallCoord::ArcLength;
        const detail::Wall hub{pb.hub, "hub", coord}, shroud{pb.shroud, "shroud", coord};
        if (!by_z)
            detail::check_orientation(hub, shroud);

        // A station given by its feet, or by its shape
        auto station = [&](const Station &st)
        {
            return st.shape ? detail::trace_station(*st.shape, hub, shroud, n_shape)
                            : detail::straight_station(hub.c_of_param(st.hub), shroud.c_of_param(st.shroud), n_shape);
        };
        // Hard stations: inlet, rows edges, outlet. The inlet and the outlet by
        // default: of constant z at the walls' common z range (by z), else between
        // the walls' ends.
        auto c_in = [&](const detail::Wall &w) { return by_z ? std::max(hub.z_begin(), shroud.z_begin()) : w.c_begin(); };
        auto c_out = [&](const detail::Wall &w) { return by_z ? std::min(hub.z_end(), shroud.z_end()) : w.c_end(); };
        std::vector<detail::StationShape> hard{
            pb.inlet_station ? station(*pb.inlet_station) : detail::straight_station(c_in(hub), c_in(shroud), n_shape)};
        // A row's edge: its trace's station, the inlet's or the outlet's when the
        // trace lies on the walls' starts or ends (a single impeller whose trailing
        // edge is the end of the channel), else the station of constant z. The
        // errors name the row and the edge.
        // which edges lie on the walls' starts (-1) or ends (1); the outlet merged
        // with such an edge
        std::vector<int> edge_on_end;
        bool outlet_on_edge = false;
        auto edge_station = [&](const BladeRow &row, bool te) -> detail::StationShape
        {
            const auto &trace = te ? row.te_trace : row.le_trace;
            const auto &feet = te ? row.te : row.le;
            const std::string what = "yams: blade row " + row.name + "'s " + (te ? "trailing" : "leading") + " edge: ";
            if (trace && feet)
                throw std::invalid_argument(what + "given both by its trace and by its feet (BladeRow::" + (te ? "te" : "le") + "), give one");
            try
            {
                if (feet && !feet->shape)
                {
                    // on the walls' ends (starts): as a trace there
                    if (feet->hub == feet->shroud && (feet->hub == 0. || feet->hub == 1.))
                        edge_on_end.back() = feet->hub == 1. ? 1 : -1;
                    return station(*feet);
                }
                // a trace, or feet given by a shape: the same
                const auto *curve = feet ? &*feet->shape : trace ? &*trace : nullptr;
                if (!curve)
                    return detail::constant_z(hub, shroud, te ? row.z_te : row.z_le, n_shape);
                for (bool at_end : {false, true})
                    if (auto st = detail::end_station(*curve, hub, shroud, at_end, n_shape))
                    {
                        edge_on_end.back() = at_end ? 1 : -1;
                        return *st;
                    }
                return detail::trace_station(*curve, hub, shroud, n_shape);
            }
            catch (const std::invalid_argument &e)
            {
                const std::string m = e.what();
                throw std::invalid_argument(what + (m.starts_with("yams: ") ? m.substr(6) : m));
            }
        };
        // the index in hard of each row's edges (2 r: leading, 2 r + 1: trailing)
        std::vector<size_t> edge_hard;
        for (const auto &row : pb.rows)
        {
            if (row.design)
            {
                if (bool(row.design->work_coefficient) == bool(row.design->beta_out))
                    throw std::invalid_argument("yams: blade row " + row.name + "'s design takes one of work_coefficient and beta_out");
                if (row.design->work_coefficient && row.rpm == 0.)
                    throw std::invalid_argument("yams: blade row " + row.name + " does not rotate: no work coefficient, give its design's beta_out");
            }
            else if (!row.metal_angle && !row.vaneless)
                throw std::invalid_argument("yams: blade row " + row.name + " has no metal angle");
            if (row.vaneless && (row.design || row.slip || row.rpm != 0.))
                throw std::invalid_argument("yams: row " + row.name + " is without blades (vaneless): no design, no slip, no rotation speed there");
            if (row.vaneless && row.loss && row.loss->swirl && !row.loss->coefficient)
                throw std::invalid_argument("yams: row " + row.name + "'s loss: the angular momentum left (swirl) is given with the loss coefficient (0 for none), not with a model");
            if (!row.vaneless && row.loss && row.loss->swirl)
                throw std::invalid_argument("yams: blade row " + row.name + "'s loss: the angular momentum left (swirl) is for a row without blades (vaneless)");
            for (bool te : {false, true})
            {
                edge_hard.push_back(hard.size());
                edge_on_end.push_back(0);
                hard.push_back(edge_station(row, te));
            }
        }
        hard.push_back(pb.outlet_station ? station(*pb.outlet_station) : detail::straight_station(c_out(hub), c_out(shroud), n_shape));
        // The first leading edge on the walls' starts, the last trailing edge on
        // their ends: one station with the inlet (the outlet), the edge's shape, in
        // place of the default one, or of the one given if its feet are the same
        // (within 1e-9 of the walls' lengths)
        if (!pb.rows.empty())
        {
            const double tol_hub = 1e-9 * (hub.c_end() - hub.c_begin()), tol_shroud = 1e-9 * (shroud.c_end() - shroud.c_begin());
            auto same_feet = [&](const detail::StationShape &a, const detail::StationShape &b)
            { return std::abs(a.c_hub - b.c_hub) <= tol_hub && std::abs(a.c_shroud - b.c_shroud) <= tol_shroud; };
            if (edge_on_end.back() == 1)
            {
                if (pb.outlet_station && !same_feet(hard[hard.size() - 2], hard.back()))
                    throw std::invalid_argument("yams: the trailing edge of blade row " + pb.rows.back().name +
                                                " lies on the end of the channel, the outlet station given elsewhere: "
                                                "give no outlet station (the edge's is the outlet), or extend the channel past the edge");
                hard.pop_back();
                outlet_on_edge = true;
            }
            // a leading edge on the inlet: refused, the leading edge's station takes
            // its rothalpy and r Vu from the station upstream (i1 - 1, out of the
            // grid at the inlet: eq_massflow_blade_direct; curvature_solver refuses
            // i1 = 0)
            if (edge_on_end.front() == -1)
                throw std::invalid_argument("yams: the leading edge of blade row " + pb.rows.front().name +
                                            " lies on the start of the channel: extend the channel upstream of it");
        }
        // an edge on the wrong end of the channel
        for (size_t e = 0; e < edge_on_end.size(); e++)
            if ((edge_on_end[e] == 1 && e + 1 != edge_on_end.size()) || (edge_on_end[e] == -1 && e != 0))
                throw std::invalid_argument("yams: the " + std::string(e % 2 ? "trailing" : "leading") + " edge of blade row " +
                                            pb.rows[e / 2].name + " lies on the " + (edge_on_end[e] == 1 ? "end" : "start") +
                                            " of the channel: only the last trailing edge can be on its end");
        // In order along the hub, the shroud and in between
        std::vector<std::vector<detail::Vec2>> hard_pts;
        for (const auto &st : hard)
            hard_pts.push_back(detail::station_points(hub, shroud, st));
        // Inside the channel at every point of their shapes: a default inlet or
        // outlet between the walls' ends crosses a wall when the walls do not start
        // (end) facing each other.
        if (!by_z)
            for (size_t k = 0; k < hard.size(); k++)
                for (size_t d = 1; d + 1 < n_shape; d++)
                    if (!(hub.side(hard_pts[k][d]) > 0. && shroud.side(hard_pts[k][d]) < 0.))
                    {
                        const bool by_default = (k == 0 && !pb.inlet_station) || (k + 1 == hard.size() && !pb.outlet_station);
                        throw std::invalid_argument(
                            k == 0 ? (by_default ? "yams: the default inlet station, between the walls' starts, leaves the channel: give the inlet station by its feet"
                                                 : "yams: the inlet station leaves the channel between the hub and the shroud")
                            : k + 1 == hard.size() ? (by_default ? "yams: the default outlet station, between the walls' ends, leaves the channel: give the outlet station by its feet"
                                                                 : "yams: the outlet station leaves the channel between the hub and the shroud")
                                                   : "yams: a blade row edge's station leaves the channel between the hub and the shroud");
                    }
        // The hard stations in order, the pair out of order named, with the remedy
        // when it is the inlet or the outlet
        auto hard_name = [&](size_t k) -> std::string
        {
            for (size_t e = 0; e < edge_hard.size(); e++)
                if (edge_hard[e] == k)
                    return "the " + std::string(e % 2 ? "trailing" : "leading") + " edge of blade row " + pb.rows[e / 2].name;
            return k == 0 ? "the inlet station" : "the outlet station";
        };
        auto order_error = [&](size_t k)
        {
            std::string m = "yams: " + hard_name(k - 1) + " is not upstream of " + hard_name(k) +
                            " (blade rows inside the channel, in order from the inlet to the outlet, with their leading edge "
                            "before their trailing edge and no overlap)";
            if (k + 1 == hard.size() && !outlet_on_edge && !pb.rows.empty() && edge_hard.back() == k - 1)
                m += ": a trailing edge at the end of the channel must lie on it (its trace's ends on the walls' ends, or "
                     "its feet {1, 1}), else extend the channel downstream of it";
            else if (k == 1 && !pb.rows.empty() && edge_hard.front() == 1)
                m += ": extend the channel upstream of the leading edge";
            return std::invalid_argument(m);
        };
        for (size_t k = 1; k < hard.size(); k++)
        {
            if (by_z)
            {
                // z increasing at every point of the stations
                for (size_t d = 0; d < n_shape; d++)
                    if (!(hard_pts[k][d][0] > hard_pts[k - 1][d][0]))
                        throw order_error(k);
            }
            else if (!(hard[k].c_hub > hard[k - 1].c_hub && hard[k].c_shroud > hard[k - 1].c_shroud) ||
                     detail::stations_cross(hard_pts[k - 1], hard_pts[k]))
                // their feet downstream along each wall, the stations not crossing
                throw order_error(k);
        }

        // Stations, counted per block along the mean of the hub and shroud
        // coordinates (z, or the arc lengths)
        std::vector<double> c_mean;
        for (const auto &st : hard)
            c_mean.push_back(0.5 * (st.c_hub + st.c_shroud));
        auto counts = detail::block_intervals(c_mean, opt.n_stations);
        // StationSpacing::Normal: the stations in between crossing both walls at the
        // same angle, the pairing corrected to meet the block's hard stations, each
        // correction fading over normal_fade_widths of its station's chord
        std::optional<detail::FootPairing> pairing;
        if (opt.station_spacing == StationSpacing::Normal)
            pairing.emplace(hub, shroud);
        std::vector<std::vector<detail::Vec2>> pts{hard_pts.front()};
        std::vector<size_t> i_hard{0};
        std::vector<double> m_station{c_mean.front()}; // each station's mean coordinate
        for (size_t b = 0; b < counts.size(); b++)
        {
            const auto &a = hard[b], &z = hard[b + 1];
            const double ma = 0.5 * (a.c_hub + a.c_shroud), mb = 0.5 * (z.c_hub + z.c_shroud);
            const double ea = pairing ? a.c_shroud - a.c_hub - pairing->offset(ma) : 0.;
            const double eb = pairing ? z.c_shroud - z.c_hub - pairing->offset(mb) : 0.;
            auto chord = [](const std::vector<detail::Vec2> &p) { return std::hypot(p.back()[0] - p.front()[0], p.back()[1] - p.front()[1]); };
            const double la = std::min(mb - ma, detail::normal_fade_widths * chord(hard_pts[b])),
                         lb = std::min(mb - ma, detail::normal_fade_widths * chord(hard_pts[b + 1]));
            double h_prev = a.c_hub, s_prev = a.c_shroud;
            // the last station of a block is the hard one itself: recomputing it can
            // land one ulp past it, i.e. outside the channel at the outlet
            for (size_t k = 1; k < counts[b]; k++)
            {
                const double f = double(k) / counts[b];
                auto st = detail::blend(a, z, f);
                if (pairing)
                {
                    const double m = ma + f * (mb - ma);
                    const double wa = std::max(0., 1. - (m - ma) / la), wb = std::max(0., 1. - (mb - m) / lb);
                    const double d = pairing->offset(m) + wa * ea + wb * eb;
                    st.c_hub = m - 0.5 * d;
                    st.c_shroud = m + 0.5 * d;
                    if (!(st.c_hub > h_prev && st.c_shroud > s_prev && z.c_hub > st.c_hub && z.c_shroud > st.c_shroud))
                        throw std::invalid_argument(
                            "yams: the stations crossing both walls at the same angle (StationSpacing::Normal) go back along a "
                            "wall between " + hard_name(b) + " and " + hard_name(b + 1) +
                            ": a hard station there leans far from them; take StationSpacing::ArcLength, or more stations");
                    h_prev = st.c_hub;
                    s_prev = st.c_shroud;
                }
                pts.push_back(detail::station_points(hub, shroud, st));
                m_station.push_back(0.5 * (st.c_hub + st.c_shroud));
            }
            pts.push_back(hard_pts[b + 1]);
            m_station.push_back(c_mean[b + 1]);
            i_hard.push_back(pts.size() - 1);
        }
        const size_t ni = pts.size();

        // A station refused (its flow crossing, a point out of the channel): which,
        // a hard one or the two hard ones around it, and why
        struct StationFault
        {
            std::string what, why;
        };
        auto station_fault = [&](size_t i, bool leaves) -> StationFault
        {
            const size_t k = std::ranges::lower_bound(i_hard, i) - i_hard.begin();
            if (i_hard[k] == i)
            {
                const bool end = k == 0 || k + 1 == i_hard.size();
                return {std::format("station {}, {}", i, hard_name(k)),
                        end ? (leaves ? "the station leaning too much for the shape of the walls" : "the station lies along the flow: give it crossing the channel")
                            : (leaves ? "a row edge leaning too much for the shape of the walls" : "a row edge lying along the flow")};
            }
            const std::string what = std::format("station {}, between {} and {}", i, hard_name(k - 1), hard_name(k));
            if (pairing && pairing->fans(m_station[i]))
                return {what, "a station in between fanning out of a sharp corner of a wall, or of a bend tight against the "
                              "channel's width (an inner radius small against it), where no feet cross both walls at the same "
                              "angle (StationSpacing::Normal; more stations make it worse): round the wall, or take "
                              "StationSpacing::ArcLength"};
            if (pairing)
                return {what, "a station in between, leaning as the hard stations around it: a row edge lying along the flow, "
                              "a sharp corner or a tight bend of a wall nearby (round it, or take StationSpacing::ArcLength), "
                              "or too few stations"};
            if (by_z)
                return {what, leaves ? "a station in between, leaning as the hard stations around it: a row edge leaning too much for the shape of the walls"
                                     : "a station in between, leaning as the hard stations around it: a row edge lying along the flow, or too few stations"};
            return {what, "a station in between, its feet at the same fraction of each wall's arc length: they drift apart where "
                          "the walls' lengths differ (a bend), take StationSpacing::Normal; or it leans as a row edge next to it"};
        };

        // Grid: the stations, stream lines evenly spread along them from hub to shroud.
        // A leaning station's chord can cross a wall that is not straight: refused.
        MeridionalGrid<double> g(ni, nj);
        for (size_t i = 0; i < ni; i++)
        {
            for (size_t j = 0; j < nj; j++)
            {
                const auto &p = pts[i][j * n_sub];
                // (an edge on the walls' ends is the channel's end itself: its points
                // can lie on a wall's prolongation)
                const bool end_edge = i + 1 == ni && outlet_on_edge;
                if (j > 0 && j + 1 < nj && !end_edge && !(hub.side(p) > 0. && shroud.side(p) < 0.))
                {
                    const auto [what, why] = station_fault(i, true);
                    throw std::invalid_argument(std::format("yams: {}, leaves the channel between the hub and the shroud at stream line {}, "
                                                            "(z, r) = ({:.6g}, {:.6g}): {}",
                                                            what, j, p[0], p[1], why));
                }
                g(i, j).x = p[0];
                g(i, j).y = p[1];
            }
        }

        // Blade rows
        std::vector<BladeInfo<double>> blades;
        std::vector<RowStations> stations;
        for (size_t r = 0; r < pb.rows.size(); r++)
        {
            const auto &row = pb.rows[r];
            BladeInfo<double> b;
            b.name = row.name;
            b.i1 = static_cast<int>(i_hard[edge_hard[2 * r]]);
            b.i2 = static_cast<int>(i_hard[edge_hard[2 * r + 1]]);
            b.is = (b.i1 + b.i2) / 2;
            b.omg = row.rpm * std::numbers::pi / 30.;
            b.z_ = row.blade_count;
            effective_blade_count(row); // splitter_length checked, whatever the slip
            if (!opt.incidence_blending.empty() && row.blade_count > 0 && !row.vaneless)
            {
                b.incidence_blending = blade_models::incidence(opt.incidence_blending == "default" ? std::string() : opt.incidence_blending).weight;
                b.incidence_pitch = 2. * std::numbers::pi / double(row.blade_count);
            }
            if (row.vaneless)
            {
                b.mode = MeridionalBladeMode::VANELESS;
                b.z_ = 0;
            }
            else if (!row.design)
            {
                b.mode = MeridionalBladeMode::DIRECT;
                b.k = row.metal_angle;
            }
            else if (row.design->work_coefficient)
            {
                b.mode = MeridionalBladeMode::DESIGN_PSI;
                b.psi = row.design->work_coefficient;
            }
            else
            {
                b.mode = MeridionalBladeMode::DESIGN_BETA_OUT;
                b.beta_out = row.design->beta_out;
            }
            if (row.slip)
            {
                // (the blade count a model needs, here and not at the end of a run)
                if (!(row.slip->trailing_edge_thickness >= 0.))
                    throw std::invalid_argument("yams: blade row " + row.name + "'s trailing edge thickness is negative");
                if (!row.slip->factor && !(effective_blade_count(row) >= 1.))
                    throw std::invalid_argument("yams: blade row " + row.name + "'s slip model needs its blade count");
                // (yams' own linear distribution has no function)
                const auto distribution = blade_models::slip_distribution(row.slip->distribution);
                if (distribution.weight && row.blade_count + row.splitter_count > 0)
                {
                    b.slip_distribution = distribution.weight;
                    b.slip_pitch = 2. * std::numbers::pi / double(row.blade_count + row.splitter_count);
                }
                if (row.slip->factor)
                {
                    if (!std::ranges::all_of(std::views::iota(0, 21), [&f = row.slip->factor](int d)
                                             { const double sigma = f(d / 20.); return sigma >= 0. && sigma <= 1.; }))
                        throw std::invalid_argument("yams: blade row " + row.name + "'s slip factor is not in [0, 1]");
                    b.slip = row.slip->factor;
                }
                else
                {
                    // (throws without such a model: no plugin, or an unknown name)
                    const auto model = blade_models::slip(row.slip->model);
                    // one radius ratio for the row, from its edges' radii on the grid
                    // (detail::edge_radius), as design_to_direct and solve take it
                    const double r1 = detail::edge_radius(g, size_t(b.i1)), r2 = detail::edge_radius(g, size_t(b.i2));
                    const bool centrifugal = r1 > 0. && r1 < r2;
                    const bool of_impellers = model.flags & YAMS_SLIP_CENTRIFUGAL;
                    // with centrifugal_only, the model only on a clearly centrifugal row
                    const bool applies = row.slip->centrifugal_only ? r1 > 0. && r1 <= centrifugal_ratio_limit * r2 : centrifugal || !of_impellers;
                    if ((model.flags & YAMS_SLIP_TURNING) && row.design && b.slip_distribution)
                        throw std::invalid_argument(
                            "yams: blade row " + row.name + " is designed with the slip model '" + model.name +
                            "', which takes the slope of the metal angle at the trailing edge: give Slip::distribution \"linear\" (with the "
                            "slip set in near the trailing edge that slope is the design's own and the slip factor has no single "
                            "solution), or another model");
                    if ((model.flags & YAMS_SLIP_ROTOR) && row.rpm == 0.)
                        throw std::invalid_argument("yams: blade row " + row.name + " does not rotate: the slip model '" + model.name + "' is one of rotors");
                    if (!centrifugal && !row.slip->centrifugal_only && of_impellers)
                        throw std::invalid_argument("yams: blade row " + row.name +
                                                    " is not centrifugal (r1 = " + std::to_string(r1) + ", r2 = " + std::to_string(r2) +
                                                    "): the slip model '" + model.name + "' is one of centrifugal impellers, give the slip factor "
                                                    "instead, or Slip::centrifugal_only for no slip there");
                    // not clearly centrifugal with centrifugal_only: no slip (solve warns)
                    // (a designed row has no metal angle yet: design_to_direct sets its
                    // slip factor from the angle it finds)
                    if (applies && row.design)
                        b.design_slip = [model, base = detail::slip_input(row, r1, r2), name = row.name](double l, double phi2, double k2, double dk_dm,
                                                                                                          double sin_gamma, double r)
                        {
                            auto in = base;
                            in.l = l;
                            in.phi2 = phi2;
                            in.k2 = k2;
                            in.dk_dm = dk_dm;
                            in.sin_gamma = sin_gamma;
                            in.r2 = r;
                            return detail::slip_sigma(model, in, name);
                        };
                    if (applies && !row.design)
                    {
                        const auto base = detail::slip_input(row, r1, r2);
                        if (model.flags & (YAMS_SLIP_FLOW | YAMS_SLIP_TURNING))
                            b.slip_flow = [model, base, name = row.name](double l, double phi2, double k2, double dk_dm, double sin_gamma, double r)
                            {
                                auto in = base;
                                in.l = l;
                                in.phi2 = phi2;
                                in.k2 = k2;
                                in.dk_dm = dk_dm;
                                in.sin_gamma = sin_gamma;
                                in.r2 = r;
                                return detail::slip_sigma(model, in, name);
                            };
                        else
                            b.slip = [k = row.metal_angle, model, base, name = row.name](double l)
                            {
                                auto in = base;
                                in.l = l;
                                in.k2 = k(1., l);
                                return detail::slip_sigma(model, in, name);
                            };
                    }
                }
            }
            if (row.loss)
            {
                const auto &loss = *row.loss;
                for (const auto &[what, value] : {std::pair{"tip clearance", loss.tip_clearance}, {"roughness", loss.roughness},
                                                  {"leading edge thickness", loss.leading_edge_thickness},
                                                  {"trailing edge thickness", loss.trailing_edge_thickness}, {"largest thickness", loss.max_thickness},
                                                  {"position of the largest camber", loss.max_camber_position}, {"shape factor", loss.shape_factor},
                                                  {"viscosity", loss.viscosity}})
                    if (!(value >= 0.) || !std::isfinite(value))
                        throw std::invalid_argument(std::string("yams: blade row ") + row.name + "'s loss: its " + what + " is negative or not a number");
                if (loss.throat_position && !loss.throat_width)
                    throw std::invalid_argument("yams: blade row " + row.name + "'s loss: a throat's position without its width");
                if (loss.throat_width && !std::ranges::all_of(std::views::iota(0, 21), [&f = loss.throat_width](int d)
                                                              { const double o = f(d / 20.); return o > 0. && std::isfinite(o); }))
                    throw std::invalid_argument("yams: blade row " + row.name + "'s loss: its throat width is not positive");
                if (loss.throat_position && !std::ranges::all_of(std::views::iota(0, 21), [&f = loss.throat_position](int d)
                                                                 { const double x = f(d / 20.); return x >= 0. && x <= 1.; }))
                    throw std::invalid_argument("yams: blade row " + row.name + "'s loss: its throat's position is outside [0, 1]");
                if (loss.coefficient)
                {
                    if (!std::ranges::all_of(std::views::iota(0, 21), [&f = loss.coefficient](int d)
                                             { const double w = f(d / 20.); return w >= 0. && std::isfinite(w); }))
                        throw std::invalid_argument("yams: blade row " + row.name + "'s loss coefficient is negative or not a number");
                    b.loss = loss.coefficient;
                    if (loss.swirl)
                    {
                        if (!std::ranges::all_of(std::views::iota(0, 21), [&f = loss.swirl](int d)
                                                 { const double w = f(d / 20.); return w >= 0. && w <= 1.; }))
                            throw std::invalid_argument("yams: row " + row.name + "'s loss: the angular momentum left (swirl) is outside [0, 1]");
                        b.swirl = loss.swirl;
                    }
                }
                else if (row.vaneless)
                {
                    // (throws without such a model: no plugin, or an unknown name)
                    const auto model = blade_models::vaneless(loss.model);
                    b.vaneless_model = model.span;
                    b.loss_mean_line = model.flags & YAMS_LOSS_MEAN_LINE;
                    b.loss_base.roughness = loss.roughness;
                    b.loss_base.viscosity = loss.viscosity;
                }
                else
                {
                    // (throws without such a model: no plugin, or an unknown name)
                    const auto model = blade_models::loss(loss.model);
                    if (row.blade_count == 0)
                        throw std::invalid_argument("yams: blade row " + row.name + " has no blade: no loss model there, give the loss coefficient, or say the row vaneless");
                    const double r1 = detail::edge_radius(g, size_t(b.i1)), r2 = detail::edge_radius(g, size_t(b.i2));
                    if ((model.flags & YAMS_LOSS_ROTOR) && row.rpm == 0.)
                        throw std::invalid_argument("yams: blade row " + row.name + " does not rotate: the loss model '" + model.name + "' is one of rotors");
                    if ((model.flags & YAMS_LOSS_CENTRIFUGAL) && !(r1 > 0. && r1 < r2))
                        throw std::invalid_argument(std::format(
                            "yams: blade row {} is not centrifugal (r1 / r2 = {:.3f}): the loss model '{}' is one of centrifugal impellers, give "
                            "the loss coefficient instead",
                            row.name, r1 / r2, model.name));
                    b.loss_model = model.loss;
                    b.loss_mean_line = model.flags & YAMS_LOSS_MEAN_LINE;
                    auto &in = b.loss_base;
                    in.z_full = double(row.blade_count);
                    in.z_splitter = double(row.splitter_count);
                    in.z_effective = effective_blade_count(row);
                    in.le_thickness = loss.leading_edge_thickness;
                    in.te_thickness = loss.trailing_edge_thickness;
                    in.max_thickness = loss.max_thickness;
                    in.max_camber_position = loss.max_camber_position;
                    in.shape_factor = loss.shape_factor;
                    in.tip_clearance = loss.tip_clearance;
                    in.roughness = loss.roughness;
                    b.loss_throat_width = loss.throat_width;
                    b.loss_throat_position = loss.throat_position;
                    in.viscosity = loss.viscosity;
                }
            }
            blades.push_back(b);
            stations.push_back({size_t(b.i1), size_t(b.i2)});
        }
        auto sc = make_solver_case<double>(std::move(g), blades);
        // The stations' blockage: linear along the middle stream line between the
        // inlet and the rows' edges, where it is given
        {
            auto share = [](double b, const std::string &where)
            {
                if (!(b >= 0. && b < 1.))
                    throw std::invalid_argument(std::format("yams: the blockage {} must be in [0, 1[.", where));
                return b;
            };
            std::vector<std::pair<size_t, double>> given{{0, share(pb.inlet.blockage, "of the inlet")}};
            bool any = pb.inlet.blockage > 0.;
            for (size_t r = 0; r < pb.rows.size(); r++)
            {
                const auto &row = pb.rows[r];
                const std::string name = row.name.empty() ? std::format("row {}", r) : std::format("row '{}'", row.name);
                if (row.blockage_le)
                    given.emplace_back(stations[r].i_le, share(*row.blockage_le, "at the leading edge of " + name));
                if (row.blockage_te)
                    given.emplace_back(stations[r].i_te, share(*row.blockage_te, "at the trailing edge of " + name));
                any = any || row.blockage_le.value_or(0.) > 0. || row.blockage_te.value_or(0.) > 0.;
            }
            if (any)
            {
                const auto &gs = *sc.gi->g;
                const size_t ni = gs.nRows(), jm = gs.nCols() / 2;
                std::vector<double> m(ni, 0.);
                for (size_t i = 1; i < ni; i++)
                    m[i] = m[i - 1] + std::hypot(gs(i, jm).x - gs(i - 1, jm).x, gs(i, jm).y - gs(i - 1, jm).y);
                given.emplace_back(ni - 1, given.back().second);
                sc.gi->blockage.assign(ni, 0.);
                for (size_t k = 1; k < given.size(); k++)
                {
                    const auto [i0, b0] = given[k - 1];
                    const auto [i1, b1] = given[k];
                    for (size_t i = i0; i <= i1 && i < ni; i++)
                        sc.gi->blockage[i] = i1 > i0 && m[i1] > m[i0] ? b0 + (b1 - b0) * (m[i] - m[i0]) / (m[i1] - m[i0]) : b1;
                }
            }
        }
        // The flow crosses every station, on the same side
        if (!(opt.min_crossing_cos > 0. && opt.min_crossing_cos < 1.))
            throw std::invalid_argument("yams: min_crossing_cos must be in ]0, 1[");
        {
            const auto &gs = *sc.gi->g;
            for (size_t i = 0; i < gs.nRows(); i++)
                for (size_t j = 0; j < gs.nCols(); j++)
                    if (!(gs(i, j).cgp >= opt.min_crossing_cos))
                    {
                        const auto [what, why] = station_fault(i, false);
                        throw std::invalid_argument(std::format(
                            "yams: the flow crosses {}, at stream line {}, (z, r) = ({:.6g}, {:.6g}), at cos(phi + gamma) = {:.6f}, "
                            "under min_crossing_cos {}: {}",
                            what, j, gs(i, j).x, gs(i, j).y, gs(i, j).cgp, opt.min_crossing_cos, why));
                    }
        }

        // The stations keep their shapes: the stream lines move along them
        std::vector<double> u_shape(n_shape), u_grid(nj);
        for (size_t d = 0; d < n_shape; d++)
            u_shape[d] = double(d) / (n_shape - 1);
        for (size_t j = 0; j < nj; j++)
            u_grid[j] = u_shape[j * n_sub];
        for (size_t i = 0; i < ni; i++)
            sc.station_curves.push_back(gbs::interpolate(pts[i], u_shape, 1));
        sc.station_params.assign(ni, u_grid);

        // Boundary conditions, gas and solver settings
        // The inlet is given by its mass flow (INLET_Mf_Ts_Ps_Vu, apply_mf keeps it).
        // The solver sets the inlet totals from its Ts / Ps and its velocity before
        // Vm is computed (Vm = 0, the swirl Vu only): Ts and Ps are the given totals
        // less the swirl's dynamic part, so that the totals it keeps are the given
        // ones; no first guess of Vm here, it would raise them. (A static inlet would
        // need its own formulation.)
        if (pb.inlet.mass_flow)
        {
            if (!(*pb.inlet.mass_flow > 0.) || !std::isfinite(*pb.inlet.mass_flow))
                throw std::invalid_argument("The inlet mass flow must be positive and finite.");
        }
        else if (!(pb.inlet.vm_mean > 0.) || !std::isfinite(pb.inlet.vm_mean))
            throw std::invalid_argument("The inlet vm_mean must be positive and finite.");
        sc.inlet.mode = MeridionalBC::INLET_Mf_Ts_Ps_Vu;
        pb.gas.validate();
        {
            const auto cp = pb.gas.cp, ga = pb.gas.gamma();
            sc.inlet.Ts = [Tt = pb.inlet.Tt, Vu = pb.inlet.Vu, cp](double l)
            {
                const auto vu = Vu(l);
                return Tt(l) - vu * vu / (2. * cp);
            };
            sc.inlet.Ps = [Tt = pb.inlet.Tt, Pt = pb.inlet.Pt, Ts = sc.inlet.Ts, ga](double l)
            { return Pt(l) * std::pow(Ts(l) / Tt(l), ga / (ga - 1.)); };

            // The static state of the inlet at a meridional velocity vm, on the
            // initial stream lines (relative span l = l / l_tot): refused where the
            // velocity takes all the total enthalpy (Ts <= 0), or, from vm_mean,
            // reaches the speed of sound (the mass flux peaks at the meridional Mach
            // number 1: the absolute one is a margin with swirl)
            const auto &g = *sc.gi->g;
            const size_t nj0 = g.nCols();
            const double l_tot = g(0, nj0 - 1).l;
            const bool by_vm = !pb.inlet.mass_flow;
            auto inlet_static = [&](size_t j, double vm)
            {
                const double l = g(0, j).l / l_tot, tt = pb.inlet.Tt(l), vu = pb.inlet.Vu(l);
                const double ts = tt - (vm * vm + vu * vu) / (2. * cp);
                if (!(ts > 0.) || !std::isfinite(ts))
                    throw std::invalid_argument(std::format(
                        "yams: the inlet static temperature Tt - (Vm^2 + Vu^2) / (2 cp) = {:.6g} K is not positive at the "
                        "relative span {:.3g} (Tt {:.6g} K, Vm {:.6g} m/s, Vu {:.6g} m/s): the velocity takes all the total "
                        "enthalpy, its bound sqrt(2 cp Tt) is {:.6g} m/s; {}",
                        ts, l, tt, vm, vu, std::sqrt(2. * cp * tt),
                        by_vm ? "lower vm_mean or the swirl" : "lower the swirl (the mass flow's Vm is not known yet, 0 here)"));
                const double a = std::sqrt(ga * pb.gas.R * ts), v = std::hypot(vm, vu);
                if (by_vm && !(v < a))
                    throw std::invalid_argument(std::format(
                        "yams: the inlet velocity sqrt(vm_mean^2 + Vu^2) = {:.6g} m/s reaches the speed of sound "
                        "sqrt(gamma R Ts) = {:.6g} m/s at the relative span {:.3g} (vm_mean {:.6g} m/s, Vu {:.6g} m/s): "
                        "refused from an absolute Mach number of 1, a margin with swirl: the mass flux rho Vm peaks at "
                        "Vm = sqrt(gamma R Ts) (the meridional Mach number 1), past which vm_mean's mass flow would be that "
                        "of a lower, subsonic velocity; lower vm_mean or the swirl, or give the mass flow",
                        v, a, l, vm, vu));
                return std::array{ts, pb.inlet.Pt(l) * std::pow(ts / tt, ga / (ga - 1.))};
            };
            if (pb.inlet.mass_flow)
            {
                for (size_t j = 0; j < nj0; j++)
                    inlet_static(j, 0.);
                sc.inlet.Mf = *pb.inlet.mass_flow;
            }
            else
            {
                // vm_mean's mass flow: vm_mean across the inlet station at its static
                // density there, Ts = Tt - (vm_mean^2 + Vu^2) / (2 cp) (the same
                // integration as the solver's, compute_massflow); the solver then
                // keeps it, the inlet's mean Vm is vm_mean
                std::vector<std::decay_t<decltype(g(0, 0))>> inlet(nj0);
                for (size_t j = 0; j < nj0; j++)
                {
                    const auto [ts, ps] = inlet_static(j, pb.inlet.vm_mean);
                    inlet[j] = g(0, j);
                    inlet[j].Vm = pb.inlet.vm_mean;
                    if (opt.compressible)
                        inlet[j].rho = ps / pb.gas.R / ts;
                }
                sc.inlet.Mf = yams::compute_massflow(*sc.gi, 0, [&inlet](size_t j) -> const auto & { return inlet[j]; });
                if (!(sc.inlet.Mf > 0.) || !std::isfinite(sc.inlet.Mf))
                    throw std::invalid_argument(std::format("yams: vm_mean {} m/s gives a mass flow of {} kg/s, not positive and finite",
                                                            pb.inlet.vm_mean, sc.inlet.Mf));
            }
        }
        sc.inlet.Vu = pb.inlet.Vu;
        sc.gi->R = pb.gas.R;
        sc.gi->Tref = pb.gas.Tref;
        sc.gi->Pref = pb.gas.Pref;
        sc.gi->rho_cst = !opt.compressible;
        sc.gi->RF = opt.relax_factor;
        sc.gi->RF_local = opt.local_relaxation;
        sc.gi->RF_B = relax_constant;
        sc.gi->curvature = opt.curvature;
        sc.gi->curvature_blend = opt.curvature_blend;
        sc.gi->min_crossing_cos = opt.min_crossing_cos;
        // the meridional gradient's terms: Auto, on when a station of the initial
        // grid is crossed under warn_crossing_cos
        {
            double c_min = 1.;
            for (const auto &gp : *sc.gi->g)
                c_min = std::min(c_min, gp.cgp);
            sc.use_meridional_grad = opt.meridional_gradient == MeridionalGradient::On ||
                                     (opt.meridional_gradient == MeridionalGradient::Auto && c_min < opt.warn_crossing_cos);
        }
        // the density follows the flow from the first iteration: held until the
        // stream lines settle (the solver's default), a run that stalls before
        // that never converges (a flow near choke downstream of a rotor)
        sc.gi->rho_update_residual = std::numeric_limits<double>::max();
        sc.gi->RF_Mm2_max = opt.relax_mach2_max;
        for (auto &gp : *sc.gi->g)
            gp.Cp = pb.gas.cp;
        sc.max_geom = opt.max_geom;
        sc.tol_rel_pos = opt.tol_rel_pos;
        sc.relocate = true;
        sc.mf_uniform = true;

        if (rows_stations)
            *rows_stations = stations;
        return sc;
    }

    /// Smallest spacing of a station of a case (station_curvature_spacing),
    /// relative to the span of the station (see Result::station_spacing): the
    /// inverse of the largest aspect ratio that station_relaxation sees.
    inline double station_spacing(const SolverCase<double> &sc)
    {
        const auto &g = *sc.gi->g;
        const size_t nj = g.nCols();
        double spacing = std::numeric_limits<double>::max();
        for (size_t i = 0; i < g.nRows(); i++)
            spacing = std::min(spacing, yams::station_curvature_spacing(g, i) / g(i, nj - 1).l);
        return spacing;
    }

    /// The radius ratio r1 / r2 of blade row `row` that a slip model takes: the
    /// root mean squares of its leading and trailing edges' radii at the walls, on
    /// the stations make_case builds (under 1: a centrifugal row).
    /// @throw std::invalid_argument for a row out of range, or as make_case
    inline double row_radius_ratio(const Problem &pb, size_t row)
    {
        if (row >= pb.rows.size())
            throw std::invalid_argument("yams: row_radius_ratio: no blade row " + std::to_string(row));
        auto p = pb;
        for (auto &r : p.rows)
            r.slip.reset();
        std::vector<RowStations> rows;
        const auto sc = make_case(p, &rows);
        const auto &g = *sc.gi->g;
        const size_t nj = g.nCols();
        auto rms = [&g](size_t i) { return detail::edge_radius(g, i); };
        return rms(rows[row].i_le) / rms(rows[row].i_te);
    }

    /**
     * @brief The designed rows of a solved case (BladeRow::design) set in DIRECT mode,
     * with the metal angle that makes the design's flow with the row's slip
     * (switch_to_direct): tan(k2) = tan(beta2) + (1 - sigma) U2 / Vm2 at the trailing
     * edge, the slip's angle taken off along the row as DIRECT adds it (slip_weight,
     * Slip::distribution).
     *
     * With a slip model, sigma depends on the metal angle it gives: both are found
     * together on each stream line (fixed point), with the row's effective blade
     * count and its radius ratio (the root mean squares of its edges' radii at the
     * walls, as make_case), and the row's slip factor (BladeInfo::slip) is then that
     * sigma against the relative span, held: another run of the case in DIRECT mode
     * gives the design's flow again. As in DIRECT mode, no slip with
     * Slip::centrifugal_only on a row that is not clearly centrifugal.
     *
     * A model may also take the slope of the metal angle at the trailing edge
     * (YAMS_SLIP_TURNING), which is the one this gives when it takes the slip's
     * angle off. With the slip set in near the trailing edge that slope is the
     * inversion's own, large, and sigma has several solutions that differ from one
     * stream line to the next: make_case refuses it, a designed row with such a
     * model takes Slip::distribution "linear". Sigma is found by bisection, the
     * root nearest to no slip.
     *
     * @return warnings: a stream line whose slip factor and metal angle did not
     * settle together (a model taking the slope)
     *
     * The metal angles are on the grid (GridPoint::k of solver_case.gi->g, between
     * the row's edge stations) and BladeInfo::k is their surface k(m, l)
     * (metal_angle_surface; Result::metal_angles after solve).
     *
     * @param pb the problem the case was made from (make_case)
     * @param sc its case, solved (curvature_solver)
     */
    inline std::vector<std::string> design_to_direct(const Problem &pb, SolverCase<double> &sc)
    {
        std::vector<std::string> warnings;
        const auto &g = *sc.gi->g;
        const size_t nj = g.nCols();
        auto rms = [&g](size_t i) { return detail::edge_radius(g, i); };
        for (size_t r = 0; r < pb.rows.size() && r < sc.bld_info_lst.size(); r++)
        {
            const auto &row = pb.rows[r];
            auto &bld = sc.bld_info_lst[r];
            if (!row.design || bld.mode == MeridionalBladeMode::DIRECT || !row.slip || row.slip->factor)
                continue;
            const double r1 = rms(bld.i1), r2 = rms(bld.i2), ratio = r1 / r2;
            const auto model = blade_models::slip(row.slip->model);
            const bool turning = model.flags & YAMS_SLIP_TURNING;
            const bool applies = row.slip->centrifugal_only ? ratio > 0. && ratio <= centrifugal_ratio_limit
                                                            : (ratio > 0. && ratio < 1.) || !(model.flags & YAMS_SLIP_CENTRIFUGAL);
            if (!applies)
                continue;
            const auto base = detail::slip_input(row, r1, r2);
            std::vector<double> l(nj), sigma(nj);
            std::vector<std::optional<yams_slip_input>> at(nj); // the model's input, but the metal angle
            size_t unsettled = 0;
            for (size_t j = 0; j < nj; j++)
            {
                const auto &te = g(bld.i2, j), &b = g(bld.i2 - 1, j);
                l[j] = te.l / g(bld.i2, nj - 1).l;
                const double dm = te.m - b.m, u2 = te.y * te.omg;
                if (turning && !(te.y > 0. && dm > 0.))
                {
                    // on the axis (U2 = 0) or without length before the edge: no slip
                    sigma[j] = 1.;
                    continue;
                }
                // the model at a trailing edge metal angle k2, with the design's flow
                // and the slope of its stream line there
                auto in = base;
                in.l = l[j];
                in.r2 = te.y;
                in.sin_gamma = dm > 0. ? (te.y - b.y) / dm : 1.;
                in.phi2 = u2 != 0. ? te.Vm / std::abs(u2) : 0.;
                at[j] = in;
                if (turning)
                {
                    // sigma also takes the metal angle's slope at the trailing edge,
                    // between the station before it and the edge as DIRECT reads it
                    // (slip_factor), the angle before being the flow's less the
                    // slip's share there (slip_weight). By bisection: the slope
                    // moves much with sigma.
                    const double w = slip_weight(g, bld, int(bld.i2) - 1, int(j));
                    auto model_at = [&](double k2)
                    {
                        const double k_before = b.bet - w * (te.bet - k2);
                        auto in2 = in;
                        in2.k2 = k2;
                        in2.dk_dm = (k2 - k_before) / dm;
                        return detail::slip_sigma(model, in2, row.name);
                    };
                    sigma[j] = model_at(te.bet);
                    if (te.Vm > 0. && u2 != 0.)
                    {
                        // sigma = model(k2(sigma)): the model is in [0, 1], so the
                        // difference changes sign between sigma = 0 and 1
                        auto diff = [&](double sg) { return model_at(std::atan(std::tan(te.bet) + (1. - sg) * u2 / te.Vm)) - sg; };
                        // the root nearest to no slip: a model held at its bounds
                        // makes others (sigma = 0 where it is held there)
                        double lo = 0., hi = 1.;
                        for (int n = 199; n >= 0; n--)
                            if (diff(n / 200.) > 0.)
                            {
                                lo = n / 200.;
                                hi = (n + 1) / 200.;
                                break;
                            }
                        for (int it = 0; it < 60; it++)
                        {
                            const double mid = 0.5 * (lo + hi);
                            (diff(mid) > 0. ? lo : hi) = mid;
                        }
                        sigma[j] = 0.5 * (lo + hi);
                        // (a jump of the model, at its bounds: no fixed point)
                        unsettled += !(std::abs(diff(sigma[j])) < 1e-9);
                    }
                    continue;
                }
                // sigma and k2 together: sigma changes little with k2, a fixed point
                // converges in a few steps
                auto model_at = [&](double k)
                {
                    auto in2 = in;
                    in2.k2 = k;
                    return detail::slip_sigma(model, in2, row.name);
                };
                double k2 = te.bet;
                for (int it = 0; it < 100; it++)
                {
                    sigma[j] = model_at(k2);
                    const double k2_new = te.Vm > 0. ? std::atan(std::tan(te.bet) + (1. - sigma[j]) * te.y * te.omg / te.Vm) : te.bet;
                    const bool done = std::abs(k2_new - k2) < 1e-13;
                    k2 = k2_new;
                    if (done)
                        break;
                }
                sigma[j] = model_at(k2);
            }
            // linear between the stream lines
            bld.slip = [l, sigma](double x)
            {
                if (x <= l.front())
                    return sigma.front();
                if (x >= l.back())
                    return sigma.back();
                const size_t k = std::ranges::upper_bound(l, x) - l.begin();
                const double t = (x - l[k - 1]) / (l[k] - l[k - 1]);
                return (1. - t) * sigma[k - 1] + t * sigma[k];
            };
            // what the model says of the design's flow with the angle found
            {
                std::vector<std::pair<size_t, yams_slip_input>> inputs;
                for (size_t j = 0; j < nj; j++)
                    if (at[j])
                    {
                        const auto &te = g(bld.i2, j), &b = g(bld.i2 - 1, j);
                        const double dm = te.m - b.m, u2 = te.y * te.omg;
                        auto in = *at[j];
                        in.k2 = te.Vm > 0. && u2 != 0. ? std::atan(std::tan(te.bet) + (1. - sigma[j]) * u2 / te.Vm) : te.bet;
                        if (turning)
                            in.dk_dm = (in.k2 - (b.bet - slip_weight(g, bld, int(bld.i2) - 1, int(j)) * (te.bet - in.k2))) / dm;
                        inputs.emplace_back(j, in);
                    }
                if (auto w = detail::slip_warning(model, inputs, nj, row.name); !w.empty())
                    warnings.push_back(std::move(w));
            }
            if (unsettled > 0)
                warnings.push_back(std::format(
                    "blade row {}: the slip factor of the model '{}' and the metal angle did not settle together on {} stream line(s) of {}; "
                    "the angle given back may not make the design's flow again",
                    row.name, model.name, unsettled, nj));
        }
        switch_to_direct(sc);
        return warnings;
    }

    /// The fraction of a station's area averaged Vm below which Vm counts as slow
    /// in FloorRegion::low_vm_area_share: half, a meridional kinetic energy under a
    /// quarter of the mean.
    /// - The share converges with the stream lines from the default 11. On Turbo
    ///   Blade Forge's demo channel at 50 m/s, the run along the shroud in the rotor
    ///   gives 0.207, 0.242, 0.258, 0.252, 0.248 at 6, 8, 11, 16, 21 stream lines;
    ///   on ko_impeller_1 at 100 m/s, the bend's 0.331, 0.453, 0.439, 0.429 at 6,
    ///   11, 16, 21.
    /// - A lower fraction does not: it falls into the dip next to the floor's
    ///   stream line, whose Vm the stream lines do not resolve and which keeps
    ///   falling as they refine (15, 11, 8 m/s at 6, 11, 21 stream lines on the demo
    ///   channel's shroud). At 0.1 the share is 0 but on 3 to 8 stream lines; at 0.3
    ///   it goes from 0.072 to 0.125 between 11 and 21.
    /// - The cost: a valid profile has slow parts too, the demo channel 0.105 at
    ///   80 m/s, Rotor 37 at design 0. The share is the size of the station's slow
    ///   zone, not a criterion of stall; the floor points are.
    inline constexpr double low_vm_fraction = 0.5;

    /// The share of station i's area 2 pi int r dl where Vm is below fraction of
    /// its area averaged Vm, Vm and r linear between the stream lines (0 without
    /// area).
    inline double low_vm_area_share(const MeridionalGrid<double> &g, size_t i, double fraction = low_vm_fraction)
    {
        const size_t nj = g.nCols();
        double area = 0., vm_area = 0.;
        for (size_t j = 1; j < nj; j++)
        {
            const auto &a = g(i, j - 1), &b = g(i, j);
            const double da = std::numbers::pi * (a.y + b.y) * std::hypot(b.x - a.x, b.y - a.y);
            area += da;
            vm_area += 0.5 * (a.Vm + b.Vm) * da;
        }
        if (area <= 0.)
            return 0.;
        const double vm_low = fraction * vm_area / area;
        double low = 0.;
        for (size_t j = 1; j < nj; j++)
        {
            const auto &a = g(i, j - 1), &b = g(i, j);
            const double len = std::hypot(b.x - a.x, b.y - a.y);
            const bool a_low = a.Vm < vm_low, b_low = b.Vm < vm_low;
            if (a_low && b_low)
                low += std::numbers::pi * (a.y + b.y) * len;
            else if (a_low || b_low)
            {
                // the part from the slow end to where Vm crosses vm_low
                const auto &s = a_low ? a : b, &f = a_low ? b : a;
                const double t = (vm_low - s.Vm) / (f.Vm - s.Vm);
                const double r_cut = s.y + t * (f.y - s.y);
                low += std::numbers::pi * (s.y + r_cut) * t * len;
            }
        }
        return low / area;
    }

    /// The runs of stations with points at the Vm floor (Result::floor_regions): in
    /// one place of the channel each, a blade row (its edges included) or the duct
    /// between two hard stations (FloorRegion).
    inline std::vector<FloorRegion> floor_regions(const GridInfo<double> &gi, const std::vector<RowStations> &rows,
                                                  const Problem &pb)
    {
        const auto &g = *gi.g;
        const size_t ni = g.nRows(), nj = g.nCols();
        std::vector<FloorRegion> regions;
        if (gi.vm_floor.size() != g.size() || nj < 2)
            return regions;
        const std::span<const unsigned char> floor(gi.vm_floor);
        const size_t n_rows = std::min(rows.size(), pb.rows.size());
        // the place of station i: 2 r + 1 in blade row r (its edges included), 2 r
        // in the duct before it, 2 n_rows after the last
        auto place = [&](size_t i)
        {
            for (size_t r = 0; r < n_rows; r++)
                if (i < rows[r].i_le)
                    return 2 * r;
                else if (i <= rows[r].i_te)
                    return 2 * r + 1;
            return 2 * n_rows;
        };
        auto place_name = [&](size_t k)
        {
            if (k % 2)
                return "in blade row " + pb.rows[k / 2].name;
            const size_t r = k / 2;
            return "between " + (r == 0 ? std::string("the inlet station") : "the trailing edge of blade row " + pb.rows[r - 1].name) +
                   " and " + (r == n_rows ? std::string("the outlet station") : "the leading edge of blade row " + pb.rows[r].name);
        };
        auto floored = [&](size_t i, size_t j) { return floor[i * nj + j] == 1; };
        auto any = [&](size_t i) { return std::ranges::contains(floor.subspan(i * nj, nj), 1); };
        for (size_t i = 0; i < ni;)
        {
            if (!any(i))
            {
                i++;
                continue;
            }
            const size_t where = place(i);
            FloorRegion fr{.i_first = i, .j_first = nj};
            if (where % 2)
                fr.row = where / 2;
            fr.place = place_name(where);
            bool first = true;
            size_t i1 = i;
            for (; i1 < ni && any(i1) && place(i1) == where; i1++)
            {
                for (size_t j = 0; j < nj; j++)
                    if (floored(i1, j))
                    {
                        fr.j_first = std::min(fr.j_first, j), fr.j_last = std::max(fr.j_last, j), fr.points++;
                        const std::array p{g(i1, j).x, g(i1, j).y};
                        if (first)
                            fr.first = fr.box_min = fr.box_max = p, first = false;
                        fr.last = p;
                        for (size_t c = 0; c < 2; c++)
                            fr.box_min[c] = std::min(fr.box_min[c], p[c]), fr.box_max[c] = std::max(fr.box_max[c], p[c]);
                    }
                fr.low_vm_area_share = std::max(fr.low_vm_area_share, low_vm_area_share(g, i1));
            }
            fr.i_last = i1 - 1;
            // across the run's first station, by the trapezoidal rule: the mass
            // averaged Vm^2 / 2 (q, the mass flow from the hub), and the effective
            // total enthalpy H - int (Vu / r) d(r Vu) from the hub
            double k = 0., m = 0., swirl = 0., e_min = g(i, 0).H, e_max = e_min;
            auto vu_r = [](const auto &p) { return p.y > 0. ? p.Vu / p.y : 0.; };
            for (size_t j = 1; j < nj; j++)
            {
                const auto &a = g(i, j - 1), &b = g(i, j);
                const double dq = b.q - a.q;
                k += dq * 0.25 * (a.Vm * a.Vm + b.Vm * b.Vm);
                m += dq;
                swirl += 0.5 * (vu_r(a) + vu_r(b)) * (b.y * b.Vu - a.y * a.Vu);
                e_min = std::min(e_min, b.H - swirl), e_max = std::max(e_max, b.H - swirl);
            }
            fr.mean_kinetic = m > 0. ? k / m : 0.;
            if (!fr.row)
                fr.effective_spread = e_max - e_min;
            regions.push_back(std::move(fr));
            i = i1;
        }
        return regions;
    }

    /// Result::floor_regions in words (Result::warnings): the floor points, then
    /// the first four regions with their stations, place, stream lines, (z, r),
    /// share of the area where Vm is low, mean Vm^2 / 2 and, in a duct, effective
    /// total enthalpy spread. Empty without regions.
    inline std::string floor_warning(const std::vector<FloorRegion> &regions, size_t n_streams)
    {
        auto line = [n_streams](size_t j)
        { return j == 0 ? std::string("0 (hub)") : j + 1 == n_streams ? std::format("{} (shroud)", j) : std::to_string(j); };
        if (regions.empty())
            return {};
        size_t n = 0;
        for (const auto &fr : regions)
            n += fr.points;
        std::string s = std::format("{} points where the radial equilibrium gives no positive Vm, held at its floor: ", n);
        for (size_t r = 0; r < regions.size() && r < 4; r++)
        {
            const auto &fr = regions[r];
            const std::string energy =
                fr.effective_spread
                    ? std::format("effective total enthalpy spread, H - int (Vu / r) d(r Vu), {:.0f} J/kg, mean Vm^2 / 2 {:.0f} J/kg",
                                  *fr.effective_spread, fr.mean_kinetic)
                    : std::format("mean Vm^2 / 2 {:.0f} J/kg", fr.mean_kinetic);
            s += std::format(
                "{}{} at station{} {}, {}, stream line{} {}, (z, r) = ({:.4g}, {:.4g}){}, Vm below {:.0f} % of its mean "
                "on {:.0f} % of the area (across station {}: {})",
                r ? "; " : "", fr.points, fr.i_last > fr.i_first ? "s" : "",
                fr.i_last > fr.i_first ? std::format("{} to {}", fr.i_first, fr.i_last) : std::to_string(fr.i_first), fr.place,
                fr.j_last > fr.j_first ? "s" : "",
                fr.j_last > fr.j_first ? line(fr.j_first) + " to " + line(fr.j_last) : line(fr.j_first), fr.first[0],
                fr.first[1], fr.points > 1 ? std::format(" to ({:.4g}, {:.4g})", fr.last[0], fr.last[1]) : std::string{},
                100. * low_vm_fraction, 100. * fr.low_vm_area_share, fr.i_first, energy);
        }
        if (regions.size() > 4)
            s += std::format("; and {} more run{} of stations", regions.size() - 4, regions.size() > 5 ? "s" : "");
        return s;
    }

    /**
     * @brief Solve a problem.
     *
     * Blocking: run it in a worker thread from a GUI. The progress callback is called
     * from the calling thread after each stream lines relocation.
     *
     * With MeridionalGradient::Auto, a run diverging with the meridional gradient's
     * terms is run again without them (Result::warnings[0]). Progress's iteration
     * counts on through both runs; on_rerun is called once in between, so a
     * progress bar can start over and say why:
     * @code
     * size_t base = 0, total = pb.options.max_geom;
     * auto res = yams::api::solve(pb,
     *     [&](size_t it, double r_max, double) { bar.set(it - base, total); return !stop; },
     *     [&](const yams::api::RerunInfo &r) {
     *         base = r.first_iterations; total = r.max_iterations;
     *         bar.set_label("diverged (" + r.divergence + "): run again without the meridional gradient's terms");
     *     });
     * @endcode
     *
     * @param progress called after each iteration, return false to cancel
     * @param on_rerun called once before Auto's second run, never without one; an
     *        exception it throws goes up to the caller, without the second run
     */
    inline Result solve(const Problem &pb, const Progress &progress = {}, const Rerun &on_rerun = {})
    {
        Result res;
        res.solver_case = make_case(pb, &res.rows);
        auto &sc = res.solver_case;
        res.station_spacing = station_spacing(sc);
        // the Progress calls of this run, a rerun's first iteration being the next:
        // the log can have one more residual, that of a relocation which crossed a
        // station under min_crossing_cos (the solver stops before its count)
        size_t n_calls = 0;
        sc.on_iteration = [&progress, &n_calls](size_t it, double r_max, double r_moy)
        {
            ++n_calls;
            return !progress || progress(it, r_max, r_moy);
        };

        curvature_solver(sc);
        sc.on_iteration = nullptr; // do not keep a reference to the callback

        // Auto: a run diverging with the meridional gradient's terms is run again
        // without them, from the same initial state (they can make a blade row with
        // close stations diverge, doc/design/meridional-gradient.md, 6)
        if (pb.options.meridional_gradient == MeridionalGradient::Auto && sc.use_meridional_grad && !sc.cancelled)
        {
            const auto &gd = *sc.gi->g;
            const bool finite = std::all_of(gd.begin(), gd.end(), [](const auto &gp)
                                            { return std::isfinite(gp.Vm) && std::isfinite(gp.Ps) && std::isfinite(gp.Ts) && std::isfinite(gp.Vu); });
            if (sc.diverged || !finite)
            {
                auto off = pb;
                off.options.meridional_gradient = MeridionalGradient::Off;
                // the progress goes on from the first run's iterations
                const size_t n_first = n_calls;
                Progress shifted;
                if (progress)
                    shifted = [&progress, n_first](size_t it, double r_max, double r_moy) { return progress(n_first + it, r_max, r_moy); };
                const std::string why = sc.divergence.empty() ? "values not finite" : sc.divergence;
                if (on_rerun)
                    on_rerun(RerunInfo{n_first, Status::Diverged, why, off.options.max_geom});
                auto rerun = solve(off, shifted); // Off: no other rerun
                rerun.warnings.insert(rerun.warnings.begin(),
                                      std::format("diverged with the meridional gradient's terms (Options::meridional_gradient Auto) "
                                                  "after {} iterations ({}): run again without them, this result is without them",
                                                  n_first, why));
                return rerun;
            }
        }

        res.iterations = sc.log.delta_pos_max.size();
        res.divergence = sc.divergence;
        res.residual_max = sc.log.delta_pos_max;
        res.residual_mean = sc.log.delta_pos_moy;

        const auto &g = *sc.gi->g;
        bool finite = std::all_of(g.begin(), g.end(), [](const auto &gp)
                                  { return std::isfinite(gp.Vm) && std::isfinite(gp.Ps) && std::isfinite(gp.Ts) && std::isfinite(gp.Vu); });
        // the solver clips Vm to sqrt(gamma R Ts): a point there is choked
        const double R = sc.gi->R;
        res.sonic_points = static_cast<size_t>(std::count_if(g.begin(), g.end(), [R](const auto &gp)
                                  { return gp.Vm >= (1. - 1e-3) * std::sqrt(gp.ga * R * gp.Ts); }));
        const auto &floor = sc.gi->vm_floor;
        res.floor_points = static_cast<size_t>(std::count(floor.begin(), floor.end(), 1));
        for (size_t i = 0; i < g.nRows(); i++)
            res.mass_flow_error = std::max(res.mass_flow_error,
                                           std::abs(yams::compute_massflow(*sc.gi, i) - sc.inlet.Mf) / sc.inlet.Mf);
        // warnings: oblique stations, what a row's slip model has to say
        {
            size_t n_oblique = 0, i_min = 0, j_min = 0;
            const bool grad = sc.use_meridional_grad;
            const double warn_cos = grad ? pb.options.warn_crossing_cos_with_gradient : pb.options.warn_crossing_cos;
            for (size_t i = 0; i < g.nRows(); i++)
                for (size_t j = 0; j < g.nCols(); j++)
                {
                    if (g(i, j).cgp < warn_cos)
                        n_oblique++;
                    if (g(i, j).cgp < g(i_min, j_min).cgp)
                        i_min = i, j_min = j;
                }
            if (n_oblique > 0)
                res.warnings.push_back(std::format(
                    "{} points where the flow crosses its station at cos(phi + gamma) under {}, the least {:.3f} at station {}, "
                    "stream line {}: {}",
                    n_oblique, warn_cos, g(i_min, j_min).cgp, i_min, j_min,
                    grad ? "the iterations slow down along very oblique stations and stop converging towards 0.37"
                         : "without the meridional gradient's terms, Vm r is about 5 % off at 0.9 on a radial diffuser "
                           "(Options::meridional_gradient On takes them, but can diverge in a blade row with close stations: "
                           "doc/design/meridional-gradient.md, 6)"));
            const size_t nj = g.nCols();
            auto rms = [&g](size_t i) { return detail::edge_radius(g, i); };
            for (size_t r = 0; r < pb.rows.size() && r < res.rows.size(); r++)
                if (pb.rows[r].slip && !pb.rows[r].slip->factor)
                {
                    const double ratio = rms(res.rows[r].i_le) / rms(res.rows[r].i_te);
                    const auto model = blade_models::slip(pb.rows[r].slip->model);
                    if (pb.rows[r].slip->centrifugal_only && !(ratio <= centrifugal_ratio_limit))
                        res.warnings.push_back(std::format(
                            "blade row {}: not centrifugal (r1 / r2 = {:.3f}, over {}): no slip there (Slip::centrifugal_only)",
                            pb.rows[r].name, ratio, centrifugal_ratio_limit));
                    else if (finite && !sc.diverged && r < sc.bld_info_lst.size() && sc.bld_info_lst[r].has_slip() && !pb.rows[r].design)
                    {
                        // what the model says of the solved flow at the trailing
                        // edge (slip_factor's input). A designed row's is said by
                        // design_to_direct, with the metal angle it finds.
                        const size_t i2 = res.rows[r].i_te;
                        auto in = detail::slip_input(pb.rows[r], rms(res.rows[r].i_le), rms(i2));
                        std::vector<std::pair<size_t, yams_slip_input>> inputs;
                        for (size_t j = 0; j < nj; j++)
                        {
                            const auto &te = g(i2, j), &b = g(i2 - 1, j);
                            const double dm = te.m - b.m, u2 = std::abs(te.y * te.omg);
                            in.l = te.l / g(i2, nj - 1).l;
                            in.phi2 = u2 > 0. ? te.Vm / u2 : 0.;
                            in.k2 = te.k;
                            in.dk_dm = dm > 0. ? (te.k - b.k) / dm : 0.;
                            in.sin_gamma = dm > 0. ? (te.y - b.y) / dm : 0.;
                            in.r2 = te.y;
                            inputs.emplace_back(j, in);
                        }
                        if (auto w = detail::slip_warning(model, inputs, nj, pb.rows[r].name); !w.empty())
                            res.warnings.push_back(std::move(w));
                    }
                }
        }
        // the rows' losses: the coefficients taken, and what their models say
        // of the solved flow (the stream lines they are asked on)
        res.loss_coefficients.assign(pb.rows.size(), {});
        res.swirl_left.assign(pb.rows.size(), {});
        for (size_t r = 0; r < pb.rows.size() && r < sc.bld_info_lst.size(); r++)
        {
            if (r < sc.loss_held.size())
                res.loss_coefficients[r].assign(sc.loss_held[r].begin(), sc.loss_held[r].end());
            const auto &bld = sc.bld_info_lst[r];
            // a loss the solver did not take whole: it stops at loss_limit of
            // the relative total pressure
            if (finite && bld.has_loss() && !res.loss_coefficients[r].empty())
            {
                constexpr double loss_limit = 0.95;
                size_t n_limit = 0, j_limit = 0;
                for (size_t j = 0; j < g.nCols() && j < res.loss_coefficients[r].size(); j++)
                {
                    const auto &le = g(bld.i1, j);
                    const double wu = le.Vu - bld.omg * le.y;
                    const double ptr = le.Ps * std::pow(1. + (le.Vm * le.Vm + wu * wu) / (2. * le.Cp * le.Ts), le.ga / (le.ga - 1.));
                    if (res.loss_coefficients[r][j] * (ptr - le.Ps) / ptr >= loss_limit && n_limit++ == 0)
                        j_limit = j;
                }
                if (n_limit > 0)
                    res.warnings.push_back(std::format(
                        "blade row {}: the loss coefficient ({:.3f} at stream line {}) would take more than {:.0f} % of the relative total "
                        "pressure on {} of {} stream line(s): the solver stops there, the coefficient is not applied whole",
                        pb.rows[r].name, res.loss_coefficients[r][j_limit], j_limit, 100. * loss_limit, n_limit, g.nCols()));
            }
            if (r < sc.swirl_held.size())
                res.swirl_left[r].assign(sc.swirl_held[r].begin(), sc.swirl_held[r].end());
            if (bld.has_vaneless_model() && finite && !sc.diverged)
            {
                const auto model = blade_models::vaneless(pb.rows[r].loss->model);
                const size_t nj = g.nCols(), n_asked = bld.loss_mean_line ? 1 : nj;
                std::vector<LossArrays> arrays(n_asked);
                std::vector<std::pair<size_t, yams_loss_input>> inputs;
                size_t n_out = 0, j_out = 0;
                for (size_t q = 0; q < n_asked; q++)
                {
                    const size_t j = bld.loss_mean_line ? nj / 2 : q;
                    inputs.emplace_back(j, loss_input(sc, bld, int(j), arrays[q]));
                    yams_vaneless_output out{std::numeric_limits<double>::quiet_NaN(), 1.};
                    model.span(&inputs.back().second, &out);
                    if (!(out.loss >= 0.) || !std::isfinite(out.loss) || !(out.swirl >= 0. && out.swirl <= 1.))
                        if (n_out++ == 0)
                            j_out = j;
                }
                if (n_out > 0)
                    res.warnings.push_back(std::format(
                        "row {}, vaneless span model '{}': the solved flow is outside the model's domain on {} of {} stream line(s) asked "
                        "(stream line {}): the loss coefficient and the angular momentum left stay where the iterations left them ({:.4f} and "
                        "{:.4f} there)",
                        pb.rows[r].name, model.name, n_out, n_asked, j_out, j_out < res.loss_coefficients[r].size() ? res.loss_coefficients[r][j_out] : 0.,
                        j_out < res.swirl_left[r].size() ? res.swirl_left[r][j_out] : 1.));
                if (auto w = detail::model_warning("vaneless span", model, inputs, n_asked, pb.rows[r].name); !w.empty())
                    res.warnings.push_back(std::move(w));
            }
            if (!bld.loss_model || !finite || sc.diverged)
                continue;
            const auto model = blade_models::loss(pb.rows[r].loss->model);
            const size_t nj = g.nCols(), n_asked = bld.loss_mean_line ? 1 : nj;
            // (each input keeps its own arrays)
            std::vector<LossArrays> arrays(n_asked);
            std::vector<std::pair<size_t, yams_loss_input>> inputs;
            size_t n_out = 0, j_out = 0;
            for (size_t q = 0; q < n_asked; q++)
            {
                const size_t j = bld.loss_mean_line ? nj / 2 : q;
                inputs.emplace_back(j, loss_input(sc, bld, int(j), arrays[q]));
                if (const double w = model.loss(&inputs.back().second); !(w >= 0.) || !std::isfinite(w))
                    if (n_out++ == 0)
                        j_out = j;
            }
            if (n_out > 0)
                res.warnings.push_back(std::format(
                    "blade row {}, loss model '{}': the solved flow is outside the model's domain on {} of {} stream line(s) asked (stream line "
                    "{}): the loss coefficient stays where the iterations left it ({:.4f} there)",
                    pb.rows[r].name, model.name, n_out, n_asked, j_out, j_out < res.loss_coefficients[r].size() ? res.loss_coefficients[r][j_out] : 0.));
            if (auto w = detail::model_warning("loss", model, inputs, n_asked, pb.rows[r].name); !w.empty())
                res.warnings.push_back(std::move(w));
        }
        if (res.floor_points > 0)
        {
            res.floor_regions = floor_regions(*sc.gi, res.rows, pb);
            res.warnings.push_back(floor_warning(res.floor_regions, sc.gi->g->nCols()));
        }
        if (!finite || sc.diverged)
            res.status = Status::Diverged;
        else if (sc.cancelled)
            res.status = Status::Cancelled;
        else if (sc.converged)
            // sonic points first: more mass flow, FlowReversal's remedy, would choke
            // it more; a mass flow error alone after the floor (at a loose
            // tol_rel_pos, the stations' mass flows may not have settled yet:
            // ko_impeller_1 at 105 m/s, 2e-3 at 1e-4, 1e-4 at 1e-6, no sonic point)
            res.status = res.sonic_points > 0                    ? Status::Choked
                       : res.floor_points > 0                    ? Status::FlowReversal
                       : !(res.mass_flow_error <= 1e-3)          ? Status::Choked
                                                                 : Status::Converged;
        else
            res.status = Status::NotConverged;
        // the designed rows' metal angles, from a converged flow
        if (finite && sc.converged && !sc.diverged && !sc.cancelled)
            std::ranges::move(design_to_direct(pb, sc), std::back_inserter(res.warnings));
        for (const auto &bld : sc.bld_info_lst)
            res.metal_angles.push_back(bld.mode == MeridionalBladeMode::DIRECT ? bld.k : nullptr);
        return res;
    }
}
