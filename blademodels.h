#pragma once
/**
 * @file blademodels.h
 * The blade models of a throughflow calculation that yams does not carry: the slip
 * factor of an impeller, how the slip sets in along a row, how the incidence
 * fades after a leading edge, the deviation of a cascade, the loss of a blade
 * row, the loss and the angular momentum left along a span of the channel
 * without blades. They come from a
 * plugin: a shared library loaded at run time (load, or the YAMS_BLADE_MODELS
 * environment variable), or tables registered by the program itself
 * (register_models).
 *
 * Without a plugin yams has the flow on the metal angle, a slip factor, a
 * deviation and a loss coefficient that are given (BladeInfo::slip,
 * BladeInfo::dev, BladeInfo::omg_), and a slip angle growing linearly from the
 * leading edge.
 *
 * The first part of this file is the plugin's interface, in C: plain functions of
 * doubles, no C++ type crosses the library's boundary. A plugin includes this
 * file alone and exports
 *
 *     extern "C" const yams_blade_models *yams_blade_models_plugin(void);
 *
 * returning a table that lives as long as the library (it is never unloaded).
 */
#ifdef __cplusplus
extern "C"
{
#endif

/// The interface's version, yams_blade_models::abi: a plugin of another one is refused
#define YAMS_BLADE_MODELS_ABI 3u

/// What a slip model is given, on one stream line of a blade row
typedef struct yams_slip_input
{
    double l;            ///< relative span of the trailing edge, 0 hub to 1 shroud
    double phi2;         ///< trailing edge's flow coefficient Vm2 / |U2| (0 when not known)
    double k2;           ///< trailing edge's metal angle, rad, from the meridional direction, signed as yams' beta
    double dk_dm;        ///< its slope along the stream line, rad/m
    double sin_gamma;    ///< dr/dm of the stream line at the trailing edge (1 radial, 0 axial)
    double r2;           ///< the trailing edge's radius on this stream line, m
    double row_r1;       ///< the row's leading edge radius (root mean square of the walls'), m
    double row_r2;       ///< the row's trailing edge radius (root mean square of the walls'), m
    double z_effective;  ///< blades + splitters weighted by their meridional length
    double z_exit;       ///< blades + splitters, the count at the trailing edge
    double rotation;     ///< sign of the rotation speed: 1, -1, or 0 for a row that does not rotate
    double te_thickness; ///< blades' thickness at the trailing edge, m
} yams_slip_input;

/// yams_slip_model::flags
enum
{
    /// a model of centrifugal impellers: rows with 0 < row_r1 < row_r2 only
    YAMS_SLIP_CENTRIFUGAL = 1,
    /// a model of rotors: refused on a row that does not rotate
    YAMS_SLIP_ROTOR = 2,
    /// sigma depends on the trailing edge's flow (phi2, sin_gamma, r2): it is
    /// evaluated at each iteration, per stream line
    YAMS_SLIP_FLOW = 4,
    /// sigma depends on the metal angle's slope (dk_dm): on a designed row the
    /// slope is the design's own, and the slip has to set in linearly
    YAMS_SLIP_TURNING = 8
};

typedef struct yams_slip_model
{
    const char *name;
    /// The slip factor in [0, 1], multiplying the slip velocity over U2:
    /// Vu2 = sigma U2 + Vm2 tan(k2). Not a number: outside the model's domain.
    double (*sigma)(const yams_slip_input *);
    unsigned flags;
    /// What the model has to say of this input, for the user: outside the range
    /// it was fitted on, a correction it applied, a bound it was held at. Writes
    /// a sentence in `text` (`size` bytes, ended by a 0, cut if longer) without
    /// the row's or the model's name, which the caller adds, and returns its
    /// length; 0 when it has nothing to say. Null: a model that never warns.
    /// yams asks it once a calculation is solved, without a field that is not a
    /// number, on each stream line, with the solved flow in the input (for a
    /// designed row dk_dm is given to the models of YAMS_SLIP_TURNING only). A
    /// model without it is silent wherever it is used: what it has to say of a
    /// row far from what it was fitted on is its own to write.
    int (*warning)(const yams_slip_input *, char *text, int size);
} yams_slip_model;

/// A weight along a blade row's stream line of n points, from the leading edge
/// (index 0) to the trailing edge (n - 1): m their meridional abscissas, r their
/// radii, i the point asked for, pitch the angular width of the passage between
/// blades (rad; at the trailing edge for a slip distribution, at the leading edge
/// for an incidence blending).
/// - slip distribution: the share of the trailing edge's slip angle at point i,
///   0 where the flow follows the blades to 1 at the trailing edge;
/// - incidence blending: the share of the leading edge's incidence left at point
///   i, 1 at the leading edge to 0 where the flow follows the blades.
typedef struct yams_weight_model
{
    const char *name;
    double (*weight)(const double *m, const double *r, int n, int i, double pitch);
} yams_weight_model;

/// What a deviation model is given: a cascade section, angles in degrees, positive
/// with the stagger
typedef struct yams_deviation_input
{
    double beta1;         ///< inlet flow angle
    double kappa1;        ///< leading edge's metal angle
    double solidity;      ///< chord over pitch
    double camber;        ///< kappa1 - kappa2
    double stagger;
    double max_camber_position; ///< over the chord
    double chord;         ///< m
    double max_thickness; ///< m
    double vm1;           ///< meridional velocities at the edges, m/s (0: not known yet)
    double vm2;
    double shape_factor;  ///< the profile family's (Ksh)
} yams_deviation_input;

typedef struct yams_deviation_model
{
    const char *name;
    /// The deviation at the trailing edge, degrees: beta2 = kappa2 + deviation
    double (*deviation)(const yams_deviation_input *);
    /// What the model has to say of this input, as yams_slip_model::warning
    int (*warning)(const yams_deviation_input *, char *text, int size);
} yams_deviation_model;

/// What a loss model is given: one stream line through a blade row, with the
/// flow of the iteration, and the row. SI units, angles in rad from the
/// meridional direction, signed as yams' beta = atan2(Wu, Vm). The arrays have n
/// points, from the leading edge (index 0) to the trailing edge (n - 1), on the
/// row's computing stations; they belong to the caller and live for the call
/// only. A row that yams is designing has no metal angle yet: `k` are those its
/// design would give the blades for this flow (the relative flow's angle, less
/// the shares of the row's slip and deviation; at the leading edge, the flow's:
/// no incidence), the blades yams returns once the design is solved.
typedef struct yams_loss_input
{
    int n;             ///< points of the stream line in the row, 2 at least
    const double *m;   ///< meridional abscissas, m
    const double *r;   ///< radii, m
    const double *vm;  ///< meridional velocities, m/s
    const double *wu;  ///< tangential velocities relative to the row, Vu - omega r, m/s
    const double *k;   ///< metal angles, rad
    const double *b;   ///< widths of the channel from hub to shroud, along the stations, m
    const double *rho; ///< static densities, kg/m3
    const double *ts;  ///< static temperatures, K
    const double *ps;  ///< static pressures, Pa
    double l;          ///< relative span of the stream line at the trailing edge, 0 hub to 1 shroud
    double omega;      ///< the row's rotation speed, rad/s, signed (0: a row that does not rotate)
    double gamma;      ///< ratio of the gas' specific heats
    double r_gas;      ///< the gas' constant, J/kg/K
    double viscosity;  ///< dynamic viscosity, Pa s (0 when not known)
    double mass_flow;  ///< through the whole row, kg/s (with a blockage, through the share of the stations' area that flows: the widths and areas given here are the whole ones)
    /// The leading edge at the walls: radius, meridional velocity, relative
    /// tangential velocity and metal angle on the hub and on the shroud
    double hub_r1, hub_vm1, hub_wu1, hub_k1;
    double shroud_r1, shroud_vm1, shroud_wu1, shroud_k1;
    double z_full;      ///< blades
    double z_splitter;  ///< splitter blades
    double z_effective; ///< blades + splitters weighted by their meridional length
    double le_thickness;        ///< blades' thickness at the leading edge, m (0 when not known)
    double te_thickness;        ///< at the trailing edge, m (0 when not known)
    double max_thickness;       ///< the largest, m (0 when not known)
    double max_camber_position; ///< over the chord (0 when not known)
    double shape_factor;        ///< the profile family's (Ksh; 0 when not known)
    double tip_clearance;       ///< gap between the blades and the wall they do not hold to, m (0: none, shrouded)
    double roughness;           ///< of the walls and blades, arithmetic average (Ra), m (0: smooth)
    /// The throat, when the row's is known (all three 0 when it is not): the
    /// smallest distance between two neighbouring blades on this stream line's
    /// surface, m; the meridional abscissa where it is (as `m`); and the area
    /// of the whole row's throats, m2: z_full times the width integrated from
    /// hub to shroud, across the stream lines
    double throat_width;
    double throat_m;
    double throat_area;
} yams_loss_input;

/// yams_loss_model::flags
enum
{
    /// a model of centrifugal impellers: rows with 0 < r1 < r2 only (the root
    /// mean squares of the walls' radii at the edges)
    YAMS_LOSS_CENTRIFUGAL = 1,
    /// a model of rotors: refused on a row that does not rotate
    YAMS_LOSS_ROTOR = 2,
    /// a mean line model: it is asked on the middle stream line only, and its
    /// coefficient is taken on every stream line of the row
    YAMS_LOSS_MEAN_LINE = 4
};

typedef struct yams_loss_model
{
    const char *name;
    /// The row's loss coefficient on this stream line, 0 or more: the loss of
    /// total pressure relative to the row, taken at the leading edge's state,
    /// over the leading edge's relative total pressure less its static pressure,
    /// (pt1_rel - omega_bar (pt1_rel - p1)) / pt1_rel being the ratio of the
    /// trailing edge's relative total pressure to the one without loss (the
    /// entropy rise is that of this loss at the leading edge, wherever the
    /// trailing edge is). Not a number: outside the model's domain.
    double (*loss)(const yams_loss_input *);
    unsigned flags;
    /// What the model has to say of this input, as yams_slip_model::warning;
    /// yams asks it once a calculation is solved, on the stream lines the model
    /// is asked on
    int (*warning)(const yams_loss_input *, char *text, int size);
} yams_loss_model;

typedef struct yams_blade_models
{
    unsigned abi; ///< YAMS_BLADE_MODELS_ABI
    const char *name;
    const char *version;
    const yams_slip_model *slip;
    unsigned n_slip;
    const yams_weight_model *slip_distribution;
    unsigned n_slip_distribution;
    const yams_weight_model *incidence;
    unsigned n_incidence;
    const yams_deviation_model *deviation;
    unsigned n_deviation;
    /// The models taken when none is named (0: none)
    const char *default_slip;
    const char *default_slip_distribution;
    const char *default_incidence;
    const char *default_deviation;
    // (version 3)
    const yams_loss_model *loss;
    unsigned n_loss;
    const char *default_loss;
} yams_blade_models;

/// The function a plugin exports, named YAMS_BLADE_MODELS_ENTRY
typedef const yams_blade_models *(*yams_blade_models_entry)(void);
#define YAMS_BLADE_MODELS_ENTRY "yams_blade_models_plugin"

/// What the model of a span of the channel without blades gives
typedef struct yams_vaneless_output
{
    /// The span's loss coefficient, as yams_loss_model::loss: the loss of total
    /// pressure over the total pressure of the span's start less its static
    /// pressure, 0 or more
    double loss;
    /// What the span leaves of the angular momentum: r Vu at its end over r Vu at
    /// its start, in [0, 1] (1: none taken)
    double swirl;
} yams_vaneless_output;

/// The model of a span of the channel without blades (a row that is said
/// vaneless): between two stations the walls take total pressure and angular
/// momentum from the flow. It is given a stream line through the span as a loss
/// model is one through a blade row (yams_loss_input), from the span's start
/// (index 0) to its end (n - 1), with what a span without blades has of it: no
/// rotation, no blade (the counts, the thicknesses, the clearance and the
/// throat are 0), `k` the flow's own angles, and the row's roughness and
/// viscosity.
typedef struct yams_vaneless_model
{
    const char *name;
    /// Writes the span's loss coefficient and the angular momentum it leaves on
    /// this stream line. Not a number in either: outside the model's domain.
    void (*span)(const yams_loss_input *, yams_vaneless_output *);
    /// YAMS_LOSS_MEAN_LINE: asked on the middle stream line only, what it gives
    /// is taken on every stream line of the span
    unsigned flags;
    /// What the model has to say of this input, as yams_slip_model::warning
    int (*warning)(const yams_loss_input *, char *text, int size);
} yams_vaneless_model;

/// The version of the table below, yams_vaneless_models::abi
#define YAMS_VANELESS_MODELS_ABI 1u

/// The models of the spans without blades: a table of its own, that came after
/// yams_blade_models and leaves it as it is
typedef struct yams_vaneless_models
{
    unsigned abi; ///< YAMS_VANELESS_MODELS_ABI
    const yams_vaneless_model *models;
    unsigned n;
    const char *default_model; ///< the model taken when none is named (0: none)
} yams_vaneless_models;

/// A second function a plugin may export, named YAMS_VANELESS_MODELS_ENTRY: a
/// plugin without it has no such model, and a yams that came before it does not
/// look for it
typedef const yams_vaneless_models *(*yams_vaneless_models_entry)(void);
#define YAMS_VANELESS_MODELS_ENTRY "yams_vaneless_models_plugin"

#ifdef __cplusplus
} // extern "C"

#include <algorithm>
#include <cstdlib>
#include <mutex>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>
#if defined(_WIN32)
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#else
#include <dlfcn.h>
#endif

namespace yams::blade_models
{
    /// The name of the slip distribution yams has itself: the slip angle grows
    /// linearly from the leading edge
    inline constexpr std::string_view linear = "linear";

    namespace detail
    {
        /// A model's warning on an input, empty when it has none
        template <typename In>
        std::string warning_text(int (*warning)(const In *, char *, int), const In &in)
        {
            if (!warning)
                return {};
            // (whatever the function does of its contract: the text ends in the
            // buffer, at the length it returned at most, and no exception of a
            // table registered by the program leaves a calculation that is done)
            char text[1024] = {};
            try
            {
                const int n = warning(&in, text, int(sizeof text));
                if (n <= 0)
                    return {};
                text[std::min(size_t(n), sizeof text - 1)] = 0;
                return std::string(text);
            }
            catch (...)
            {
                return {};
            }
        }
    }

    struct SlipModel
    {
        std::string name;
        double (*sigma)(const yams_slip_input *){};
        unsigned flags{};
        int (*warning)(const yams_slip_input *, char *, int){};
        /// What the model has to say of this input (yams_slip_model::warning),
        /// empty when nothing
        std::string warn(const yams_slip_input &in) const { return detail::warning_text(warning, in); }
    };
    struct WeightModel
    {
        std::string name;
        double (*weight)(const double *, const double *, int, int, double){};
    };
    struct DeviationModel
    {
        std::string name;
        double (*deviation)(const yams_deviation_input *){};
        int (*warning)(const yams_deviation_input *, char *, int){};
        /// What the model has to say of this input (yams_deviation_model::warning),
        /// empty when nothing
        std::string warn(const yams_deviation_input &in) const { return detail::warning_text(warning, in); }
    };

    struct LossModel
    {
        std::string name;
        double (*loss)(const yams_loss_input *){};
        unsigned flags{};
        int (*warning)(const yams_loss_input *, char *, int){};
        /// What the model has to say of this input (yams_loss_model::warning),
        /// empty when nothing
        std::string warn(const yams_loss_input &in) const { return detail::warning_text(warning, in); }
    };

    struct VanelessModel
    {
        std::string name;
        void (*span)(const yams_loss_input *, yams_vaneless_output *){};
        unsigned flags{};
        int (*warning)(const yams_loss_input *, char *, int){};
        /// What the model has to say of this input (yams_vaneless_model::warning),
        /// empty when nothing
        std::string warn(const yams_loss_input &in) const { return detail::warning_text(warning, in); }
    };

    namespace detail
    {
        struct Registry
        {
            std::mutex mutex;
            std::vector<SlipModel> slip;
            std::vector<WeightModel> slip_distribution, incidence;
            std::vector<DeviationModel> deviation;
            std::vector<LossModel> loss;
            std::vector<VanelessModel> vaneless;
            std::string default_slip, default_slip_distribution, default_incidence, default_deviation, default_loss, default_vaneless;
            std::vector<std::string> plugins; ///< "name version" of each table registered
            bool env_read{false};
        };
        inline Registry &registry()
        {
            static Registry r;
            return r;
        }

        template <typename M>
        void put(std::vector<M> &list, M model)
        {
            for (auto &m : list)
                if (m.name == model.name)
                {
                    m = std::move(model);
                    return;
                }
            list.push_back(std::move(model));
        }

        inline void add(Registry &r, const yams_blade_models &t)
        {
            if (t.abi != YAMS_BLADE_MODELS_ABI)
                throw std::runtime_error("yams: blade models plugin " + std::string(t.name ? t.name : "?") + " has interface version " +
                                         std::to_string(t.abi) + ", this yams takes " + std::to_string(YAMS_BLADE_MODELS_ABI));
            for (unsigned k = 0; k < t.n_slip; k++)
                if (t.slip[k].name && t.slip[k].sigma)
                    put(r.slip, SlipModel{t.slip[k].name, t.slip[k].sigma, t.slip[k].flags, t.slip[k].warning});
            for (unsigned k = 0; k < t.n_slip_distribution; k++)
                if (t.slip_distribution[k].name && t.slip_distribution[k].weight)
                    put(r.slip_distribution, WeightModel{t.slip_distribution[k].name, t.slip_distribution[k].weight});
            for (unsigned k = 0; k < t.n_incidence; k++)
                if (t.incidence[k].name && t.incidence[k].weight)
                    put(r.incidence, WeightModel{t.incidence[k].name, t.incidence[k].weight});
            for (unsigned k = 0; k < t.n_deviation; k++)
                if (t.deviation[k].name && t.deviation[k].deviation)
                    put(r.deviation, DeviationModel{t.deviation[k].name, t.deviation[k].deviation, t.deviation[k].warning});
            for (unsigned k = 0; k < t.n_loss; k++)
                if (t.loss[k].name && t.loss[k].loss)
                    put(r.loss, LossModel{t.loss[k].name, t.loss[k].loss, t.loss[k].flags, t.loss[k].warning});
            auto set = [](std::string &d, const char *s) { if (s && *s) d = s; };
            set(r.default_slip, t.default_slip);
            set(r.default_slip_distribution, t.default_slip_distribution);
            set(r.default_incidence, t.default_incidence);
            set(r.default_deviation, t.default_deviation);
            set(r.default_loss, t.default_loss);
            r.plugins.push_back(std::string(t.name ? t.name : "?") + " " + (t.version ? t.version : ""));
        }

        inline void add(Registry &r, const yams_vaneless_models &t)
        {
            if (t.abi != YAMS_VANELESS_MODELS_ABI)
                throw std::runtime_error("yams: a table of vaneless span models has interface version " + std::to_string(t.abi) +
                                         ", this yams takes " + std::to_string(YAMS_VANELESS_MODELS_ABI));
            for (unsigned k = 0; k < t.n; k++)
                if (t.models[k].name && t.models[k].span)
                    put(r.vaneless, VanelessModel{t.models[k].name, t.models[k].span, t.models[k].flags, t.models[k].warning});
            if (t.default_model && *t.default_model)
                r.default_vaneless = t.default_model;
        }

        inline void load_into(Registry &r, const std::string &path)
        {
#if defined(_WIN32)
            HMODULE lib = LoadLibraryA(path.c_str());
            if (!lib)
                throw std::runtime_error("yams: cannot load the blade models plugin " + path + " (error " + std::to_string(GetLastError()) + ")");
            auto entry = reinterpret_cast<yams_blade_models_entry>(reinterpret_cast<void *>(GetProcAddress(lib, YAMS_BLADE_MODELS_ENTRY)));
            auto vaneless = reinterpret_cast<yams_vaneless_models_entry>(reinterpret_cast<void *>(GetProcAddress(lib, YAMS_VANELESS_MODELS_ENTRY)));
#else
            void *lib = dlopen(path.c_str(), RTLD_NOW | RTLD_LOCAL);
            if (!lib)
            {
                const char *why = dlerror();
                throw std::runtime_error("yams: cannot load the blade models plugin " + path + (why ? std::string(": ") + why : std::string()));
            }
            auto entry = reinterpret_cast<yams_blade_models_entry>(dlsym(lib, YAMS_BLADE_MODELS_ENTRY));
            auto vaneless = reinterpret_cast<yams_vaneless_models_entry>(dlsym(lib, YAMS_VANELESS_MODELS_ENTRY));
#endif
            if (!entry)
                throw std::runtime_error("yams: " + path + " is not a blade models plugin (no " YAMS_BLADE_MODELS_ENTRY ")");
            const yams_blade_models *t = entry();
            if (!t)
                throw std::runtime_error("yams: the blade models plugin " + path + " gave no table");
            // (both tables read before either is taken: a plugin is loaded whole
            // or not at all)
            const yams_vaneless_models *v = vaneless ? vaneless() : nullptr;
            if (v && v->abi != YAMS_VANELESS_MODELS_ABI)
                throw std::runtime_error("yams: the blade models plugin " + path + " has vaneless span models of interface version " +
                                         std::to_string(v->abi) + ", this yams takes " + std::to_string(YAMS_VANELESS_MODELS_ABI));
            add(r, *t);
            if (v)
                add(r, *v);
        }

        /// The registry, locked, the YAMS_BLADE_MODELS plugin loaded at the first call
        struct Locked
        {
            Registry &r;
            std::unique_lock<std::mutex> lock;
            Locked() : r(registry()), lock(r.mutex)
            {
                if (r.env_read)
                    return;
                r.env_read = true;
                if (const char *path = std::getenv("YAMS_BLADE_MODELS"); path && *path)
                    load_into(r, path);
            }
        };

        template <typename M>
        const M *find(const std::vector<M> &list, const std::string &fallback, std::string_view name)
        {
            const std::string_view key = name.empty() ? std::string_view(fallback) : name;
            if (key.empty())
                return nullptr;
            for (const auto &m : list)
                if (m.name == key)
                    return &m;
            return nullptr;
        }

        [[noreturn]] inline void missing(std::string_view kind, std::string_view name, bool any)
        {
            std::string what = "yams: ";
            what += name.empty() ? "no default " + std::string(kind) + " model" : std::string(kind) + " model '" + std::string(name) + "' not found";
            what += any ? "" : " (no blade models plugin is loaded: yams::blade_models::load, or the YAMS_BLADE_MODELS environment variable)";
            throw std::invalid_argument(what);
        }
    }

    /// Loads a plugin, a shared library exporting yams_blade_models_plugin. Its
    /// models replace those of the same name; it stays loaded.
    /// @throw std::runtime_error when it cannot be loaded or is not one
    inline void load(const std::string &path)
    {
        detail::Locked reg;
        detail::load_into(reg.r, path);
    }

    /// Registers a table of models made by the program itself (the table's strings
    /// are copied, its functions must stay)
    inline void register_models(const yams_blade_models &table)
    {
        detail::Locked reg;
        detail::add(reg.r, table);
    }

    /// Registers the models of spans without blades made by the program itself,
    /// as register_models
    inline void register_vaneless_models(const yams_vaneless_models &table)
    {
        detail::Locked reg;
        detail::add(reg.r, table);
    }

    /// "name version" of the plugins and tables registered, in order
    inline std::vector<std::string> plugins()
    {
        detail::Locked reg;
        return reg.r.plugins;
    }

    /// Whether any plugin or table is registered
    inline bool loaded() { return !plugins().empty(); }

    /// The names of the models of each kind
    inline std::vector<std::string> slip_names()
    {
        detail::Locked reg;
        std::vector<std::string> names;
        for (const auto &m : reg.r.slip)
            names.push_back(m.name);
        return names;
    }
    inline std::vector<std::string> slip_distribution_names()
    {
        detail::Locked reg;
        std::vector<std::string> names{std::string(linear)};
        for (const auto &m : reg.r.slip_distribution)
            names.push_back(m.name);
        return names;
    }
    inline std::vector<std::string> incidence_names()
    {
        detail::Locked reg;
        std::vector<std::string> names;
        for (const auto &m : reg.r.incidence)
            names.push_back(m.name);
        return names;
    }
    inline std::vector<std::string> deviation_names()
    {
        detail::Locked reg;
        std::vector<std::string> names;
        for (const auto &m : reg.r.deviation)
            names.push_back(m.name);
        return names;
    }

    inline std::vector<std::string> loss_names()
    {
        detail::Locked reg;
        std::vector<std::string> names;
        for (const auto &m : reg.r.loss)
            names.push_back(m.name);
        return names;
    }

    inline std::vector<std::string> vaneless_names()
    {
        detail::Locked reg;
        std::vector<std::string> names;
        for (const auto &m : reg.r.vaneless)
            names.push_back(m.name);
        return names;
    }

    /// The model of spans without blades `name`, or the default one for an empty
    /// name
    /// @throw std::invalid_argument when there is none
    inline VanelessModel vaneless(std::string_view name = {})
    {
        detail::Locked reg;
        if (const auto *m = detail::find(reg.r.vaneless, reg.r.default_vaneless, name))
            return *m;
        // (a table of such models alone counts as one loaded; a plugin without
        // any came before them)
        detail::missing("vaneless span", name, !reg.r.plugins.empty() || !reg.r.vaneless.empty());
    }

    /// The loss model `name`, or the default one for an empty name
    /// @throw std::invalid_argument when there is none
    inline LossModel loss(std::string_view name = {})
    {
        detail::Locked reg;
        if (const auto *m = detail::find(reg.r.loss, reg.r.default_loss, name))
            return *m;
        detail::missing("loss", name, !reg.r.plugins.empty());
    }

    /// The slip model `name`, or the default one for an empty name
    /// @throw std::invalid_argument when there is none
    inline SlipModel slip(std::string_view name = {})
    {
        detail::Locked reg;
        if (const auto *m = detail::find(reg.r.slip, reg.r.default_slip, name))
            return *m;
        detail::missing("slip", name, !reg.r.plugins.empty());
    }

    /// The slip distribution `name`; for an empty name the plugins' default one,
    /// or, without any, yams' own (linear). The linear one has no function.
    /// @throw std::invalid_argument for a name that is not found
    inline WeightModel slip_distribution(std::string_view name = {})
    {
        detail::Locked reg;
        if (name == linear || (name.empty() && reg.r.default_slip_distribution.empty()))
            return {std::string(linear), nullptr};
        if (const auto *m = detail::find(reg.r.slip_distribution, reg.r.default_slip_distribution, name))
            return *m;
        detail::missing("slip distribution", name, !reg.r.plugins.empty());
    }

    /// The incidence blending `name`, or the default one for an empty name
    /// @throw std::invalid_argument when there is none
    inline WeightModel incidence(std::string_view name = {})
    {
        detail::Locked reg;
        if (const auto *m = detail::find(reg.r.incidence, reg.r.default_incidence, name))
            return *m;
        detail::missing("incidence blending", name, !reg.r.plugins.empty());
    }

    /// The deviation model `name`, or the default one for an empty name
    /// @throw std::invalid_argument when there is none
    inline DeviationModel deviation(std::string_view name = {})
    {
        detail::Locked reg;
        if (const auto *m = detail::find(reg.r.deviation, reg.r.default_deviation, name))
            return *m;
        detail::missing("deviation", name, !reg.r.plugins.empty());
    }
}
#endif // __cplusplus
