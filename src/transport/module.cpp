#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "engine.h"
#include "multigroup.h"
#include "neutron.h"
#include "photon.h"

#include <chrono>
#include <optional>
#include <tuple>
#include <variant>

namespace py = pybind11;
using namespace transport;

namespace {

using Array3 = std::array<double, 3>;
Vec3 vec(const Array3& a) { return {a[0], a[1], a[2]}; }

template<class T>
T choose(const std::string& name, const std::vector<std::pair<const char*, T>>& options, const char* what) {
    for (const auto& [key, value]: options) {
        if (name == key) { return value; }
    }
    throw std::invalid_argument(std::string("unknown ") + what + " '" + name + "'");
}

Boundary boundary_from(const std::string& name) {
    return choose<Boundary>(name, {{"transmission", Boundary::Transmission}, {"vacuum", Boundary::Vacuum}, {"reflective", Boundary::Reflective}, {"periodic", Boundary::Periodic}}, "boundary");
}
Score score_from(const std::string& name) {
    return choose<Score>(name, {{"flux", Score::Flux}, {"total", Score::Total}, {"scatter", Score::Scatter}, {"absorption", Score::Absorption}, {"fission", Score::Fission}, {"nu-fission", Score::NuFission}, {"heating", Score::Heating}, {"current", Score::Current}}, "score");
}
Reaction reaction_from(const std::string& name) {
    return choose<Reaction>(name, {{"total", Reaction::Total}, {"scatter", Reaction::Scatter}, {"absorption", Reaction::Absorption}, {"capture", Reaction::Capture}, {"fission", Reaction::Fission}, {"coherent", Reaction::Coherent}, {"incoherent", Reaction::Incoherent}, {"photoelectric", Reaction::Photoelectric}, {"pair", Reaction::Pair}}, "reaction");
}

py::array_t<double> moments_array(const std::vector<Moments>& sums) {
    py::array_t<double> out({static_cast<py::ssize_t>(sums.size()), py::ssize_t{4}});
    static_assert(sizeof(Moments) == 4 * sizeof(double));
    std::copy_n(reinterpret_cast<const double*>(sums.data()), 4 * sums.size(), out.mutable_data());
    return out;
}

using Numbers = py::array_t<double, py::array::c_style | py::array::forcecast>;
std::vector<double> numbers(const Numbers& a) { return {a.data(), a.data() + a.size()}; }

// (x, y, breakpoints, interpolation laws); x is empty for a polynomial
using FunctionData = std::tuple<Numbers, Numbers, std::vector<int>, std::vector<int>>;
Neutron::Function function_from(const FunctionData& f) {
    return {numbers(std::get<0>(f)), numbers(std::get<1>(f)), std::get<2>(f), std::get<3>(f)};
}
// (start of each density, number of lines, linear interpolation, value, density, distribution function)
using DensityData = std::tuple<std::vector<int>, std::vector<int>, std::vector<int>, Numbers, Numbers, Numbers>;
Neutron::Densities densities_from(const DensityData& d) {
    Neutron::Densities out{std::get<0>(d), std::get<1>(d), std::get<2>(d), numbers(std::get<3>(d)), numbers(std::get<4>(d)), numbers(std::get<5>(d))};
    const std::size_t n = out.linear.size();
    bool valid = out.first.size() == n + 1 && out.discrete.size() == n && out.p.size() == out.x.size() && out.c.size() == out.x.size() && out.first.front() == 0 && out.first.back() == static_cast<int>(out.x.size());
    for (std::size_t i = 0; valid && i < n; ++i) { valid = out.first[i] < out.first[i + 1] && out.discrete[i] <= out.first[i + 1] - out.first[i]; }
    if (!valid) { throw std::invalid_argument("malformed table of probability densities"); }
    return out;
}
Neutron::Law law_from(const py::dict& d) {
    using Kind = Neutron::Law::Kind;
    Neutron::Law law;
    law.kind = choose<Kind>(d["kind"].cast<std::string>(), {{"elastic", Kind::Elastic}, {"level", Kind::Level}, {"continuous", Kind::Tabular}, {"correlated", Kind::Correlated}, {"kalbach-mann", Kind::Kalbach}, {"nbody", Kind::NBody}, {"maxwell", Kind::Maxwell}, {"evaporation", Kind::Evaporation}, {"watt", Kind::Watt}}, "neutron energy distribution");
    for (const auto& [name, member]: {std::pair<const char*, Neutron::Function Neutron::Law::*>{"probability", &Neutron::Law::probability}, {"theta", &Neutron::Law::theta}, {"b", &Neutron::Law::b}}) {
        if (d.contains(name)) { law.*member = function_from(d[name].cast<FunctionData>()); }
    }
    for (const auto& [name, member]: {std::pair<const char*, std::vector<double> Neutron::Law::*>{"angle_energy", &Neutron::Law::angle_energy}, {"energy", &Neutron::Law::energy}, {"r", &Neutron::Law::r}, {"a", &Neutron::Law::a}}) {
        if (d.contains(name)) { law.*member = numbers(d[name].cast<Numbers>()); }
    }
    for (const auto& [name, member]: {std::pair<const char*, Neutron::Densities Neutron::Law::*>{"angle", &Neutron::Law::angle}, {"out", &Neutron::Law::out}, {"cosines", &Neutron::Law::cosines}}) {
        if (d.contains(name)) { law.*member = densities_from(d[name].cast<DensityData>()); }
    }
    if (d.contains("stepwise")) { law.stepwise = d["stepwise"].cast<bool>(); }
    if (d.contains("constant")) { law.constant = d["constant"].cast<std::array<double, 4>>(); }
    const std::size_t points = law.out.x.size();
    const bool parameters = law.kind != Kind::Kalbach || (law.r.size() == points && law.a.size() == points);
    const bool tabulated = law.kind == Kind::Tabular || law.kind == Kind::Correlated || law.kind == Kind::Kalbach;
    if (law.angle_energy.size() != law.angle.linear.size() || law.energy.size() != law.out.linear.size() || tabulated == law.energy.empty() || !parameters || (law.kind == Kind::Correlated && law.cosines.linear.size() != points)) {
        throw std::invalid_argument("malformed neutron energy and angle distribution");
    }
    return law;
}

class Engine {
public:
    Model model;
    std::variant<std::monostate, Multigroup, Photon, Neutron> physics;
    bool ready = false;

    void finalize() {
        if (model.params.size() > static_cast<std::size_t>(MAX_PARAMS)) { throw std::invalid_argument("at most " + std::to_string(MAX_PARAMS) + " sensitivity parameters are supported"); }
        model.finalize();
        const int n = std::visit([](auto& p) {
            if constexpr (std::is_same_v<std::decay_t<decltype(p)>, std::monostate>) {
                return -1;
            } else {
                p.finalize();
                return p.n_materials();
            }
        },
                                 physics);
        if (n < 0) { throw std::invalid_argument("no physics model was set"); }
        const auto check = [n](int m) { if (m >= n) { throw std::invalid_argument("a cell refers to an unknown material"); } };
        for (const Cell& c: model.geometry.cells) {
            check(c.material);
            if (c.grid >= static_cast<int>(model.geometry.grids.size())) { throw std::invalid_argument("a cell refers to an unknown voxel grid"); }
        }
        for (const VoxelGrid& g: model.geometry.grids) {
            for (const int m: g.material) { check(m); }
        }
        ready = true;
    }

    double run(const Source& source, const RunOptions& options) {
        if (!ready) { throw std::runtime_error("finalize() was not called"); }
        const auto start = std::chrono::steady_clock::now();
        {
            const py::gil_scoped_release release;
            std::visit([&](auto& p) {
                using P = std::decay_t<decltype(p)>;
                if constexpr (!std::is_same_v<P, std::monostate>) {
                    Transport<P>(model, p).run(source, options, [] {
                        const py::gil_scoped_acquire acquire;
                        return PyErr_CheckSignals() != 0;
                    });
                }
            },
                       physics);
        }
        if (PyErr_Occurred()) { throw py::error_already_set(); }
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    }
};

}// namespace

PYBIND11_MODULE(_transport, m) {
    m.doc() = "Native Monte Carlo transport engine (does not use Geant4)";
    m.attr("MAX_PARAMS") = MAX_PARAMS;

    py::class_<Source>(m, "Source")
            .def(py::init<>())
            .def("point", [](Source& s, const Array3& r) { s.space = Source::Space::Point; s.center = vec(r); })
            .def("box", [](Source& s, const Array3& center, const Array3& half_size) { s.space = Source::Space::Box; s.center = vec(center); s.half_size = vec(half_size); })
            .def("shell", [](Source& s, const Array3& center, double inner, double outer) { s.space = Source::Space::Shell; s.center = vec(center); s.radius[0] = inner; s.radius[1] = outer; })
            .def("cylinder", [](Source& s, const Array3& center, const Array3& axis, double inner, double outer, double height) {
                s.space = Source::Space::Cylinder;
                s.center = vec(center);
                s.axis = unit(vec(axis));
                s.radius[0] = inner;
                s.radius[1] = outer;
                s.height = height;
            })
            .def("particles", [](Source& s, std::vector<double> xyz, std::vector<double> uvw, std::vector<double> energies, std::vector<double> weights) {
                s.space = Source::Space::Array;
                s.xyz = std::move(xyz);
                s.uvw = std::move(uvw);
                s.energies = std::move(energies);
                s.weights = std::move(weights);
            })
            .def("isotropic", [](Source& s) { s.angle = Source::Angle::Isotropic; })
            .def("beam", [](Source& s, const Array3& u) { s.angle = Source::Angle::Beam; s.direction = unit(vec(u)); })
            .def("cone", [](Source& s, const Array3& u, double cos_max) { s.angle = Source::Angle::Cone; s.direction = unit(vec(u)); s.cos_max = cos_max; })
            .def("energy", [](Source& s, const std::string& kind, std::vector<double> e, std::vector<double> p) {
                s.energy = choose<Source::Energy>(kind, {{"discrete", Source::Energy::Discrete}, {"tabular", Source::Energy::Tabular}, {"histogram", Source::Energy::Histogram}}, "energy distribution");
                s.e = std::move(e);
                s.p = std::move(p);
            })
            .def("watt", [](Source& s, double a, double b) { s.energy = Source::Energy::Watt; s.a = a; s.b = b; })
            .def("maxwell", [](Source& s, double t) { s.energy = Source::Energy::Maxwell; s.a = t; })
            .def("finalize", &Source::finalize);

    py::class_<Engine>(m, "Engine")
            .def(py::init<>())
            .def("add_surface", [](Engine& e, const std::string& type, const Array3& p, const Array3& axis, double c, const std::vector<double>& q, const std::string& boundary) {
                Surface s;
                s.type = choose<Surface::Type>(type, {{"plane", Surface::Type::Plane}, {"sphere", Surface::Type::Sphere}, {"cylinder", Surface::Type::Cylinder}, {"cone", Surface::Type::Cone}, {"quadric", Surface::Type::Quadric}}, "surface");
                s.p = vec(p);
                s.axis = vec(axis);
                s.c = c;
                if (s.type == Surface::Type::Quadric) {
                    if (q.size() != 10) { throw std::invalid_argument("a quadric needs 10 coefficients"); }
                    std::copy(q.begin(), q.end(), s.q.begin());
                    s.axis = {0, 0, 1};
                } else if (s.type != Surface::Type::Sphere) {
                    const double length = norm(s.axis);
                    if (!(length > 0)) { throw std::invalid_argument("a surface axis must not be zero"); }
                    s.axis = s.axis * (1 / length);
                    if (s.type == Surface::Type::Plane) { s.c /= length; }
                }
                if (s.type == Surface::Type::Cone && !q.empty()) { s.radius = q[0]; }
                s.boundary = boundary_from(boundary);
                e.model.geometry.surfaces.push_back(s);
                return e.model.geometry.surfaces.size() - 1;
            })
            .def("set_periodic", [](Engine& e, int a, int b, const Array3& shift) {
                auto& s = e.model.geometry.surfaces;
                s.at(a).periodic = b;
                s.at(b).periodic = a;
                s.at(a).shift = vec(shift);
                s.at(b).shift = vec(shift) * -1.0;
            })
            .def("add_cell", [](Engine& e, std::vector<int> rpn, int material, double density, int grid) {
                Cell c;
                c.rpn = std::move(rpn);
                c.material = material;
                c.density = density;
                c.grid = grid;
                e.model.geometry.cells.push_back(std::move(c));
                return e.model.geometry.cells.size() - 1;
            })
            .def("add_grid", [](Engine& e, const Array3& lower, const Array3& spacing, const std::array<int, 3>& shape, std::vector<std::int32_t> material, std::vector<double> density, bool delta) {
                VoxelGrid g;
                g.lower = vec(lower);
                g.spacing = vec(spacing);
                g.shape = shape;
                g.material = std::move(material);
                g.density = std::move(density);
                g.delta = delta;
                const std::size_t n = static_cast<std::size_t>(shape[0]) * shape[1] * shape[2];
                if (g.material.size() != n || (!g.density.empty() && g.density.size() != n)) { throw std::invalid_argument("voxel arrays do not match the grid shape"); }
                e.model.geometry.grids.push_back(std::move(g));
                return e.model.geometry.grids.size() - 1;
            })
            .def("set_multigroup", [](Engine& e, int groups) {
                Multigroup p;
                p.groups = groups;
                e.physics = std::move(p);
            })
            .def("add_multigroup_material", [](Engine& e, std::vector<double> total, std::vector<double> capture, std::vector<double> fission, std::vector<double> nu_fission, std::vector<double> chi, std::vector<double> scatter, std::vector<double> mubar) {
                auto& p = std::get<Multigroup>(e.physics);
                p.materials.push_back({std::move(total), std::move(capture), std::move(fission), std::move(nu_fission), std::move(chi), std::move(scatter), std::move(mubar), {}, {}, {}});
            })
            .def("set_photon", [](Engine& e) { e.physics = Photon{}; })
            .def("add_photon_element", [](Engine& e, std::vector<double> energy, std::vector<double> coherent, std::vector<double> incoherent, std::vector<double> photoelectric, std::vector<double> pair, std::vector<double> sf_x, std::vector<double> sf, std::vector<double> ff_x, std::vector<double> ff) {
                Photon::Element x;
                x.E = std::move(energy);
                x.coherent = std::move(coherent);
                x.incoherent = std::move(incoherent);
                x.photoelectric = std::move(photoelectric);
                x.pair = std::move(pair);
                x.sf_x = std::move(sf_x);
                x.sf_s = std::move(sf);
                x.ff_x = std::move(ff_x);
                x.ff_f = std::move(ff);
                auto& p = std::get<Photon>(e.physics);
                p.elements.push_back(std::move(x));
                return p.elements.size() - 1;
            })
            .def("add_photon_shell", [](Engine& e, int element, double binding, int threshold, const std::vector<double>& xs, const std::vector<std::array<double, 4>>& transitions) {
                Photon::Shell s;
                s.binding = binding;
                s.threshold = threshold;
                for (const double x: xs) { s.xs.push_back(x > 0 ? std::log(x) : -INF); }
                double sum = 0;
                for (const auto& t: transitions) { sum += t[3]; }
                double cdf = 0;
                for (const auto& t: transitions) { s.transitions.push_back({static_cast<int>(t[0]), static_cast<int>(t[1]), t[2], (cdf += t[3]) / sum}); }
                std::get<Photon>(e.physics).elements.at(element).shells.push_back(std::move(s));
            })
            .def("add_photon_material", [](Engine& e, std::vector<int> elements, std::vector<double> densities) {
                std::get<Photon>(e.physics).materials.push_back({std::move(elements), std::move(densities)});
            })
            .def("set_neutron", [](Engine& e) { e.physics = Neutron{}; })
            .def("add_nuclide", [](Engine& e, std::uint64_t label, double awr, double kT, const Numbers& energy, const Numbers& scatter, const Numbers& capture, const Numbers& fission, const Numbers& elastic, const Numbers& heating, const std::optional<FunctionData>& nu, const py::dict& elastic_law) {
                Neutron::Nuclide n;
                n.label = label;
                n.awr = awr;
                n.kT = kT;
                n.energy = numbers(energy);
                n.scatter = numbers(scatter);
                n.capture = numbers(capture);
                n.fission = numbers(fission);
                n.elastic = numbers(elastic);
                n.heating = numbers(heating);
                for (const auto* x: {&n.scatter, &n.capture, &n.fission, &n.elastic, &n.heating}) {
                    if (n.energy.size() < 2 || x->size() != n.energy.size()) { throw std::invalid_argument("cross sections do not match the energy grid"); }
                }
                if (nu) { n.nu = function_from(*nu); }
                n.elastic_law = law_from(elastic_law);
                auto& p = std::get<Neutron>(e.physics);
                p.nuclides.push_back(std::move(n));
                return p.nuclides.size() - 1;
            })
            .def("add_neutron_channel", [](Engine& e, int nuclide, bool fission, bool center_of_mass, int threshold, const Numbers& xs, const std::vector<std::pair<FunctionData, std::vector<py::dict>>>& products) {
                Neutron::Channel c;
                c.center_of_mass = center_of_mass;
                c.threshold = threshold;
                c.xs = numbers(xs);
                for (const auto& [yield, laws]: products) {
                    Neutron::Product product;
                    product.yield = function_from(yield);
                    for (const py::dict& d: laws) { product.laws.push_back(law_from(d)); }
                    if (product.laws.empty()) { throw std::invalid_argument("a reaction product has no distribution"); }
                    c.products.push_back(std::move(product));
                }
                if (c.products.empty()) { throw std::invalid_argument("a neutron channel needs products"); }
                auto& n = std::get<Neutron>(e.physics).nuclides.at(nuclide);
                (fission ? n.fissions : n.inelastic).push_back(std::move(c));
            })
            .def("set_probability_tables", [](Engine& e, int nuclide, const Numbers& energy, int bands, bool logarithmic, bool factors, const Numbers& cdf, const Numbers& elastic, const Numbers& fission, const Numbers& capture, const Numbers& inelastic) {
                auto& u = std::get<Neutron>(e.physics).nuclides.at(nuclide).urr;
                u = {numbers(energy), bands, logarithmic, factors, numbers(cdf), numbers(elastic), numbers(fission), numbers(capture), numbers(inelastic)};
                for (const auto* x: {&u.cdf, &u.elastic, &u.fission, &u.capture}) {
                    if (x->size() != u.energy.size() * bands) { throw std::invalid_argument("malformed probability tables"); }
                }
            })
            .def("add_thermal_table", [](Engine& e, double energy_max, const FunctionData& inelastic, const py::dict& d) {
                Neutron::Thermal t;
                t.energy_max = energy_max;
                t.inelastic = function_from(inelastic);
                for (const auto& [name, member]: {std::pair<const char*, std::vector<double> Neutron::Thermal::*>{"energy", &Neutron::Thermal::energy}, {"energy_out", &Neutron::Thermal::energy_out}, {"mu", &Neutron::Thermal::mu}, {"edges", &Neutron::Thermal::edges}, {"factors", &Neutron::Thermal::factors}, {"elastic_mu", &Neutron::Thermal::elastic_mu}}) {
                    if (d.contains(name)) { t.*member = numbers(d[name].cast<Numbers>()); }
                }
                for (const auto& [name, member]: {std::pair<const char*, int Neutron::Thermal::*>{"n_out", &Neutron::Thermal::n_out}, {"n_mu", &Neutron::Thermal::n_mu}, {"n_elastic_mu", &Neutron::Thermal::n_elastic_mu}}) {
                    if (d.contains(name)) { t.*member = d[name].cast<int>(); }
                }
                for (const auto& [name, member]: {std::pair<const char*, double Neutron::Thermal::*>{"bound_xs", &Neutron::Thermal::bound_xs}, {"debye_waller", &Neutron::Thermal::debye_waller}}) {
                    if (d.contains(name)) { t.*member = d[name].cast<double>(); }
                }
                if (d.contains("skewed")) { t.skewed = d["skewed"].cast<bool>(); }
                if (d.contains("out")) { t.out = densities_from(d["out"].cast<DensityData>()); }
                if (d.contains("incoherent")) { t.incoherent = function_from(d["incoherent"].cast<FunctionData>()); }
                const std::size_t rows = t.n_out > 0 ? t.energy.size() * t.n_out : t.out.x.size();
                const std::size_t tables = t.n_out > 0 ? t.energy.size() : t.out.linear.size();
                if (t.energy.size() < 2 || tables != t.energy.size() || t.n_mu < 1 || t.mu.size() != rows * t.n_mu || (t.n_out > 0 && t.energy_out.size() != rows) || t.elastic_mu.size() != t.incoherent.x.size() * t.n_elastic_mu || t.edges.size() != t.factors.size()) {
                    throw std::invalid_argument("malformed thermal scattering table");
                }
                auto& p = std::get<Neutron>(e.physics);
                p.tables.push_back(std::move(t));
                return p.tables.size() - 1;
            })
            .def("add_neutron_material", [](Engine& e, std::vector<int> nuclides, std::vector<double> densities, std::vector<int> thermal) {
                auto& p = std::get<Neutron>(e.physics);
                for (const int i: nuclides) { static_cast<void>(p.nuclides.at(i)); }
                p.materials.push_back({std::move(nuclides), std::move(densities), std::move(thermal)});
            })
            .def("add_param", [](Engine& e, int material, int component, const std::string& reaction, double e_min, double e_max) {
                e.model.params.push_back({material, component, reaction_from(reaction), e_min, e_max});
            })
            .def("add_tally", [](Engine& e, const std::string& kind, const std::string& score, const std::string& estimator, std::vector<int> bins, const Array3& lower, const Array3& spacing, const std::array<int, 3>& shape, const std::vector<Array3>& points, double exclusion, bool collided_only, std::vector<double> energy, std::vector<double> response_energy, std::vector<double> response, bool derivatives) {
                Tally t;
                t.kind = choose<Tally::Kind>(kind, {{"cell", Tally::Kind::Cell}, {"mesh", Tally::Kind::Mesh}, {"surface", Tally::Kind::Surface}, {"point", Tally::Kind::Point}, {"global", Tally::Kind::Global}}, "tally");
                t.score = score_from(score);
                t.collision_estimator = estimator == "collision";
                t.bins = std::move(bins);
                t.lower = vec(lower);
                t.spacing = vec(spacing);
                t.shape = shape;
                for (const Array3& p: points) { t.points.push_back(vec(p)); }
                t.exclusion = exclusion;
                t.collided_only = collided_only;
                t.energy = std::move(energy);
                t.response_energy = std::move(response_energy);
                t.response = std::move(response);
                t.derivatives = derivatives;
                e.model.tallies.push_back(std::move(t));
                return e.model.tallies.size() - 1; }, py::kw_only(), py::arg("kind"), py::arg("score"), py::arg("estimator"), py::arg("bins"), py::arg("lower"), py::arg("spacing"), py::arg("shape"), py::arg("points"), py::arg("exclusion"), py::arg("collided_only"), py::arg("energy"), py::arg("response_energy"), py::arg("response"), py::arg("derivatives"))
            .def("set_options", [](Engine& e, std::uint64_t seed, int threads, bool survival_biasing, double weight_cutoff, double weight_survive, double energy_cutoff) {
                Settings& s = e.model.settings;
                s.seed = seed;
                s.threads = threads;
                s.survival_biasing = survival_biasing;
                s.weight_cutoff = weight_cutoff;
                s.weight_survive = weight_survive;
                s.energy_cutoff = energy_cutoff; })
            .def("set_weight_windows", [](Engine& e, const Array3& lower, const Array3& spacing, const std::array<int, 3>& shape, std::vector<double> energy, std::vector<double> bound, double upper_ratio, double survival_ratio, int max_split) {
                WeightWindows w;
                w.lower = vec(lower);
                w.spacing = vec(spacing);
                w.shape = shape;
                w.energy = std::move(energy);
                w.bound = std::move(bound);
                w.upper_ratio = upper_ratio;
                w.survival_ratio = survival_ratio;
                w.max_split = max_split;
                if (!w.bound.empty() && static_cast<int>(w.bound.size()) != w.size()) { throw std::invalid_argument("weight window bounds do not match the mesh"); }
                e.model.windows = std::move(w); })
            .def("set_generator", [](Engine& e, const Array3& lower, const Array3& spacing, const std::array<int, 3>& shape, std::vector<double> energy, int tally) {
                e.model.generator.lower = vec(lower);
                e.model.generator.spacing = vec(spacing);
                e.model.generator.shape = shape;
                e.model.generator.energy = std::move(energy);
                e.model.generator_tally = tally;
                e.model.generate = true;
                e.model.reset_generator(); })
            .def("clear_generator", [](Engine& e) {
                e.model.generate = false;
                e.model.reset_generator(); })
            .def("generator_sums", [](const Engine& e) { return py::make_tuple(py::array_t<double>(e.model.generator_weight.size(), e.model.generator_weight.data()),
                                                                               py::array_t<double>(e.model.generator_score.size(), e.model.generator_score.data())); })
            .def("record_surfaces", [](Engine& e, std::vector<int> surfaces, std::size_t limit) {
                e.model.record_surfaces = std::move(surfaces);
                e.model.max_records = limit; })
            .def("finalize", &Engine::finalize)
            .def("reset", [](Engine& e) { e.model.reset(); })
            .def("run", [](Engine& e, const Source& source, std::uint64_t histories, std::uint64_t first, std::uint64_t stage) {
                RunOptions o;
                o.histories = histories;
                o.first = first;
                o.stage = stage;
                return e.run(source, o); })
            .def("run_cycle", [](Engine& e, const Source& source, std::uint64_t histories, std::uint64_t stage, double k, bool active, std::uint64_t label) {
                RunOptions o;
                o.histories = histories;
                o.stage = stage;
                o.eigenvalue = true;
                o.k = k;
                o.tally = active;
                o.label = label;
                e.model.sites.clear();
                const Counters before = e.model.counters;
                const std::size_t recorded = e.model.records.size();
                try {
                    e.run(source, o);
                } catch (...) {// results contain complete cycles only
                    e.model.records.erase(e.model.records.begin() + static_cast<std::ptrdiff_t>(recorded), e.model.records.end());
                    e.model.counters = before;
                    throw;
                }
                if (active) { e.model.end_cycle(static_cast<double>(histories)); }
                const auto& sites = e.model.sites;
                py::array_t<double> out({static_cast<py::ssize_t>(sites.size()), py::ssize_t{5}});
                double* data = out.mutable_data();
                for (const Site& s: sites) {
                    for (const double x: {s.r.x, s.r.y, s.r.z, s.E, s.w}) { *data++ = x; }
                }
                const Counters& c = e.model.counters;
                return py::make_tuple((c.k_collision - before.k_collision) / histories, (c.k_track - before.k_track) / histories, out); })
            .def("moments", [](const Engine& e, std::size_t t) { return moments_array(e.model.sums.at(t)); })
            .def("total_moments", [](const Engine& e, std::size_t t) {
                const Moments& s = e.model.totals.at(t);
                return std::array<double, 4>{s.s1, s.s2, s.s3, s.s4}; })
            .def("cycle_scores", [](const Engine& e, std::size_t t) {
                const auto& x = e.model.last_cycle.at(t);
                return py::array_t<double>(x.size(), x.data()); })
            .def("largest_scores", [](const Engine& e, std::size_t t) { return e.model.largest.at(t); })
            .def_property_readonly("samples", [](const Engine& e) { return e.model.samples; })
            .def("load", [](Engine& e, std::uint64_t samples, const std::vector<py::array_t<double, py::array::c_style | py::array::forcecast>>& moments, const std::vector<std::array<double, 4>>& totals, const std::vector<std::vector<double>>& largest) {
                Model& model = e.model;
                if (moments.size() != model.sums.size() || totals.size() != model.sums.size() || largest.size() != model.sums.size()) { throw std::invalid_argument("the checkpoint belongs to a different set of tallies"); }
                for (std::size_t t = 0; t < moments.size(); ++t) {
                    if (static_cast<std::size_t>(moments[t].size()) != 4 * model.sums[t].size()) { throw std::invalid_argument("the checkpoint belongs to a different set of tallies"); }
                }
                for (std::size_t t = 0; t < moments.size(); ++t) {
                    std::copy_n(moments[t].data(), moments[t].size(), reinterpret_cast<double*>(model.sums[t].data()));
                    model.totals[t] = {totals[t][0], totals[t][1], totals[t][2], totals[t][3]};
                    model.largest[t] = largest[t];
                }
                model.samples = samples; })
            .def("set_counters", [](Engine& e, std::uint64_t collisions, std::uint64_t crossings, std::uint64_t lost, std::uint64_t truncated, std::uint64_t splits, std::uint64_t roulettes, std::uint64_t dropped, double leakage, double source_weight, const std::string& lost_message) {
                Counters c;
                c.collisions = collisions;
                c.crossings = crossings;
                c.lost = lost;
                c.truncated = truncated;
                c.splits = splits;
                c.roulettes = roulettes;
                c.dropped = dropped;
                c.leakage = leakage;
                c.source_weight = source_weight;
                e.model.counters = c;
                e.model.lost_message = lost_message; }, py::kw_only(), py::arg("collisions"), py::arg("crossings"), py::arg("lost"), py::arg("truncated"), py::arg("splits"), py::arg("roulettes"), py::arg("dropped"), py::arg("leakage"), py::arg("source_weight"), py::arg("lost_message"))
            .def("counters", [](const Engine& e) {
                const Counters& c = e.model.counters;
                py::dict d;
                d["collisions"] = c.collisions;
                d["crossings"] = c.crossings;
                d["lost"] = c.lost;
                d["truncated"] = c.truncated;
                d["splits"] = c.splits;
                d["roulettes"] = c.roulettes;
                d["dropped"] = c.dropped;
                d["leakage"] = c.leakage;
                d["source_weight"] = c.source_weight;
                d["lost_message"] = e.model.lost_message;
                return d; })
            .def("crossings", [](const Engine& e) {
                const auto& records = e.model.records;
                py::array_t<double> out({static_cast<py::ssize_t>(records.size()), py::ssize_t{11}});
                double* data = out.mutable_data();
                for (const Crossing& c: records) {
                    for (const double x: {c.r.x, c.r.y, c.r.z, c.u.x, c.u.y, c.u.z, c.E, c.w, static_cast<double>(c.surface), static_cast<double>(c.history), c.repeat ? 1.0 : 0.0}) { *data++ = x; }
                }
                return out; })
            .def("load_crossings", [](Engine& e, const py::array_t<double, py::array::c_style | py::array::forcecast>& rows) {
                if (rows.ndim() != 2 || rows.shape(1) != 11) { throw std::invalid_argument("malformed list of crossings"); }
                e.model.records.clear();
                const double* x = rows.data();
                for (py::ssize_t i = 0; i < rows.shape(0); ++i, x += 11) {
                    e.model.records.push_back({{x[0], x[1], x[2]}, {x[3], x[4], x[5]}, x[6], x[7], static_cast<int>(x[8]), static_cast<std::uint64_t>(x[9]), x[10] != 0});
                } })
            .def("set_max_records", [](Engine& e, std::size_t limit) { e.model.max_records = limit; })
            .def("set_threads", [](Engine& e, int threads) { e.model.settings.threads = threads; })
            .def("find_cell", [](const Engine& e, const Array3& r, const Array3& u) { return e.model.geometry.find(vec(r), vec(u)); })
            .def("containing_cells", [](const Engine& e, const Array3& r) {
                std::vector<int> found;
                const auto& g = e.model.geometry;
                for (std::size_t i = 0; i < g.cells.size(); ++i) {
                    if (g.contains(g.cells[i], vec(r), Vec3{0.8017837257372732, 0.5345224838248488, 0.2672612419124244})) { found.push_back(static_cast<int>(i)); }
                }
                return found; })
            .def("cross_sections", [](const Engine& e, int material, const std::vector<double>& energies) {
                // macroscopic cross sections (1/cm): total, scatter, capture, fission, nu-fission, coherent, incoherent, pair, heating
                py::array_t<double> out({static_cast<py::ssize_t>(energies.size()), py::ssize_t{9}});
                double* data = out.mutable_data();
                std::visit([&](const auto& p) {
                    if constexpr (!std::is_same_v<std::decay_t<decltype(p)>, std::monostate>) {
                        if (material < 0 || material >= p.n_materials()) { throw std::out_of_range("unknown material"); }
                        for (const double E: energies) {
                            Particle particle;
                            particle.E = E;
                            particle.g = static_cast<int>(E);
                            Xs xs;
                            p.lookup(material, particle, true, xs);
                            const Parts& s = xs.parts;
                            for (const double x: {xs.total, s.scatter, s.capture, s.fission, s.nu_fission, s.coherent, s.incoherent, s.pair, s.heating}) { *data++ = x; }
                        }
                    } },
                           e.physics);
                return out; });
}
