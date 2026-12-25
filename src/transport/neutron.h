#pragma once

#include "physics.h"
#include "source.h"

#include <algorithm>
#include <cstring>

namespace transport {

// Neutrons with pointwise (continuous-energy) evaluated data. The sampling rules
// are those that the ACE format prescribes, so results can be compared one to one
// with OpenMC and MCNP; OpenMC (MIT licence) served as documentation for the HDF5
// layout, the unit-base interpolation of tabulated spectra, the smearing of
// discrete thermal cosines, the skewed weights and the energy shift of thermal spectra,
// and the probability tables.
class Neutron {
public:
    static constexpr bool NEXT_EVENT = false;

    // Position of v in an ascending table: between points i and i + 1, at fraction f.
    struct Bracket {
        int i = 0;
        double f = 0;
        // Point i or i + 1, chosen at random with the interpolation weights.
        int choose(Rng& rng) const { return rng() < f ? i + 1 : i; }
    };
    static Bracket bracket(const std::vector<double>& x, double v) {
        if (x.size() < 2 || v <= x.front()) { return {}; }
        const int i = find_interval(x, v);
        return {i, v >= x.back() ? 1.0 : (v - x[i]) / (x[i + 1] - x[i])};
    }

    // Function of the incident energy: tabulated with ENDF interpolation laws, or a
    // polynomial with coefficients y when x is empty.
    struct Function {
        std::vector<double> x, y;
        std::vector<int> breaks, laws;// each law holds up to point number `break`, from 1

        double operator()(double v) const {
            if (x.empty()) {
                double sum = 0;
                for (std::size_t i = y.size(); i-- > 0;) { sum = sum * v + y[i]; }
                return sum;
            }
            if (v <= x.front()) { return y.front(); }
            if (v >= x.back()) { return y.back(); }
            const int i = find_interval(x, v);
            int law = 2;
            for (std::size_t r = 0; r < breaks.size(); ++r) {
                law = laws[r];
                if (i + 1 < breaks[r]) { break; }
            }
            const double a = y[i], b = y[i + 1];
            if (law == 1) { return a; }
            const double f = law == 3 || law == 5 ? std::log(v / x[i]) / std::log(x[i + 1] / x[i]) : (v - x[i]) / (x[i + 1] - x[i]);
            return law >= 4 && a > 0 && b > 0 ? a * std::pow(b / a, f) : a + f * (b - a);
        }
    };

    // Tabulated probability densities stored back to back.
    struct Densities {
        std::vector<int> first;   // start of each density, and the end of the last
        std::vector<int> discrete;// number of lines that precede its continuous part
        std::vector<int> linear;  // interpolation between points: linear, otherwise constant
        std::vector<double> x, p, c;

        struct Sample {
            double value;
            int k;      // index of the line or of the lower end of the interval
            double rest;// probability between point k and the sampled value
            bool line, linear;
        };
        int count() const { return static_cast<int>(first.size()) - 1; }
        double lowest(int i) const { return x[first[i] + discrete[i]]; }
        double highest(int i) const { return x[first[i + 1] - 1]; }

        Sample sample(int i, Rng& rng) const {
            const double xi = rng();
            const auto cdf = c.begin();
            const int start = first[i] + discrete[i], end = first[i + 1];
            if (discrete[i] > 0 && (start == end || xi < c[start - 1])) {
                const int k = static_cast<int>(std::upper_bound(cdf + first[i], cdf + start - 1, xi) - cdf);
                return {x[k], k, 0, true, false};
            }
            if (end - start < 2) { return {x[start], start, 0, true, false}; }
            const int k = std::max(static_cast<int>(std::upper_bound(cdf + start, cdf + end - 1, xi) - cdf) - 1, start);
            const double rest = std::max(xi - c[k], 0.0), width = x[k + 1] - x[k];
            const double slope = linear[i] && width > 0 ? (p[k + 1] - p[k]) / width : 0;
            // solve p t + slope t^2 / 2 = rest without cancellation
            const double divisor = p[k] + std::sqrt(std::max(p[k] * p[k] + 2 * slope * rest, 0.0));
            return {x[k] + (divisor > 0 ? std::min(2 * rest / divisor, width) : 0), k, rest, false, linear[i] != 0};
        }
    };

    // Distribution of the outgoing energy and scattering cosine of a neutron.
    struct Law {
        enum class Kind { Elastic,
                          Level,
                          Tabular,
                          Correlated,
                          Kalbach,
                          NBody,
                          Maxwell,
                          Evaporation,
                          Watt };
        Kind kind = Kind::Elastic;
        Function probability;// of this law, where a reaction has several
        std::vector<double> angle_energy;
        Densities angle;// empty: isotropic

        std::vector<double> energy;// incident energies of the tabulated laws
        bool stepwise = false;     // no interpolation between incident energies
        Densities out;
        std::vector<double> r, a;        // Kalbach-Mann parameters at each point of `out`
        Densities cosines;               // correlated: one density for each point of `out`
        Function theta, b;               // Maxwell, evaporation; a and b of the Watt spectrum
        std::array<double, 4> constant{};// Level: threshold, mass ratio; spectra: restriction
                                         // energy; NBody: bodies, total mass, target mass, Q

        double cosine(double E, Rng& rng) const {
            if (angle_energy.empty()) { return 2 * rng() - 1; }
            return angle.sample(bracket(angle_energy, E).choose(rng), rng).value;
        }

        double sample(double E, double& mu, Rng& rng) const {
            switch (kind) {
                case Kind::Elastic:
                    mu = cosine(E, rng);
                    return E;
                case Kind::Level:
                    mu = cosine(E, rng);
                    return constant[1] * (E - constant[0]);
                case Kind::NBody:
                    mu = 2 * rng() - 1;
                    return n_body(E, rng);
                case Kind::Tabular:
                    mu = cosine(E, rng);
                    return tabulated(E, rng).value;
                case Kind::Correlated: {
                    const Densities::Sample s = tabulated(E, rng);
                    // the density of the nearer point in terms of probability
                    const bool upper = s.linear && s.rest >= out.c[s.k + 1] - out.c[s.k] - s.rest;
                    mu = cosines.sample(upper ? s.k + 1 : s.k, rng).value;
                    return s.value;
                }
                case Kind::Kalbach: {
                    double f;
                    const Densities::Sample s = tabulated(E, rng, &f);
                    const double R = r[s.k] + (f > 0 ? f * (r[s.k + 1] - r[s.k]) : 0), A = a[s.k] + (f > 0 ? f * (a[s.k + 1] - a[s.k]) : 0);
                    const bool symmetric = rng() > R;
                    const double xi = rng();
                    if (A < 1e-6) {
                        mu = 2 * xi - 1;
                    } else if (symmetric) {
                        mu = std::asinh((2 * xi - 1) * std::sinh(A)) / A;
                    } else {
                        mu = 1 + std::log(xi + (1 - xi) * std::exp(-2 * A)) / A;
                    }
                    return s.value;
                }
                case Kind::Maxwell:
                case Kind::Evaporation:
                case Kind::Watt:
                    mu = cosine(E, rng);
                    return spectrum(E, rng);
            }
            return E;
        }

    private:
        // Spectra at the two nearest incident energies are stretched to the range of
        // energies interpolated between them. `fraction`: position between the points
        // k and k + 1 of the sampled spectrum, zero where it is constant in between.
        Densities::Sample tabulated(double E, Rng& rng, double* fraction = nullptr) const {
            const Bracket at = bracket(energy, E);
            const int i = stepwise ? (at.f < 1 ? at.i : at.i + 1) : at.choose(rng);
            Densities::Sample s = out.sample(i, rng);
            if (fraction) { *fraction = s.linear ? (s.value - out.x[s.k]) / (out.x[s.k + 1] - out.x[s.k]) : 0; }
            if (s.line || stepwise || out.count() < 2) { return s; }
            const double low = (1 - at.f) * out.lowest(at.i) + at.f * out.lowest(at.i + 1);
            const double high = (1 - at.f) * out.highest(at.i) + at.f * out.highest(at.i + 1);
            const double width = out.highest(i) - out.lowest(i);
            if (width > 0) { s.value = low + (s.value - out.lowest(i)) * (high - low) / width; }
            return s;
        }

        static double maxwell(double T, Rng& rng) {
            const double c = std::cos(0.5 * PI * rng());
            return -T * (std::log(rng()) + std::log(rng()) * c * c);
        }
        double spectrum(double E, Rng& rng) const {
            const double limit = E - constant[0], T = theta(E);
            if (!(limit > 0)) { return 0; }
            if (kind == Kind::Evaporation) {
                const double y = limit / T, v = -std::expm1(-y);
                while (true) {
                    const double t = -std::log1p(-v * rng()) - std::log1p(-v * rng());
                    if (t <= y) { return t * T; }
                }
            }
            for (int i = 0; i < 100000; ++i) {
                double out_energy = maxwell(T, rng);
                if (kind == Kind::Watt) {
                    const double s = T * T * b(E);
                    out_energy += 0.25 * s + (2 * rng() - 1) * std::sqrt(s * out_energy);
                }
                if (out_energy <= limit) { return out_energy; }
            }
            return limit * rng();// just above the threshold, where hardly any sample fits
        }
        double n_body(double E, Rng& rng) const {
            const double total = constant[1], A = constant[2];
            const double E_max = (total - 1) / total * (A / (A + 1) * E + constant[3]);
            const double x = maxwell(1, rng);
            double y = 0;
            if (constant[0] == 4) {
                y = -std::log(rng() * rng() * rng());
            } else {// three bodies, or five
                y = maxwell(1, rng);
                if (constant[0] == 5) { y -= std::log(rng()) + std::log(rng() * rng()); }
            }
            return E_max * x / (x + y);
        }
    };

    struct Product {
        Function yield;
        std::vector<Law> laws;

        double sample(double E, double& mu, Rng& rng) const {
            std::size_t i = 0;
            if (laws.size() > 1) {
                double xi = rng();
                while (i + 1 < laws.size() && (xi -= laws[i].probability(E)) >= 0) { ++i; }
            }
            return laws[i].sample(E, mu, rng);
        }
    };

    // Reaction with neutrons in the exit channel.
    struct Channel {
        bool center_of_mass = false;
        int threshold = 0;            // first point of the nuclide's energy grid
        std::vector<double> xs;       // barn
        std::vector<Product> products;// fission: prompt, then one for each delayed group

        double at(int i, double f) const {
            const int k = i - threshold;
            if (k < 0 || k + 1 >= static_cast<int>(xs.size())) { return 0; }
            return (1 - f) * xs[k] + f * xs[k + 1];
        }
    };

    // Probability tables for the unresolved resonance range.
    struct Unresolved {
        std::vector<double> energy;// empty: none
        int bands = 0;
        bool logarithmic = false, factors = false;         // factors multiply the smooth cross sections
        std::vector<double> cdf, elastic, fission, capture;// [energy][band]
        std::vector<double> inelastic;                     // competing reaction on the energy grid
    };

    struct Nuclide {
        double awr = 1, kT = 0; // target mass in neutron masses; temperature in eV
        std::uint64_t label = 0;// shared by all temperatures of a nuclide
        std::vector<double> energy;
        std::vector<double> scatter, capture, fission, elastic, heating;
        Function nu;// total number of fission neutrons; empty: sum of the products
        Unresolved urr;
        Law elastic_law;
        std::vector<Channel> inelastic, fissions;

        // built by finalize()
        struct Point {
            double scatter, capture, fission, nu_fission, elastic, heating;
        };
        std::vector<Point> points;
        std::vector<int> index;// start of the search for every hash value

        double nubar(double E) const {
            if (!nu.y.empty()) { return nu(E); }
            double sum = 0;
            for (const Product& p: fissions[0].products) { sum += p.yield(E); }
            return sum;
        }
    };

    // Scattering by bound atoms, tabulated as S(alpha, beta).
    struct Thermal {
        double energy_max = 0;
        Function inelastic;// barn
        std::vector<double> energy;
        // equally likely or skewed outgoing energies, each with equally likely cosines
        int n_out = 0, n_mu = 0;
        bool skewed = false;
        std::vector<double> energy_out, mu;// [energy][out], [energy][out][mu]
        // or a continuous spectrum with n_mu equally likely cosines at each point
        Densities out;
        // coherent elastic: Bragg edges and cumulative structure factors (eV barn)
        std::vector<double> edges, factors;
        // incoherent elastic: tabulated with discrete cosines, or analytic
        Function incoherent;
        int n_elastic_mu = 0;
        std::vector<double> elastic_mu;// [energy][mu]
        double bound_xs = 0, debye_waller = 0;

        double coherent(double E) const { return edges.empty() || E < edges[0] ? 0 : factors[last_edge(E)] / E; }
        double incoherent_elastic(double E) const {
            if (n_elastic_mu > 0) { return incoherent(E); }
            const double x = 4 * E * debye_waller;
            return x > 0 ? -bound_xs * std::expm1(-x) / x : bound_xs;
        }
        // Returns the outgoing energy; `elastic` is the elastic part of the cross section.
        double sample(double E, bool elastic, double& cosine, Rng& rng) const {
            if (!elastic) { return n_out > 0 ? inelastic_discrete(E, cosine, rng) : inelastic_continuous(E, cosine, rng); }
            const double bragg = coherent(E);
            if (bragg > 0 && rng() * (bragg + incoherent_elastic(E)) < bragg) {
                const int last = last_edge(E);
                const auto it = std::lower_bound(factors.begin(), factors.begin() + last, rng() * factors[last]);
                cosine = 1 - 2 * edges[it - factors.begin()] / E;
            } else if (n_elastic_mu > 0) {
                const Bracket at = bracket(incoherent.x, E);
                cosine = smeared(&elastic_mu[at.i * n_elastic_mu], &elastic_mu[(at.i + 1) * n_elastic_mu], at.f, n_elastic_mu, rng);
            } else {
                const double c = 2 * E * debye_waller;
                cosine = c > 1e-9 ? 1 + std::log(rng() * -std::expm1(-2 * c) + std::exp(-2 * c)) / c : 2 * rng() - 1;
            }
            return E;
        }

    private:
        int last_edge(double E) const { return static_cast<int>(std::upper_bound(edges.begin(), edges.end(), E) - edges.begin()) - 1; }

        // One of n equally likely cosines, interpolated between two rows and spread
        // over half the distance to its nearer neighbour.
        static double smeared(const double* a, const double* b, double f, int n, Rng& rng) {
            const auto at = [&](int k) { return (1 - f) * a[k] + f * b[k]; };
            const int k = std::min(static_cast<int>(rng() * n), n - 1);
            const double x = at(k), left = k > 0 ? x - at(k - 1) : 2 * (x + 1), right = k + 1 < n ? at(k + 1) - x : 2 * (1 - x);
            return x + std::min(left, right) * (rng() - 0.5);
        }
        double inelastic_discrete(double E, double& cosine, Rng& rng) const {
            const Bracket at = bracket(energy, E);
            int j;
            if (skewed) {// relative probabilities 0.1, 0.4, 1, ..., 1, 0.4, 0.1
                const double xi = rng() * (n_out - 3);
                j = xi >= 1 ? static_cast<int>(xi) + 1 : (xi < 0.1 ? 0 : (xi < 0.5 ? 1 : (xi < 0.6 ? n_out - 1 : n_out - 2)));
            } else {
                j = static_cast<int>(rng() * n_out);
            }
            j = std::min(j, n_out - 1);
            const int k = std::min(static_cast<int>(rng() * n_mu), n_mu - 1), row = at.i * n_out + j;
            cosine = (1 - at.f) * mu[row * n_mu + k] + at.f * mu[(row + n_out) * n_mu + k];
            return (1 - at.f) * energy_out[row] + at.f * energy_out[row + n_out];
        }
        double inelastic_continuous(double E, double& cosine, Rng& rng) const {
            const Bracket at = bracket(energy, E);
            const int i = at.f > 0.5 ? at.i + 1 : at.i;
            const Densities::Sample s = out.sample(i, rng);
            const double nearest = energy[i], step = s.line ? 0 : out.c[s.k + 1] - out.c[s.k];
            const double* a = &mu[s.k * n_mu];
            cosine = smeared(a, step > 0 ? a + n_mu : a, step > 0 ? s.rest / step : 0, n_mu, rng);
            return s.value < 0.5 * nearest ? s.value * (2 * E / nearest - 1) : s.value + E - nearest;
        }
    };

    struct Material {
        std::vector<int> nuclides;
        std::vector<double> densities;// atom/(barn cm)
        std::vector<int> thermal;     // index of a table or -1, for each nuclide
    };
    std::vector<Nuclide> nuclides;
    std::vector<Thermal> tables;
    std::vector<Material> materials;

    void finalize() {
        energy_max = INF;
        for (Nuclide& n: nuclides) {
            energy_max = std::min(energy_max, n.energy.back());
            if (!n.points.empty()) { continue; }
            const std::size_t size = n.energy.size();
            n.points.resize(size);
            for (std::size_t i = 0; i < size; ++i) {
                const double nu = n.fission[i] > 0 ? n.nubar(n.energy[i]) : 0;
                n.points[i] = {n.scatter[i], n.capture[i], n.fission[i], nu * n.fission[i], n.elastic[i], n.heating[i]};
            }
            n.index.assign(BINS + 1, static_cast<int>(size) - 2);
            int i = 0;
            for (int bin = 0; bin < BINS; ++bin) {
                const double edge = lower_edge(bin);
                while (i + 2 < static_cast<int>(size) && n.energy[i + 1] <= edge) { ++i; }
                n.index[bin] = i;
            }
            for (auto* x: {&n.scatter, &n.capture, &n.fission, &n.elastic, &n.heating}) { std::vector<double>().swap(*x); }
        }
    }
    // Source neutrons must have energies that the data cover. Fission spectra have a tail
    // beyond, which is cut off.
    void check_source(const Source& source, Particle& p, Rng& rng) const {
        for (int tries = 0; p.E > energy_max; ++tries) {
            if (!source.energy_is_fission_spectrum() || tries == 1000) { beyond(p.E); }
            p.E = source.sample_energy(rng);
        }
    }
    int n_materials() const { return static_cast<int>(materials.size()); }

    void lookup(int material, const Particle& p, bool, Xs& xs) const {
        // exothermic reactions may lead slightly above the end of the data
        if (p.E > 1.2 * energy_max) { beyond(p.E); }
        const Material& m = materials[material];
        const std::size_t n = m.nuclides.size();
        const int bin = hash(p.E);
        xs.parts = Parts{};
        xs.components.resize(n);
        xs.scratch.resize(n * SLOTS);
        for (std::size_t j = 0; j < n; ++j) {
            const Nuclide& nuclide = nuclides[m.nuclides[j]];
            Parts& part = xs.components[j];
            part = Parts{};
            evaluate(nuclide, m.thermal[j] < 0 ? nullptr : &tables[m.thermal[j]], p, bin, part, &xs.scratch[j * SLOTS]);
            const double density = m.densities[j];
            for (double Parts::* x: {&Parts::scatter, &Parts::capture, &Parts::fission, &Parts::nu_fission, &Parts::heating}) {
                part.*x *= density;
                xs.parts.*x += part.*x;
            }
        }
        xs.total = xs.parts.total();
    }

    bool collide(int material, const Xs& xs, Particle& p, Context& ctx) const {
        const Material& m = materials[material];
        const double E = p.E;
        if (xs.parts.nu_fission > 0) {
            const double yield = xs.parts.nu_fission / xs.total;
            // criticality sites have unit weight; otherwise progeny inherits the weight
            const int n = ctx.sample_count(ctx.eigenvalue ? p.w * yield / ctx.k : yield);
            for (int i = 0; i < n; ++i) {
                const int j = pick(xs, &Parts::nu_fission, ctx.rng);
                double mu;
                const double out = fission_neutron(nuclides[m.nuclides[j]], &xs.scratch[j * SLOTS], E, mu, ctx.rng);
                if (ctx.eigenvalue) {
                    ctx.sites.push_back({p.r, out, 1.0});
                } else {
                    Particle born = p;
                    ctx.match(born, material, j, Reaction::Fission, E);
                    born.E = out;
                    born.u = rotate(p.u, mu, 2 * PI * ctx.rng());
                    ctx.bank.push_back(born);
                }
            }
        }
        const double survive = xs.parts.scatter / xs.total;
        if (ctx.settings->survival_biasing) {
            p.w *= survive;
            if (!(p.w > 0)) { return false; }
        } else if (ctx.rng() >= survive) {
            return false;
        }
        const int j = pick(xs, &Parts::scatter, ctx.rng);
        ctx.match(p, material, j, Reaction::Scatter, E);
        const Nuclide& nuclide = nuclides[m.nuclides[j]];
        const double* s = &xs.scratch[j * SLOTS];
        double xi = ctx.rng() * xs.components[j].scatter / m.densities[j];
        if ((xi -= s[FREE]) >= 0) {
            if ((xi -= s[BOUND]) < 0) {
                double mu;
                const bool is_elastic = ctx.rng() * s[BOUND] < s[BOUND_ELASTIC];
                p.E = std::max(tables[m.thermal[j]].sample(E, is_elastic, mu, ctx.rng), E_FLOOR);
                p.u = rotate(p.u, std::clamp(mu, -1.0, 1.0), 2 * PI * ctx.rng());
                return true;
            }
            const Channel* channel = pick(nuclide.inelastic, s, ctx.rng);
            if (channel) { return inelastic(nuclide, *channel, p, ctx); }
        }
        elastic(nuclide, p, ctx.rng);// also if rounding errors led past the last channel
        return true;
    }

private:
    // What a collision needs to know from the lookup, for each nuclide (barn)
    enum Slot { GRID,
                FRACTION,
                FREE, // elastic scattering by free atoms
                BOUND,// scattering by bound atoms, and its elastic part
                BOUND_ELASTIC,
                TABLE,// probability tables were used
                SLOTS };
    static constexpr double E_FLOOR = 1e-11;         // eV, keeps directions defined
    static constexpr double FREE_GAS_THRESHOLD = 400;// kT; heavier targets are at rest above

    double energy_max = INF;

    [[noreturn]] void beyond(double E) const {
        throw std::domain_error("a neutron has " + std::to_string(E * 1e-6) + " MeV, but the nuclear data end at " + std::to_string(energy_max * 1e-6) + " MeV");
    }

    // Energies are hashed by their exponent and leading mantissa bits: 256 bins for
    // every factor of two, from 2^-17 eV (7.6 ueV) to 2^30 eV (1.1 GeV).
    static constexpr int BINS = 47 * 256, FIRST = (1023 - 17) * 256;
    static int hash(double E) {
        std::uint64_t bits;
        std::memcpy(&bits, &E, sizeof bits);
        return static_cast<int>(std::clamp<std::int64_t>(static_cast<std::int64_t>(bits >> 44) - FIRST, 0, BINS - 1));
    }
    static double lower_edge(int bin) {
        const std::uint64_t bits = static_cast<std::uint64_t>(bin + FIRST) << 44;
        double E;
        std::memcpy(&E, &bits, sizeof E);
        return E;
    }

    static void evaluate(const Nuclide& n, const Thermal* table, const Particle& p, int bin, Parts& out, double* s) {
        const double E = p.E;
        int i = n.index[bin], end = n.index[bin + 1] + 1;
        while (end - i > 1) {
            const int mid = (i + end) / 2;
            (E >= n.energy[mid] ? i : end) = mid;
        }
        const double f = std::clamp((E - n.energy[i]) / (n.energy[i + 1] - n.energy[i]), 0.0, 1.0);
        const Nuclide::Point &a = n.points[i], &b = n.points[i + 1];
        out.scatter = (1 - f) * a.scatter + f * b.scatter;
        out.capture = (1 - f) * a.capture + f * b.capture;
        out.fission = (1 - f) * a.fission + f * b.fission;
        out.nu_fission = (1 - f) * a.nu_fission + f * b.nu_fission;
        out.heating = (1 - f) * a.heating + f * b.heating;
        s[GRID] = i;
        s[FRACTION] = f;
        s[FREE] = (1 - f) * a.elastic + f * b.elastic;
        s[BOUND] = s[BOUND_ELASTIC] = s[TABLE] = 0;
        if (table && E <= table->energy_max) {
            s[BOUND_ELASTIC] = table->coherent(E) + table->incoherent_elastic(E);
            s[BOUND] = s[BOUND_ELASTIC] + table->inelastic(E);
            out.scatter = std::max(out.scatter - s[FREE], 0.0) + s[BOUND];
            s[FREE] = 0;
        }
        const Unresolved& u = n.urr;
        if (!u.energy.empty() && E > u.energy.front() && E < u.energy.back()) { unresolved(n, p, i, f, out, s); }
    }

    static void unresolved(const Nuclide& n, const Particle& p, int grid, double f, Parts& out, double* s) {
        const Unresolved& u = n.urr;
        // the same for repeated lookups, and for all temperatures of a nuclide
        const double xi = static_cast<double>(mix64(p.tag ^ mix64(n.label)) >> 11) * 0x1.0p-53;
        const int i = find_interval(u.energy, p.E);
        const auto band = [&](int row) {
            const auto begin = u.cdf.begin() + row * u.bands;
            return static_cast<int>(row * u.bands + std::min<std::ptrdiff_t>(std::upper_bound(begin, begin + u.bands, xi) - begin, u.bands - 1));
        };
        const int a = band(i), b = band(i + 1);
        const double e0 = u.energy[i], e1 = u.energy[i + 1];
        const double t = u.logarithmic ? std::log(p.E / e0) / std::log(e1 / e0) : (p.E - e0) / (e1 - e0);
        const auto value = [&](const std::vector<double>& y) {
            if (!u.logarithmic) { return std::max((1 - t) * y[a] + t * y[b], 0.0); }
            return y[a] > 0 && y[b] > 0 ? y[a] * std::pow(y[b] / y[a], t) : 0.0;
        };
        const double nu = out.fission > 0 ? out.nu_fission / out.fission : 0;
        const double elastic = value(u.elastic) * (u.factors ? s[FREE] : 1);
        out.capture = value(u.capture) * (u.factors ? out.capture : 1);
        out.fission = value(u.fission) * (u.factors ? out.fission : 1);
        out.nu_fission = nu * out.fission;
        out.scatter = elastic + (u.inelastic.empty() ? 0 : (1 - f) * u.inelastic[grid] + f * u.inelastic[grid + 1]);
        s[FREE] = elastic;
        s[TABLE] = 1;
    }

    static int pick(const Xs& xs, double Parts::* reaction, Rng& rng) {
        double xi = rng() * xs.parts.*reaction;
        const int n = static_cast<int>(xs.components.size());
        int last = 0;
        for (int j = 0; j < n; ++j) {
            const double x = xs.components[j].*reaction;
            if (x <= 0) { continue; }
            if ((xi -= x) < 0) { return j; }
            last = j;
        }
        return last;
    }

    // Null if every channel is closed.
    static const Channel* pick(const std::vector<Channel>& channels, const double* s, Rng& rng) {
        const int i = static_cast<int>(s[GRID]);
        double sum = 0;
        for (const Channel& c: channels) { sum += c.at(i, s[FRACTION]); }
        double xi = rng() * sum;
        const Channel* last = nullptr;
        for (const Channel& c: channels) {
            const double x = c.at(i, s[FRACTION]);
            if (x <= 0) { continue; }
            last = &c;
            if ((xi -= x) < 0) { break; }
        }
        return last;
    }

    // Two-body elastic scattering, with the target at rest or moving with the
    // velocity distribution of a free gas.
    static void elastic(const Nuclide& n, Particle& p, Rng& rng) {
        const double A = n.awr;
        const double mu = std::clamp(n.elastic_law.cosine(p.E, rng), -1.0, 1.0), phi = 2 * PI * rng();
        if (p.E >= FREE_GAS_THRESHOLD * n.kT && A > 1) {
            const double x = A * A + 2 * A * mu + 1;
            p.E = std::max(p.E * x / ((A + 1) * (A + 1)), E_FLOOR);
            p.u = rotate(p.u, std::clamp((1 + A * mu) / std::sqrt(x), -1.0, 1.0), phi);
            return;
        }
        // speeds in units where the energy of a neutron is the square of its speed
        const Vec3 neutron = p.u * std::sqrt(p.E), target = target_velocity(n, p, rng);
        const Vec3 center = (neutron + target * A) * (1 / (A + 1)), relative = neutron - center;
        const double speed = norm(relative);
        const Vec3 v = speed > 0 ? center + rotate(relative * (1 / speed), mu, phi) * speed : center;
        p.E = std::max(dot(v, v), E_FLOOR);
        p.u = unit(v);
    }

    // Maxwellian target velocities weighted with the relative speed, for a cross
    // section that is constant over the range of relative energies. The usual
    // rejection scheme: sample x^3 exp(-x^2) or x^2 exp(-x^2) for the reduced
    // speed x and accept with the ratio of the relative speed to the sum of speeds.
    static Vec3 target_velocity(const Nuclide& n, const Particle& p, Rng& rng) {
        const double y = std::sqrt(n.awr * p.E / n.kT), threshold = 1 / (1 + 0.5 * std::sqrt(PI) * y);
        while (true) {
            double x2 = -std::log(rng());
            if (rng() < threshold) {
                x2 -= std::log(rng());
            } else {
                const double c = std::cos(0.5 * PI * rng());
                x2 -= std::log(rng()) * c * c;
            }
            const double x = std::sqrt(x2), mu = 2 * rng() - 1;
            if (rng() * (x + y) < std::sqrt(std::max(x2 + y * y - 2 * x * y * mu, 0.0))) {
                return rotate(p.u, mu, 2 * PI * rng()) * (x * std::sqrt(n.kT / n.awr));
            }
        }
    }

    // Inelastic scattering, (n,xn) and other reactions that emit neutrons.
    static bool inelastic(const Nuclide& n, const Channel& channel, Particle& p, Context& ctx) {
        const Product& product = channel.products[0];
        const double E = p.E, A = n.awr;
        const int count = ctx.sample_count(product.yield(E));
        const Vec3 u = p.u;
        for (int i = count; i-- > 0;) {
            double mu, out = std::max(product.sample(E, mu, ctx.rng), 0.0);
            if (channel.center_of_mass) {
                const double lab = out + (E + 2 * mu * (A + 1) * std::sqrt(E * out)) / ((A + 1) * (A + 1));
                if (lab > 0) { mu = mu * std::sqrt(out / lab) + std::sqrt(E / lab) / (A + 1); }
                out = lab;
            }
            p.E = std::max(out, E_FLOOR);
            p.u = rotate(u, std::clamp(mu, -1.0, 1.0), 2 * PI * ctx.rng());
            if (i > 0) { ctx.bank.push_back(p); }
        }
        return count > 0;
    }

    double fission_neutron(const Nuclide& n, const double* s, double E, double& mu, Rng& rng) const {
        // the tables do not distinguish the partial fission reactions
        const Channel* partial = n.fissions.size() == 1 || s[TABLE] > 0 ? nullptr : pick(n.fissions, s, rng);
        const Channel& channel = partial ? *partial : n.fissions[0];
        double xi = rng() * n.nubar(E);
        std::size_t group = 0;
        for (std::size_t d = 1; d < channel.products.size(); ++d) {
            if ((xi -= channel.products[d].yield(E)) < 0) {
                group = d;
                break;
            }
        }
        double out = 0;
        for (int i = 0; i < 1000; ++i) {
            out = channel.products[group].sample(E, mu, rng);
            if (out < energy_max) { break; }
        }
        mu = std::clamp(mu, -1.0, 1.0);
        return std::clamp(out, E_FLOOR, energy_max);
    }
};

}// namespace transport
