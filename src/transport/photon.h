#pragma once

#include "physics.h"
#include "source.h"

#include <algorithm>

namespace transport {

// Photon transport with evaluated atomic data: coherent scattering with form
// factors, incoherent scattering with the scattering function, photoelectric
// absorption with fluorescence, and pair production. Electrons are not
// transported: their energy is deposited where they are produced, and their
// bremsstrahlung is neglected.
class Photon {
public:
    static constexpr bool NEXT_EVENT = true;

    struct Transition {
        int primary, secondary;// shells left vacant; secondary -1: radiative
        double energy, cdf;
    };
    struct Shell {
        double binding = 0;
        int threshold = 0;     // first grid point of xs
        std::vector<double> xs;// log
        std::vector<Transition> transitions;
    };
    struct Element {
        std::vector<double> E;// eV
        std::vector<double> coherent, incoherent, photoelectric, pair;
        std::vector<Shell> shells;
        std::vector<double> sf_x, sf_s;// incoherent scattering function, x in 1/Angstrom
        std::vector<double> ff_x, ff_f;// atomic form factor

        // built by finalize()
        std::vector<int> buckets;// grid index at equal steps of ln(E), to speed up searches
        std::vector<double> logE, log_coherent, log_incoherent, log_photoelectric, log_pair;
        std::vector<double> t, f2, area;    // F^2 on a grid of x^2, and its integral
        std::vector<double> log_kn, log_ray;// normalisation of the angular distributions
    };
    struct Material {
        std::vector<int> elements;
        std::vector<double> densities;// atom/(barn cm)
    };
    std::vector<Element> elements;
    std::vector<Material> materials;

    void finalize() {
        for (Element& e: elements) { prepare(e); }
    }
    static void check_source(const Source&, const Particle&, Rng&) {}
    int n_materials() const { return static_cast<int>(materials.size()); }

    void lookup(int material, const Particle& p, bool, Xs& xs) const {
        const Material& m = materials[material];
        const double logE = std::log(p.E);
        xs.parts = Parts{};
        xs.components.resize(m.elements.size());
        for (std::size_t j = 0; j < m.elements.size(); ++j) {
            const Element& e = elements[m.elements[j]];
            const double n = m.densities[j];
            const int i = grid_index(e, logE);
            const double f = std::clamp((logE - e.logE[i]) / (e.logE[i + 1] - e.logE[i]), 0.0, 1.0);
            Parts& part = xs.components[j];
            part = Parts{};
            part.coherent = n * interpolate(e.log_coherent, i, f);
            part.incoherent = n * interpolate(e.log_incoherent, i, f);
            part.capture = n * interpolate(e.log_photoelectric, i, f);
            part.pair = n * interpolate(e.log_pair, i, f);
            part.scatter = part.coherent + part.incoherent;
            xs.parts.coherent += part.coherent;
            xs.parts.incoherent += part.incoherent;
            xs.parts.capture += part.capture;
            xs.parts.pair += part.pair;
        }
        xs.parts.scatter = xs.parts.coherent + xs.parts.incoherent;
        xs.total = xs.parts.total();
    }

    bool collide(int material, const Xs& xs, Particle& p, Context& ctx) const {
        const double absorbed = xs.parts.capture / xs.total;
        if (ctx.settings->survival_biasing) {
            Particle q = p;
            q.w *= absorbed;
            if (q.w > 0) { photoelectric(material, xs, q, ctx); }
            p.w *= 1 - absorbed;
            if (p.w <= 0) { return false; }
        } else if (ctx.rng() < absorbed) {
            photoelectric(material, xs, p, ctx);
            return false;
        }
        const double E = p.E;
        double xi = ctx.rng() * (xs.parts.scatter + xs.parts.pair);
        if ((xi -= xs.parts.incoherent) < 0) {
            const int j = pick(xs, &Parts::incoherent, ctx.rng);
            ctx.match(p, material, j, Reaction::Incoherent, E);
            double mu;
            const double out = incoherent(elements[materials[material].elements[j]], E, mu, ctx.rng);
            ctx.deposit(p, E - out);// before the change: deposits are binned by the incident energy
            p.E = out;
            p.u = rotate(p.u, mu, 2 * PI * ctx.rng());
            return true;
        }
        if (xs.parts.pair <= 0 || (xi -= xs.parts.coherent) < 0) {
            const int j = pick(xs, &Parts::coherent, ctx.rng);
            ctx.match(p, material, j, Reaction::Coherent, E);
            p.u = rotate(p.u, coherent(elements[materials[material].elements[j]], E, ctx.rng), 2 * PI * ctx.rng());
            return true;
        }
        const int j = pick(xs, &Parts::pair, ctx.rng);
        ctx.match(p, material, j, Reaction::Pair, E);
        ctx.deposit(p, E - 2 * ELECTRON_MASS);
        p.E = ELECTRON_MASS;
        p.u = isotropic(ctx.rng);
        p.fresh = true;
        ctx.bank.push_back(p);
        ctx.bank.back().u = p.u * -1.0;
        return true;
    }

    template<class Emit>
    void next_event(int material, const Xs& xs, const Particle& p, const Vec3& direction, Context& ctx, Emit&& emit) const {
        const Material& m = materials[material];
        const double mu = std::clamp(dot(p.u, direction), -1.0, 1.0);
        const double kappa = p.E / ELECTRON_MASS, x = p.E / HC * std::sqrt(0.5 * (1 - mu));
        const double logE = std::log(p.E);
        const std::size_t n = m.elements.size();
        const std::size_t n_params = ctx.params->size();
        for (const Reaction reaction: {Reaction::Incoherent, Reaction::Coherent}) {
            double sum = 0;
            std::array<double, MAX_PARAMS> D{};
            const double eps = 1 / (1 + kappa * (1 - mu));
            for (std::size_t j = 0; j < n; ++j) {
                const Element& e = elements[m.elements[j]];
                double value;
                if (reaction == Reaction::Incoherent) {
                    const double kn = eps * eps * (eps + 1 / eps - (1 - mu * mu));
                    value = xs.components[j].incoherent * kn * scattering_function(e, x) / std::exp(table(e.log_kn, logE));
                } else {
                    value = xs.components[j].coherent * (1 + mu * mu) * form_factor2(e, x * x) / std::exp(table(e.log_ray, logE));
                }
                sum += value;
                if (n_params > 0) {
                    Particle q;
                    q.D = p.D;
                    ctx.match(q, material, static_cast<int>(j), reaction, p.E);
                    for (std::size_t i = 0; i < n_params; ++i) { D[i] += value * q.D[i]; }
                }
            }
            if (sum <= 0) { continue; }
            for (std::size_t i = 0; i < n_params; ++i) { D[i] /= sum; }
            emit(reaction == Reaction::Incoherent ? p.E * eps : p.E, 0, p.w * sum / xs.total, D);
        }
    }

private:
    // The normalisation tables share one logarithmic energy grid.
    static constexpr int N_NORM = 1200;
    static constexpr double LOG_MIN = 0, LOG_MAX = 27.7;// 1 eV to 1 TeV

    static constexpr int N_BUCKETS = 4096;

    // Same as find_interval(e.logE, logE).
    static int grid_index(const Element& e, double logE) {
        const int last = static_cast<int>(e.logE.size()) - 2;
        const double x = (logE - e.logE.front()) / (e.logE.back() - e.logE.front()) * N_BUCKETS;
        if (!(x > 0)) { return 0; }
        // one bucket back, in case rounding put the energy into the next one
        int i = e.buckets[std::clamp(static_cast<int>(x) - 1, 0, N_BUCKETS)];
        while (i < last && e.logE[i + 1] <= logE) { ++i; }
        return i;
    }

    static double table(const std::vector<double>& y, double logE) {
        const double x = std::clamp((logE - LOG_MIN) / (LOG_MAX - LOG_MIN), 0.0, 1.0) * (N_NORM - 1);
        const int i = std::min(static_cast<int>(x), N_NORM - 2);
        return y[i] + (x - i) * (y[i + 1] - y[i]);
    }
    static double interpolate(const std::vector<double>& log_y, int i, double f) {
        const double a = log_y[i], b = log_y[i + 1];
        // zero cross sections are stored as -infinity
        if (a == -INF) { return b == -INF || f < 1 ? 0 : std::exp(b); }
        return b == -INF ? 0 : std::exp(a + f * (b - a));
    }
    static double log_log(const std::vector<double>& x, const std::vector<double>& y, double v) {
        if (v >= x.back()) { return y.back(); }
        const int i = find_interval(x, v);
        if (x[i] <= 0 || y[i] <= 0 || y[i + 1] <= 0) {// first interval starts at zero
            return y[i] + (y[i + 1] - y[i]) * (v - x[i]) / (x[i + 1] - x[i]);
        }
        return y[i] * std::pow(y[i + 1] / y[i], std::log(v / x[i]) / std::log(x[i + 1] / x[i]));
    }
    static double scattering_function(const Element& e, double x) { return log_log(e.sf_x, e.sf_s, x); }
    static double form_factor2(const Element& e, double t) {
        if (t >= e.t.back()) { return 0; }
        const int i = find_interval(e.t, t);
        return e.f2[i] + (e.f2[i + 1] - e.f2[i]) * (t - e.t[i]) / (e.t[i + 1] - e.t[i]);
    }

    static void prepare(Element& e) {
        const auto logs = [](const std::vector<double>& v) {
            std::vector<double> out(v.size());
            for (std::size_t i = 0; i < v.size(); ++i) { out[i] = v[i] > 0 ? std::log(v[i]) : -INF; }
            return out;
        };
        e.logE = logs(e.E);
        e.log_coherent = logs(e.coherent);
        e.log_incoherent = logs(e.incoherent);
        e.log_photoelectric = logs(e.photoelectric);
        e.log_pair = logs(e.pair);
        e.buckets.clear();
        for (int i = 0; i <= N_BUCKETS; ++i) {
            e.buckets.push_back(find_interval(e.logE, e.logE.front() + (e.logE.back() - e.logE.front()) * i / N_BUCKETS));
        }

        // Refine the form factor table so that F^2 is linear in x^2 between points;
        // sampling and evaluation then use exactly the same distribution.
        constexpr int N_SUB = 16;
        e.t.assign(1, e.ff_x[0] * e.ff_x[0]);
        for (std::size_t i = 0; i + 1 < e.ff_x.size(); ++i) {
            for (int k = 1; k <= N_SUB; ++k) {
                const double f = static_cast<double>(k) / N_SUB, a = e.ff_x[i], b = e.ff_x[i + 1];
                const double x = k == N_SUB ? b : (a > 0 ? a * std::pow(b / a, f) : b * f);
                e.t.push_back(x * x);
            }
        }
        e.f2.clear();
        for (const double t: e.t) {
            const double F = log_log(e.ff_x, e.ff_f, std::sqrt(t));
            e.f2.push_back(F * F);
        }
        e.area.assign(1, 0);
        for (std::size_t i = 0; i + 1 < e.t.size(); ++i) { e.area.push_back(e.area[i] + 0.5 * (e.f2[i] + e.f2[i + 1]) * (e.t[i + 1] - e.t[i])); }

        e.log_kn.resize(N_NORM);
        e.log_ray.resize(N_NORM);
        for (int n = 0; n < N_NORM; ++n) {
            const double E = std::exp(LOG_MIN + (LOG_MAX - LOG_MIN) * n / (N_NORM - 1));
            const double kappa = E / ELECTRON_MASS;
            // integral over solid angle of eps^2 (eps + 1/eps - sin^2) S(x), by Simpson's
            // rule in v with ln(eps) = -L v^2, since S(x) rises steeply at small angles
            const double L = std::log1p(2 * kappa);
            constexpr int N = 400;
            double sum = 0;
            for (int i = 0; i <= N; ++i) {
                const double v = static_cast<double>(i) / N;
                const double eps = std::exp(-L * v * v), s = -std::expm1(-L * v * v) / (kappa * eps);// 1 - mu
                const double x = E / HC * std::sqrt(0.5 * s);
                const double value = (eps + 1 / eps - s * (2 - s)) * eps * scattering_function(e, x) * 2 * v;
                sum += value * (i == 0 || i == N ? 1 : (i % 2 ? 4 : 2));
            }
            e.log_kn[n] = std::log(2 * PI / kappa * sum * L / (3 * N));
            // integral over solid angle of (1 + mu^2) F^2, exact for piecewise linear F^2(t)
            const double t_max = E / HC * (E / HC);
            sum = 0;
            for (std::size_t i = 0; i + 1 < e.t.size() && e.t[i] < t_max; ++i) {
                const double a = e.t[i], b = std::min(e.t[i + 1], t_max), c = 0.5 * (a + b);
                const auto value = [&](double t) {
                    const double mu = 1 - 2 * t / t_max;
                    return (1 + mu * mu) * (e.f2[i] + (e.f2[i + 1] - e.f2[i]) * (t - e.t[i]) / (e.t[i + 1] - e.t[i]));
                };
                sum += (b - a) / 6 * (value(a) + 4 * value(c) + value(b));
            }
            e.log_ray[n] = std::log(4 * PI / t_max * sum);
        }
    }

    static int pick(const Xs& xs, double Parts::* reaction, Rng& rng) {
        double sum = 0;
        for (const Parts& c: xs.components) { sum += c.*reaction; }
        double xi = rng() * sum;
        const int n = static_cast<int>(xs.components.size());
        for (int j = 0; j < n; ++j) {
            if ((xi -= xs.components[j].*reaction) < 0) { return j; }
        }
        return n - 1;
    }

    // Klein-Nishina sampling after Butcher and Messel, with the scattering
    // function as an additional rejection. Returns the outgoing energy.
    static double incoherent(const Element& e, double E, double& mu, Rng& rng) {
        const double kappa = E / ELECTRON_MASS;
        const double eps0 = 1 / (1 + 2 * kappa), a1 = -std::log(eps0), a2 = 0.5 * (1 - eps0 * eps0);
        const double s_max = scattering_function(e, E / HC);
        while (true) {
            const double eps = rng() * (a1 + a2) < a1 ? std::exp(-a1 * rng()) : std::sqrt(eps0 * eps0 + (1 - eps0 * eps0) * rng());
            const double t = std::clamp((1 - eps) / (kappa * eps), 0.0, 2.0);// 1 - mu
            if (rng() > 1 - eps * t * (2 - t) / (1 + eps * eps)) { continue; }
            if (rng() * s_max > scattering_function(e, E / HC * std::sqrt(0.5 * t))) { continue; }
            mu = 1 - t;
            return E * eps;
        }
    }

    static double coherent(const Element& e, double E, Rng& rng) {
        const double t_max = E / HC * (E / HC);
        const int last = find_interval(e.t, t_max);
        const double end = std::min(t_max, e.t.back()), width = e.t[last + 1] - e.t[last];
        const double f_end = e.f2[last] + (e.f2[last + 1] - e.f2[last]) * (end - e.t[last]) / width;
        const double area = e.area[last] + 0.5 * (e.f2[last] + f_end) * (end - e.t[last]);
        while (true) {
            const double xi = rng() * area;
            const int i = std::min(find_interval(e.area, xi), last);
            const double slope = (e.f2[i + 1] - e.f2[i]) / (e.t[i + 1] - e.t[i]), rest = xi - e.area[i];
            // solve f t + slope t^2 / 2 = rest without cancellation
            const double step = 2 * rest / (e.f2[i] + std::sqrt(std::max(0.0, e.f2[i] * e.f2[i] + 2 * slope * rest)));
            const double mu = std::clamp(1 - 2 * (e.t[i] + step) / t_max, -1.0, 1.0);
            if (rng() < 0.5 * (1 + mu * mu)) { return mu; }
        }
    }

    void photoelectric(int material, const Xs& xs, Particle p, Context& ctx) const {
        const int j = pick(xs, &Parts::capture, ctx.rng);
        const Element& e = elements[materials[material].elements[j]];
        ctx.match(p, material, j, Reaction::Photoelectric, p.E);
        const double E = p.E, logE = std::log(E);
        const int i = grid_index(e, logE);
        const double f = std::clamp((logE - e.logE[i]) / (e.logE[i + 1] - e.logE[i]), 0.0, 1.0);
        const auto shell_xs = [&](const Shell& shell) {
            const int k = i - shell.threshold;
            if (k < 0 || k + 1 >= static_cast<int>(shell.xs.size()) || E < shell.binding) { return 0.0; }
            return interpolate(shell.xs, k, f);
        };
        double sum = 0;
        for (const Shell& shell: e.shells) { sum += shell_xs(shell); }
        double xi = ctx.rng() * sum, emitted = 0;
        int vacancy = -1;
        for (std::size_t s = 0; s < e.shells.size() && sum > 0; ++s) {
            if ((xi -= shell_xs(e.shells[s])) < 0) {
                vacancy = static_cast<int>(s);
                break;
            }
        }
        // follow the vacancy outwards, emitting fluorescence photons
        std::vector<int> stack;
        if (vacancy >= 0) { stack.push_back(vacancy); }
        const double cutoff = std::max(ctx.settings->energy_cutoff, 1.0);
        while (!stack.empty()) {
            const Shell& shell = e.shells[stack.back()];
            stack.pop_back();
            if (shell.transitions.empty() || shell.binding < cutoff) { continue; }
            const double u = ctx.rng();
            const auto it = std::find_if(shell.transitions.begin(), shell.transitions.end() - 1, [u](const Transition& t) { return u < t.cdf; });
            if (it->primary >= 0) { stack.push_back(it->primary); }
            if (it->secondary >= 0) {
                stack.push_back(it->secondary);
            } else if (it->energy > cutoff && emitted + it->energy <= E) {
                emitted += it->energy;
                Particle x = p;
                x.E = it->energy;
                x.u = isotropic(ctx.rng);
                x.fresh = true;
                ctx.bank.push_back(x);
            }
        }
        ctx.deposit(p, E - emitted);
    }
};

}// namespace transport
