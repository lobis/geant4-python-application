#pragma once

#include "physics.h"
#include "source.h"

#include <algorithm>

namespace transport {

// Neutrons (or any neutral particle) with multigroup cross sections and
// isotropic or linearly anisotropic scattering. Group 0 is the fastest.
class Multigroup {
public:
    static constexpr bool NEXT_EVENT = true;

    struct Material {
        std::vector<double> total, capture, fission, nu_fission, chi;
        std::vector<double> scatter;// [from][to]
        std::vector<double> mubar;  // [from][to] mean cosine; empty: isotropic
        std::vector<double> scatter_total, scatter_cdf, chi_cdf;
    };
    int groups = 1;
    std::vector<Material> materials;

    void finalize() {
        const int G = groups;
        for (Material& m: materials) {
            m.scatter_total.assign(G, 0);
            m.scatter_cdf.assign(G * G, 0);
            for (int g = 0; g < G; ++g) {
                double sum = 0;
                for (int h = 0; h < G; ++h) { m.scatter_cdf[g * G + h] = sum += m.scatter[g * G + h]; }
                m.scatter_total[g] = sum;
            }
            m.chi_cdf.assign(G, 0);
            double sum = 0;
            for (int g = 0; g < G; ++g) { m.chi_cdf[g] = sum += m.chi.empty() ? 0 : m.chi[g]; }
        }
    }
    static void check_source(const Source&, const Particle&, Rng&) {}
    int n_materials() const { return static_cast<int>(materials.size()); }

    void lookup(int material, const Particle& p, bool components, Xs& xs) const {
        const Material& m = materials[material];
        const int g = p.g;
        xs.parts = Parts{};
        xs.parts.scatter = m.scatter_total[g];
        xs.parts.capture = m.capture[g];
        xs.parts.fission = m.fission[g];
        xs.parts.nu_fission = m.nu_fission[g];
        xs.total = xs.parts.total();
        if (components) { xs.components.assign(1, xs.parts); }
    }

    bool collide(int material, const Xs& xs, Particle& p, Context& ctx) const {
        const Material& m = materials[material];
        const int G = groups;
        if (xs.parts.nu_fission > 0) {
            Particle born = p;
            ctx.match(born, material, 0, Reaction::Fission, p.E);
            const double yield = xs.parts.nu_fission / xs.total;
            // criticality sites have unit weight; otherwise progeny inherits the weight
            const int n = ctx.sample_count(ctx.eigenvalue ? p.w * yield / ctx.k : yield);
            for (int i = 0; i < n; ++i) {
                const int g = pick(&m.chi_cdf[0], G, ctx.rng);
                if (ctx.eigenvalue) {
                    ctx.sites.push_back({p.r, g + 0.5, 1.0});
                } else {
                    set_group(born, g);
                    born.u = isotropic(ctx.rng);
                    born.fresh = true;
                    ctx.bank.push_back(born);
                }
            }
        }
        const double survive = xs.parts.scatter / xs.total;
        if (ctx.settings->survival_biasing) {
            p.w *= survive;
            if (p.w <= 0) { return false; }
        } else if (ctx.rng() >= survive) {
            return false;
        }
        ctx.match(p, material, 0, Reaction::Scatter, p.E);
        const int from = p.g, to = pick(&m.scatter_cdf[from * G], G, ctx.rng);
        double mu = 2 * ctx.rng() - 1;
        const double b = m.mubar.empty() ? 0 : 3 * m.mubar[from * G + to];
        if (std::fabs(b) > 1e-12) {
            // invert the distribution function of (1 + b mu) / 2
            const double xi = 0.5 * (mu + 1);
            mu = std::clamp((std::sqrt((1 - b) * (1 - b) + 4 * b * xi) - 1) / b, -1.0, 1.0);
        }
        p.u = rotate(p.u, mu, 2 * PI * ctx.rng());
        set_group(p, to);
        return true;
    }

    template<class Emit>
    void next_event(int material, const Xs& xs, const Particle& p, const Vec3& direction, Context& ctx, Emit&& emit) const {
        if (xs.parts.scatter <= 0) { return; }
        const Material& m = materials[material];
        Particle q = p;
        ctx.match(q, material, 0, Reaction::Scatter, p.E);
        const int to = pick(&m.scatter_cdf[p.g * groups], groups, ctx.rng);
        const double b = m.mubar.empty() ? 0 : 3 * m.mubar[p.g * groups + to];
        const double density = (1 + b * dot(p.u, direction)) / (4 * PI);
        emit(to + 0.5, to, p.w * xs.parts.scatter / xs.total * density, q.D);
    }

private:
    static void set_group(Particle& p, int g) {
        p.g = g;
        p.E = g + 0.5;
    }
    static int pick(const double* cdf, int n, Rng& rng) {
        const double xi = rng() * cdf[n - 1];
        return std::min(static_cast<int>(std::lower_bound(cdf, cdf + n, xi) - cdf), n - 1);
    }
};

}// namespace transport
