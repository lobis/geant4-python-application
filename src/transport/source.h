#pragma once

#include "common.h"

#include <algorithm>

namespace transport {

struct Source {
    enum class Space { Point,
                       Box,
                       Shell,   // spherical shell between radius[0] and radius[1]
                       Cylinder,// radius[0]..radius[1], centred, along axis, full height
                       Array };
    enum class Angle { Isotropic,
                       Beam,
                       Cone };
    enum class Energy { Discrete,
                        Tabular,// piecewise linear density on energies
                        Histogram,
                        Watt,
                        Maxwell };
    Space space = Space::Point;
    Vec3 center, half_size, axis{0, 0, 1};
    double radius[2] = {0, 0}, height = 0;
    Angle angle = Angle::Isotropic;
    Vec3 direction{0, 0, 1};
    double cos_max = 1;// cone half-opening
    Energy energy = Energy::Discrete;
    std::vector<double> e, p, cdf;// energies and (unnormalised) probabilities
    double a = 0, b = 0;          // Watt a (eV) and b (1/eV); Maxwell temperature a

    // Space::Array: explicit particles. Directions may be empty (use `angle`),
    // and so may weights (1) and energies (use `energy`).
    std::vector<double> xyz, uvw, energies, weights;

    void finalize() {
        if (space == Space::Array) {
            const std::size_t n = xyz.size() / 3;
            if (n == 0) { throw std::invalid_argument("source holds no particles"); }
            if ((!uvw.empty() && uvw.size() != 3 * n) || (!energies.empty() && energies.size() != n) ||
                (!weights.empty() && weights.size() != n)) { throw std::invalid_argument("source arrays differ in length"); }
            if (!energies.empty()) { return; }
        }
        if (energy == Energy::Watt || energy == Energy::Maxwell) { return; }
        const std::size_t n = e.size();
        if (n == 0 || p.size() + (energy == Energy::Histogram ? 1 : 0) != n) { throw std::invalid_argument("source energies and probabilities do not match"); }
        cdf.clear();
        double sum = 0;
        if (energy == Energy::Discrete) {
            for (const double x: p) { cdf.push_back(sum += x); }
        } else {
            cdf.push_back(0);
            for (std::size_t i = 0; i + 1 < n; ++i) {
                sum += (e[i + 1] - e[i]) * (energy == Energy::Histogram ? p[i] : 0.5 * (p[i] + p[i + 1]));
                cdf.push_back(sum);
            }
        }
        if (!(sum > 0)) { throw std::invalid_argument("source probabilities must have a positive sum"); }
        for (double& x: cdf) { x /= sum; }
    }

    static double maxwell(double T, Rng& rng) {
        const double c = std::cos(0.5 * PI * rng());
        return -T * (std::log(rng()) + std::log(rng()) * c * c);
    }
    static double watt(double a, double b, Rng& rng) {
        const double w = maxwell(a, rng);
        return w + 0.25 * a * a * b + (2 * rng() - 1) * std::sqrt(a * a * b * w);
    }
    bool energy_is_fission_spectrum() const {
        return (energy == Energy::Watt || energy == Energy::Maxwell) && (space != Space::Array || energies.empty());
    }
    double sample_energy(Rng& rng) const {
        switch (energy) {
            case Energy::Watt:
                return watt(a, b, rng);
            case Energy::Maxwell:
                return maxwell(a, rng);
            case Energy::Discrete: {
                const auto i = std::lower_bound(cdf.begin(), cdf.end(), rng()) - cdf.begin();
                return e[std::min<std::size_t>(i, e.size() - 1)];
            }
            default: {
                const double xi = rng();
                const int i = find_interval(cdf, xi);
                const double width = e[i + 1] - e[i], frac = (xi - cdf[i]) / (cdf[i + 1] - cdf[i]);
                if (energy == Energy::Histogram || p[i] == p[i + 1]) { return e[i] + frac * width; }
                const double p0 = p[i], p1 = p[i + 1];
                const double y = std::sqrt(p0 * p0 + frac * (p1 * p1 - p0 * p0));
                return e[i] + width * (y - p0) / (p1 - p0);
            }
        }
    }
    Particle sample(std::uint64_t history, Rng& rng) const {
        Particle particle;
        std::size_t i = 0;
        switch (space) {
            case Space::Point:
                particle.r = center;
                break;
            case Space::Box:
                for (int k = 0; k < 3; ++k) { particle.r[k] = center[k] + (2 * rng() - 1) * half_size[k]; }
                break;
            case Space::Shell: {
                const double r0 = radius[0], r1 = radius[1];
                const double r = std::cbrt(r0 * r0 * r0 + rng() * (r1 * r1 * r1 - r0 * r0 * r0));
                particle.r = center + isotropic(rng) * r;
                break;
            }
            case Space::Cylinder: {
                const double r = std::sqrt(radius[0] * radius[0] + rng() * (radius[1] * radius[1] - radius[0] * radius[0]));
                const Vec3 radial = rotate(axis, 0, 2 * PI * rng());
                particle.r = center + axis * ((rng() - 0.5) * height) + radial * r;
                break;
            }
            case Space::Array:
                i = history % (xyz.size() / 3);
                particle.r = {xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2]};
                if (!weights.empty()) { particle.w = weights[i]; }
                break;
        }
        if (space == Space::Array && !uvw.empty()) {
            particle.u = unit({uvw[3 * i], uvw[3 * i + 1], uvw[3 * i + 2]});
        } else {
            switch (angle) {
                case Angle::Isotropic:
                    particle.u = isotropic(rng);
                    particle.fresh = true;
                    break;
                case Angle::Beam:
                    particle.u = direction;
                    break;
                case Angle::Cone:
                    particle.u = rotate(direction, 1 - rng() * (1 - cos_max), 2 * PI * rng());
                    break;
            }
        }
        particle.E = space == Space::Array && !energies.empty() ? energies[i] : sample_energy(rng);
        particle.g = static_cast<int>(particle.E);// only meaningful in multigroup problems
        return particle;
    }
};

}// namespace transport
