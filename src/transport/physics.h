#pragma once

#include "common.h"

namespace transport {

// Macroscopic cross sections of a material (or of one of its components), by reaction.
struct Parts {
    double scatter = 0, capture = 0, fission = 0, nu_fission = 0;
    double coherent = 0, incoherent = 0;// photons; together equal to scatter
    double pair = 0;
    double heating = 0;// kerma factor times density, eV/cm (neutrons only)

    double total() const { return scatter + capture + fission + pair; }
    double absorption() const { return capture + fission; }
};

// Part of the total cross section that a parameter for reaction r scales.
inline double governed(Reaction r, const Parts& p) {
    switch (r) {
        case Reaction::Total:
            return p.total();
        case Reaction::Scatter:
            return p.scatter;
        case Reaction::Absorption:
            return p.absorption();
        case Reaction::Capture:
        case Reaction::Photoelectric:
            return p.capture;
        case Reaction::Fission:
            return p.fission;
        case Reaction::Coherent:
            return p.coherent;
        case Reaction::Incoherent:
            return p.incoherent;
        case Reaction::Pair:
            return p.pair;
    }
    return 0;
}

inline bool includes(Reaction parameter, Reaction event) {
    if (parameter == event || parameter == Reaction::Total) { return true; }
    switch (parameter) {
        case Reaction::Scatter:
            return event == Reaction::Coherent || event == Reaction::Incoherent;
        case Reaction::Absorption:
            return event == Reaction::Capture || event == Reaction::Photoelectric || event == Reaction::Fission;
        case Reaction::Capture:
            return event == Reaction::Photoelectric;
        default:
            return false;
    }
}

inline double response(Score score, const Parts& p) {
    switch (score) {
        case Score::Flux:
            return 1;
        case Score::Total:
            return p.total();
        case Score::Scatter:
            return p.scatter;
        case Score::Absorption:
            return p.absorption();
        case Score::Fission:
            return p.fission;
        case Score::NuFission:
            return p.nu_fission;
        case Score::Heating:
            return p.heating;
        case Score::Current:
            return 0;
    }
    return 0;
}

// Derivative of response(score) with respect to the logarithm of a scale factor
// on reaction r, where p holds only the component that the parameter scales.
inline double response_derivative(Score score, Reaction r, const Parts& p) {
    const bool all = r == Reaction::Total;
    switch (score) {
        case Score::Total:
            return governed(r, p);
        case Score::Scatter:
            if (r == Reaction::Coherent) { return p.coherent; }
            if (r == Reaction::Incoherent) { return p.incoherent; }
            return all || r == Reaction::Scatter ? p.scatter : 0;
        case Score::Absorption:
            if (r == Reaction::Capture || r == Reaction::Photoelectric) { return p.capture; }
            if (r == Reaction::Fission) { return p.fission; }
            return all || r == Reaction::Absorption ? p.absorption() : 0;
        case Score::Fission:
            return includes(r, Reaction::Fission) ? p.fission : 0;
        case Score::NuFission:
            return includes(r, Reaction::Fission) ? p.nu_fission : 0;
        case Score::Heating:
            return all ? p.heating : 0;
        default:
            return 0;
    }
}

struct Settings {
    std::uint64_t seed = 1;
    int threads = 0;// 0: all hardware threads
    bool survival_biasing = false;
    double weight_cutoff = 0.25, weight_survive = 1.0;// roulette below cutoff
    double energy_cutoff = 0;                         // eV; particles below are absorbed locally
    std::uint64_t max_events = 100000000;             // per history, against infinite loops
};

struct Site {
    Vec3 r;
    double E, w;
};

// What a collision may do besides changing the colliding particle.
struct Context {
    Rng rng;
    const Settings* settings = nullptr;
    const std::vector<Param>* params = nullptr;
    bool eigenvalue = false;
    double k = 1;// current multiplication factor estimate (criticality)
    std::vector<Particle> bank;
    std::vector<Site> sites;
    // energy deposited by the current collision: (particle state for D, weighted energy)
    std::vector<std::pair<Particle, double>> deposits;
    bool want_deposits = false;

    // Account for an event whose probability is proportional to a parameter.
    void match(Particle& p, int material, int component, Reaction event, double E) const {
        for (std::size_t i = 0; i < params->size(); ++i) {
            const Param& q = (*params)[i];
            if (q.covers(material, E) && (q.component < 0 || q.component == component) && includes(q.reaction, event)) { p.D[i] += 1; }
        }
    }
    void deposit(const Particle& p, double energy) {
        if (want_deposits && energy != 0) { deposits.emplace_back(p, p.w * energy); }
    }
    // Number of particles with the given expectation value.
    int sample_count(double expected) { return static_cast<int>(expected + rng()); }
};

// Cross sections of one material at one energy, for unit density factor. `scratch`
// lets a physics model keep per-component values between lookup and collision.
struct Xs {
    Parts parts;
    double total = 0;
    double E = -1;
    std::uint64_t tag = 0;
    bool valid = false;
    std::vector<Parts> components;// filled when the model needs or is asked for them
    std::vector<double> scratch;
};

// A physics model provides
//   static constexpr bool NEXT_EVENT;             can score point detectors
//   int n_materials() const;
//   void check_source(const Source&, Particle&, Rng&) const;      refuses or corrects its energy
//   void lookup(int material, const Particle&, bool components, Xs&) const;
//   bool collide(int material, const Xs&, Particle&, Context&) const;   false: absorbed
//   template<class Emit> void next_event(int material, const Xs&, const Particle&,
//                                        const Vec3& direction, Context&, Emit&&) const;
// next_event calls emit(E, g, value, D) for scattering into `direction`, where value is the
// expected emission per steradian of a collision (including the particle's weight).

}// namespace transport
