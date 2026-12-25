#pragma once

#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

// Native Monte Carlo transport engine. Independent of Geant4: nothing in this
// directory may include a Geant4 header. Lengths are in cm, energies in eV,
// cross sections in barn and atom densities in atom/(barn cm).
namespace transport {

constexpr double INF = std::numeric_limits<double>::infinity();
constexpr double PI = 3.14159265358979323846;
constexpr double ELECTRON_MASS = 510998.95;// eV
constexpr double HC = 12398.4198;          // eV Angstrom
constexpr int MAX_PARAMS = 32;

struct Vec3 {
    double x = 0, y = 0, z = 0;
    double& operator[](int i) { return i == 0 ? x : (i == 1 ? y : z); }
    double operator[](int i) const { return i == 0 ? x : (i == 1 ? y : z); }
};
inline Vec3 operator+(const Vec3& a, const Vec3& b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
inline Vec3 operator-(const Vec3& a, const Vec3& b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline Vec3 operator*(const Vec3& a, double s) { return {a.x * s, a.y * s, a.z * s}; }
inline double dot(const Vec3& a, const Vec3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline double norm(const Vec3& a) { return std::sqrt(dot(a, a)); }
inline Vec3 unit(const Vec3& a) { return a * (1.0 / norm(a)); }

inline std::uint64_t mix64(std::uint64_t z) {
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

// xoshiro256++ with one independent stream per history. A history's random
// numbers depend only on (seed, stage, history index), so results do not depend
// on the number of threads or on scheduling.
class Rng {
public:
    Rng() = default;
    Rng(std::uint64_t seed, std::uint64_t stage, std::uint64_t history) {
        // mix64 is a bijection, so two histories of a stage never share a stream
        std::uint64_t h = mix64(mix64(mix64(seed + GOLDEN) + stage) + history);
        for (auto& word: s) { word = mix64(h += GOLDEN); }
    }
    std::uint64_t next() {
        const std::uint64_t result = rotl(s[0] + s[3], 23) + s[0];
        const std::uint64_t t = s[1] << 17;
        s[2] ^= s[0];
        s[3] ^= s[1];
        s[1] ^= s[2];
        s[0] ^= s[3];
        s[2] ^= t;
        s[3] = rotl(s[3], 45);
        return result;
    }
    // uniform on the open interval (0, 1), so that log() is always finite
    double operator()() { return (static_cast<double>(next() >> 12) + 0.5) * 0x1.0p-52; }

private:
    static constexpr std::uint64_t GOLDEN = 0x9e3779b97f4a7c15ULL;
    static std::uint64_t rotl(std::uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
    std::array<std::uint64_t, 4> s{};
};

inline Vec3 isotropic(Rng& rng) {
    const double mu = 2 * rng() - 1, phi = 2 * PI * rng();
    const double s = std::sqrt(std::max(0.0, 1 - mu * mu));
    return {s * std::cos(phi), s * std::sin(phi), mu};
}

// Direction at polar cosine mu from u, with the given azimuth.
inline Vec3 rotate(const Vec3& u, double mu, double phi) {
    const double s = std::sqrt(std::max(0.0, 1 - mu * mu));
    const double a = std::sqrt(std::max(0.0, 1 - u.z * u.z));
    const double c = std::cos(phi), d = std::sin(phi);
    Vec3 v;
    if (a > 1e-10) {
        v = {mu * u.x + s * (u.x * u.z * c - u.y * d) / a,
             mu * u.y + s * (u.y * u.z * c + u.x * d) / a,
             mu * u.z - s * a * c};
    } else {
        const double sign = u.z > 0 ? 1.0 : -1.0;
        v = {s * c, s * d, mu * sign};
    }
    return unit(v);// stops rounding errors from accumulating over many collisions
}

// Index i with x[i] <= v < x[i+1], clamped to the table.
inline int find_interval(const std::vector<double>& x, double v) {
    int lo = 0, hi = static_cast<int>(x.size()) - 1;
    while (hi - lo > 1) {
        const int mid = (lo + hi) / 2;
        if (v >= x[mid]) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    return lo;
}

// The surface that a particle has just reached, and the side of it that it is on.
// Coordinates alone cannot tell: they are rounded, all the more far from the origin.
struct On {
    int surface = -1;
    bool positive = false;
};

// Direction of flight. For planes that contain it, `lean` tells the side it is on: it is
// zero, which means the negative side, or points to the side.
struct Way {
    Vec3 u, lean;
    Way(const Vec3& u, const Vec3& lean = {}) : u(u), lean(lean) {}
};

struct Particle {
    Vec3 r, u;
    Vec3 lean;   // see Way
    double E = 0;// eV, or group index + 0.5 in multigroup problems
    double w = 1;
    int g = 0;
    int cell = -1;
    On on;
    bool source = false;  // emitted by the source and not scored yet
    int node = -1;        // weight window generator bookkeeping
    bool fresh = false;   // just emitted isotropically, not yet scored by point detectors
    std::uint64_t tag = 0;// random label that lasts until the next collision (URR tables)
    Way way() const { return {u, lean}; }
    std::array<double, MAX_PARAMS> D{};// d ln(probability of this history) / d ln(parameter)
};

enum class Reaction { Total,
                      Scatter,
                      Absorption,
                      Capture,
                      Fission,
                      Coherent,
                      Incoherent,
                      Photoelectric,
                      Pair };

// A parameter that tallies are differentiated with respect to: a scale factor on
// one reaction of one nuclide/element (component -1: all) of a material.
struct Param {
    int material = 0;
    int component = -1;
    Reaction reaction = Reaction::Total;
    double e_min = 0, e_max = INF;
    bool covers(int mat, double E) const { return mat == material && E >= e_min && E < e_max; }
};

enum class Score { Flux,
                   Total,
                   Scatter,
                   Absorption,
                   Fission,
                   NuFission,
                   Heating,
                   Current };

}// namespace transport
