#pragma once

#include "geometry.h"

#include <algorithm>

namespace transport {

inline int bins_of(const std::array<int, 3>& shape) {
    if (static_cast<double>(shape[0]) * shape[1] * shape[2] > INT32_MAX) { throw std::invalid_argument("a mesh has too many bins"); }
    return shape[0] * shape[1] * shape[2];
}

struct Tally {
    enum class Kind { Cell,
                      Mesh,
                      Surface,
                      Point,
                      Global };
    Kind kind = Kind::Global;
    Score score = Score::Flux;
    bool collision_estimator = false;

    std::vector<int> bins;// cell or surface indices
    Vec3 lower, spacing;  // mesh
    std::array<int, 3> shape{};
    std::vector<Vec3> points;  // point detectors
    bool collided_only = false;// point detectors: without the direct flux of the source
    double exclusion = 0;      // radius around a point detector where the flux is averaged

    std::vector<double> energy;                   // ascending bin edges; empty: one bin
    std::vector<double> response_energy, response;// optional flux-to-response function
    bool derivatives = false;

    // Set by finalize(). A tally holds (1 + n_params) blocks of n_space * n_energy bins:
    // the value, then its derivative with respect to each parameter.
    int n_space = 1, n_energy = 1, n_blocks = 1;
    std::vector<int> lookup;

    void finalize(int n_cells, int n_surfaces, int n_params) {
        n_energy = energy.empty() ? 1 : static_cast<int>(energy.size()) - 1;
        n_blocks = derivatives ? 1 + n_params : 1;
        switch (kind) {
            case Kind::Cell:
            case Kind::Surface: {
                const int n = kind == Kind::Cell ? n_cells : n_surfaces;
                n_space = static_cast<int>(bins.size()) * (kind == Kind::Surface ? 2 : 1);
                lookup.assign(n, -1);
                for (std::size_t i = 0; i < bins.size(); ++i) {
                    if (bins[i] < 0 || bins[i] >= n) { throw std::invalid_argument("tally refers to an unknown cell or surface"); }
                    lookup[bins[i]] = static_cast<int>(i);
                }
                break;
            }
            case Kind::Mesh:
                n_space = bins_of(shape);
                break;
            case Kind::Point:
                n_space = static_cast<int>(points.size());
                break;
            case Kind::Global:
                n_space = 1;
                break;
        }
        if (static_cast<double>(n_space) * n_energy * n_blocks > INT32_MAX) { throw std::invalid_argument("a tally has too many bins"); }
    }
    std::size_t size() const { return static_cast<std::size_t>(n_space) * n_energy * n_blocks; }
    std::size_t block() const { return static_cast<std::size_t>(n_space) * n_energy; }

    int energy_bin(double E) const {
        if (energy.empty()) { return 0; }
        if (E < energy.front() || E >= energy.back()) { return -1; }
        return find_interval(energy, E);
    }
    double weight(double E) const {
        if (response.empty()) { return 1; }
        if (E < response_energy.front() || E > response_energy.back()) { return 0; }
        const int i = find_interval(response_energy, E);
        const double f = (E - response_energy[i]) / (response_energy[i + 1] - response_energy[i]);
        return response[i] + f * (response[i + 1] - response[i]);
    }
};

// Sums of the first four powers of the per-history score.
struct Moments {
    double s1 = 0, s2 = 0, s3 = 0, s4 = 0;
    void add(double x) {
        const double x2 = x * x;
        s1 += x;
        s2 += x2;
        s3 += x2 * x;
        s4 += x2 * x2;
    }
    void add(const Moments& o) {
        s1 += o.s1;
        s2 += o.s2;
        s3 += o.s3;
        s4 += o.s4;
    }
};

// Per-thread accumulator. Scores are collected per history, histories per chunk;
// chunks are then merged into the totals in a fixed order. Floating point sums
// are therefore identical for any number of threads.
class Accumulator {
public:
    static constexpr std::size_t N_TOP = 200;// largest scores kept for the tail fit

    void resize(std::size_t n, std::size_t block) {
        n_block = block;
        current.assign(n, 0.0);
        in_history.assign(n, 0);
        chunk.assign(n, Moments{});
        in_chunk.assign(n, 0);
    }
    void score(std::size_t bin, double x) {
        if (!in_history[bin]) {
            in_history[bin] = 1;
            touched.push_back(static_cast<std::uint32_t>(bin));
        }
        current[bin] += x;
    }
    void end_history() {
        double total = 0;
        for (const auto bin: touched) {
            const double x = current[bin];
            if (bin < n_block) { total += x; }
            mark(bin);
            chunk[bin].add(x);
            current[bin] = 0;
            in_history[bin] = 0;
        }
        if (!touched.empty()) {
            total_moments.add(total);
            if (total > 0) { top.push_back(total); }
            if (top.size() > 4 * N_TOP) { trim(top); }
        }
        touched.clear();
    }
    // Merge this chunk into the totals and clear it.
    void merge_into(std::vector<Moments>& sums, Moments& total, std::vector<double>& largest) {
        for (const auto bin: touched_chunk) {
            sums[bin].add(chunk[bin]);
            chunk[bin] = Moments{};
            in_chunk[bin] = 0;
        }
        touched_chunk.clear();
        total.add(total_moments);
        total_moments = Moments{};
        largest.insert(largest.end(), top.begin(), top.end());
        trim(largest);
        top.clear();
    }
    // Criticality: histories of a cycle are correlated, so only the plain sum is kept.
    void merge_sum_into(std::vector<double>& sums) {
        for (const auto bin: touched) {
            sums[bin] += current[bin];
            current[bin] = 0;
            in_history[bin] = 0;
        }
        touched.clear();
    }
    void clear() {
        std::fill(current.begin(), current.end(), 0.0);
        std::fill(in_history.begin(), in_history.end(), 0);
        std::fill(chunk.begin(), chunk.end(), Moments{});
        std::fill(in_chunk.begin(), in_chunk.end(), 0);
        touched.clear();
        touched_chunk.clear();
        top.clear();
        total_moments = Moments{};
    }

private:
    void mark(std::uint32_t bin) {
        if (!in_chunk[bin]) {
            in_chunk[bin] = 1;
            touched_chunk.push_back(bin);
        }
    }
    static void trim(std::vector<double>& v) {
        std::sort(v.begin(), v.end(), std::greater<double>());
        if (v.size() > N_TOP) { v.resize(N_TOP); }
    }
    std::size_t n_block = 0;
    std::vector<double> current;
    std::vector<std::uint8_t> in_history, in_chunk;
    std::vector<std::uint32_t> touched, touched_chunk;
    std::vector<Moments> chunk;
    std::vector<double> top;
    Moments total_moments;
};

// Mesh- and energy-dependent weight windows, and the running sums from which
// better ones are generated.
struct WeightWindows {
    Vec3 lower, spacing;
    std::array<int, 3> shape{};
    std::vector<double> energy;// ascending edges; empty: one group
    std::vector<double> bound; // lower weight bound per [energy][space] bin; <= 0: no window
    double upper_ratio = 5, survival_ratio = 3;
    int max_split = 20;

    int n_space() const { return bins_of(shape); }
    int n_energy() const { return energy.empty() ? 1 : static_cast<int>(energy.size()) - 1; }
    int size() const {
        if (static_cast<double>(n_space()) * n_energy() > INT32_MAX) { throw std::invalid_argument("weight windows have too many bins"); }
        return n_space() * n_energy();
    }
    int bin(const Vec3& r, double E) const {
        int idx[3];
        for (int i = 0; i < 3; ++i) {
            idx[i] = grid_bin((r[i] - lower[i]) / spacing[i], shape[i]);
            if (idx[i] < 0) { return -1; }
        }
        int e = 0;
        if (!energy.empty()) {
            if (E < energy.front() || E >= energy.back()) { return -1; }
            e = find_interval(energy, E);
        }
        return e * n_space() + (idx[0] * shape[1] + idx[1]) * shape[2] + idx[2];
    }
};

}// namespace transport
