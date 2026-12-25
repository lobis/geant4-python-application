#pragma once

#include "geometry.h"
#include "physics.h"
#include "source.h"
#include "tally.h"

#include <atomic>
#include <condition_variable>
#include <exception>
#include <functional>
#include <memory>
#include <mutex>
#include <thread>

namespace transport {

// Sum over bins that are mostly untouched within one chunk.
struct SparseSum {
    std::vector<double> value;
    std::vector<std::uint8_t> flag;
    std::vector<std::uint32_t> touched;

    void resize(std::size_t n) {
        value.assign(n, 0.0);
        flag.assign(n, 0);
        touched.clear();
    }
    void add(std::size_t i, double x) {
        if (!flag[i]) {
            flag[i] = 1;
            touched.push_back(static_cast<std::uint32_t>(i));
        }
        value[i] += x;
    }
    void merge_into(std::vector<double>& total) {
        for (const auto i: touched) {
            total[i] += value[i];
            value[i] = 0;
            flag[i] = 0;
        }
        touched.clear();
    }
};

struct Counters {
    std::uint64_t collisions = 0, crossings = 0, lost = 0, truncated = 0, splits = 0, roulettes = 0, dropped = 0;
    double leakage = 0, k_collision = 0, k_track = 0, source_weight = 0;
    void add(const Counters& o) {
        collisions += o.collisions;
        crossings += o.crossings;
        lost += o.lost;
        truncated += o.truncated;
        splits += o.splits;
        roulettes += o.roulettes;
        dropped += o.dropped;
        leakage += o.leakage;
        source_weight += o.source_weight;
        k_collision += o.k_collision;
        k_track += o.k_track;
    }
};

struct Crossing {
    Vec3 r, u;
    double E, w;
    int surface;
    std::uint64_t history;
    bool repeat;// the same crossing as the previous record, of another surface at the same place
};

struct RunOptions {
    std::uint64_t histories = 0, first = 0, stage = 0;
    bool eigenvalue = false;
    double k = 1;
    bool tally = true;      // false in the inactive cycles of a criticality calculation
    std::uint64_t label = 0;// added to the history numbers of recorded crossings
};

// Everything a run needs besides the physics model, plus the accumulated results.
struct Model {
    Geometry geometry;
    Settings settings;
    std::vector<Param> params;
    std::vector<Tally> tallies;
    WeightWindows windows;// windows.bound empty: none

    WeightWindows generator;// grid on which importances are estimated
    int generator_tally = -1;
    bool generate = false;

    std::vector<int> record_surfaces;// surfaces whose crossings are written out
    std::size_t max_records = 1000000;

    // results
    std::vector<std::vector<Moments>> sums;
    std::vector<Moments> totals;
    std::vector<std::vector<double>> largest;
    std::vector<std::vector<double>> cycle, last_cycle;// criticality: scores of the current and the last cycle
    std::vector<double> generator_weight, generator_score;
    std::vector<Crossing> records;
    std::vector<Site> sites;
    Counters counters;
    std::uint64_t samples = 0;// histories, or active cycles
    std::string lost_message;

    void finalize() {
        geometry.finalize();
        for (Tally& t: tallies) {
            t.finalize(static_cast<int>(geometry.cells.size()), static_cast<int>(geometry.surfaces.size()), static_cast<int>(params.size()));
        }
        reset();
    }
    void reset() {
        sums.clear();
        largest.assign(tallies.size(), {});
        totals.assign(tallies.size(), Moments{});
        cycle.clear();
        last_cycle.clear();
        for (const Tally& t: tallies) {
            sums.emplace_back(t.size());
            cycle.emplace_back(t.size(), 0.0);
            last_cycle.emplace_back();
        }
        reset_generator();
        records.clear();
        sites.clear();
        counters = Counters{};
        samples = 0;
        lost_message.clear();
    }
    void reset_generator() {
        generator_weight.assign(generate ? generator.size() : 0, 0.0);
        generator_score.assign(generate ? generator.size() : 0, 0.0);
    }
    // Close an active cycle of a criticality calculation: it becomes one sample.
    void end_cycle(double histories) {
        for (std::size_t t = 0; t < tallies.size(); ++t) {
            last_cycle[t].resize(cycle[t].size());
            double total = 0;
            for (std::size_t i = 0; i < cycle[t].size(); ++i) {
                const double x = cycle[t][i] / histories;
                if (i < tallies[t].block()) { total += x; }
                sums[t][i].add(x);
                last_cycle[t][i] = x;
                cycle[t][i] = 0;
            }
            totals[t].add(total);
        }
        ++samples;
    }
};

struct Worker {
    struct Node {
        int bin, parent;
        double weight, score;
    };
    Context ctx;
    std::vector<Accumulator> tallies;
    std::vector<Xs> cache, ray_cache;
    std::vector<Node> nodes;
    SparseSum generator_weight, generator_score;
    std::vector<Crossing> records;
    Counters counters;
    std::string lost_message;
    std::uint64_t history = 0, events = 0, splits = 0;// splits: of this history
    double source_weight = 1;
    bool recorded = false;// whether the current crossing was written out already
    const std::atomic<bool>* stop = nullptr;
    bool stopped() const { return stop->load(std::memory_order_relaxed); }
};

template<class Physics>
class Transport {
public:
    Transport(Model& model, const Physics& physics) : model(model), physics(physics) {
        const Geometry& g = model.geometry;
        for (std::size_t t = 0; t < model.tallies.size(); ++t) {
            const Tally& tally = model.tallies[t];
            switch (tally.kind) {
                case Tally::Kind::Surface:
                    surface_tallies.push_back(t);
                    break;
                case Tally::Kind::Point:
                    point_tallies.push_back(t);
                    break;
                default:
                    if (tally.score == Score::Heating && Physics::NEXT_EVENT) {
                        deposit_tallies.push_back(t);// photons: energy balance of each collision
                    } else if (tally.collision_estimator) {
                        collision_tallies.push_back(t);
                    } else {
                        track_tallies.push_back(t);
                    }
            }
        }
        need_components = !model.params.empty();
        stepwise = model.generate || !model.windows.bound.empty();
        record.assign(g.surfaces.size(), 0);
        for (const int s: model.record_surfaces) { record.at(s) = 1; }
        watched = record;
        for (const std::size_t t: surface_tallies) {
            for (const int s: model.tallies[t].bins) { watched.at(s) = 1; }
        }
        for (const VoxelGrid& grid: g.grids) {
            std::vector<double> densest(physics.n_materials(), 0.0);
            for (std::size_t i = 0; i < grid.material.size(); ++i) {
                const int m = grid.material[i];
                if (m >= 0) { densest[m] = std::max(densest[m], grid.density.empty() ? 1.0 : grid.density[i]); }
            }
            majorants.push_back(std::move(densest));
        }
    }

    // Runs the histories on several threads. `poll` is called regularly from the
    // calling thread and stops the run when it returns true; what has been merged
    // by then remains a valid result.
    void run(const Source& source, const RunOptions& options, const std::function<bool()>& poll) {
        constexpr std::uint64_t CHUNK = 200;
        const std::uint64_t n_chunks = (options.histories + CHUNK - 1) / CHUNK;
        int n_threads = model.settings.threads > 0 ? model.settings.threads : static_cast<int>(std::thread::hardware_concurrency());
        n_threads = static_cast<int>(std::clamp<std::uint64_t>(n_threads, 1, std::max<std::uint64_t>(n_chunks, 1)));

        std::atomic<std::uint64_t> next{0};
        std::mutex mutex;
        std::condition_variable changed;
        std::uint64_t merged = 0;
        int running = n_threads;
        std::atomic<bool> stop{false};
        std::exception_ptr error;

        const auto work = [&] {
            try {
                Worker w;
                setup(w, options);
                w.stop = &stop;
                while (!stop) {
                    const std::uint64_t chunk = next++;
                    if (chunk >= n_chunks) { break; }
                    const std::uint64_t begin = chunk * CHUNK, end = std::min(begin + CHUNK, options.histories);
                    for (std::uint64_t i = begin; i < end && !stop; ++i) { run_history(w, source, options, options.first + i); }
                    std::unique_lock<std::mutex> lock(mutex);
                    // chunks are merged in order, which makes the sums reproducible
                    changed.wait(lock, [&] { return merged == chunk || stop; });
                    if (stop) { break; }
                    merge(w, options, end - begin);
                    ++merged;
                    changed.notify_all();
                }
            } catch (...) {
                const std::lock_guard<std::mutex> lock(mutex);
                if (!error) { error = std::current_exception(); }
                stop = true;
            }
            const std::lock_guard<std::mutex> lock(mutex);
            --running;
            changed.notify_all();
        };
        std::vector<std::thread> threads;
        try {
            for (int i = 0; i < n_threads; ++i) { threads.emplace_back(work); }
        } catch (...) {// could not start every thread: carry on with those that run
            const std::lock_guard<std::mutex> lock(mutex);
            running -= n_threads - static_cast<int>(threads.size());
            if (threads.empty()) { throw; }
        }
        {
            std::unique_lock<std::mutex> lock(mutex);
            while (running > 0) {
                changed.wait_for(lock, std::chrono::milliseconds(50));
                if (running == 0 || stop) { continue; }
                lock.unlock();
                const bool interrupted = poll();
                lock.lock();
                if (interrupted) {
                    stop = true;
                    changed.notify_all();
                }
            }
        }
        for (std::thread& t: threads) { t.join(); }
        if (error) { std::rethrow_exception(error); }
    }

private:
    // particles of one history that may wait at a time
    static constexpr std::size_t MAX_BANK = 50000;
    // Beyond this many splits a history is no longer split, against runaway
    // cascades in windows that change abruptly. Not splitting causes no bias.
    static constexpr std::uint64_t MAX_SPLITS = 10000;

    Model& model;
    const Physics& physics;
    std::vector<std::size_t> track_tallies, collision_tallies, deposit_tallies, surface_tallies, point_tallies;
    std::vector<std::uint8_t> record, watched; // by surface: written out; scored in any way
    std::vector<std::vector<double>> majorants;// [grid][material] largest density factor
    bool need_components = false;
    // With weight windows, flights pause after every mean free path to check the
    // window. This is exact, because the free path distribution has no memory.
    bool stepwise = false;

    void setup(Worker& w, const RunOptions& options) const {
        w.ctx.settings = &model.settings;
        w.ctx.params = &model.params;
        w.ctx.eigenvalue = options.eigenvalue;
        w.ctx.k = options.k;
        w.ctx.want_deposits = !deposit_tallies.empty() && options.tally;
        w.tallies.resize(model.tallies.size());
        for (std::size_t t = 0; t < model.tallies.size(); ++t) { w.tallies[t].resize(model.tallies[t].size(), model.tallies[t].block()); }
        w.cache.resize(physics.n_materials());
        w.ray_cache.resize(physics.n_materials());
        w.generator_weight.resize(model.generator_weight.size());
        w.generator_score.resize(model.generator_score.size());
    }

    void merge(Worker& w, const RunOptions& options, std::uint64_t histories) {
        if (options.tally) {
            for (std::size_t t = 0; t < w.tallies.size(); ++t) {
                if (options.eigenvalue) {
                    w.tallies[t].merge_sum_into(model.cycle[t]);
                } else {
                    w.tallies[t].merge_into(model.sums[t], model.totals[t], model.largest[t]);
                }
            }
            if (!options.eigenvalue) { model.samples += histories; }
        }
        w.generator_weight.merge_into(model.generator_weight);
        w.generator_score.merge_into(model.generator_score);
        for (const Crossing& c: w.records) {
            if (model.records.size() < model.max_records) {
                model.records.push_back(c);
            } else {
                ++w.counters.dropped;
            }
        }
        w.records.clear();
        model.sites.insert(model.sites.end(), w.ctx.sites.begin(), w.ctx.sites.end());
        w.ctx.sites.clear();
        model.counters.add(w.counters);
        w.counters = Counters{};
        if (model.lost_message.empty()) { model.lost_message = w.lost_message; }
    }

    void run_history(Worker& w, const Source& source, const RunOptions& options, std::uint64_t history) const {
        w.ctx.rng = Rng(model.settings.seed, options.stage, history);
        w.history = history + options.label;
        w.events = w.splits = 0;
        w.nodes.clear();
        for (Xs& xs: w.cache) { xs.valid = false; }
        Particle p = source.sample(history, w.ctx.rng);
        physics.check_source(source, p, w.ctx.rng);
        p.source = true;
        p.tag = w.ctx.rng.next();
        w.source_weight = p.w;
        w.counters.source_weight += p.w;
        w.ctx.bank.clear();
        w.ctx.bank.push_back(p);
        while (!w.ctx.bank.empty() && !w.stopped()) {
            if (w.ctx.bank.size() > MAX_BANK) {
                throw std::runtime_error("a history has more than " + std::to_string(MAX_BANK) + " particles waiting: the problem is supercritical, or close to it, so that a fixed source has no steady state; use criticality()");
            }
            p = w.ctx.bank.back();
            w.ctx.bank.pop_back();
            track(w, p, options);
        }
        if (!options.eigenvalue) {
            for (Accumulator& t: w.tallies) { t.end_history(); }
        }
        // hand every score back to all the states it descended from
        for (std::size_t i = w.nodes.size(); i-- > 0;) {
            const Worker::Node& n = w.nodes[i];
            if (n.parent >= 0) { w.nodes[n.parent].score += n.score; }
            if (n.bin >= 0) {
                w.generator_weight.add(n.bin, n.weight);
                if (n.score != 0) { w.generator_score.add(n.bin, n.score); }
            }
        }
    }

    const Xs& lookup(std::vector<Xs>& cache, int material, const Particle& p) const {
        Xs& xs = cache[material];
        if (!xs.valid || xs.E != p.E || xs.tag != p.tag) {
            physics.lookup(material, p, need_components, xs);
            xs.E = p.E;
            xs.tag = p.tag;
            xs.valid = true;
        }
        return xs;
    }

    // Macroscopic cross section governed by parameter i in this medium.
    double governed_by(std::size_t i, const Medium& m, const Xs& xs, double E) const {
        const Param& q = model.params[i];
        if (!q.covers(m.material, E)) { return 0; }
        return m.density * governed(q.reaction, q.component < 0 ? xs.parts : xs.components[q.component]);
    }

    void track(Worker& w, Particle& p, const RunOptions& options) const {
        const Geometry& geometry = model.geometry;
        if (p.cell < 0) {
            p.cell = geometry.find(p.r, p.u);
            if (p.cell < 0) { settle(p); }
            if (p.cell < 0) { return lose(w, p, "a particle started outside every cell"); }
        }
        if (p.fresh) {
            if constexpr (Physics::NEXT_EVENT) {
                if (!point_tallies.empty() && options.tally) { score_birth(w, p); }
            }
            p.fresh = false;
        }
        p.source = false;
        if (p.E < model.settings.energy_cutoff) { return absorb_locally(w, p); }
        if (!checkpoint(w, p)) { return; }
        int still = 0;// crossings in a row without moving, at edges
        while (true) {
            if (++w.events > model.settings.max_events) {
                ++w.counters.truncated;
                return;
            }
            if (w.events % 4096 == 0 && w.stopped()) { return; }
            const Cell& cell = geometry.cells[p.cell];
            int surface;
            const double boundary = geometry.distance(p.cell, p.r, p.way(), p.on, surface);
            // A flight must not end so close to a surface that it counts as crossed.
            const double inside = boundary < INF ? boundary - 2 * tolerance(p.r + p.u * boundary) : INF;
            if (cell.grid >= 0 && !(geometry.grids[cell.grid].covers(p.r) && geometry.grids[cell.grid].covers(p.r + p.u * boundary))) {
                throw std::invalid_argument("a cell extends beyond the voxel grid that fills it");
            }
            bool collided = false, paused = false;
            Medium medium;
            if (cell.grid >= 0 && geometry.grids[cell.grid].delta) {
                const double majorant = grid_majorant(w, cell, p);
                const double d = majorant > 0 ? -std::log(w.ctx.rng()) / majorant : INF;
                if (d < inside) {
                    advance(p, d);
                    medium = geometry.medium(p.cell, p.r);
                    const Xs* xs = medium.material >= 0 ? &lookup(w.cache, medium.material, p) : nullptr;
                    const double total = xs ? medium.density * xs->total : 0;
                    // a tentative collision estimates the flux whether or not it is real
                    score_point(w, p, medium, xs, 1 / majorant, options, track_tallies);
                    score_point(w, p, medium, xs, 1 / majorant, options, collision_tallies);
                    if (xs) {
                        w.counters.k_track += p.w / majorant * medium.density * xs->parts.nu_fission;
                    }
                    if (w.ctx.rng() * majorant >= total) {
                        for (std::size_t i = 0; xs && i < model.params.size(); ++i) {
                            p.D[i] -= governed_by(i, medium, *xs, p.E) / (majorant - total);
                        }
                        if (stepwise && !checkpoint(w, p)) { return; }
                        continue;
                    }
                    collided = true;
                } else if (majorant > 0) {
                    advance(p, boundary);
                } else {// nothing interacts, so there are no tentative collisions to score at
                    fly(w, p, {}, nullptr, boundary, options);
                }
            } else if (cell.grid >= 0) {
                double depth = -std::log(w.ctx.rng());
                const bool long_flight = stepwise && depth > 1;
                if (long_flight) { depth = 1; }
                const VoxelGrid& grid = geometry.grids[cell.grid];
                const Vec3 start = p.r, end = p.r + p.u * boundary;
                walk_grid<true>(grid.lower, grid.spacing, grid.shape, start, p.u, boundary, [&](int voxel, double a, double b) {
                    medium = {grid.material[voxel], cell.density * (grid.density.empty() ? 1.0 : grid.density[voxel])};
                    const Xs* xs = medium.material >= 0 ? &lookup(w.cache, medium.material, p) : nullptr;
                    const double total = xs ? medium.density * xs->total : 0;
                    double length = b - a;
                    if (total > 0 && total * length >= depth && a + depth / total < inside) {
                        length = depth / total;
                        (long_flight ? paused : collided) = true;
                    }
                    depth = std::max(depth - total * length, 0.0);
                    fly(w, p, medium, xs, length, options);
                    return !collided && !paused;
                });
                if (!collided && !paused) { p.r = end; }// without the rounding errors of many steps
            } else {
                medium = {cell.material, cell.density};
                const Xs* xs = medium.material >= 0 ? &lookup(w.cache, medium.material, p) : nullptr;
                const double total = xs ? medium.density * xs->total : 0;
                double d = total > 0 ? -std::log(w.ctx.rng()) / total : INF;
                const bool long_flight = stepwise && total > 0 && d * total > 1;
                if (long_flight) { d = 1 / total; }
                (long_flight ? paused : collided) = d < inside;
                const double length = d < inside ? d : boundary;
                if (length < INF) { fly(w, p, medium, xs, length, options); }
            }
            if (collided) {
                if (!collide(w, p, medium, options)) { return; }
                if (p.E < model.settings.energy_cutoff) { return absorb_locally(w, p); }
                p.tag = w.ctx.rng.next();
                if (!checkpoint(w, p)) { return; }
                continue;
            }
            if (paused) {
                if (!checkpoint(w, p)) { return; }
                continue;
            }
            if (surface < 0) { return lose(w, p, "a particle can fly to infinity; enclose the geometry in vacuum boundaries"); }
            still = boundary > COINCIDENT ? 0 : still + 1;
            if (still > 100) { return lose(w, p, "a particle was caught in an edge"); }
            const int before = p.cell;
            if (!cross(w, p, surface, options)) { return; }
            if (p.cell != before && !checkpoint(w, p)) { return; }
        }
    }

    double grid_majorant(Worker& w, const Cell& cell, const Particle& p) const {
        double best = 0;
        const std::vector<double>& densest = majorants[cell.grid];
        for (std::size_t m = 0; m < densest.size(); ++m) {
            if (densest[m] > 0) { best = std::max(best, densest[m] * lookup(w.cache, static_cast<int>(m), p).total); }
        }
        // Derivatives need virtual collisions to be possible in every material: where
        // they are not, their likelihood ratio does not exist.
        return best * cell.density * (model.params.empty() ? 1.0 : 1.5);
    }

    static void advance(Particle& p, double length) {
        p.r = p.r + p.u * length;
        if (length > 0) { p.on = On{}; }
    }

    // Move in a uniform medium, scoring track lengths.
    void fly(Worker& w, Particle& p, const Medium& medium, const Xs* xs, double length, const RunOptions& options) const {
        const std::size_t n_params = xs ? model.params.size() : 0;
        std::array<double, MAX_PARAMS> sigma;
        for (std::size_t i = 0; i < n_params; ++i) { sigma[i] = governed_by(i, medium, *xs, p.E); }
        if (xs) { w.counters.k_track += p.w * length * medium.density * xs->parts.nu_fission; }
        // without collisions, collision estimators of the flux use the track as well
        const bool empty = !xs || medium.density * xs->total == 0;
        const std::size_t n_track = track_tallies.size(), n_tallies = n_track + (empty ? collision_tallies.size() : 0);
        for (std::size_t k = 0; options.tally && k < n_tallies; ++k) {
            const std::size_t t = k < n_track ? track_tallies[k] : collision_tallies[k - n_track];
            const Tally& tally = model.tallies[t];
            const int e = tally.energy_bin(p.E);
            const bool flux = tally.score == Score::Flux;
            if (e < 0 || (k >= n_track && !flux)) { continue; }
            if (!flux && !xs) { continue; }
            const double scale = p.w * tally.weight(p.E);
            const double R = flux ? 1 : medium.density * response(tally.score, xs->parts);
            // The derivative of the flux at depth s carries D - sigma s: integrate over the segment.
            const auto score = [&](int space, double a, double b) {
                add(w, t, tally, space, e, p, scale * R * (b - a), [&](std::size_t i) {
                    const double own = i < n_params ? sigma[i] : 0;
                    double value = R * (p.D[i] * (b - a) - 0.5 * own * (b * b - a * a));
                    if (!flux) { value += response_change(tally.score, i, medium, *xs, p.E) * (b - a); }
                    return scale * value;
                });
            };
            if (tally.kind == Tally::Kind::Mesh) {
                walk_grid(tally.lower, tally.spacing, tally.shape, p.r, p.u, length, [&](int voxel, double a, double b) {
                    score(voxel, a, b);
                    return true;
                });
            } else {
                const int space = tally.kind == Tally::Kind::Global ? 0 : tally.lookup[p.cell];
                if (space >= 0) { score(space, 0, length); }
            }
        }
        for (std::size_t i = 0; i < n_params; ++i) { p.D[i] -= sigma[i] * length; }
        advance(p, length);
    }

    double response_change(Score score, std::size_t i, const Medium& m, const Xs& xs, double E) const {
        const Param& q = model.params[i];
        if (!q.covers(m.material, E)) { return 0; }
        return m.density * response_derivative(score, q.reaction, q.component < 0 ? xs.parts : xs.components[q.component]);
    }

    int locate(const Tally& tally, const Particle& p) const {
        switch (tally.kind) {
            case Tally::Kind::Cell:
                return tally.lookup[p.cell];
            case Tally::Kind::Mesh: {
                int index = 0;
                for (int i = 0; i < 3; ++i) {
                    const int bin = grid_bin((p.r[i] - tally.lower[i]) / tally.spacing[i], tally.shape[i]);
                    if (bin < 0) { return -1; }
                    index = index * tally.shape[i] + bin;
                }
                return index;
            }
            default:
                return 0;
        }
    }

    // Score value and derivatives; derivative(i) is only evaluated if the tally wants it.
    template<class Derivative>
    void add(Worker& w, std::size_t t, const Tally& tally, int space, int energy, const Particle& p, double value, Derivative&& derivative) const {
        const std::size_t bin = static_cast<std::size_t>(space) * tally.n_energy + energy;
        w.tallies[t].score(bin, value);
        for (int i = 0; i + 1 < tally.n_blocks; ++i) { w.tallies[t].score((i + 1) * tally.block() + bin, derivative(i)); }
        if (static_cast<int>(t) == model.generator_tally && p.node >= 0) { w.nodes[p.node].score += value; }
    }

    // Collision estimator: the point stands for a track of the given length.
    void score_point(Worker& w, const Particle& p, const Medium& medium, const Xs* xs, double length,
                     const RunOptions& options, const std::vector<std::size_t>& which) const {
        for (std::size_t k = 0; options.tally && k < which.size(); ++k) {
            const Tally& tally = model.tallies[which[k]];
            const int e = tally.energy_bin(p.E), space = locate(tally, p);
            const bool flux = tally.score == Score::Flux;
            if (e < 0 || space < 0 || (!flux && !xs)) { continue; }
            const double scale = p.w * tally.weight(p.E) * length;
            const double R = flux ? 1 : medium.density * response(tally.score, xs->parts);
            add(w, which[k], tally, space, e, p, scale * R, [&](std::size_t i) {
                return scale * (R * p.D[i] + (flux ? 0 : response_change(tally.score, i, medium, *xs, p.E)));
            });
        }
    }

    bool collide(Worker& w, Particle& p, const Medium& medium, const RunOptions& options) const {
        const Xs& xs = lookup(w.cache, medium.material, p);
        ++w.counters.collisions;
        w.counters.k_collision += p.w * xs.parts.nu_fission / xs.total;
        const bool delta = model.geometry.cells[p.cell].grid >= 0 && model.geometry.grids[model.geometry.cells[p.cell].grid].delta;
        if (!delta) { score_point(w, p, medium, &xs, 1 / (medium.density * xs.total), options, collision_tallies); }
        if constexpr (Physics::NEXT_EVENT) {
            if (!point_tallies.empty() && options.tally) { score_next_event(w, p, medium, xs); }
        }
        const std::size_t before = w.ctx.bank.size();
        const Vec3 position = p.r;
        p.lean = Vec3{};
        const bool alive = physics.collide(medium.material, xs, p, w.ctx);
        for (std::size_t i = before; i < w.ctx.bank.size(); ++i) {
            w.ctx.bank[i].cell = p.cell;
            w.ctx.bank[i].tag = w.ctx.rng.next();
        }
        for (const auto& [particle, energy]: w.ctx.deposits) { score_deposit(w, particle, position, energy); }
        w.ctx.deposits.clear();
        if (alive && p.fresh) {
            // emitted isotropically (annihilation): score like a source particle
            p.tag = w.ctx.rng.next();
            w.ctx.bank.push_back(p);
            return false;
        }
        return alive;
    }

    void score_deposit(Worker& w, const Particle& p, const Vec3& position, double energy) const {
        Particle q = p;
        q.r = position;
        for (const std::size_t t: deposit_tallies) {
            const Tally& tally = model.tallies[t];
            const int space = locate(tally, q), e = tally.energy_bin(p.E);
            if (space < 0 || e < 0) { continue; }
            const double value = energy * tally.weight(p.E);
            add(w, t, tally, space, e, p, value, [&](std::size_t i) { return value * p.D[i]; });
        }
    }

    void absorb_locally(Worker& w, const Particle& p) const {
        if (w.ctx.want_deposits) { score_deposit(w, p, p.r, p.w * p.E); }
    }

    // Take the particle, which has reached `surface`, to the other side. False: it is gone.
    bool cross(Worker& w, Particle& p, int surface, const RunOptions& options) const {
        const Geometry& geometry = model.geometry;
        const Surface& s = geometry.surfaces[surface];
        const int here = p.cell;
        const On before = p.on;
        p.on = {surface, s.heads_positive(s.gradient(p.r), p.way())};
        w.recorded = false;
        // Where the cell continues behind the surface, as inside a union or beyond the
        // face of a solid that was cut out, the surface bounds nothing and does nothing.
        // Neither does it if the particle only touches it.
        if (geometry.contains(geometry.cells[here], p.r, p.way(), p.on)) { return true; }
        if (const int other = bounding(p, surface); other != surface) {
            p.on = before;
            return cross(w, p, other, options);
        }
        ++w.counters.crossings;
        switch (s.boundary) {
            case Boundary::Vacuum:
                score_crossing(w, p, surface, p.on.positive, options);
                score_coincident(w, p, here, -1, options);
                w.counters.leakage += p.w;
                return false;
            case Boundary::Reflective: {
                score_crossing(w, p, surface, p.on.positive, options);
                const Vec3 normal = unit(s.gradient(p.r));
                p.u = unit(p.u - normal * (2 * dot(p.u, normal)));
                p.on.positive = !p.on.positive;
                // it may run along this mirror: it stays on the side of the cell then
                p.lean = p.lean + normal * ((p.on.positive ? 1 : -1) - dot(p.lean, normal));
                return true;
            }
            case Boundary::Periodic: {
                Particle q = p;
                shift(q, s);
                if (q.cell >= 0) {
                    score_crossing(w, p, surface, p.on.positive, options);
                    p = q;
                    return true;
                }
                break;
            }
            case Boundary::Transmission: {
                const int next = geometry.find(p.r, p.way(), p.on);
                if (next >= 0) {
                    score_crossing(w, p, surface, p.on.positive, options);
                    score_coincident(w, p, here, next, options);
                    p.cell = next;
                    return true;
                }
            }
        }
        // There is no cell behind it, but perhaps a boundary at the same place or edge.
        const bool periodic = s.boundary == Boundary::Periodic;
        const int end = geometry.left_through(here, p.r, p.way(), p.on, [&](const Surface& other) {
            return other.boundary != Boundary::Transmission && !(periodic && other.boundary == Boundary::Periodic);
        });
        if (end >= 0) {
            p.on = before;
            return cross(w, p, end, options);
        }
        if (!periodic && settle(p)) { return true; }
        lose(w, p, "a particle left every cell; the geometry has a gap");
        return false;
    }

    // Of several surfaces of a union or complement that lie at the same place, the one
    // that bounds the cell where the particle leaves it.
    int bounding(const Particle& p, int surface) const {
        const Geometry& geometry = model.geometry;
        const Cell& cell = geometry.cells[p.cell];
        if (cell.simple) { return surface; }
        const Way back{p.u * -1.0, p.lean};
        const On behind{surface, !p.on.positive};
        if (!geometry.contains(cell, p.r, back, behind) || !geometry.contains(cell, p.r, back, p.on)) { return surface; }
        for (const int k: cell.surfaces) {
            const Surface& s = geometry.surfaces[k];
            Vec3 g;
            if (k == surface || !s.on_surface(p.r, s.value(p.r), g) || dot(g, p.u) == 0) { continue; }
            if (!geometry.contains(cell, p.r, back, behind, {k, dot(g, p.u) > 0})) { return k; }
        }
        return surface;
    }

    // A particle moving within a plane is taken to be on its negative side. If there is no
    // cell, as when the plane is a mirror, it leans to the other side until it collides.
    bool settle(Particle& p) const {
        for (int i = 0; i < 8; ++i) {
            const Vec3 lean{i & 1 ? -1.0 : 1.0, i & 2 ? -1.0 : 1.0, i & 4 ? -1.0 : 1.0};
            const int cell = model.geometry.find(p.r, {p.u, lean}, p.on);
            if (cell >= 0) {
                p.lean = lean;
                p.cell = cell;
                return true;
            }
        }
        return false;
    }

    // Surfaces at the same place as the one just crossed are crossed as well: touching
    // solids may each have their own. `next` is -1 outside of the geometry.
    void score_coincident(Worker& w, const Particle& p, int here, int next, const RunOptions& options) const {
        if (!options.tally || (surface_tallies.empty() && model.record_surfaces.empty())) { return; }
        const Geometry& geometry = model.geometry;
        const Way back{p.u * -1.0, p.lean};
        const On behind{p.on.surface, !p.on.positive};
        std::vector<int> scored;// hardly ever used, and does not allocate until then
        const auto score = [&](int k, bool arriving) {
            const Surface& s = geometry.surfaces[k];
            Vec3 g;
            const double f = watched[k] && k != p.on.surface && s.boundary == Boundary::Transmission ? s.value(p.r) : INF;
            if (f == INF || !s.on_surface(p.r, f, g) || dot(g, p.u) == 0) { return; }
            const bool positive = dot(g, p.u) > 0;
            const bool bounds = arriving ? !geometry.contains(geometry.cells[next], p.r, p.way(), p.on, {k, !positive})
                                         : !geometry.contains(geometry.cells[here], p.r, back, behind, {k, positive});
            if (bounds) {
                score_crossing(w, p, k, positive, options);
                scored.push_back(k);
            }
        };
        for (const int k: geometry.cells[here].surfaces) { score(k, false); }
        if (next < 0) { return; }
        for (const int k: geometry.cells[next].surfaces) {
            if (std::find(scored.begin(), scored.end(), k) == scored.end()) { score(k, true); }
        }
    }

    // Periodic boundary. At an edge the particle leaves through several planes at once.
    void shift(Particle& p, const Surface& s) const {
        const Geometry& geometry = model.geometry;
        p.r = p.r + s.shift;
        p.on.surface = s.periodic;
        p.cell = geometry.find(p.r, p.way(), p.on);
        for (int edges = 0; edges < 4 && p.cell < 0; ++edges) {
            for (const Surface& other: geometry.surfaces) {
                Vec3 g;
                if (other.boundary != Boundary::Periodic || dot(other.shift, p.u) >= 0 || !other.on_surface(p.r, other.value(p.r), g)) { continue; }
                p.r = p.r + other.shift;
                p.on = {other.periodic, dot(g, p.u) > 0};
                p.cell = geometry.find(p.r, p.way(), p.on);
                break;
            }
        }
    }

    void score_crossing(Worker& w, const Particle& p, int surface, bool outwards, const RunOptions& options) const {
        if (!options.tally || !watched[surface]) { return; }
        for (const std::size_t t: surface_tallies) {
            const Tally& tally = model.tallies[t];
            const int i = tally.lookup[surface], e = tally.energy_bin(p.E);
            if (i < 0 || e < 0) { continue; }
            const double value = p.w * tally.weight(p.E);
            add(w, t, tally, 2 * i + (outwards ? 0 : 1), e, p, value, [&](std::size_t k) { return value * p.D[k]; });
        }
        if (!record[surface]) { return; }
        if (w.records.size() < model.max_records) {
            w.records.push_back({p.r, p.u, p.E, p.w, surface, w.history, w.recorded});
            w.recorded = true;
        } else {
            ++w.counters.dropped;
        }
    }

    // Record the state for the weight window generator, then apply the weight
    // window or plain roulette. Returns false if the particle was killed.
    bool checkpoint(Worker& w, Particle& p) const {
        if (model.generate) {
            w.nodes.push_back({model.generator.bin(p.r, p.E), p.node, p.w, 0});
            p.node = static_cast<int>(w.nodes.size()) - 1;
        }
        Rng& rng = w.ctx.rng;
        if (!model.windows.bound.empty()) {
            const int bin = model.windows.bin(p.r, p.E);
            const double low = bin >= 0 ? model.windows.bound[bin] * w.source_weight : 0;
            if (low > 0) {
                const double high = low * model.windows.upper_ratio;
                if (p.w > high && w.splits < MAX_SPLITS) {
                    const int n = static_cast<int>(std::min<double>(std::ceil(p.w / high), model.windows.max_split));
                    p.w /= n;
                    for (int i = 1; i < n; ++i) { w.ctx.bank.push_back(p); }
                    w.counters.splits += n - 1;
                    w.splits += n - 1;
                } else if (p.w < low) {
                    const double survive = std::min(low * model.windows.survival_ratio, p.w * 100);
                    ++w.counters.roulettes;
                    if (rng() * survive >= p.w) { return false; }
                    p.w = survive;
                }
                return true;
            }
        }
        const Settings& s = model.settings;
        if (s.survival_biasing && p.w < s.weight_cutoff * w.source_weight) {
            const double survive = s.weight_survive * w.source_weight;
            ++w.counters.roulettes;
            if (rng() * survive >= p.w) { return false; }
            p.w = survive;
        }
        return true;
    }

    void lose(Worker& w, const Particle& p, const char* why) const {
        ++w.counters.lost;
        if (w.lost_message.empty()) {
            w.lost_message = std::string(why) + " (at " + std::to_string(p.r.x) + ", " + std::to_string(p.r.y) + ", " + std::to_string(p.r.z) + " cm)";
        }
    }

    // Point detectors -------------------------------------------------------

    void score_birth(Worker& w, const Particle& p) const {
        for (const std::size_t t: point_tallies) {
            const Tally& tally = model.tallies[t];
            if (p.source && tally.collided_only) { continue; }
            for (int i = 0; i < tally.n_space; ++i) {
                const Vec3 path = tally.points[i] - p.r;
                detect(w, t, i, p, path, p.E, p.g, p.w / (4 * PI), p.D);
            }
        }
    }

    void score_next_event(Worker& w, const Particle& p, const Medium& medium, const Xs& xs) const {
        for (const std::size_t t: point_tallies) {
            const Tally& tally = model.tallies[t];
            for (int i = 0; i < tally.n_space; ++i) {
                const Vec3 path = tally.points[i] - p.r;
                const double distance = norm(path);
                const Vec3 direction = distance > 0 ? path * (1 / distance) : p.u;
                physics.next_event(medium.material, xs, p, direction, w.ctx,
                                   [&](double E, int g, double value, const std::array<double, MAX_PARAMS>& D) {
                                       detect(w, t, i, p, path, E, g, value, D);
                                   });
            }
        }
    }

    // Uncollided flux at the detector from `value` particles per steradian emitted at p.r.
    void detect(Worker& w, std::size_t t, int detector, const Particle& p, const Vec3& path, double E, int g,
                double value, std::array<double, MAX_PARAMS> D) const {
        const Tally& tally = model.tallies[t];
        const int e = tally.energy_bin(E);
        if (e < 0 || E < model.settings.energy_cutoff || !(value > 0)) { return; }
        const double distance = norm(path);
        Particle q = p;
        q.E = E;
        q.g = g;
        q.tag = p.tag + 1;
        q.lean = Vec3{};
        const std::size_t n_params = model.params.size();
        double flux;
        if (distance < tally.exclusion || distance == 0) {
            // average over the exclusion sphere, taken as filled with the local medium
            const double R = tally.exclusion;
            if (R <= 0) { return; }
            const Medium medium = model.geometry.medium(p.cell, p.r);
            const Xs* xs = medium.material >= 0 ? &lookup(w.ray_cache, medium.material, q) : nullptr;
            const double total = xs ? medium.density * xs->total : 0;
            const double escape = -std::expm1(-total * R), mean = total * R > 1e-8 ? escape / total : R;
            flux = 3 * value * mean / (R * R * R);
            for (std::size_t i = 0; xs && total * R > 1e-8 && i < n_params; ++i) {
                D[i] += governed_by(i, medium, *xs, E) * (R * (1 - escape) / escape - 1 / total);
            }
        } else {
            q.u = path * (1 / distance);
            std::array<double, MAX_PARAMS> thickness{};
            const double depth = optical_depth(w, q, distance, thickness);
            if (depth == INF) { return; }
            flux = value * std::exp(-depth) / (distance * distance);
            for (std::size_t i = 0; i < n_params; ++i) { D[i] -= thickness[i]; }
        }
        flux *= tally.weight(E);
        add(w, t, tally, detector, e, p, flux, [&](std::size_t i) { return flux * D[i]; });
    }

    double optical_depth(Worker& w, Particle& q, double distance, std::array<double, MAX_PARAMS>& thickness) const {
        const Geometry& geometry = model.geometry;
        double depth = 0;
        const auto pass = [&](const Medium& m, double length) {
            if (m.material < 0) { return; }
            const Xs& xs = lookup(w.ray_cache, m.material, q);
            depth += m.density * xs.total * length;
            for (std::size_t i = 0; i < model.params.size(); ++i) { thickness[i] += governed_by(i, m, xs, q.E) * length; }
        };
        for (int crossings = 0; crossings < 1000000; ++crossings) {
            const Cell& cell = geometry.cells[q.cell];
            int surface;
            const double boundary = geometry.distance(q.cell, q.r, q.u, q.on, surface);
            const double length = std::min(boundary, distance);
            if (cell.grid >= 0) {
                const VoxelGrid& grid = geometry.grids[cell.grid];
                walk_grid<true>(grid.lower, grid.spacing, grid.shape, q.r, q.u, length, [&](int voxel, double a, double b) {
                    pass({grid.material[voxel], cell.density * (grid.density.empty() ? 1.0 : grid.density[voxel])}, b - a);
                    return depth < 200;
                });
            } else {
                pass({cell.material, cell.density}, length);
            }
            if (depth > 200) { return INF; }
            if (boundary >= distance - tolerance(q.r + q.u * length)) { return depth; }// may lie on the surface
            distance -= length;
            advance(q, length);
            q.on = {surface, geometry.surfaces[surface].heads_positive(geometry.surfaces[surface].gradient(q.r), q.u)};
            if (geometry.contains(cell, q.r, q.u, q.on)) { continue; }
            if (geometry.surfaces[surface].boundary != Boundary::Transmission) { return INF; }
            q.cell = geometry.find(q.r, q.u, q.on);
            if (q.cell < 0) { return INF; }
        }
        return INF;
    }
};

}// namespace transport
