
#include "geant4_application/Tallies.h"
#include "geant4_application/Biasing.h"

#include <G4Event.hh>
#include <G4EventManager.hh>
#include <G4HadronicProcessType.hh>
#include <G4LogicalVolume.hh>
#include <G4PhysicalVolumeStore.hh>
#include <G4PrimaryVertex.hh>
#include <G4TransportationManager.hh>
#include <G4VPhysicalVolume.hh>
#include <G4VProcess.hh>
#include <G4VSolid.hh>
#include <Randomize.hh>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <functional>

using namespace std;
using namespace geant4_app;

map<string, TallyDefinition> TallyRecorder::definitions = {};
map<string, TallyResult> TallyRecorder::results = {};
unordered_map<const G4VPhysicalVolume*, vector<int>> TallyRecorder::byVolume = {};

static int BinOf(const vector<double>& edges, double x) {
    if (edges.empty()) { return 0; }
    if (!(x >= edges.front() && x < edges.back())) { return -1; }
    return static_cast<int>(upper_bound(edges.begin(), edges.end(), x) - edges.begin()) - 1;
}

/// 0 outside of the table: a response that is not known must not be made up.
static double Response(const TallyDefinition& definition, double energy) {
    const auto &x = definition.responseEnergy, &y = definition.responseValue;
    if (x.empty()) { return 1; }
    if (energy < x.front() || energy > x.back()) { return 0; }
    const size_t i = min<size_t>(upper_bound(x.begin(), x.end(), energy) - x.begin(), x.size() - 1);
    if (definition.logarithmic && x[i - 1] > 0 && y[i - 1] > 0 && y[i] > 0) {
        return y[i - 1] * pow(y[i] / y[i - 1], log(energy / x[i - 1]) / log(x[i] / x[i - 1]));
    }
    return y[i - 1] + (y[i] - y[i - 1]) * (energy - x[i - 1]) / (x[i] - x[i - 1]);
}

void TallyRecorder::Prepare() {
    // how often each volume exists: one placed inside of several copies of its mother has one object only
    unordered_map<const G4VPhysicalVolume*, double> copies;
    const function<void(const G4VPhysicalVolume*, double)> count = [&](const G4VPhysicalVolume* volume, double n) {
        n *= volume->GetMultiplicity();
        copies[volume] += n;
        const auto* logical = volume->GetLogicalVolume();
        for (size_t i = 0; i < logical->GetNoDaughters(); ++i) { count(logical->GetDaughter(static_cast<int>(i)), n); }
    };
    count(G4TransportationManager::GetTransportationManager()->GetNavigatorForTracking()->GetWorldVolume(), 1);

    results.clear();
    byVolume.clear();
    int index = 0;
    for (const auto& [name, definition]: definitions) {
        auto& result = results[name];
        const size_t bins = definition.edges.empty() ? 1 : definition.edges.size() - 1;
        if (definition.kind != TallyDefinition::Kind::Nuclides) {
            result.sum.assign(bins, 0);
            result.squares.assign(bins, 0);
        }
        result.size = definition.size;
        const auto volumes = FindVolumes(definition.volume, definition.daughters);
        if (definition.daughters) {
            // a volume inside of another one is one object for all places of that one
            for (const auto* volume: volumes) {
                const auto* mother = volume->GetMotherLogical();
                if (mother == nullptr || volume->GetName() == definition.volume || volume->GetLogicalVolume()->GetName() == definition.volume) { continue; }
                for (const auto* other: *G4PhysicalVolumeStore::GetInstance()) {
                    if (other->GetLogicalVolume() == mother && volumes.count(other) == 0) {
                        throw invalid_argument("Tally '" + name + "': '" + volume->GetName() + "' is inside of '" + definition.volume +
                                               "' and also of '" + other->GetName() + "', and Geant4 cannot tell these apart here. " +
                                               "Give the logical volume of '" + definition.volume + "' to count all of them, or give the places their own logical volumes");
                    }
                }
            }
        }
        // The size of one copy of a volume is not that of the others for some kinds.
        const auto computable = [&](const G4VPhysicalVolume* volume) {
            EAxis axis;
            G4int replicas;
            G4double width, offset;
            G4bool consuming;
            if (volume->IsReplicated()) { volume->GetReplicationData(axis, replicas, width, offset, consuming); }
            if (volume->IsParameterised() || (volume->IsReplicated() && axis == kRho)) {
                throw invalid_argument("Tally '" + name + "': the size of '" + volume->GetName() +
                                       "' differs from copy to copy; give volume_cm3");
            }
        };
        for (const auto* volume: volumes) {
            byVolume[volume].push_back(index);
            if (definition.kind == TallyDefinition::Kind::Fluence && definition.size <= 0) {
                // without the volumes inside, whose steps do not count either
                computable(volume);
                auto* logical = volume->GetLogicalVolume();
                double size = logical->GetSolid()->GetCubicVolume();
                for (size_t i = 0; i < logical->GetNoDaughters(); ++i) {
                    const auto* daughter = logical->GetDaughter(static_cast<int>(i));
                    computable(daughter);
                    size -= daughter->GetMultiplicity() * daughter->GetLogicalVolume()->GetSolid()->GetCubicVolume();
                }
                result.size += size * copies[volume];
            }
        }
        ++index;
    }
}

TallyRecorder::TallyRecorder() {
    for (const auto& [name, definition]: definitions) {
        Local local;
        local.definition = &definition;
        const size_t bins = definition.edges.empty() ? 1 : definition.edges.size() - 1;
        if (definition.kind != TallyDefinition::Kind::Nuclides) {
            local.total.sum.assign(bins, 0);
            local.total.squares.assign(bins, 0);
        }
        if (definition.kind == TallyDefinition::Kind::Fluence) { local.event.assign(bins, 0); }
        tallies.push_back(std::move(local));
    }
}

void TallyRecorder::BeginEvent() {
    if (Branches::active) { Branches::Reset(); }
}

void TallyRecorder::TrackBegin(const G4Track* track) {
    // Nuclides that reactions leave behind. Decays do not count, and neither do nuclei that
    // elastic scattering only pushed.
    // Suspended tracks start again, and a particle that was biased has a copy that goes on.
    if (track->GetCurrentStepNumber() > 0) { return; }
    const auto* info = TrackInfo::needed ? TrackInfo::Of(*track) : nullptr;
    if (info != nullptr && info->survivor) { return; }
    const auto* creator = track->GetCreatorProcess();
    if (byVolume.empty() || creator == nullptr || track->GetParticleDefinition()->GetParticleType() != "nucleus") { return; }
    if (creator->GetProcessType() != fHadronic || creator->GetProcessSubType() == fHadronElastic || track->GetVolume() == nullptr) { return; }
    const auto it = byVolume.find(track->GetVolume());
    if (it == byVolume.end()) { return; }
    for (const int i: it->second) {
        if (tallies[i].definition->kind == TallyDefinition::Kind::Nuclides) {
            tallies[i].eventNuclides[track->GetParticleDefinition()->GetParticleName()] += track->GetWeight();
        }
    }
}

void TallyRecorder::Step(const G4Step* step) {
    const auto* before = step->GetPreStepPoint();
    const auto it = byVolume.find(before->GetPhysicalVolume());
    if (it != byVolume.end()) {
        const auto* track = step->GetTrack();
        const double deposit = step->GetTotalEnergyDeposit();
        // charged particles lose energy on the way of a step
        const double high = before->GetKineticEnergy();
        const double loss = before->GetCharge() != 0 ? max(deposit - step->GetNonIonizingEnergyDeposit(), 0.) : 0.;
        const double low = max(high - loss, 0.);
        for (const int i: it->second) {
            auto& tally = tallies[i];
            const auto& definition = *tally.definition;
            if (definition.kind == TallyDefinition::Kind::Fluence) {
                const auto& particles = definition.particles;
                if (!particles.empty() && find(particles.begin(), particles.end(), track->GetParticleDefinition()->GetParticleName()) == particles.end()) { continue; }
                const double length = before->GetWeight() * step->GetStepLength();
                const auto score = [&](double from, double to, double part) {
                    const double energy = (from + to) / 2;
                    const int bin = BinOf(definition.edges, energy);
                    if (bin < 0) { return; }
                    const double x = length * part * Response(definition, energy);
                    if (x == 0) { return; }
                    if (tally.event[bin] == 0) { tally.touched.push_back(bin); }
                    tally.event[bin] += x;
                };
                const auto& edges = definition.edges;
                if (high - low <= 1e-9 * high) {
                    score(high, high, 1);
                } else if (edges.empty()) {
                    score(low, high, 1);
                } else {
                    // shared by the energy that the particle has on the way
                    auto k = static_cast<size_t>(max<ptrdiff_t>(upper_bound(edges.begin(), edges.end(), low) - edges.begin() - 1, 0));
                    for (; k + 1 < edges.size() && edges[k] < high; ++k) {
                        const double from = max(low, edges[k]), to = min(high, edges[k + 1]);
                        if (to > from) { score(from, to, (to - from) / (high - low)); }
                    }
                }
            } else if (definition.kind == TallyDefinition::Kind::PulseHeight && deposit > 0) {
                const size_t branch = Branches::active ? TrackInfo::Of(*track)->stepBranch : 0;
                if (tally.event.size() <= branch) { tally.event.resize(branch + 1, 0); }
                tally.event[branch] += deposit;
            }
        }
    }
}

vector<pair<double, double>> TallyRecorder::Deposits(const Local& tally, int branch) const {
    // More combinations than this are sampled, which keeps the average right.
    constexpr size_t limit = 1000;
    const auto simplify = [](vector<pair<double, double>>& x) {
        sort(x.begin(), x.end());
        size_t n = 0;
        for (size_t i = 1; i < x.size(); ++i) {
            if (x[i].first == x[n].first) {
                x[n].second += x[i].second;
            } else {
                x[++n] = x[i];
            }
        }
        x.resize(n + 1);
    };
    vector<pair<double, double>> result = {{branch < static_cast<int>(tally.event.size()) ? tally.event[branch] : 0., 1.}};
    if (!Branches::active) { return result; }
    for (const auto& split: Branches::In(branch)) {
        vector<pair<double, double>> one, sums;
        for (int i = 0; i < split.n; ++i) {
            for (const auto& [energy, p]: Deposits(tally, split.first + i)) { one.emplace_back(energy, p / split.n); }
        }
        simplify(one);
        if (one.size() == 1 && one[0].first == 0) { continue; }
        for (const auto& [e1, p1]: result) {
            for (const auto& [e2, p2]: one) { sums.emplace_back(e1 + e2, p1 * p2); }
        }
        simplify(sums);
        if (sums.size() > limit) {
            vector<pair<double, double>> sample;
            double cumulative = 0;
            size_t taken = 0;
            const double offset = G4UniformRand();
            for (const auto& [energy, p]: sums) {
                cumulative += p;
                size_t n = 0;
                while (taken < limit && (static_cast<double>(taken) + offset) / limit < cumulative) {
                    ++taken;
                    ++n;
                }
                if (n > 0) { sample.emplace_back(energy, static_cast<double>(n) / limit); }
            }
            sums = std::move(sample);
        }
        result = std::move(sums);
    }
    return result;
}

void TallyRecorder::AddPulseHeight(Local& tally) {
    if (tally.event.empty()) { return; }
    const auto* event = G4EventManager::GetEventManager()->GetConstCurrentEvent();
    const auto* vertex = event == nullptr ? nullptr : event->GetPrimaryVertex();
    const double weight = vertex == nullptr ? 1 : vertex->GetWeight();
    map<int, double> bins;
    for (const auto& [energy, p]: Deposits(tally, 0)) {
        const int bin = energy > 0 ? BinOf(tally.definition->edges, energy) : -1;
        if (bin >= 0) { bins[bin] += p * weight; }
    }
    for (const auto& [bin, x]: bins) {
        tally.total.sum[bin] += x;
        tally.total.squares[bin] += x * x;
    }
    tally.event.clear();
}

void TallyRecorder::EndEvent() {
    for (auto& tally: tallies) {
        ++tally.total.events;
        if (tally.definition->kind == TallyDefinition::Kind::PulseHeight) {
            AddPulseHeight(tally);
        }
        for (const int bin: tally.touched) {
            tally.total.sum[bin] += tally.event[bin];
            tally.total.squares[bin] += tally.event[bin] * tally.event[bin];
            tally.event[bin] = 0;
        }
        tally.touched.clear();
        for (const auto& [name, x]: tally.eventNuclides) {
            auto& total = tally.total.nuclides[name];
            total.first += x;
            total.second += x * x;
        }
        tally.eventNuclides.clear();
    }
}

void TallyRecorder::Merge() {
    size_t i = 0;
    for (const auto& [name, definition]: definitions) {
        auto& result = results[name];
        const auto& total = tallies[i++].total;
        for (size_t bin = 0; bin < total.sum.size(); ++bin) {
            result.sum[bin] += total.sum[bin];
            result.squares[bin] += total.squares[bin];
        }
        for (const auto& [nuclide, x]: total.nuclides) {
            result.nuclides[nuclide].first += x.first;
            result.nuclides[nuclide].second += x.second;
        }
        result.events += total.events;
    }
}
