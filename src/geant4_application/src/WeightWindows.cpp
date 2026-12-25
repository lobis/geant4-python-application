
#include "geant4_application/WeightWindows.h"
#include "geant4_application/Biasing.h"
#include "geant4_application/PhysicsData.h"

#include <G4Event.hh>
#include <G4EventManager.hh>
#include <G4ParticleTable.hh>
#include <G4ProcessManager.hh>
#include <G4Run.hh>
#include <G4RunManager.hh>
#include <G4Step.hh>
#include <G4SystemOfUnits.hh>
#include <G4Track.hh>
#include <Randomize.hh>

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <stdexcept>

using namespace std;
using namespace geant4_app;

// Steps end this far behind a face, so that the next one starts in the next voxel.
static constexpr double overshoot = 1e-6 * CLHEP::mm;

// Beyond this many copies an event is not split any more, against runaway cascades in
// windows that change abruptly. Not splitting causes no bias.
static constexpr int maxSplitsPerEvent = 10000;

void WeightWindowMesh::Validate() const {
    double bins = energy.empty() ? 1 : static_cast<double>(energy.size()) - 1;
    for (int i = 0; i < 3; ++i) {
        if (shape[i] < 1 || !(spacing[i] > 0) || !isfinite(spacing[i]) || !isfinite(lower[i])) {
            throw invalid_argument("Invalid weight window mesh");
        }
        bins *= shape[i];
    }
    if (bins != static_cast<double>(bounds.size())) {
        throw invalid_argument("The weight window bounds do not match the mesh and energy groups");
    }
    if (adjacent_find(energy.begin(), energy.end(), [](double a, double b) { return !(a < b); }) != energy.end() || energy.size() == 1) {
        throw invalid_argument("Weight window energies must be ascending");
    }
    if (!all_of(bounds.begin(), bounds.end(), [](double x) { return isfinite(x) && x >= 0; })) {
        throw invalid_argument("Weight window bounds must be finite and not negative");
    }
    if (!(survivalRatio > 1 && upperRatio > survivalRatio && isfinite(upperRatio)) || maxSplit < 1) {
        throw invalid_argument("Weight window ratios must fulfil 1 < survival < upper, and max_split >= 1");
    }
}

double WeightWindowMesh::Bound(const G4ThreeVector& position, const G4ThreeVector& direction, double kineticEnergy) const {
    size_t index = 0;
    if (!energy.empty()) {
        if (kineticEnergy < energy.front() || kineticEnergy >= energy.back()) { return 0; }
        index = upper_bound(energy.begin(), energy.end(), kineticEnergy) - energy.begin() - 1;
    }
    for (int i = 0; i < 3; ++i) {
        const double x = (position[i] + direction[i] * 0.5 * overshoot - lower[i]) / spacing[i];
        if (!(x >= 0 && x < shape[i])) { return 0; }
        index = index * shape[i] + static_cast<size_t>(x);
    }
    return bounds[index];
}

double WeightWindowMesh::DistanceToNextVoxel(const G4ThreeVector& position, const G4ThreeVector& direction) const {
    double enter = 0, leave = DBL_MAX, next = DBL_MAX;
    for (int i = 0; i < 3; ++i) {
        const double x = position[i] + direction[i] * 0.5 * overshoot - lower[i], size = spacing[i] * shape[i];
        if (direction[i] == 0) {
            if (x < 0 || x >= size) { return DBL_MAX; }
            continue;
        }
        const double a = -x / direction[i], b = (size - x) / direction[i];
        enter = max(enter, min(a, b));
        leave = min(leave, max(a, b));
        const int forward = direction[i] > 0 ? 1 : -1;
        double face = floor(x / spacing[i]) + (forward > 0 ? 1 : 0);
        // A face that the particle is on already does not count: flying along it, it might
        // not get off it for ages.
        if ((face * spacing[i] - x) * forward < 0.1 * overshoot) { face += forward; }
        next = min(next, (face * spacing[i] - x) / direction[i]);
    }
    if (enter >= leave) { return DBL_MAX; }// misses the mesh
    return max(enter > 0 ? enter : next, 0.0) + overshoot;
}

map<string, WeightWindowMesh> WeightWindowProcess::windows = {};

WeightWindowProcess::WeightWindowProcess() : G4VProcess("weightWindow", fUserDefined) {
    pParticleChange = &particleChange;
    // the copies have weights of their own instead of the one of their parent
    particleChange.SetSecondaryWeightByProcess(true);
}

const WeightWindowMesh* WeightWindowProcess::Find(const G4Track& track) {
    const auto it = windows.find(track.GetDefinition()->GetParticleName());
    return it == windows.end() ? nullptr : &it->second;
}

G4double WeightWindowProcess::PostStepGetPhysicalInteractionLength(const G4Track& track, G4double, G4ForceCondition* condition) {
    const auto* mesh = Find(track);
    *condition = mesh == nullptr ? NotForced : Forced;
    return mesh == nullptr ? DBL_MAX : mesh->DistanceToNextVoxel(track.GetPosition(), track.GetMomentumDirection());
}

G4VParticleChange* WeightWindowProcess::PostStepDoIt(const G4Track& track, const G4Step& step) {
    particleChange.Initialize(track);
    const auto* mesh = Find(track);
    if (mesh == nullptr || track.GetTrackStatus() != fAlive || step.GetPostStepPoint()->GetPhysicalVolume() == nullptr) {
        return &particleChange;
    }
    const double low = mesh->Bound(track.GetPosition(), track.GetMomentumDirection(), track.GetKineticEnergy());
    if (low <= 0) { return &particleChange; }
    const double weight = track.GetWeight(), high = low * mesh->upperRatio;
    if (weight > high) {
        const auto* current = G4EventManager::GetEventManager()->GetConstCurrentEvent();
        const auto* currentRun = G4RunManager::GetRunManager()->GetCurrentRun();
        if (current != nullptr && currentRun != nullptr && (current->GetEventID() != event || currentRun->GetRunID() != run)) {
            event = current->GetEventID();
            run = currentRun->GetRunID();
            splits = 0;
        }
        const int n = static_cast<int>(min<double>(ceil(weight / high), mesh->maxSplit));
        if (splits >= maxSplitsPerEvent || n < 2) { return &particleChange; }
        splits += n - 1;
        SplitTrack(track, step, n, weight / n, particleChange);
    } else if (weight < low && !Branches::active) {
        const double survivor = min(low * mesh->survivalRatio, weight * 100);
        if (G4UniformRand() * survivor < weight) {
            particleChange.ProposeParentWeight(survivor);
        } else {
            particleChange.ProposeTrackStatus(fStopAndKill);
        }
    }
    return &particleChange;
}

std::set<string> ExtraProcesses::windowParticles = {};

void ExtraProcesses::ConstructProcess() {
    PhysicsData::ApplyUserCrossSections();
    Biasing::ConstructProcesses();
    for (const auto& name: windowParticles) {
        auto* particle = G4ParticleTable::GetParticleTable()->FindParticle(name);
        if (particle == nullptr || particle->GetProcessManager() == nullptr) {
            throw invalid_argument("Unknown particle '" + name + "' in the weight windows");
        }
        // last, so that it sees the particle as the interaction leaves it
        particle->GetProcessManager()->AddProcess(new WeightWindowProcess, ordInActive, ordInActive, ordLast);
    }
}
