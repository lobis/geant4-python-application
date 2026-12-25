
#include "geant4_application/Biasing.h"

#include <G4EmProcessSubType.hh>
#include <G4LogicalVolume.hh>
#include <G4OpProcessSubType.hh>
#include <G4ParticleTable.hh>
#include <G4PhysicalVolumeStore.hh>
#include <G4ProcessManager.hh>
#include <G4Step.hh>
#include <G4Track.hh>
#include <G4VPhysicalVolume.hh>
#include <Randomize.hh>

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <functional>
#include <stdexcept>

using namespace std;
using namespace geant4_app;

// Beyond this many copies at once a particle is not split any further. No bias: they weigh more.
static constexpr int maxCopies = 1000;

bool Branches::active = false;
bool TrackInfo::needed = false;
static thread_local vector<vector<Branches::Split>> branches;

void Branches::Reset() {
    branches.assign(1, {});
}

const vector<Branches::Split>& Branches::In(int branch) {
    return branches[branch];
}

int Branches::Count() {
    return static_cast<int>(branches.size());
}

int Branches::Add(int branch, int n) {
    const int first = Count();
    branches[branch].push_back({first, n});
    branches.resize(first + n);
    return first;
}

void geant4_app::SplitTrack(const G4Track& track, const G4Step& step, int n, double weight, G4ParticleChange& change) {
    auto* info = TrackInfo::Of(track);
    const int first = Branches::active ? Branches::Add(info->branch, n) : 0;
    info->branch = first;
    change.ProposeParentWeight(weight);
    change.SetNumberOfSecondaries(n - 1);
    for (int i = 1; i < n; ++i) {
        auto* copy = new G4Track(track);
        copy->SetWeight(weight);
        copy->SetTouchableHandle(step.GetPostStepPoint()->GetTouchableHandle());
        copy->SetUserInformation(info->Inherit(Branches::active ? first + i : 0));
        change.AddSecondary(copy);
    }
}

set<const G4VPhysicalVolume*> geant4_app::FindVolumes(const string& name, bool daughters) {
    set<const G4VPhysicalVolume*> found;
    const function<void(const G4VPhysicalVolume*)> add = [&](const G4VPhysicalVolume* volume) {
        if (!found.insert(volume).second || !daughters) { return; }
        const auto* logical = volume->GetLogicalVolume();
        for (size_t i = 0; i < logical->GetNoDaughters(); ++i) { add(logical->GetDaughter(static_cast<int>(i))); }
    };
    for (const auto* volume: *G4PhysicalVolumeStore::GetInstance()) {
        if (volume->GetName() == name || volume->GetLogicalVolume()->GetName() == name) { add(volume); }
    }
    if (found.empty()) {
        throw invalid_argument("There is no volume '" + name + "'");
    }
    return found;
}

unordered_map<const G4VPhysicalVolume*, double> ImportanceProcess::importances = {};

ImportanceProcess::ImportanceProcess() : G4VProcess("importance", fUserDefined) {
    pParticleChange = &particleChange;
    particleChange.SetSecondaryWeightByProcess(true);
}

G4double ImportanceProcess::PostStepGetPhysicalInteractionLength(const G4Track&, G4double, G4ForceCondition* condition) {
    *condition = importances.empty() ? NotForced : Forced;
    return DBL_MAX;
}

G4VParticleChange* ImportanceProcess::PostStepDoIt(const G4Track& track, const G4Step& step) {
    particleChange.Initialize(track);
    const auto* after = step.GetPostStepPoint();
    if (after->GetStepStatus() != fGeomBoundary || after->GetPhysicalVolume() == nullptr || track.GetTrackStatus() != fAlive) {
        return &particleChange;
    }
    const auto it = importances.find(after->GetPhysicalVolume());
    if (it == importances.end()) { return &particleChange; }
    auto* info = TrackInfo::Of(track);
    const double target = it->second, weight = track.GetWeight();
    double ratio = target / info->importance;
    info->importance = target;// before splitting, for the copies
    if (Branches::active) {
        // Without roulette, a particle that goes back and forth would be split each time.
        ratio = min(ratio, weight / info->primaryWeight * target);
    }
    if (ratio > 1) {
        const int whole = static_cast<int>(min<double>(ratio, maxCopies));
        const int n = whole + (whole < maxCopies && G4UniformRand() < ratio - whole ? 1 : 0);
        if (whole == maxCopies) { ratio = maxCopies; }
        // n is ratio on average, hence the weights add up to that of the particle
        SplitTrack(track, step, n, weight / ratio, particleChange);
    } else if (ratio < 1 && !Branches::active) {
        if (G4UniformRand() < ratio) {
            particleChange.ProposeParentWeight(weight / ratio);
        } else {
            particleChange.ProposeTrackStatus(fStopAndKill);
        }
    }
    return &particleChange;
}

CollisionProcess::CollisionProcess(G4VProcess* process, const Factors* factors, double factor, size_t number)
    : G4WrapperProcess("", process->GetProcessType()), factors(factors), everywhere(factor), number(number) {
    RegisterProcess(process);// appends the name of the process, and keeps its type
    SetProcessSubType(process->GetProcessSubType());
    particleChange.SetSecondaryWeightByProcess(true);
}

double CollisionProcess::Factor(const G4Track& track) const {
    double factor = everywhere;
    if (factors != nullptr) {
        const auto it = factors->find(track.GetVolume());
        factor = it == factors->end() ? 1. : it->second;
    }
    return TrackInfo::Of(track)->Share(number) * factor > 1 + 1e-9 ? factor : 1.;
}

G4double CollisionProcess::PostStepGetPhysicalInteractionLength(const G4Track& track, G4double previousStepSize, G4ForceCondition* condition) {
    // The process counts its free path in mean free paths. Stretch the steps for it.
    const double length = pRegProcess->PostStepGetPhysicalInteractionLength(track, previousStepSize > 0 ? previousStepSize * current : previousStepSize, condition);
    current = Factor(track);
    return length == DBL_MAX ? length : length / current;
}

G4VParticleChange* CollisionProcess::PostStepDoIt(const G4Track& track, const G4Step& step) {
    auto* change = pRegProcess->PostStepDoIt(track, step);
    if (current == 1) { return change; }

    particleChange.Initialize(track);
    auto* info = TrackInfo::Of(track);
    const double part = 1 / current, weight = track.GetWeight();

    // the particle after the interaction, on another step, since some processes write to the track
    *result.GetPreStepPoint() = *step.GetPreStepPoint();
    *result.GetPostStepPoint() = *step.GetPostStepPoint();
    result.SetTrack(const_cast<G4Track*>(&track));
    const double energy = track.GetKineticEnergy();
    change->UpdateStepForPostStep(&result);
    const_cast<G4Track&>(track).SetKineticEnergy(energy);
    const auto* point = result.GetPostStepPoint();
    const auto status = change->GetTrackStatus();
    const bool survives = (status == fAlive || status == fStopButAlive) &&
                          (point->GetKineticEnergy() > 0 || track.GetDefinition()->GetProcessManager()->GetAtRestProcessVector()->entries() > 0);

    const int n = change->GetNumberOfSecondaries();
    particleChange.SetNumberOfSecondaries(n + (survives ? 1 : 0));
    if (survives) {
        auto* copy = new G4Track(track);
        copy->SetKineticEnergy(point->GetKineticEnergy());
        copy->SetMomentumDirection(point->GetMomentumDirection());
        copy->SetPolarization(point->GetPolarization());
        copy->SetTouchableHandle(step.GetPostStepPoint()->GetTouchableHandle());
        copy->SetTrackStatus(point->GetKineticEnergy() > 0 ? fAlive : fStopButAlive);
        copy->SetWeight(weight * part);
        auto* rest = info->Inherit(info->branch);
        rest->Reduce(number, part);
        rest->survivor = true;
        copy->SetUserInformation(rest);
        particleChange.AddSecondary(copy);
    }
    for (int i = 0; i < n; ++i) {
        auto* secondary = change->GetSecondary(i);
        secondary->SetWeight(secondary->GetWeight() * part);
        auto* inherited = info->Inherit(info->branch);
        inherited->Reduce(number, part);
        secondary->SetUserInformation(inherited);
        particleChange.AddSecondary(secondary);
    }
    // Energy left at the point of the interaction is counted with the weight of the step.
    particleChange.ProposeLocalEnergyDeposit(change->GetLocalEnergyDeposit() * part);
    particleChange.ProposeNonIonizingEnergyDeposit(change->GetNonIonizingEnergyDeposit() * part);
    particleChange.ProposeParentWeight(weight * (1 - part));
    info->Reduce(number, 1 - part);
    change->Clear();// the secondaries belong to particleChange now
    return &particleChange;
}

BiasingSettings Biasing::settings = {};
vector<CollisionProcess::Factors> Biasing::factors = {};

void Biasing::ConstructProcesses() {
    const auto manager = [](const string& name) {
        auto* particle = G4ParticleTable::GetParticleTable()->FindParticle(name);
        if (particle == nullptr || particle->GetProcessManager() == nullptr) {
            throw invalid_argument("Unknown particle '" + name + "' in the biasing settings");
        }
        return particle->GetProcessManager();
    };
    if (factors.size() != settings.collisions.size()) { factors.resize(settings.collisions.size()); }// on the master, before all workers
    for (size_t i = 0; i < settings.collisions.size(); ++i) {
        const auto& entry = settings.collisions[i];
        auto* processes = manager(entry.particle);
        // Processes that act on every step, such as the Cherenkov light or the behaviour
        // at surfaces, cannot be made more frequent.
        const auto possible = [&](G4VProcess* candidate) {
            if (processes->GetProcessOrdering(candidate, idxAlongStep) >= 0 || processes->GetProcessOrdering(candidate, idxAtRest) >= 0) { return false; }
            switch (candidate->GetProcessType()) {
                case fHadronic:
                case fPhotolepton_hadron:
                    return true;
                case fElectromagnetic:
                    return candidate->GetProcessSubType() != fCerenkov && candidate->GetProcessSubType() != fScintillation;
                case fOptical:
                    return candidate->GetProcessSubType() == fOpAbsorption || candidate->GetProcessSubType() == fOpRayleigh ||
                           candidate->GetProcessSubType() == fOpMieHG;
                default:
                    return false;
            }
        };
        G4VProcess* process = nullptr;
        string names;
        const auto* list = processes->GetProcessList();
        for (size_t j = 0; j < list->size(); ++j) {
            auto* candidate = (*list)[j];
            if (candidate->GetProcessName() == entry.process) { process = candidate; }
            if (possible(candidate)) { names += (names.empty() ? "" : ", ") + candidate->GetProcessName(); }
        }
        if (process == nullptr || !possible(process)) {
            throw invalid_argument("Cannot make '" + entry.process + "' of '" + entry.particle + "' more frequent. Possible with this physics list: " + names);
        }
        processes->RemoveProcess(process);
        processes->AddDiscreteProcess(new CollisionProcess(process, entry.factors.empty() ? nullptr : &factors[i], entry.factor, i));
    }
    for (const auto& name: settings.importanceParticles) {
        manager(name)->AddProcess(new ImportanceProcess, ordInActive, ordInActive, ordLast);
    }
}

void Biasing::ResolveVolumes() {
    const auto resolve = [](const vector<BiasingSettings::Volume>& entries, unordered_map<const G4VPhysicalVolume*, double>& result) {
        result.clear();
        // those that name a volume itself win over those that include it as a daughter
        for (const bool daughters: {true, false}) {
            for (const auto& entry: entries) {
                if (daughters && !entry.daughters) { continue; }
                for (const auto* volume: FindVolumes(entry.name, daughters)) { result[volume] = entry.value; }
            }
        }
    };
    resolve(settings.importances, ImportanceProcess::importances);
    for (size_t i = 0; i < settings.collisions.size(); ++i) { resolve(settings.collisions[i].factors, factors[i]); }
}
