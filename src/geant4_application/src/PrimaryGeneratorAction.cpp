
#include "geant4_application/PrimaryGeneratorAction.h"
#include "geant4_application/Application.h"

#include <G4Event.hh>
#include <G4IonTable.hh>
#include <G4Ions.hh>
#include <G4Navigator.hh>
#include <G4NistManager.hh>
#include <G4LevelManager.hh>
#include <G4NuclearLevelData.hh>
#include <G4ParticleDefinition.hh>
#include <G4ParticleTable.hh>
#include <G4PrimaryVertex.hh>
#include <G4RunManager.hh>
#include <G4SystemOfUnits.hh>
#include <G4Threading.hh>
#include <G4TransportationManager.hh>
#include <G4VSolid.hh>
#include <G4VUserPrimaryGeneratorAction.hh>
#include <G4Version.hh>

#include <cmath>
#include <optional>
#include <regex>

using namespace std;
using namespace geant4_app;

PrimaryGeneratorAction::PrimaryGeneratorAction() : G4VUserPrimaryGeneratorAction() {
#if G4VERSION_NUMBER >= 1140
    // Geant4 11.4 keeps the previous gun position, with only a warning, when a new
    // one is outside the world (and only after initialization). Accept every
    // position instead; GeneratePrimaries reports a vertex outside the world as an error.
    gun.CheckInside(false);
#endif
}


// Geant4 crashes (11.4: null dereference in G4SteppingManager::SetInitialStep)
// on a primary that starts outside the world. Generate no vertex instead, stop
// the run cleanly and let Application::Run report the error once BeamOn returns:
// throwing from here would leave the run manager in the middle of a run.
bool PrimaryGeneratorAction::RejectOutsideWorld(const G4ThreeVector& position) {
    const auto world = G4TransportationManager::GetTransportationManager()->GetNavigatorForTracking()->GetWorldVolume();
    if (world == nullptr ||
        world->GetLogicalVolume()->GetSolid()->Inside(position - world->GetTranslation()) != kOutside) {
        return false;
    }
    AbortRunWithError("Primary vertex at (" + to_string(position.x() / cm) + ", " + to_string(position.y() / cm) +
                      ", " + to_string(position.z() / cm) + ") cm is outside the world volume '" +
                      world->GetName() + "'");
    return true;
}

void PrimaryGeneratorAction::AbortRunWithError(const string& error) {
    {
        lock_guard<mutex> lock(pendingErrorMutex);
        if (pendingError.empty()) {
            pendingError = error;
        }
    }
    G4RunManager::GetRunManager()->AbortRun(true);
}

G4ParticleDefinition* PrimaryGeneratorAction::FindParticle(const string& name) {
    if (auto* particle = G4ParticleTable::GetParticleTable()->FindParticle(name)) {
        return particle;
    }
    // Ions are only in the table once they were used. Read their names like "Co60[1332.5]",
    // with the excitation energy in keV, and maybe a letter as in "Pa234[73.920X]".
    static const regex ion("([A-Z][a-z]?)([0-9]{1,3})(?:\\[([0-9]+(?:\\.[0-9]*)?)([+A-Z]?)\\])?");
    smatch match;
    if (!regex_match(name, match, ion)) {
        return nullptr;
    }
    const int z = G4NistManager::Instance()->GetZ(match[1].str()), a = stoi(match[2]);
    if (z < 1 || a < z) { return nullptr; }
    auto* table = G4IonTable::GetIonTable();
    const double energy = match[3].matched ? stod(match[3]) * keV : 0.;
    if (match[4].length() == 1) {
        return table->GetIon(z, a, energy, G4Ions::FloatLevelBase(match[4].str()[0]));
    }
    if (energy <= 0) { return table->GetIon(z, a, 0.); }
    // An ion with an energy that is not exactly that of a level would not decay like it.
    // Take the level that is meant.
    const auto* levels = G4NuclearLevelData::GetInstance()->GetLevelManager(z, a);
    if (levels == nullptr) { return nullptr; }
    const size_t index = levels->NearestLevelIndex(energy);
    if (abs(levels->LevelEnergy(index) - energy) > 1 * keV) { return nullptr; }
    if (index == 0) { return table->GetIon(z, a, 0.); }
    return table->GetIon(z, a, levels->LevelEnergy(index), G4Ions::FloatLevelBase(levels->FloatingLevel(index)));
}

G4ParticleDefinition* PrimaryGeneratorAction::FindParticle(int pdgCode) {
    auto* particle = G4ParticleTable::GetParticleTable()->FindParticle(pdgCode);
    return particle == nullptr && pdgCode > 1000000000 ? G4IonTable::GetIonTable()->GetIon(pdgCode) : particle;
}

void PrimaryGeneratorAction::ThrowPendingError() {
    lock_guard<mutex> lock(pendingErrorMutex);
    if (!pendingError.empty()) {
        const auto error = pendingError;
        pendingError.clear();
        throw runtime_error(error);
    }
}

string PrimaryGeneratorAction::pendingError;
mutex PrimaryGeneratorAction::pendingErrorMutex;

bool PrimaryGeneratorAction::SetUpGun(size_t i) {
    // the definition comes first: setting it can change the energy and the charge
    if (!awkwardPrimaryParticles.empty() || !awkwardPrimaryPdgCodes.empty()) {
        const bool byName = !awkwardPrimaryParticles.empty();
        auto* particle = byName ? FindParticle(awkwardPrimaryParticles[i]) : FindParticle(awkwardPrimaryPdgCodes[i]);
        if (particle == nullptr) {
            AbortRunWithError("Primary particle not found: " + (byName ? awkwardPrimaryParticles[i] : "PDG code " + to_string(awkwardPrimaryPdgCodes[i])));
            return false;
        }
        gun.SetParticleDefinition(particle);
    }
    if (!awkwardPrimaryEnergies.empty()) gun.SetParticleEnergy(awkwardPrimaryEnergies[i] * keV);
    if (!awkwardPrimaryPositions.empty()) {
        const auto& p = awkwardPrimaryPositions[i];
        gun.SetParticlePosition(G4ThreeVector(p[0] * cm, p[1] * cm, p[2] * cm));
    }
    if (!awkwardPrimaryDirections.empty()) {
        const auto& d = awkwardPrimaryDirections[i];
        gun.SetParticleMomentumDirection(G4ThreeVector(d[0], d[1], d[2]));
    }
    if (!awkwardPrimaryTimes.empty()) gun.SetParticleTime(awkwardPrimaryTimes[i] * microsecond);
    return true;
}

namespace {
/// Puts the gun back the way app.generator set it, after primaries from an array.
class RestoreGun {
public:
    explicit RestoreGun(G4ParticleGun& gun)
        : gun(gun), particle(gun.GetParticleDefinition()), energy(gun.GetParticleEnergy()), momentum(gun.GetParticleMomentum()),
          charge(gun.GetParticleCharge()), time(gun.GetParticleTime()), position(gun.GetParticlePosition()),
          direction(gun.GetParticleMomentumDirection()), polarization(gun.GetParticlePolarization()) {}
    ~RestoreGun() {
        // the definition first: setting it can change the energy and the charge
        if (particle != nullptr && particle != gun.GetParticleDefinition()) { gun.SetParticleDefinition(particle); }
        if (momentum > 0) {
            gun.SetParticleMomentum(momentum);
        } else {
            gun.SetParticleEnergy(energy);
        }
        gun.SetParticleCharge(charge);
        gun.SetParticleTime(time);
        gun.SetParticlePosition(position);
        gun.SetParticleMomentumDirection(direction);
        gun.SetParticlePolarization(polarization);
    }
    RestoreGun(const RestoreGun&) = delete;
    RestoreGun& operator=(const RestoreGun&) = delete;

private:
    G4ParticleGun& gun;
    G4ParticleDefinition* const particle;
    const double energy, momentum, charge, time;
    const G4ThreeVector position, direction, polarization;
};
}// namespace

void PrimaryGeneratorAction::GeneratePrimaries(G4Event* event) {
    const auto eventId = static_cast<size_t>(event->GetEventID());
    const auto generate = [&](size_t i) {
        gun.GeneratePrimaryVertex(event);
        if (!awkwardPrimaryWeights.empty()) {
            event->GetPrimaryVertex(event->GetNumberOfPrimaryVertex() - 1)->SetWeight(awkwardPrimaryWeights[i]);
        }
    };
    // with arrays, what one event sets must not reach into the next one, or a later run
    optional<RestoreGun> restore;
    if (hasAwkwardPrimaries) { restore.emplace(gun); }
    if (!awkwardPrimaryEventOffsets.empty()) {
        for (size_t i = awkwardPrimaryEventOffsets[eventId]; i < awkwardPrimaryEventOffsets[eventId + 1]; ++i) {
            if (!SetUpGun(i) || RejectOutsideWorld(gun.GetParticlePosition())) return;
            generate(i);
        }
        return;
    }
    if (hasAwkwardPrimaries && !SetUpGun(eventId)) return;

    if (generatorType == "gun") {
        if (RejectOutsideWorld(gun.GetParticlePosition())) return;
        generate(eventId);
    } else if (generatorType == "gps") {
        gps.GeneratePrimaryVertex(event);
    } else {
        throw runtime_error("PrimaryGeneratorAction::GeneratePrimaries - generatorType must be 'gun', 'gps'");
    }
}

void PrimaryGeneratorAction::SetGeneratorType(const string& type) {
    const auto allowedTypes = set<string>({"gun", "gps"});
    if (allowedTypes.find(type) == allowedTypes.end()) {
        throw runtime_error("PrimaryGeneratorAction::SetGeneratorType - type must be 'gun' or 'gps'");
    }
    generatorType = type;
}

void PrimaryGeneratorAction::SetEnergy(double energy) {
    Application::Command("/gun/energy " + to_string(energy) + " MeV");
}

void PrimaryGeneratorAction::SetPosition(const array<double, 3>& position) {
    Application::Command("/gun/position " + to_string(position[0]) + " " + to_string(position[1]) + " " +
                         to_string(position[2]) + " cm");
}

void PrimaryGeneratorAction::SetDirection(const array<double, 3>& direction) {
    Application::Command("/gun/direction " + to_string(direction[0]) + " " + to_string(direction[1]) + " " +
                         to_string(direction[2]));
}

void PrimaryGeneratorAction::SetParticle(const string& particle) {
    Application::Command("/gun/particle " + particle);
}

string PrimaryGeneratorAction::generatorType = "gun";

void PrimaryGeneratorAction::ClearAwkwardPrimaries() {
    awkwardPrimaryEnergies.clear();
    awkwardPrimaryPositions.clear();
    awkwardPrimaryDirections.clear();
    awkwardPrimaryParticles.clear();
    awkwardPrimaryPdgCodes.clear();
    awkwardPrimaryTimes.clear();
    awkwardPrimaryWeights.clear();
    awkwardPrimaryEventOffsets.clear();
    hasAwkwardPrimaries = false;
}

vector<double> PrimaryGeneratorAction::awkwardPrimaryEnergies = {};
vector<array<double, 3>> PrimaryGeneratorAction::awkwardPrimaryPositions = {};
vector<array<double, 3>> PrimaryGeneratorAction::awkwardPrimaryDirections = {};
vector<string> PrimaryGeneratorAction::awkwardPrimaryParticles = {};
vector<int> PrimaryGeneratorAction::awkwardPrimaryPdgCodes = {};
vector<double> PrimaryGeneratorAction::awkwardPrimaryTimes = {};
vector<double> PrimaryGeneratorAction::awkwardPrimaryWeights = {};
bool PrimaryGeneratorAction::hasAwkwardPrimaries = false;
vector<size_t> PrimaryGeneratorAction::awkwardPrimaryEventOffsets = {};
