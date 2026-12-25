
#include "geant4_application/StackingAction.h"

#include <G4HadronicProcessType.hh>
#include <G4ParticlePropertyTable.hh>
#include <G4SystemOfUnits.hh>
#include <G4Track.hh>
#include <G4VProcess.hh>

#include <cmath>

using namespace std;
using namespace geant4_app;

StackingAction::StackingAction() : G4UserStackingAction() {}

G4ClassificationOfNewTrack StackingAction::ClassifyNewTrack(const G4Track* track) {
    const auto particleName = track->GetParticleDefinition()->GetParticleName();
    if (particlesToIgnore.find(particleName) != particlesToIgnore.end()) {
        return fKill;
    }

    const auto* creator = track->GetCreatorProcess();
    if (longestDaughterHalfLife > 0 && creator != nullptr && creator->GetProcessSubType() == fRadioactiveDecay) {
        const auto* particle = track->GetParticleDefinition();
        if (particle->GetParticleType() == "nucleus" && !particle->GetPDGStable() &&
            particle->GetPDGLifeTime() * log(2.) > longestDaughterHalfLife * s) {
            return fKill;
        }
    }

    return fUrgent;
}

void StackingAction::NewStage() {}

void StackingAction::SetParticlesToIgnore(const std::set<string>& particles) {
    const auto table = G4ParticleTable::GetParticleTable();
    for (const auto& particle: particles) {
        if (table->FindParticle(particle) == nullptr) {
            throw invalid_argument("Particle '" + particle + "' not found in particle table.");
        }
    }
    particlesToIgnore = particles;
}

double StackingAction::longestDaughterHalfLife = 0;
std::set<string> StackingAction::particlesToIgnore = {};
