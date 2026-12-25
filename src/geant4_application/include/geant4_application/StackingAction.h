
#pragma once

#include <G4ParticleDefinition.hh>
#include <G4UserStackingAction.hh>

#include <set>
#include <string>

namespace geant4_app {

class StackingAction : public G4UserStackingAction {
public:
    StackingAction();

    G4ClassificationOfNewTrack ClassifyNewTrack(const G4Track*) override;
    void NewStage() override;

    static std::set<std::string> GetParticlesToIgnore() { return particlesToIgnore; }
    static void SetParticlesToIgnore(const std::set<std::string>& particles);

    /// Removes the products of radioactive decays that live longer than this half-life (s)
    /// themselves; 0: none. Nuclides then decay once instead of through their whole chain.
    static void SetLongestDaughterHalfLife(double halfLife) { longestDaughterHalfLife = halfLife; }
    static double GetLongestDaughterHalfLife() { return longestDaughterHalfLife; }

private:
    static double longestDaughterHalfLife;
    static std::set<std::string> particlesToIgnore;
};

}// namespace geant4_app
