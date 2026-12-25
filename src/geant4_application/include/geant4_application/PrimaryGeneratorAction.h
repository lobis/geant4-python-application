
#pragma once

#include <pybind11/functional.h>
#include <pybind11/pybind11.h>

#include <G4GeneralParticleSource.hh>
#include <G4ParticleGun.hh>
#include <G4VUserPrimaryGeneratorAction.hh>

#include <mutex>

namespace py = pybind11;

namespace geant4_app {

class PrimaryGeneratorAction : public G4VUserPrimaryGeneratorAction {
public:
    PrimaryGeneratorAction();

    void GeneratePrimaries(G4Event*) override;

    static void SetEnergy(double energy);
    static void SetPosition(const std::array<double, 3>& position);
    static void SetDirection(const std::array<double, 3>& direction);
    static void SetParticle(const std::string& particle);

    static std::string GetGeneratorType() { return generatorType; }
    static void SetGeneratorType(const std::string& generatorType);

    inline static void SetAwkwardPrimaryEnergies(const std::vector<double>& energies) { awkwardPrimaryEnergies = energies; }
    inline static void SetAwkwardPrimaryPositions(const std::vector<std::array<double, 3>>& positions) { awkwardPrimaryPositions = positions; }
    inline static void SetAwkwardPrimaryDirections(const std::vector<std::array<double, 3>>& directions) { awkwardPrimaryDirections = directions; }
    inline static void SetAwkwardPrimaryParticles(const std::vector<std::string>& particles) { awkwardPrimaryParticles = particles; }
    inline static void SetAwkwardPrimaryPdgCodes(const std::vector<int>& codes) { awkwardPrimaryPdgCodes = codes; }
    inline static void SetAwkwardPrimaryTimes(const std::vector<double>& times) { awkwardPrimaryTimes = times; }
    inline static void SetAwkwardPrimaryWeights(const std::vector<double>& weights) { awkwardPrimaryWeights = weights; }
    inline static void SetAwkwardPrimaryEventOffsets(const std::vector<size_t>& offsets) { awkwardPrimaryEventOffsets = offsets; }
    // Call before the setters: every run with awkward primaries starts from none.
    static void ClearAwkwardPrimaries();
    static void EnableAwkwardPrimaries() { hasAwkwardPrimaries = true; }
    // Throws (and clears) the error recorded when a primary vertex was outside the world.
    static void ThrowPendingError();
    // Ends the run cleanly and keeps the first error for ThrowPendingError. Throwing during
    // a run instead would leave the run manager in the middle of it.
    static void AbortRunWithError(const std::string& error);
    // Particles by name; also ions, such as "Co60" or "Am242[48.6]". Null if there is none.
    static G4ParticleDefinition* FindParticle(const std::string& name);
    static G4ParticleDefinition* FindParticle(int pdgCode);

private:
    static bool RejectOutsideWorld(const G4ThreeVector& position);
    // Prepares the gun for the i-th of the awkward primaries; false if there is an error.
    bool SetUpGun(size_t i);
    static std::string pendingError;
    static std::mutex pendingErrorMutex;
    G4ParticleGun gun;
    G4GeneralParticleSource gps;
    static std::string generatorType;

    static std::vector<double> awkwardPrimaryEnergies;
    static std::vector<std::array<double, 3>> awkwardPrimaryPositions;
    static std::vector<std::array<double, 3>> awkwardPrimaryDirections;
    static std::vector<std::string> awkwardPrimaryParticles;
    static bool hasAwkwardPrimaries;
    static std::vector<int> awkwardPrimaryPdgCodes;
    static std::vector<double> awkwardPrimaryTimes;
    static std::vector<double> awkwardPrimaryWeights;
    static std::vector<size_t> awkwardPrimaryEventOffsets;
};

}// namespace geant4_app
