
#pragma once

#include <G4ParticleChange.hh>
#include <G4VPhysicsConstructor.hh>
#include <G4VProcess.hh>

#include <array>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <vector>

namespace geant4_app {

/// Lower weight bounds on a regular mesh for one kind of particle, relative to a weight
/// of 1 for the primaries. Lengths and energies are in Geant4's internal units.
struct WeightWindowMesh {
    std::array<double, 3> lower{}, spacing{};
    std::array<int, 3> shape{};
    std::vector<double> energy;// ascending edges; empty: one group
    std::vector<double> bounds;// by [energy][x][y][z]; 0: no window
    double upperRatio = 5, survivalRatio = 3;
    int maxSplit = 20;

    void Validate() const;
    /// Lower bound at a place, 0 if there is no window. A point on a face belongs to the
    /// voxel that the particle flies into.
    double Bound(const G4ThreeVector& position, const G4ThreeVector& direction, double kineticEnergy) const;
    /// Distance to just behind the next face of a voxel.
    double DistanceToNextVoxel(const G4ThreeVector& position, const G4ThreeVector& direction) const;
};

/// Splits particles that weigh more than the window at their place and plays Russian
/// roulette with those that weigh less. Checks them at the faces of the mesh and after
/// every step, hence after every interaction and at every volume boundary.
class WeightWindowProcess : public G4VProcess {
public:
    WeightWindowProcess();

    G4double PostStepGetPhysicalInteractionLength(const G4Track& track, G4double, G4ForceCondition* condition) override;
    G4VParticleChange* PostStepDoIt(const G4Track& track, const G4Step& step) override;

    G4double AlongStepGetPhysicalInteractionLength(const G4Track&, G4double, G4double, G4double&, G4GPILSelection*) override { return -1; }
    G4VParticleChange* AlongStepDoIt(const G4Track&, const G4Step&) override { return nullptr; }
    G4double AtRestGetPhysicalInteractionLength(const G4Track&, G4ForceCondition*) override { return -1; }
    G4VParticleChange* AtRestDoIt(const G4Track&, const G4Step&) override { return nullptr; }

    /// Windows by particle name. Must only be changed between runs: all threads read them.
    static std::map<std::string, WeightWindowMesh> windows;

private:
    static const WeightWindowMesh* Find(const G4Track& track);
    G4ParticleChange particleChange;
    G4int run = -1, event = -1, splits = 0;// copies made in the current event
};

/// Attaches the processes that this package adds, after those of the physics list.
class ExtraProcesses : public G4VPhysicsConstructor {
public:
    ExtraProcesses() : G4VPhysicsConstructor("ExtraProcesses") {}
    void ConstructParticle() override {}
    void ConstructProcess() override;

    /// Particles that can have weight windows; fixed by the initialization.
    static std::set<std::string> windowParticles;
};

}// namespace geant4_app
