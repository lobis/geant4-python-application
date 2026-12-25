
#pragma once

#include <G4RunManager.hh>
#include <G4UImanager.hh>

#include "pybind11/chrono.h"
#include "pybind11/complex.h"
#include "pybind11/functional.h"
#include "pybind11/pybind11.h"
#include "pybind11/stl.h"

#include "geant4_application/ActionInitialization.h"
#include "geant4_application/Biasing.h"
#include "geant4_application/DetectorConstruction.h"
#include "geant4_application/PhysicsList.h"
#include "geant4_application/PhysicsData.h"
#include "geant4_application/PrimaryGeneratorAction.h"
#include "geant4_application/StackingAction.h"
#include "geant4_application/Tallies.h"
#include "geant4_application/WeightWindows.h"

#include <filesystem>

namespace py = pybind11;

namespace geant4_app {

class Application {
private:
    std::unique_ptr<G4RunManager> runManager = nullptr;
    bool isInitialized = false;
    bool hasExtraProcesses = false;
    bool hasPhysicsTables = false;
    std::string initializationFailure;

    long randomSeed = 0;

    static Application* pInstance;
    void SetupRandomEngine();
    static void RecordWeights();
    static bool HasPulseHeights();
    static void PrepareRun();
    static bool HasBiasing();
    /// Throws unless processes can still be added.
    void RequireUninitialized(const std::string& what) const;

    static std::unordered_set<std::string> eventFieldsComplete;
    static std::unordered_set<std::string> eventFields;

    // /gun/ and /gps/ commands issued before their messengers exist, applied by Initialize
    static std::vector<std::string> pendingGeneratorCommands;

public:
    Application();
    ~Application();

    Application(const Application&) = delete;
    Application& operator=(const Application&) = delete;

    void SetRandomSeed(long seed);
    void SetupManager(unsigned short nThreads);
    static bool MultithreadingAvailable();
    void SetupDetector(const std::string& gdml);
    void SetupPhysics(const std::string& physicsListName = "custom", bool optical = false);
    static std::vector<std::string> GetAvailablePhysicsLists();
    void AddExtraPhysics(const std::string& constructorName);
    static std::vector<std::string> GetAvailableExtraPhysics();
    void SetupAction();

    /// Replaces the weight windows of all particles; empty: none. The first ones have to be
    /// set before the initialization.
    void SetWeightWindows(const std::map<std::string, WeightWindowMesh>& windows);
    /// Importances of volumes. They can change later, but not the kinds of particles.
    void SetImportances(const std::vector<BiasingSettings::Volume>& importances, const std::set<std::string>& particles);
    void SetCollisionBiasing(const std::vector<BiasingSettings::Collisions>& collisions);
    void SetUserCrossSections(const std::vector<UserCrossSection>& crossSections);
    void SetTallies(const std::map<std::string, TallyDefinition>& tallies);
    /// Gets the application ready for questions to its geometry and physics.
    void RequireInitialized();

    void Initialize();
    py::list Run(const py::object& primaries);

    bool IsSetup() const;
    bool IsInitialized() const;

    inline static std::unordered_set<std::string> GetEventFieldsComplete() { return eventFieldsComplete; }
    inline static std::unordered_set<std::string> GetEventFields() { return eventFields; }
    static void SetEventFields(const std::unordered_set<std::string>& fields);
    inline long GetRandomSeed() const { return randomSeed; }

    static void Command(const std::string& command);
    static void ListCommands(const std::string& directory);
    static G4UImanager* GetUIManager();

    const DetectorConstruction& GetDetectorConstruction() const;

    static std::filesystem::path GetTemporaryApplicationDirectory();
};

}// namespace geant4_app
