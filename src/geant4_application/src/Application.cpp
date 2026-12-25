
#include "geant4_application/Application.h"
#include "geant4_application/ActionInitialization.h"
#include "geant4_application/DetectorConstruction.h"
#include "geant4_application/PhysicsList.h"
#include "geant4_application/RunAction.h"
#include "geant4_application/SteppingVerbose.h"

#include <G4DecayPhysics.hh>
#include <G4EmDNAChemistry.hh>
#include <G4EmDNAChemistry_option1.hh>
#include <G4EmDNAChemistry_option2.hh>
#include <G4EmDNAChemistry_option3.hh>
#include <G4EmDNAPhysics.hh>
#include <G4EmDNAPhysics_option1.hh>
#include <G4EmDNAPhysics_option2.hh>
#include <G4EmDNAPhysics_option3.hh>
#include <G4EmDNAPhysics_option4.hh>
#include <G4EmDNAPhysics_option5.hh>
#include <G4EmDNAPhysics_option6.hh>
#include <G4EmDNAPhysics_option7.hh>
#include <G4EmDNAPhysics_option8.hh>
#include <G4EmExtraPhysics.hh>
#include <G4EmParameters.hh>
#include <G4HadronicParameters.hh>
#include <G4OpticalPhysics.hh>
#include <G4PhysListFactory.hh>
#include <G4RadioactiveDecayPhysics.hh>
#include <G4RunManager.hh>
#include <G4RunManagerFactory.hh>
#include <G4ScoringManager.hh>
#include <G4StateManager.hh>
#include <G4VModularPhysicsList.hh>

#include <pybind11/numpy.h>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <random>
#include <unordered_set>

using namespace std;
using namespace geant4_app;
namespace py = pybind11;

Application* Application::pInstance = nullptr;

Application::Application() {
    // only a single Application can ever be created (geant4 limitation)
    if (pInstance != nullptr) {
        throw runtime_error("Application can only be created once");
    }
    pInstance = this;
}

/// We cannot clean up everything, creating a new application will fail after initializing the kernel, so we don't allow it.
/// We don't want to clear the pointer, this would suggest it's okay to create a new application.
Application::~Application() = default;

void Application::SetupRandomEngine() {
    G4Random::setTheEngine(new CLHEP::RanecuEngine);
    if (randomSeed == 0) {
        randomSeed = std::random_device()();
    }
    G4Random::setTheSeed(randomSeed);
}

void Application::SetupDetector(const string& gdml) {
    if (G4RunManager::GetRunManager() == nullptr) {
        throw runtime_error("The run manager needs to be set up before the detector");
    }

    delete runManager->GetUserDetectorConstruction();
    runManager->SetUserInitialization(new DetectorConstruction(gdml));
}

void Application::SetupPhysics(const string& physicsListName, bool optical) {
    if (G4RunManager::GetRunManager() == nullptr) {
        throw runtime_error("The run manager needs to be set up before the physics list");
    }

    if (runManager->GetUserPhysicsList() != nullptr) {
        throw runtime_error("Physics list can only be set up once");
    }

    delete runManager->GetUserPhysicsList();
    G4VUserPhysicsList* physics = nullptr;
    if (physicsListName.empty() || physicsListName == "custom") {
        physics = new PhysicsList(optical);
    } else {
        G4PhysListFactory factory;
        if (!factory.IsReferencePhysList(physicsListName)) {
            throw runtime_error("Unknown Geant4 reference physics list: " + physicsListName);
        }
        physics = factory.GetReferencePhysList(physicsListName);
        if (optical) {
            auto modular = dynamic_cast<G4VModularPhysicsList*>(physics);
            if (modular == nullptr) {
                delete physics;
                throw runtime_error("Optical physics requires a modular physics list");
            }
            modular->RegisterPhysics(new G4OpticalPhysics());
        }
    }
    physics->SetVerboseLevel(0);
    runManager->SetUserInitialization(physics);
}

vector<string> Application::GetAvailablePhysicsLists() {
    G4PhysListFactory factory;
    const auto available = factory.AvailablePhysLists();
    vector<string> names = {"custom"};
    names.reserve(available.size() + 1);
    for (const auto& name: available) {
        names.emplace_back(name.c_str());
    }
    return names;
}

static G4VPhysicsConstructor* CreateExtraPhysics(const string& name) {
    if (name == "G4OpticalPhysics") return new G4OpticalPhysics();
    if (name == "G4EmExtraPhysics") return new G4EmExtraPhysics();
    if (name == "G4RadioactiveDecayPhysics") return new G4RadioactiveDecayPhysics();
    if (name == "G4DecayPhysics") return new G4DecayPhysics();
    if (name == "G4EmDNAPhysics") return new G4EmDNAPhysics();
    if (name == "G4EmDNAPhysics_option1") return new G4EmDNAPhysics_option1();
    if (name == "G4EmDNAPhysics_option2") return new G4EmDNAPhysics_option2();
    if (name == "G4EmDNAPhysics_option3") return new G4EmDNAPhysics_option3();
    if (name == "G4EmDNAPhysics_option4") return new G4EmDNAPhysics_option4();
    if (name == "G4EmDNAPhysics_option5") return new G4EmDNAPhysics_option5();
    if (name == "G4EmDNAPhysics_option6") return new G4EmDNAPhysics_option6();
    if (name == "G4EmDNAPhysics_option7") return new G4EmDNAPhysics_option7();
    if (name == "G4EmDNAPhysics_option8") return new G4EmDNAPhysics_option8();
    if (name == "G4EmDNAChemistry") return new G4EmDNAChemistry();
    if (name == "G4EmDNAChemistry_option1") return new G4EmDNAChemistry_option1();
    if (name == "G4EmDNAChemistry_option2") return new G4EmDNAChemistry_option2();
    if (name == "G4EmDNAChemistry_option3") return new G4EmDNAChemistry_option3();
    return nullptr;
}

vector<string> Application::GetAvailableExtraPhysics() {
    return {"G4OpticalPhysics", "G4EmExtraPhysics", "G4RadioactiveDecayPhysics", "G4DecayPhysics",
            "G4EmDNAPhysics", "G4EmDNAPhysics_option1", "G4EmDNAPhysics_option2", "G4EmDNAPhysics_option3",
            "G4EmDNAPhysics_option4", "G4EmDNAPhysics_option5", "G4EmDNAPhysics_option6",
            "G4EmDNAPhysics_option7", "G4EmDNAPhysics_option8",
            "G4EmDNAChemistry", "G4EmDNAChemistry_option1", "G4EmDNAChemistry_option2", "G4EmDNAChemistry_option3"};
}

void Application::AddExtraPhysics(const string& constructorName) {
    if (G4RunManager::GetRunManager() == nullptr) {
        throw runtime_error("The run manager needs to be set up before adding physics");
    }
    if (runManager->GetUserPhysicsList() == nullptr) {
        throw runtime_error("Setup physics before adding extra physics constructors");
    }
    if (IsInitialized()) {
        throw runtime_error("Extra physics cannot be added after initialization");
    }
    auto* modular = dynamic_cast<G4VModularPhysicsList*>(const_cast<G4VUserPhysicsList*>(runManager->GetUserPhysicsList()));
    if (modular == nullptr) {
        throw runtime_error("Extra physics requires a modular physics list");
    }
    G4VPhysicsConstructor* ctor = CreateExtraPhysics(constructorName);
    if (ctor == nullptr) {
        throw runtime_error("Unknown extra physics constructor: " + constructorName +
                            ". See available_extra_physics()");
    }
    modular->RegisterPhysics(ctor);
}

void Application::RequireUninitialized(const string& what) const {
    if (hasExtraProcesses || G4StateManager::GetStateManager()->GetCurrentState() != G4State_PreInit) {
        throw runtime_error("Set " + what + " before the application is initialized, that is before the first run");
    }
    if (runManager == nullptr || runManager->GetUserPhysicsList() == nullptr) {
        throw runtime_error("Setup physics before setting " + what);
    }
    if (dynamic_cast<const G4VModularPhysicsList*>(runManager->GetUserPhysicsList()) == nullptr) {
        throw runtime_error("A modular physics list is required for " + what);
    }
}

void Application::RequireInitialized() {
    if (!IsInitialized()) {
        Initialize();
    }
    // The first run builds the tables of the physics; one without events is enough.
    if (!hasPhysicsTables) {
        runManager->BeamOn(0);
        hasPhysicsTables = true;
    }
}

void Application::SetWeightWindows(const map<string, WeightWindowMesh>& windows) {
    set<string> particles = {"gamma", "neutron"};// can have windows later in any case
    for (const auto& [particle, mesh]: windows) {
        mesh.Validate();
        particles.insert(particle);
    }
    const auto& available = ExtraProcesses::windowParticles;
    if (hasExtraProcesses && !available.empty()) {
        if (!includes(available.begin(), available.end(), particles.begin(), particles.end())) {
            throw invalid_argument("Only particles that had weight windows before the first run can get new ones");
        }
    } else if (!windows.empty()) {
        RequireUninitialized("weight windows");
        ExtraProcesses::windowParticles = particles;
    }
    WeightWindowProcess::windows = windows;
}

void Application::SetImportances(const vector<BiasingSettings::Volume>& importances, const set<string>& particles) {
    if (importances.empty() && !IsInitialized()) {
        Biasing::settings.importanceParticles.clear();
    } else if (!importances.empty()) {
        if (!hasExtraProcesses || Biasing::settings.importanceParticles.empty()) {
            RequireUninitialized("importances");
        } else if (particles != Biasing::settings.importanceParticles) {
            throw invalid_argument("The particles with importances cannot change after the first run");
        }
        Biasing::settings.importanceParticles = particles;
    }
    const auto previous = Biasing::settings.importances;
    Biasing::settings.importances = importances;
    if (IsInitialized()) {
        try {
            Biasing::ResolveVolumes();
        } catch (...) {
            Biasing::settings.importances = previous;
            Biasing::ResolveVolumes();
            throw;
        }
    }
}

// The general processes of photons and neutrons hide the single ones.
static void UseSingleProcesses() {
    G4EmParameters::Instance()->SetGeneralProcessActive(false);
    G4HadronicParameters::Instance()->SetEnableNeutronGeneralProcess(false);
}

void Application::SetCollisionBiasing(const vector<BiasingSettings::Collisions>& collisions) {
    RequireUninitialized("biased processes");
    UseSingleProcesses();
    Biasing::settings.collisions = collisions;
}

void Application::SetUserCrossSections(const vector<UserCrossSection>& crossSections) {
    RequireUninitialized("cross sections");
    UseSingleProcesses();
    // Between the points where it looks up cross sections, the integral method for charged
    // particles expects the smooth curves of Geant4.
    G4HadronicParameters::Instance()->SetEnableIntegralInelasticXS(false);
    G4HadronicParameters::Instance()->SetEnableIntegralElasticXS(false);
    // The cross section is looked up where a step starts. Short steps for charged
    // particles keep narrow structures in a table from being stepped over.
    auto* em = G4EmParameters::Instance();
    for (const auto& entry: crossSections) {
        if (entry.z == 0) { continue; }
        const auto& name = entry.particle;
        const bool nucleus = name == "GenericIon" || (name.size() > 1 && isupper(name[0]) && any_of(name.begin(), name.end(), [](char c) { return isdigit(c); }));
        if (name == "e-" || name == "e+") {
            em->SetStepFunction(0.01, 0.01 * CLHEP::mm);
        } else if (name == "deuteron" || name == "triton" || name == "He3" || name == "alpha") {
            em->SetStepFunctionLightIons(0.01, 0.01 * CLHEP::mm);
        } else if (nucleus) {
            em->SetStepFunctionIons(0.01, 0.01 * CLHEP::mm);
        } else if (name != "gamma" && name != "neutron") {
            em->SetStepFunctionMuHad(0.01, 0.01 * CLHEP::mm);
        }
    }
    PhysicsData::userCrossSections = crossSections;
}

void Application::SetTallies(const map<string, TallyDefinition>& tallies) {
    TallyRecorder::definitions = tallies;
}

bool Application::HasBiasing() {
    return !WeightWindowProcess::windows.empty() || !Biasing::settings.importances.empty() || !Biasing::settings.collisions.empty();
}

void Application::SetupAction() {
    if (G4RunManager::GetRunManager() == nullptr) {
        throw runtime_error("The run manager needs to be set up before the action initialization");
    }

    if (runManager->GetUserDetectorConstruction() == nullptr) {
        throw runtime_error("The detector needs to be set up before the action initialization");
    }

    if (runManager->GetUserPhysicsList() == nullptr) {
        throw runtime_error("The physics list to be set up before the action initialization");
    }

    delete runManager->GetUserActionInitialization();
    runManager->SetUserInitialization(new ActionInitialization());
}

void Application::SetupManager(unsigned short nThreads) {
    if (G4RunManager::GetRunManager() != nullptr) {
        throw runtime_error("The run manager can only be set up once");
    }

    delete G4VSteppingVerbose::GetInstance();
    SteppingVerbose::SetInstance(new SteppingVerbose);

#ifndef G4MULTITHREADED
    if (nThreads > 0) {
        throw runtime_error(
                "This Geant4 installation was built without multithreading support; "
                "use n_threads=0");
    }
#endif

    const auto runManagerType = nThreads > 0 ? G4RunManagerType::MTOnly : G4RunManagerType::SerialOnly;
    runManager = unique_ptr<G4RunManager>(G4RunManagerFactory::CreateRunManager(runManagerType));
    // Instantiate the command-based scoring manager so /score/* UI commands
    // are available to Python before initialization.
    G4ScoringManager::GetScoringManager();
    if (nThreads > 0) {
        runManager->SetNumberOfThreads((G4int) nThreads);
    }
}

bool Application::MultithreadingAvailable() {
#ifdef G4MULTITHREADED
    return true;
#else
    return false;
#endif
}

void Application::Initialize() {
    if (runManager != nullptr && runManager->GetUserDetectorConstruction() != nullptr &&
        runManager->GetUserPhysicsList() != nullptr && runManager->GetUserActionInitialization() == nullptr) {
        // automatically set up the action initialization if it hasn't been set up yet
        SetupAction();
    }

    if (!IsSetup()) {
        throw runtime_error("Application needs to be set up first");
    }

    if (IsInitialized()) {
        throw runtime_error("Application is already initialized");
    }
    if (!initializationFailure.empty()) {
        throw runtime_error("This application could not be initialized and cannot be used any more, create a new one: " + initializationFailure);
    }

    SetupRandomEngine();

    if (!ExtraProcesses::windowParticles.empty() || !Biasing::settings.importanceParticles.empty() ||
        !Biasing::settings.collisions.empty() || !PhysicsData::userCrossSections.empty()) {
        if (G4StateManager::GetStateManager()->GetCurrentState() != G4State_PreInit) {
            throw runtime_error("Biasing and user cross sections need the application to be initialized with initialize() or run(), not with a command");
        }
        // after all other constructors, so that its process comes after all others: it
        // changes the weight that they have to see
        auto* physics = const_cast<G4VUserPhysicsList*>(runManager->GetUserPhysicsList());
        dynamic_cast<G4VModularPhysicsList&>(*physics).RegisterPhysics(new ExtraProcesses);
        hasExtraProcesses = true;
    }

    try {
        runManager->Initialize();
        Biasing::ResolveVolumes();
    } catch (const exception& error) {
        // Geant4 cannot be initialized again, and the biasing would be there only in part.
        initializationFailure = error.what();
        throw;
    }
    isInitialized = true;

    const auto pending = std::move(pendingGeneratorCommands);
    pendingGeneratorCommands.clear();
    for (const auto& command: pending) {
        Command(command);
    }
}

bool Application::HasPulseHeights() {
    return any_of(TallyRecorder::definitions.begin(), TallyRecorder::definitions.end(), [](const auto& tally) { return tally.second.kind == TallyDefinition::Kind::PulseHeight; });
}

/// Everything that has to be in place before a run, however it is started.
void Application::PrepareRun() {
    if (HasBiasing()) {
        RecordWeights();
    }
    if (HasPulseHeights() && !Biasing::settings.collisions.empty()) {
        throw runtime_error("Pulse-height tallies do not work together with biased processes, since these split what happens in one event");
    }
    TrackInfo::needed = HasBiasing();
    Branches::active = HasPulseHeights() && HasBiasing();
    TallyRecorder::Prepare();
    PrimaryGeneratorAction::ClearAwkwardPrimaries();
}

/// Tracks and steps that have weights mean nothing without them.
void Application::RecordWeights() {
    for (const string kind: {"step_", "track_"}) {
        if (any_of(eventFields.begin(), eventFields.end(), [&](const string& field) { return field.rfind(kind, 0) == 0; })) {
            eventFields.insert(kind + "weight");
        }
    }
}

py::list Application::Run(const py::object& primaries) {
    if (!IsInitialized()) {
        Initialize();
    }
    if (eventFields.empty()) {
        throw runtime_error("Event fields cannot be empty");
    }
    const bool fromGps = PrimaryGeneratorAction::GetGeneratorType() == "gps";
    PrepareRun();

    // check if it's a python integer
    if (primaries.ptr()->ob_type == &PyLong_Type) {
        auto nEvents = py::cast<G4int>(primaries);
        if (nEvents < 1) {
            throw invalid_argument("A run needs at least one event");
        }
        runManager->BeamOn(nEvents);
        PrimaryGeneratorAction::ThrowPendingError();
        return *RunAction::GetContainer();
    }
    // check if it is an awkward array
    else {
        py::object ak = py::module::import("awkward");
        py::object ak_array = ak.attr("Array");
        if (!py::isinstance(primaries, ak_array)) {
            throw runtime_error("primaries must be an integer or an awkward array");
        }
        if (fromGps) {
            throw invalid_argument("Primaries from an array are fired by the particle gun; call app.generator.use_gun() first");
        }
        py::object len_func = py::module::import("builtins").attr("len");
        const auto fields = py::cast<py::set>(primaries.attr("fields"));
        const auto nEvents = py::cast<G4int>(len_func(primaries));
        if (nEvents < 1) {
            throw invalid_argument("There are no primaries to run");
        }
        py::object primaryRecords = primaries;
        vector<size_t> eventOffsets;
        if (fields.contains("primaries")) {
            primaryRecords = primaries.attr("primaries");
            auto countsObject = ak.attr("to_list")(ak.attr("num")(primaryRecords, py::arg("axis") = 1));
            auto counts = py::cast<vector<size_t>>(countsObject);
            vector<size_t> offsets = {0};
            for (const auto count: counts) offsets.push_back(offsets.back() + count);
            eventOffsets = offsets;
            PrimaryGeneratorAction::SetAwkwardPrimaryEventOffsets(offsets);
            primaryRecords = ak.attr("flatten")(primaryRecords, py::arg("axis") = 1);
        }
        const auto primaryFields = py::cast<py::set>(primaryRecords.attr("fields"));
        const auto column = [&](const py::object& values) {
            return py::array_t<double, py::array::c_style | py::array::forcecast>(ak.attr("to_numpy")(values));
        };
        const auto numbers = [&](const char* name) {
            const auto values = column(py::object(primaryRecords[name]));
            return vector<double>(values.data(), values.data() + values.size());
        };
        const auto vectors = [&](const char* name) {
            const py::object record = py::object(primaryRecords[name]);
            const auto x = column(record["x"]), y = column(record["y"]), z = column(record["z"]);
            vector<array<double, 3>> result(x.size());
            for (size_t i = 0; i < result.size(); ++i) { result[i] = {x.data()[i], y.data()[i], z.data()[i]}; }
            return result;
        };

        const auto count = py::cast<size_t>(len_func(primaryRecords));
        if (primaryFields.contains("particle") && primaryFields.contains("pdg")) {
            throw invalid_argument("Give primaries either a 'particle' or a 'pdg' code, not both");
        }
        if (primaryFields.contains("energy")) { PrimaryGeneratorAction::SetAwkwardPrimaryEnergies(numbers("energy")); }
        if (primaryFields.contains("position")) { PrimaryGeneratorAction::SetAwkwardPrimaryPositions(vectors("position")); }
        if (primaryFields.contains("direction")) { PrimaryGeneratorAction::SetAwkwardPrimaryDirections(vectors("direction")); }
        if (primaryFields.contains("time")) { PrimaryGeneratorAction::SetAwkwardPrimaryTimes(numbers("time")); }
        if (primaryFields.contains("weight")) {
            const auto weights = numbers("weight");
            if (!all_of(weights.begin(), weights.end(), [](double w) { return isfinite(w) && w > 0; })) {
                throw invalid_argument("Weights of primaries must be positive");
            }
            if (HasPulseHeights()) {
                for (size_t event = 0; event + 1 < eventOffsets.size(); ++event) {
                    for (size_t i = eventOffsets[event] + 1; i < eventOffsets[event + 1]; ++i) {
                        if (weights[i] != weights[eventOffsets[event]]) {
                            throw invalid_argument("With pulse-height tallies, all primaries of one event need the same weight");
                        }
                    }
                }
            }
            PrimaryGeneratorAction::SetAwkwardPrimaryWeights(weights);
            RecordWeights();
        }
        if (primaryFields.contains("pdg")) {
            const auto codes = numbers("pdg");
            PrimaryGeneratorAction::SetAwkwardPrimaryPdgCodes(vector<int>(codes.begin(), codes.end()));
        }
        if (primaryFields.contains("particle")) {
            PrimaryGeneratorAction::SetAwkwardPrimaryParticles(py::cast<vector<string>>(ak.attr("to_list")(primaryRecords["particle"])));
        }

        if (count > 0) PrimaryGeneratorAction::EnableAwkwardPrimaries();
        runManager->BeamOn(nEvents);
        PrimaryGeneratorAction::ThrowPendingError();
        return *RunAction::GetContainer();
    }
}


bool Application::IsSetup() const {
    return runManager != nullptr && runManager->GetUserDetectorConstruction() != nullptr &&
           runManager->GetUserPhysicsList() != nullptr && runManager->GetUserActionInitialization() != nullptr;
}

bool Application::IsInitialized() const {
    return runManager != nullptr && isInitialized;
}

void Application::SetRandomSeed(long seed) {
    randomSeed = seed;
}

G4UImanager* Application::GetUIManager() {
    auto ui = G4UImanager::GetUIpointer();
    if (ui == nullptr) {
        throw runtime_error("The UI manager is not available");
    }
    return ui;
}

// The particle gun and the GPS, and so their /gun/ and /gps/ commands, are created
// with the user actions. In multithreaded mode those exist only on the worker threads,
// which Geant4 starts during initialization (the master thread has no primary
// generator). Commands for them issued earlier are kept and applied, in order, right
// after initialization; the master then forwards them to every worker.
static bool IsPendingGeneratorCommand(G4UImanager* ui, const string& command) {
    const auto start = command.find_first_not_of(' ');
    if (start == string::npos) {
        return false;
    }
    const auto path = command.substr(start, command.find(' ', start) - start);
    // likewise the radioactive decay
    if (path.rfind("/gun/", 0) != 0 && path.rfind("/gps/", 0) != 0 && path.rfind("/process/had/rdm/", 0) != 0) {
        return false;
    }
    return ui->FindCommand(path.c_str()) == nullptr;
}

void Application::Command(const string& command) {
    auto ui = GetUIManager();
    if ((pInstance == nullptr || !pInstance->IsInitialized()) && IsPendingGeneratorCommand(ui, command)) {
        pendingGeneratorCommands.push_back(command);
        return;
    }
    // runs that commands or macros start need the same preparation
    const auto start = command.find_first_not_of(' ');
    const auto path = start == string::npos ? string() : command.substr(start, command.find(' ', start) - start);
    if (pInstance != nullptr && pInstance->IsInitialized() && (path == "/run/beamOn" || path == "/control/execute")) {
        PrepareRun();
    }
    int code = ui->ApplyCommand(command);
    if (code != 0 && path.rfind("/process/had/rdm/", 0) == 0 && ui->FindCommand(path.c_str()) == nullptr) {
        throw runtime_error("The physics list has no radioactive decay. Add it with add_physics('G4RadioactiveDecayPhysics')");
    }
    if (code != 0) {
        throw runtime_error("Command '" + command + "' failed with code " + to_string(code));
    }
}

void Application::ListCommands(const string& directory) {
    auto ui = GetUIManager();
    ui->ListCommands(directory.c_str());
}

const DetectorConstruction& Application::GetDetectorConstruction() const {
    if (runManager == nullptr) {
        throw runtime_error("RunManager needs to be set up first");
    }
    const auto detectorConstruction = dynamic_cast<const DetectorConstruction*>(runManager->GetUserDetectorConstruction());
    if (detectorConstruction == nullptr) {
        throw runtime_error("Detector construction is not available");
    }
    return *detectorConstruction;
}

filesystem::path Application::GetTemporaryApplicationDirectory() {
    const auto dir = filesystem::temp_directory_path() / "geant4_python_application";
    if (!filesystem::exists(dir)) {
        filesystem::create_directories(dir);
    }
    return dir;
}

void Application::SetEventFields(const unordered_set<string>& fields) {
    for (const auto& field: fields) {
        if (eventFieldsComplete.find(field) == eventFieldsComplete.end()) {
            throw runtime_error("Invalid event field: " + field);
        }
    }
    eventFields = fields;
}

unordered_set<string> Application::eventFields = {};
vector<string> Application::pendingGeneratorCommands = {};
