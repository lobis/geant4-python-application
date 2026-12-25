
#include <pybind11/pybind11.h>

#include "geant4_application/Application.h"

#include <G4GenericIon.hh>
#include <G4HadronicProcessType.hh>
#include <G4ProcessManager.hh>

#include <algorithm>
#include <cctype>
#include <optional>

#define STRINGIFY(x) #x
#define MACRO_STRINGIFY(x) STRINGIFY(x)

namespace py = pybind11;
using namespace geant4_app;
using namespace std;

// Python sends plain tuples, with lengths in mm and energies in MeV.
namespace {
using Vector = array<double, 3>;
using Matrix = array<Vector, 3>;
using VolumeValue = tuple<string, double, bool>;

G4ThreeVector ToVector(const Vector& x) { return {x[0], x[1], x[2]}; }

G4RotationMatrix ToRotation(const Matrix& m) {
    G4RotationMatrix rotation;
    rotation.set(CLHEP::HepRep3x3(m[0][0], m[0][1], m[0][2], m[1][0], m[1][1], m[1][2], m[2][0], m[2][1], m[2][2]));
    return rotation;
}

vector<BiasingSettings::Volume> ToVolumes(const vector<VolumeValue>& values) {
    vector<BiasingSettings::Volume> volumes;
    for (const auto& [name, value, daughters]: values) { volumes.push_back({name, value, daughters}); }
    return volumes;
}
}// namespace

PYBIND11_MODULE(_geant4_application, m) {
    m.doc() = R"pbdoc(
        Geant4 Python Application
        -------------------------
    )pbdoc";

    py::class_<Application>(m, "Application")
            .def(py::init<>())
            .def("setup_manager", &Application::SetupManager, py::arg("n_threads"))
            .def_static("multithreading_available", &Application::MultithreadingAvailable)
            .def("setup_detector", &Application::SetupDetector, py::arg("gdml"))
            .def("setup_physics", &Application::SetupPhysics,
                 py::arg("physics_list") = "custom", py::arg("optical") = false)
            .def_static("available_physics_lists", &Application::GetAvailablePhysicsLists)
            .def("set_weight_windows", [](Application& app, const std::map<std::string, std::tuple<std::array<double, 3>, std::array<double, 3>, std::array<int, 3>, std::vector<double>, std::vector<double>, double, double, int>>& windows) {
                std::map<std::string, WeightWindowMesh> meshes;
                for (const auto& [particle, w]: windows) {
                    const auto& [lower, spacing, shape, energy, bounds, upper, survival, split] = w;
                    meshes[particle] = {lower, spacing, shape, energy, bounds, upper, survival, split};
                }
                app.SetWeightWindows(meshes); }, py::arg("windows"))
            .def("set_importances", [](Application& app, const vector<VolumeValue>& importances, const set<string>& particles) { app.SetImportances(ToVolumes(importances), particles); }, py::arg("importances"), py::arg("particles"))
            .def("set_collision_biasing", [](Application& app, const vector<tuple<string, string, double, vector<VolumeValue>>>& entries) {
                vector<BiasingSettings::Collisions> collisions;
                for (const auto& [particle, process, factor, volumes]: entries) { collisions.push_back({particle, process, ToVolumes(volumes), factor}); }
                app.SetCollisionBiasing(collisions); }, py::arg("collisions"))
            .def("set_user_cross_sections", [](Application& app, const vector<tuple<string, string, int, int, vector<double>, vector<double>, bool, double>>& entries) {
                vector<UserCrossSection> tables;
                for (const auto& [particle, process, z, a, energy, barn, logarithmic, factor]: entries) {
                    tables.push_back({particle, process, z, a, energy, barn, logarithmic, factor});
                    for (auto& value: tables.back().value) { value *= CLHEP::barn; }
                }
                app.SetUserCrossSections(tables); }, py::arg("cross_sections"))
            .def("set_tallies", [](Application& app, const map<string, tuple<string, string, bool, vector<string>, vector<double>, vector<double>, vector<double>, bool, double>>& entries) {
                map<string, TallyDefinition> tallies;
                for (const auto& [name, entry]: entries) {
                    const auto& [kind, volume, daughters, particles, edges, energy, response, logarithmic, size] = entry;
                    const auto type = kind == "fluence" ? TallyDefinition::Kind::Fluence : kind == "pulse_height" ? TallyDefinition::Kind::PulseHeight
                                                                                                                : TallyDefinition::Kind::Nuclides;
                    tallies[name] = {type, volume, daughters, particles, edges, energy, response, logarithmic, size};
                }
                app.SetTallies(tallies); }, py::arg("tallies"))
            .def("get_tally_results", [](const Application&) {
                map<string, tuple<vector<double>, vector<double>, map<string, pair<double, double>>, double, long>> results;
                for (const auto& [name, x]: TallyRecorder::results) { results[name] = {x.sum, x.squares, x.nuclides, x.size, x.events}; }
                return results; })
            .def("prepare", &Application::RequireInitialized)
            .def("get_cross_sections", [](Application& app, const string& particle, const string& material, const vector<double>& energies) {
                app.RequireInitialized();
                return PhysicsData::CrossSections(particle, material, energies); }, py::arg("particle"), py::arg("material"), py::arg("energies"))
            .def("get_stopping_powers", [](Application& app, const string& particle, const string& material, const vector<double>& energies) {
                app.RequireInitialized();
                return PhysicsData::StoppingPowers(particle, material, energies); }, py::arg("particle"), py::arg("material"), py::arg("energies"))
            .def("get_material_densities", [](Application& app, const string& material) {
                app.RequireInitialized();
                return PhysicsData::MaterialDensities(material); }, py::arg("material"))
            .def("sample_reactions", [](Application& app, const string& particle, const string& process, const string& material, double energy, long n) {
                app.RequireInitialized();
                const auto counts = PhysicsData::SampleReactions(particle, process, material, energy, n);
                return vector<pair<map<string, int>, long>>(counts.begin(), counts.end()); }, py::arg("particle"), py::arg("process"), py::arg("material"), py::arg("energy"), py::arg("n"))
            .def("get_decay", [](Application& app, const string& nuclide, double shortest) {
                app.RequireInitialized();
                const auto decay = PhysicsData::DecayOf(nuclide, shortest);
                return make_pair(decay.halfLife, decay.daughters); }, py::arg("nuclide"), py::arg("shortest"))
            .def("get_long_lived", [](const Application&, const vector<string>& ions) {
                bool decays = false;
                const auto* generic = G4GenericIon::Definition()->GetProcessManager();
                for (size_t i = 0; generic != nullptr && i < generic->GetProcessList()->size(); ++i) {
                    decays |= (*generic->GetProcessList())[i]->GetProcessSubType() == fRadioactiveDecay;
                }
                vector<string> names;
                for (const auto& name: ions) {
                    const bool code = all_of(name.begin(), name.end(), [](char c) { return isdigit(c); });
                    const auto* ion = code ? PrimaryGeneratorAction::FindParticle(stoi(name)) : PrimaryGeneratorAction::FindParticle(name);
                    if (ion != nullptr && !ion->GetPDGStable() && ion->GetPDGLifeTime() > 365.25 * CLHEP::day) { names.push_back(ion->GetParticleName()); }
                }
                return make_pair(decays, names); }, py::arg("ions"))
            .def("add_physics", &Application::AddExtraPhysics, py::arg("constructor_name"))
            .def_static("available_extra_physics", &Application::GetAvailableExtraPhysics)
            .def("setup_action", &Application::SetupAction)
            .def("initialize", &Application::Initialize)
            .def("run", &Application::Run, py::arg("n_events"))
            .def("is_setup", &Application::IsSetup)
            .def("is_initialized", &Application::IsInitialized)
            .def("get_seed", &Application::GetRandomSeed)
            .def("set_seed", &Application::SetRandomSeed)
            .def_static("set_event_fields", &Application::SetEventFields, py::arg("fields"))
            .def_static("get_event_fields", &Application::GetEventFields)
            .def_static("get_event_fields_complete", &Application::GetEventFieldsComplete)
            .def_static("command", &Application::Command, py::arg("command"))
            .def_static("list_commands", &Application::ListCommands, py::arg("directory") = "/")
            // The generator and stacking actions belong to the worker threads in
            // multithreaded mode (the master has none), and all their state is static,
            // so these return the classes rather than an instance.
            .def_property_readonly("generator", [](const Application&) { return py::type::of<PrimaryGeneratorAction>(); })
            .def_property_readonly("detector", &Application::GetDetectorConstruction, py::return_value_policy::reference_internal)
            .def_property_readonly("stacking", [](const Application&) { return py::type::of<StackingAction>(); });

    py::class_<PrimaryGeneratorAction>(m, "PrimaryGeneratorAction")
            .def_property_static(
                    "type",
                    [](const py::object&) { return PrimaryGeneratorAction::GetGeneratorType(); },
                    [](const py::object&, const string& type) {
                        return PrimaryGeneratorAction::SetGeneratorType(type);
                    })
            .def_static("get_type", &PrimaryGeneratorAction::GetGeneratorType)
            .def_static("set_type", &PrimaryGeneratorAction::SetGeneratorType,
                        py::arg("type"))
            .def_static("set_energy", &PrimaryGeneratorAction::SetEnergy, py::arg("energy"))
            .def_static("set_position", &PrimaryGeneratorAction::SetPosition, py::arg("position"))
            .def_static("set_direction", &PrimaryGeneratorAction::SetDirection, py::arg("direction"))
            .def_static("set_particle", &PrimaryGeneratorAction::SetParticle, py::arg("particle"));

    py::class_<DetectorConstruction>(m, "DetectorConstruction")
            .def("check_overlaps", &DetectorConstruction::CheckOverlaps, py::arg("points") = 1000)
            .def_static("get_materials", &DetectorConstruction::GetMaterialNames)
            .def_static("get_logical_volumes", &DetectorConstruction::GetLogicalVolumeNames)
            .def_static("get_physical_volumes", &DetectorConstruction::GetPhysicalVolumeNames)
            .def("get_sensitive_volumes", &DetectorConstruction::GetSensitiveVolumes)
            .def("set_sensitive_volumes", &DetectorConstruction::SetSensitiveVolumes, py::arg("volumes"))
            .def("get_magnetic_field", &DetectorConstruction::GetMagneticField)
            .def("set_magnetic_field", &DetectorConstruction::SetMagneticField,
                 py::arg("field_tesla"))
            .def("get_electric_field", &DetectorConstruction::GetElectricField)
            .def("set_electric_field", &DetectorConstruction::SetElectricField,
                 py::arg("field_kV_per_cm"))
            .def_static("get_physical_volumes_from_logical_volume", &DetectorConstruction::GetPhysicalVolumesFromLogicalVolume, py::arg("logical_volume"))
            .def_static("get_logical_volume_from_physical_volume", &DetectorConstruction::GetLogicalVolumeFromPhysicalVolume, py::arg("physical_volume"))
            .def_static("get_material_from_volume", &DetectorConstruction::GetMaterialFromVolume, py::arg("volume"))
            .def("get_gdml", &DetectorConstruction::GetGDML)
            .def("set_field_maps", [](DetectorConstruction& detector, const vector<tuple<Vector, Vector, array<int, 3>, vector<double>, vector<double>, Vector, Matrix>>& entries) {
                vector<FieldMap> maps;
                for (const auto& [lower, spacing, shape, tesla, kilovoltPerCm, position, rotation]: entries) {
                    FieldMap map{lower, spacing, shape, tesla, kilovoltPerCm, ToRotation(rotation), ToVector(position)};
                    for (auto& x: map.magnetic) { x *= CLHEP::tesla; }
                    for (auto& x: map.electric) { x *= CLHEP::kilovolt / CLHEP::cm; }
                    maps.push_back(std::move(map));
                }
                detector.SetFieldMaps(maps); }, py::arg("maps"))
            .def_static("move_volume", [](const string& volume, const Vector& position, const optional<Matrix>& rotation) {
                const auto matrix = rotation ? ToRotation(*rotation) : G4RotationMatrix();
                return DetectorConstruction::MoveVolume(volume, ToVector(position), rotation ? &matrix : nullptr); }, py::arg("volume"), py::arg("position"), py::arg("rotation"))
            .def_static("get_placement", [](const string& volume) {
                const auto [position, rotation] = DetectorConstruction::GetPlacement(volume);
                Matrix matrix;
                for (int i = 0; i < 3; ++i) {
                    for (int j = 0; j < 3; ++j) { matrix[i][j] = rotation(i, j); }
                }
                return make_pair(Vector{position.x(), position.y(), position.z()}, matrix); }, py::arg("volume"));


    py::class_<StackingAction>(m, "StackingAction")
            .def_static("get_longest_daughter_half_life", &StackingAction::GetLongestDaughterHalfLife)
            .def_static("set_longest_daughter_half_life", &StackingAction::SetLongestDaughterHalfLife, py::arg("half_life"))
            .def_property_static(
                    "particles_to_ignore",
                    [](const py::object&) { return StackingAction::GetParticlesToIgnore(); },
                    [](const py::object&, const set<string>& particles) { return StackingAction::SetParticlesToIgnore(particles); });

    m.attr("__version__") = MACRO_STRINGIFY(SKBUILD_PROJECT_VERSION);
    m.attr("geant4_version") = MACRO_STRINGIFY(GEANT4_VERSION);
    m.attr("awkward_version") = MACRO_STRINGIFY(AWKWARD_VERSION);
    m.attr("pybind11_version") = MACRO_STRINGIFY(PYBIND11_VERSION);
}
