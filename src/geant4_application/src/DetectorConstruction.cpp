
#include "geant4_application/DetectorConstruction.h"
#include "geant4_application/Application.h"
#include "geant4_application/SensitiveDetector.h"

#include <G4AutoDelete.hh>
#include <G4ChordFinder.hh>
#include <G4ClassicalRK4.hh>
#include <G4ElectroMagneticField.hh>
#include <G4EqMagElectricField.hh>
#include <G4FieldManager.hh>
#include <G4GeometryManager.hh>
#include <G4GlobalMagFieldMessenger.hh>
#include <G4LogicalVolumeStore.hh>
#include <G4MagIntegratorDriver.hh>
#include <G4MagneticField.hh>
#include <G4NistManager.hh>
#include <G4PhysicalVolumeStore.hh>
#include <G4PropagatorInField.hh>
#include <G4RunManager.hh>
#include <G4SystemOfUnits.hh>
#include <G4TransportationManager.hh>

#include <algorithm>
#include <cfloat>
#include <filesystem>
#include <random>
#include <type_traits>

using namespace std;
using namespace geant4_app;
namespace fs = std::filesystem;

namespace {
// Uniform B (tesla) + E field for G4EqMagElectricField.
// Field value layout is [Bx,By,Bz,Ex,Ey,Ez] (see G4UniformElectricField).
class UniformEMField : public G4ElectroMagneticField {
public:
    UniformEMField(const G4ThreeVector& b, const G4ThreeVector& e) : bField(b), eField(e) {}
    void GetFieldValue(const G4double*, G4double* field) const override {
        field[0] = bField.x();
        field[1] = bField.y();
        field[2] = bField.z();
        field[3] = eField.x();
        field[4] = eField.y();
        field[5] = eField.z();
    }
    G4bool DoesFieldChangeEnergy() const override { return true; }

private:
    G4ThreeVector bField;
    G4ThreeVector eField;
};

/// Uniform fields and maps, added up. The base class tells Geant4 if there is an electric field.
template<class Base>
class CombinedField : public Base {
public:
    CombinedField(const G4ThreeVector& b, const G4ThreeVector& e, const vector<FieldMap>& maps) : b(b), e(e), maps(maps) {}
    void GetFieldValue(const G4double* point, G4double* field) const override {
        double sum[6] = {b.x(), b.y(), b.z(), e.x(), e.y(), e.z()};
        for (const auto& map: maps) { map.Add(point, sum); }
        copy(sum, sum + (is_same_v<Base, G4MagneticField> ? 3 : 6), field);
    }
    G4bool DoesFieldChangeEnergy() const override { return !is_same_v<Base, G4MagneticField>; }

private:
    const G4ThreeVector b, e;
    const vector<FieldMap>& maps;
};

G4VPhysicalVolume* FindPlacement(const string& name) {
    G4VPhysicalVolume* found = nullptr;
    for (auto* volume: *G4PhysicalVolumeStore::GetInstance()) {
        if (volume->GetName() != name) { continue; }
        if (found != nullptr) { throw invalid_argument("There is more than one physical volume '" + name + "'"); }
        found = volume;
    }
    if (found == nullptr) { throw invalid_argument("There is no physical volume '" + name + "'"); }
    if (found->IsReplicated() || found->GetMotherLogical() == nullptr) { throw invalid_argument("'" + name + "' is not a placed volume that can move"); }
    return found;
}
}// namespace

G4ThreadLocal G4GlobalMagFieldMessenger* DetectorConstruction::magneticFieldMessenger = nullptr;

DetectorConstruction::DetectorConstruction(const string& gdml) : G4VUserDetectorConstruction() {
    SetGDML(gdml);
    // TODO: store this string as compressed data?
}

void DetectorConstruction::SetGDML(const string& gdmlContents) {
    // Remove leading characters from gdml string, otherwise GDML parser will fail
    if (IsConstructed()) {
        throw runtime_error("Detector is already constructed");
    }
    gdml = gdmlContents;
    gdml.erase(0, this->gdml.find_first_not_of(" \n\r\t"));
}

void DetectorConstruction::SetSensitiveVolumes(const set<string>& volumes) {
    if (sensitiveDetectorConstructed) {
        throw runtime_error("Sensitive volumes cannot be set after sensitive detector construction");
    }
    sensitiveVolumes = volumes;
}

void DetectorConstruction::SetMagneticField(const array<double, 3>& fieldTesla) {
    if (fieldConstructed) {
        throw runtime_error("Magnetic field cannot be changed after initialization");
    }
    magneticFieldTesla = fieldTesla;
}

void DetectorConstruction::SetElectricField(const array<double, 3>& fieldKVperCM) {
    if (fieldConstructed) {
        throw runtime_error("Electric field cannot be changed after initialization");
    }
    electricFieldKVperCM = fieldKVperCM;
}

void DetectorConstruction::SetFieldMaps(const vector<FieldMap>& maps) {
    if (fieldConstructed) {
        throw runtime_error("Field maps cannot be changed after initialization");
    }
    for (const auto& map: maps) { map.Validate(); }
    fieldMaps = maps;
}

bool DetectorConstruction::MoveVolume(const string& physicalVolume, const G4ThreeVector& position, const G4RotationMatrix* rotation) {
    auto* volume = FindPlacement(physicalVolume);
    G4GeometryManager::GetInstance()->OpenGeometry();
    volume->SetTranslation(position);
    if (rotation != nullptr) {
        // Geant4 wants the rotation of the coordinate system, and keeps the pointer
        volume->SetRotation(new G4RotationMatrix(rotation->inverse()));
    }
    G4RunManager::GetRunManager()->GeometryHasBeenModified();
    return !volume->CheckOverlaps(1000, 0., false);
}

pair<G4ThreeVector, G4RotationMatrix> DetectorConstruction::GetPlacement(const string& physicalVolume) {
    const auto* volume = FindPlacement(physicalVolume);
    return {volume->GetTranslation(), volume->GetRotation() == nullptr ? G4RotationMatrix() : volume->GetRotation()->inverse()};
}

G4VPhysicalVolume* DetectorConstruction::Construct() {
    G4GDMLParser parser;

    const auto gdmlTemporaryDir = Application::GetTemporaryApplicationDirectory() / "gdml";
    if (!fs::exists(gdmlTemporaryDir)) {
        fs::create_directories(gdmlTemporaryDir);
    }

    // get a unique id for the temporary file. This should be unique across all processes (batch jobs)
    auto uniqueString = std::to_string(std::hash<unsigned int>{}(std::random_device()()));
    const auto gdmlTmpPath = gdmlTemporaryDir / ("GDML_" + uniqueString + ".gdml");
    // write contents of gdml string into file, raise exception if there is a problem
    ofstream gdmlTmpFile(gdmlTmpPath);
    if (!gdmlTmpFile.is_open()) {
        throw runtime_error("Could not open temporary GDML file");
    }
    gdmlTmpFile << gdml;
    gdmlTmpFile.close();
    gdml = "";// clear gdml string to save memory

    parser.Read(gdmlTmpPath.string(), false);
    // we are storing a copy of the gdml string!

    // TODO: improve cleanup. Is it necessary to write a temporary file?
    filesystem::remove(gdmlTmpPath);

    world = parser.GetWorldVolume();
    if (world == nullptr) {
        throw runtime_error("Error constructing world volume from GDML");
    }
    return world;
}

bool DetectorConstruction::CheckOverlaps(int points) const {
    if (!IsConstructed()) {
        throw runtime_error("Detector is not constructed");
    }
    bool overlaps = false;
    for (auto* volume: *G4PhysicalVolumeStore::GetInstance()) {
        if (volume->GetMotherLogical() != nullptr) { overlaps |= volume->CheckOverlaps(points, 0., false); }
    }
    return overlaps;
}

void DetectorConstruction::ConstructSDandField() {
    for (const auto& volumeName: sensitiveVolumes) {
        auto sensitiveDetector = new SensitiveDetector(volumeName);

        // TODO: Support physical volumes too
        auto logicalVolume = G4LogicalVolumeStore::GetInstance()->GetVolume(volumeName, false);
        if (logicalVolume == nullptr) {
            throw runtime_error("Could not find logical volume '" + volumeName + "'");
        }

        logicalVolume->SetSensitiveDetector(sensitiveDetector);
        // TODO: Regions
    }
    sensitiveDetectorConstructed = true;

    const bool hasElectric = (electricFieldKVperCM[0] != 0. || electricFieldKVperCM[1] != 0. || electricFieldKVperCM[2] != 0.);
    if (!fieldMaps.empty()) {
        const G4ThreeVector b = tesla * G4ThreeVector(magneticFieldTesla[0], magneticFieldTesla[1], magneticFieldTesla[2]);
        const G4ThreeVector e = kilovolt / cm * G4ThreeVector(electricFieldKVperCM[0], electricFieldKVperCM[1], electricFieldKVperCM[2]);
        auto* transportation = G4TransportationManager::GetTransportationManager();
        auto* fieldManager = transportation->GetFieldManager();
        if (hasElectric || any_of(fieldMaps.begin(), fieldMaps.end(), [](const FieldMap& map) { return !map.electric.empty(); })) {
            auto* field = new CombinedField<G4ElectroMagneticField>(b, e, fieldMaps);
            auto* equation = new G4EqMagElectricField(field);
            auto* stepper = new G4ClassicalRK4(equation, 8);
            fieldManager->SetDetectorField(field);
            fieldManager->SetFieldChangesEnergy(true);
            fieldManager->SetChordFinder(new G4ChordFinder(new G4MagInt_Driver(0.01 * mm, stepper, stepper->GetNumberOfVariables())));
            G4AutoDelete::Register(field);
            G4AutoDelete::Register(equation);
            G4AutoDelete::Register(stepper);
        } else {
            auto* field = new CombinedField<G4MagneticField>(b, e, fieldMaps);
            fieldManager->SetDetectorField(field);
            fieldManager->CreateChordFinder(field);
            G4AutoDelete::Register(field);
        }
        // The defaults are good to some 0.1 % of the momentum, and worse where maps end.
        fieldManager->SetMinimumEpsilonStep(1e-6);
        fieldManager->SetMaximumEpsilonStep(1e-5);
        // The field has kinks between its points and ends abruptly. Longer steps could miss
        // that, and even jump over a whole map.
        double length = DBL_MAX;
        for (const auto& map: fieldMaps) { length = min(length, *min_element(map.spacing.begin(), map.spacing.end())); }
        transportation->GetPropagatorInField()->SetLargestAcceptableStep(length);
    } else if (!hasElectric) {
        const G4ThreeVector field(
                magneticFieldTesla[0] * tesla,
                magneticFieldTesla[1] * tesla,
                magneticFieldTesla[2] * tesla);
        magneticFieldMessenger = new G4GlobalMagFieldMessenger(field);
        magneticFieldMessenger->SetVerboseLevel(0);
        G4AutoDelete::Register(magneticFieldMessenger);
    } else {
        // Combined uniform B (tesla) + E (kV/cm) via custom EM field.
        // Mirrors extended/field/field02 (G4EqMagElectricField + ClassicalRK4).
        auto* emField = new UniformEMField(
                G4ThreeVector(
                        magneticFieldTesla[0] * tesla,
                        magneticFieldTesla[1] * tesla,
                        magneticFieldTesla[2] * tesla),
                G4ThreeVector(
                        electricFieldKVperCM[0] * kilovolt / cm,
                        electricFieldKVperCM[1] * kilovolt / cm,
                        electricFieldKVperCM[2] * kilovolt / cm));
        auto* equation = new G4EqMagElectricField(emField);
        auto* stepper = new G4ClassicalRK4(equation, 8);
        auto* driver = new G4MagInt_Driver(0.01 * mm, stepper, stepper->GetNumberOfVariables());
        auto* fieldManager = G4TransportationManager::GetTransportationManager()->GetFieldManager();
        fieldManager->SetDetectorField(emField);
        fieldManager->SetFieldChangesEnergy(true);
        fieldManager->SetChordFinder(new G4ChordFinder(driver));
        G4AutoDelete::Register(emField);
        G4AutoDelete::Register(equation);
        G4AutoDelete::Register(stepper);
        // ChordFinder owns driver; do not double-register driver.
        magneticFieldMessenger = nullptr;
    }
    fieldConstructed = true;
}

set<string> DetectorConstruction::GetMaterialNames() {
    set<string> names;
    const auto materialTable = G4Material::GetMaterialTable();
    for (const auto& material: *materialTable) {
        names.insert(material->GetName());
    }
    return names;
}

set<string> DetectorConstruction::GetLogicalVolumeNames() {
    set<string> names;
    const auto logicalVolumeTable = G4LogicalVolumeStore::GetInstance();
    for (const auto& logicalVolume: *logicalVolumeTable) {
        names.insert(logicalVolume->GetName());
    }
    return names;
}

set<string> DetectorConstruction::GetPhysicalVolumeNames() {
    set<string> names;
    const auto physicalVolumeTable = G4PhysicalVolumeStore::GetInstance();
    for (const auto& physicalVolume: *physicalVolumeTable) {
        names.insert(physicalVolume->GetName());
    }
    return names;
}

set<string> DetectorConstruction::GetPhysicalVolumesFromLogicalVolume(const string& logicalVolumeName) {
    set<string> names;
    const auto logicalVolume = G4LogicalVolumeStore::GetInstance()->GetVolume(logicalVolumeName, false);
    if (logicalVolume == nullptr) {
        throw runtime_error("Could not find logical volume '" + logicalVolumeName + "'");
    }
    const auto physicalVolumeTable = G4PhysicalVolumeStore::GetInstance();
    for (const auto& physicalVolume: *physicalVolumeTable) {
        if (physicalVolume->GetLogicalVolume() == logicalVolume) {
            names.insert(physicalVolume->GetName());
        }
    }
    if (names.empty()) {
        throw runtime_error("Could not find physical volumes for logical volume '" + logicalVolumeName + "'");
    }
    return names;
}

string DetectorConstruction::GetLogicalVolumeFromPhysicalVolume(const string& physicalVolumeName) {
    const auto physicalVolume = G4PhysicalVolumeStore::GetInstance()->GetVolume(physicalVolumeName, false);
    if (physicalVolume == nullptr) {
        throw runtime_error("Could not find physical volume '" + physicalVolumeName + "'");
    }
    const auto logicalVolume = physicalVolume->GetLogicalVolume();
    if (logicalVolume == nullptr) {
        throw runtime_error("Could not find logical volume for physical volume '" + physicalVolumeName + "'");
    }
    return logicalVolume->GetName();
}

string DetectorConstruction::GetMaterialFromVolume(const string& volumeName) {
    const auto physicalVolume = G4PhysicalVolumeStore::GetInstance()->GetVolume(volumeName, false);
    const auto logicalVolume = G4LogicalVolumeStore::GetInstance()->GetVolume(volumeName, false);
    if (logicalVolume == nullptr && physicalVolume == nullptr) {
        throw runtime_error("Could not find volume '" + volumeName + "'");
    }
    if (logicalVolume != nullptr && physicalVolume != nullptr) {
        // not sure if this is possible, maybe instead of a runtime_error we should just return the material of the logical volume
        throw runtime_error("Volume '" + volumeName + "' is both a logical and physical volume");
    }

    const G4Material* material;
    if (logicalVolume != nullptr) {
        material = logicalVolume->GetMaterial();
    } else {
        material = physicalVolume->GetLogicalVolume()->GetMaterial();
    }

    if (material == nullptr) {
        throw runtime_error("Could not find material for logical volume '" + logicalVolume->GetName() + "'");
    }

    return material->GetName();
}
