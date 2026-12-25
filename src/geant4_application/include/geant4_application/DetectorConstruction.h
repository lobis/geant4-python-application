
#pragma once

#include "geant4_application/FieldMap.h"

#include <G4GDMLParser.hh>
#include <G4LogicalVolume.hh>
#include <G4LogicalVolumeStore.hh>
#include <G4NistManager.hh>
#include <G4PhysicalVolumeStore.hh>
#include <G4VUserDetectorConstruction.hh>
#include <G4VisAttributes.hh>
#include <array>
#include <globals.hh>

class G4GlobalMagFieldMessenger;

namespace geant4_app {

class DetectorConstruction : public G4VUserDetectorConstruction {

public:
    DetectorConstruction(const std::string& gdml);
    G4VPhysicalVolume* Construct() override;
    G4VPhysicalVolume* GetWorld() const { return world; }

    bool CheckOverlaps(int points = 1000) const;
    void ConstructSDandField() override;

    void SetSensitiveVolumes(const std::set<std::string>& sensitiveVolumes);
    std::set<std::string> GetSensitiveVolumes() const { return sensitiveVolumes; }

    void SetMagneticField(const std::array<double, 3>& fieldTesla);
    std::array<double, 3> GetMagneticField() const { return magneticFieldTesla; }

    void SetElectricField(const std::array<double, 3>& fieldKVperCM);
    std::array<double, 3> GetElectricField() const { return electricFieldKVperCM; }

    /// Fields that add up, also with the uniform ones. Only before the initialization.
    void SetFieldMaps(const std::vector<FieldMap>& maps);

    /// Moves a volume to another place in its mother, between runs. The rotation is that of
    /// the volume, not of its coordinate system. False if it overlaps with others then.
    static bool MoveVolume(const std::string& physicalVolume, const G4ThreeVector& position, const G4RotationMatrix* rotation);
    /// Position in its mother and rotation.
    static std::pair<G4ThreeVector, G4RotationMatrix> GetPlacement(const std::string& physicalVolume);

    std::string GetGDML() const { return gdml; }
    void SetGDML(const std::string& gdml);

    static std::set<std::string> GetMaterialNames();
    static std::set<std::string> GetLogicalVolumeNames();
    static std::set<std::string> GetPhysicalVolumeNames();

    static std::set<std::string> GetPhysicalVolumesFromLogicalVolume(const std::string& logicalVolumeName);
    static std::string GetLogicalVolumeFromPhysicalVolume(const std::string& physicalVolumeName);
    static std::string GetMaterialFromVolume(const std::string& volumeName);

    bool IsConstructed() const { return world != nullptr; }

private:
    std::string gdml;
    G4VPhysicalVolume* world = nullptr;

    std::set<std::string> sensitiveVolumes;
    bool sensitiveDetectorConstructed = false;
    std::array<double, 3> magneticFieldTesla = {0., 0., 0.};
    std::array<double, 3> electricFieldKVperCM = {0., 0., 0.};
    std::vector<FieldMap> fieldMaps;
    bool fieldConstructed = false;
    static G4ThreadLocal G4GlobalMagFieldMessenger* magneticFieldMessenger;
};

}// namespace geant4_app
