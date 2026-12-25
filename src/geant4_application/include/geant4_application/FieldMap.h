
#pragma once

#include <G4RotationMatrix.hh>
#include <G4ThreeVector.hh>

#include <array>
#include <memory>
#include <vector>

namespace geant4_app {

/// Field values at the points of a regular grid, in Geant4's internal units. Linear
/// interpolation between them, nothing outside.
struct FieldMap {
    std::array<double, 3> lower{}, spacing{};
    std::array<int, 3> shape{};
    std::vector<double> magnetic, electric;// by [x][y][z][component]; empty: none
    G4RotationMatrix rotation;             // from the axes of the map to those of the world
    G4ThreeVector position;                // of the origin of the map in the world

    void Validate() const;
    /// Adds the field at a point of the world to field[0..2] (magnetic) and field[3..5] (electric).
    void Add(const double* point, double* field) const;
};

}// namespace geant4_app
