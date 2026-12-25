
#include "geant4_application/FieldMap.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

using namespace std;
using namespace geant4_app;

void FieldMap::Validate() const {
    size_t n = 3;
    for (int i = 0; i < 3; ++i) {
        if (shape[i] < 2 || !(spacing[i] > 0) || !isfinite(spacing[i]) || !isfinite(lower[i])) {
            throw invalid_argument("A field map needs at least two points along each axis");
        }
        n *= shape[i];
    }
    if (magnetic.empty() && electric.empty()) { throw invalid_argument("A field map needs a magnetic or an electric field"); }
    for (const auto* values: {&magnetic, &electric}) {
        if (!values->empty() && values->size() != n) { throw invalid_argument("The field values do not match the grid of the map"); }
        if (!all_of(values->begin(), values->end(), [](double x) { return isfinite(x); })) { throw invalid_argument("Field values must be finite"); }
    }
}

void FieldMap::Add(const double* point, double* field) const {
    const G4ThreeVector local = rotation.inverse() * (G4ThreeVector(point[0], point[1], point[2]) - position);
    size_t index[3];
    double part[3];
    for (int i = 0; i < 3; ++i) {
        const double x = (local[i] - lower[i]) / spacing[i];
        if (!(x >= 0 && x <= shape[i] - 1)) { return; }
        index[i] = min(static_cast<size_t>(x), static_cast<size_t>(shape[i] - 2));
        part[i] = x - static_cast<double>(index[i]);
    }
    for (int kind = 0; kind < 2; ++kind) {
        const auto& values = kind == 0 ? magnetic : electric;
        if (values.empty()) { continue; }
        G4ThreeVector sum;
        for (int corner = 0; corner < 8; ++corner) {
            const size_t dx = corner >> 2 & 1, dy = corner >> 1 & 1, dz = corner & 1;
            const double weight = (dx ? part[0] : 1 - part[0]) * (dy ? part[1] : 1 - part[1]) * (dz ? part[2] : 1 - part[2]);
            const double* value = &values[3 * (((index[0] + dx) * shape[1] + index[1] + dy) * shape[2] + index[2] + dz)];
            sum += weight * G4ThreeVector(value[0], value[1], value[2]);
        }
        sum = rotation * sum;
        for (int i = 0; i < 3; ++i) { field[3 * kind + i] += sum[i]; }
    }
}
