#pragma once

#include "common.h"

#include <algorithm>

namespace transport {

enum class Boundary { Transmission,
                      Vacuum,
                      Reflective,
                      Periodic };

// Points closer than this to a surface count as lying on it; which side they
// are on is then decided by the flight direction.
constexpr double COINCIDENT = 1e-10;
// Rounding errors of positions grow with their size.
inline double tolerance(const Vec3& r) {
    return std::max(COINCIDENT, 1e-14 * std::max({std::fabs(r.x), std::fabs(r.y), std::fabs(r.z)}));
}

struct Surface {
    enum class Type { Plane,
                      Sphere,
                      Cylinder,
                      Cone,
                      Quadric };
    Type type = Type::Plane;
    Vec3 p, axis;              // plane: axis = unit normal; others: centre/apex and unit axis
    double c = 0;              // plane: offset; sphere/cylinder: radius; cone: radius per axial distance
    double radius = 0;         // cone: at p, which may be any point of the axis
    std::array<double, 10> q{};// quadric: xx yy zz xy yz xz x y z 1
    Boundary boundary = Boundary::Transmission;
    int periodic = -1;// partner surface
    Vec3 shift;       // translation onto the partner

    double value(const Vec3& r) const {
        switch (type) {
            case Type::Plane:
                return dot(axis, r) - c;
            case Type::Sphere: {
                const Vec3 d = r - p;
                return dot(d, d) - c * c;
            }
            case Type::Cylinder: {
                const Vec3 w = r - p, d = w - axis * dot(w, axis);
                return dot(d, d) - c * c;
            }
            case Type::Cone: {
                const Vec3 w = r - p;
                const double h = dot(w, axis), R = radius + c * h;
                const Vec3 d = w - axis * h;
                return dot(d, d) - R * R;
            }
            default:
                return q[0] * r.x * r.x + q[1] * r.y * r.y + q[2] * r.z * r.z + q[3] * r.x * r.y +
                       q[4] * r.y * r.z + q[5] * r.x * r.z + q[6] * r.x + q[7] * r.y + q[8] * r.z + q[9];
        }
    }
    Vec3 gradient(const Vec3& r) const {
        switch (type) {
            case Type::Plane:
                return axis;
            case Type::Sphere:
                return (r - p) * 2.0;
            case Type::Cylinder: {
                const Vec3 d = r - p;
                return (d - axis * dot(d, axis)) * 2.0;
            }
            case Type::Cone: {
                const Vec3 w = r - p;
                const double h = dot(w, axis);
                return (w - axis * (h + c * (radius + c * h))) * 2.0;
            }
            default:
                return {2 * q[0] * r.x + q[3] * r.y + q[5] * r.z + q[6],
                        2 * q[1] * r.y + q[3] * r.x + q[4] * r.z + q[7],
                        2 * q[2] * r.z + q[4] * r.y + q[5] * r.x + q[8]};
        }
    }
    // How far from the surface a particle on it may seem to be, given rounding errors.
    double thickness(const Vec3& r) const {
        const Vec3 a{std::max(std::fabs(r.x), std::fabs(p.x)), std::max(std::fabs(r.y), std::fabs(p.y)), std::max(std::fabs(r.z), std::fabs(p.z))};
        return type == Type::Plane ? tolerance(r) : std::max(tolerance(a), type == Type::Cone ? 0.0 : 1e-14 * std::fabs(c));
    }
    // Signed distance to first order; exact for planes.
    bool on_surface(const Vec3& r, double f, Vec3& grad) const {
        if (type == Type::Plane) {
            grad = axis;
            return std::fabs(f) < tolerance(r);
        }
        grad = gradient(r);
        const double limit = thickness(r) * std::max(norm(grad), 1e-6);
        if (type != Type::Quadric || std::fabs(f) < limit) { return std::fabs(f) < limit; }
        const double x = std::fabs(r.x), y = std::fabs(r.y), z = std::fabs(r.z);
        const auto t = [&](int i, double v) { return std::fabs(q[i]) * v; };
        return std::fabs(f) < 4e-15 * (t(0, x * x) + t(1, y * y) + t(2, z * z) + t(3, x * y) + t(4, y * z) + t(5, x * z) + t(6, x) + t(7, y) + t(8, z) + t(9, 1));
    }
    // Second derivative of value() along u, halved.
    double curvature(const Vec3& u) const {
        switch (type) {
            case Type::Plane:
                return 0;
            case Type::Sphere:
                return 1;
            case Type::Cylinder: {
                const double h = dot(u, axis);
                return 1 - h * h;
            }
            case Type::Cone: {
                const double h = dot(u, axis);
                return 1 - (1 + c * c) * h * h;
            }
            default:
                return q[0] * u.x * u.x + q[1] * u.y * u.y + q[2] * u.z * u.z + q[3] * u.x * u.y +
                       q[4] * u.y * u.z + q[5] * u.x * u.z;
        }
    }
    // Whether a particle that lies on the surface goes to the positive side. If it only
    // touches the surface, the curvature decides, and if it runs along it, its `lean`.
    bool heads_positive(const Vec3& grad, const Way& way) const {
        const double along = dot(grad, way.u), a = curvature(way.u);
        const bool curved = std::fabs(a) >= 1e-14;
        // a chord shorter than the resolution is a touch
        if (curved && std::fabs(along) <= COINCIDENT * std::fabs(a)) { return a > 0; }
        if (std::fabs(along) > 1e-14 * norm(grad)) { return along > 0; }
        return curved ? a > 0 : dot(grad, way.lean) > 0;
    }
    // True on the positive side, seen by a particle at r flying along u.
    bool sense(const Vec3& r, const Way& way) const {
        const double f = value(r);
        Vec3 grad;
        return on_surface(r, f, grad) ? heads_positive(grad, way) : f > 0;
    }
    // Distance along u to the surface. `on` tells whether the particle is known to lie on
    // it, and is set if it turns out to; that point itself does not count then.
    double distance(const Vec3& r, const Vec3& u, bool& on) const {
        const double f = value(r);
        Vec3 grad;
        const bool near = on_surface(r, f, grad);
        on = on || near;
        if (type == Type::Plane) {
            const double along = dot(axis, u);
            if (on || along == 0) { return INF; }
            const double t = -f / along;
            return t > 0 ? t : INF;
        }
        // f(r + t u) = a t^2 + 2 k t + f
        const double k = 0.5 * dot(grad, u), a = curvature(u);
        if (on) {
            // one root is the current point; only the other can be ahead
            if (std::fabs(a) < 1e-14) { return INF; }
            const double t = -2 * k / a;
            return t > COINCIDENT ? t : INF;
        }
        if (std::fabs(a) < 1e-14) {
            if (k == 0) { return INF; }
            const double t = -f / (2 * k);
            return t > 0 ? t : INF;
        }
        const double disc = k * k - a * f;
        if (disc < 0) { return INF; }
        const double root = -(k + std::copysign(std::sqrt(disc), k));
        double t1 = root / a, t2 = root != 0 ? f / root : t1;
        if (t1 > t2) { std::swap(t1, t2); }
        if (t1 > 0) { return t1; }
        return t2 > 0 ? t2 : INF;
    }
};

// Material index per voxel of a regular grid, optionally with a density factor.
struct VoxelGrid {
    Vec3 lower, spacing;
    std::array<int, 3> shape{};
    std::vector<std::int32_t> material;// x fastest is NOT assumed: index = (ix*ny + iy)*nz + iz
    std::vector<double> density;       // empty: 1 everywhere
    bool delta = true;                 // Woodcock tracking; false: step from face to face

    bool covers(const Vec3& r) const {
        for (int i = 0; i < 3; ++i) {
            const double x = (r[i] - lower[i]) / spacing[i];
            if (!(x > -1e-6 && x < shape[i] + 1e-6)) { return false; }
        }
        return true;
    }
    int index(const Vec3& r) const {
        int idx[3];
        for (int i = 0; i < 3; ++i) {
            idx[i] = std::clamp(static_cast<int>(std::floor((r[i] - lower[i]) / spacing[i])), 0, shape[i] - 1);
        }
        return (idx[0] * shape[1] + idx[1]) * shape[2] + idx[2];
    }
};

struct Cell {
    // Region in reverse Polish notation: +-(surface + 1) or one of the operators.
    static constexpr int AND = 1 << 30, OR = AND + 1, NOT = AND + 2;
    std::vector<int> rpn;
    std::vector<int> surfaces;// unique surfaces of the region
    bool simple = true;       // intersection of half spaces only
    int material = -1;        // -1: void
    double density = 1;       // factor on the material's density
    int grid = -1;            // voxel grid filling the cell
};

struct Medium {
    int material = -1;
    double density = 1;
    bool operator==(const Medium& o) const { return material == o.material && density == o.density; }
};

class Geometry {
public:
    std::vector<Surface> surfaces;
    std::vector<Cell> cells;
    std::vector<VoxelGrid> grids;

    void finalize() {
        neighbors.assign(surfaces.size(), {});
        for (std::size_t i = 0; i < cells.size(); ++i) {
            Cell& cell = cells[i];
            cell.surfaces.clear();
            cell.simple = true;
            int depth = 0;
            for (const int token: cell.rpn) {
                if (token >= Cell::AND) {
                    if (token != Cell::AND) { cell.simple = false; }
                    if (token != Cell::NOT) { --depth; }
                    if (depth < 1) { throw std::invalid_argument("malformed cell region"); }
                    continue;
                }
                const int s = std::abs(token) - 1;
                if (token == 0 || s >= static_cast<int>(surfaces.size())) { throw std::invalid_argument("cell region refers to an unknown surface"); }
                if (++depth > 64) { throw std::invalid_argument("cell region is nested too deeply"); }
                if (std::find(cell.surfaces.begin(), cell.surfaces.end(), s) == cell.surfaces.end()) { cell.surfaces.push_back(s); }
            }
            if (depth > 1) { throw std::invalid_argument("malformed cell region"); }
            for (const int s: cell.surfaces) { neighbors[s].push_back(static_cast<int>(i)); }
        }
    }

    // Side of surface s; what is known about it goes before the coordinates.
    bool sense(int s, const Vec3& r, const Way& way, const On& on, const On& other) const {
        if (s == on.surface) { return on.positive; }
        if (s == other.surface) { return other.positive; }
        return surfaces[s].sense(r, way);
    }
    bool contains(const Cell& cell, const Vec3& r, const Way& way, const On& on = {}, const On& other = {}) const {
        if (cell.simple) {
            for (const int token: cell.rpn) {
                if (token >= Cell::AND) { continue; }
                if (sense(std::abs(token) - 1, r, way, on, other) != (token > 0)) { return false; }
            }
            return true;
        }
        std::uint64_t stack = 0;
        for (const int token: cell.rpn) {
            if (token == Cell::NOT) {
                stack ^= 1;
            } else if (token == Cell::AND) {
                stack = ((stack >> 1) & ~std::uint64_t{1}) | ((stack >> 1) & stack & 1);
            } else if (token == Cell::OR) {
                stack = (stack >> 1) | (stack & 1);
            } else {
                stack = (stack << 1) | (sense(std::abs(token) - 1, r, way, on, other) == (token > 0) ? 1 : 0);
            }
        }
        return stack & 1;
    }

    // Cell at r, trying the cells that share the surface just crossed first.
    int find(const Vec3& r, const Way& way, const On& on = {}) const {
        if (on.surface >= 0) {
            for (const int i: neighbors[on.surface]) {
                if (contains(cells[i], r, way, on)) { return i; }
            }
        }
        for (std::size_t i = 0; i < cells.size(); ++i) {
            if (contains(cells[i], r, way, on)) { return static_cast<int>(i); }
        }
        return -1;
    }

    // A surface that the particle lies on, besides on.surface, and whose other side it is
    // on already, so that it is not in the cell any more. -1: there is none.
    template<class Accept>
    int left_through(int index, const Vec3& r, const Way& way, const On& on, Accept&& accept) const {
        const Cell& cell = cells[index];
        int found = -1;
        for (const int s: cell.surfaces) {
            Vec3 grad;
            const double f = s == on.surface || !accept(surfaces[s]) ? INF : surfaces[s].value(r);
            if (f == INF || !surfaces[s].on_surface(r, f, grad)) { continue; }
            const On other{s, !surfaces[s].sense(r, way)};
            if (contains(cell, r, way, on, other) || (on.surface >= 0 && contains(cell, r, way, {on.surface, !on.positive}, other))) { return s; }
            if (std::fabs(dot(grad, way.u)) <= 1e-14 * norm(grad)) { continue; }// it runs along this one
            if (cell.simple) {                                                  // at an edge, several surfaces have to be crossed one by one
                for (const int token: cell.rpn) {
                    if (std::abs(token) == s + 1 && surfaces[s].sense(r, way) != (token > 0)) { found = s; }
                }
            } else {
                found = s;
            }
        }
        return found;
    }

    // Distance to the boundary of the cell and the surface there. It is 0 if the particle
    // lies on a surface and is about to leave: after a collision there, or at an edge.
    double distance(int cell, const Vec3& r, const Way& way, const On& on, int& surface) const {
        double best = INF;
        surface = -1;
        bool touching = false;
        for (const int s: cells[cell].surfaces) {
            bool here = s == on.surface;
            const bool known = here;
            const double d = surfaces[s].distance(r, way.u, here);
            touching = touching || (here && !known);
            if (d < best) {
                best = d;
                surface = s;
            }
        }
        if (touching && !contains(cells[cell], r, way, on)) {
            const int s = left_through(cell, r, way, on, [](const Surface&) { return true; });
            if (s >= 0) {
                surface = s;
                return 0;
            }
        }
        return best;
    }

    Medium medium(int cell, const Vec3& r) const {
        const Cell& c = cells[cell];
        if (c.grid < 0) { return {c.material, c.density}; }
        const VoxelGrid& grid = grids[c.grid];
        const int i = grid.index(r);
        return {grid.material[i], c.density * (grid.density.empty() ? 1.0 : grid.density[i])};
    }

private:
    std::vector<std::vector<int>> neighbors;
};

// Bin of coordinate x (in units of the spacing) among n, which include both ends.
inline int grid_bin(double x, int n) { return x >= 0 && x <= n ? std::min(static_cast<int>(x), n - 1) : -1; }

// Calls visit(flat voxel index, start, end) for the parts of the ray r + t u,
// 0 < t < length, inside a regular grid. visit returns false to stop early. A ray known
// to lie `within` the grid is covered completely, even if it runs along the outer faces.
template<bool within = false, class Visit>
void walk_grid(const Vec3& lower, const Vec3& spacing, const std::array<int, 3>& shape,
               const Vec3& r, const Vec3& u, double length, Visit&& visit) {
    double t = 0, t_end = length;
    for (int i = 0; i < 3 && !within; ++i) {
        const double lo = lower[i] - r[i], hi = lo + spacing[i] * shape[i];
        if (u[i] == 0) {
            if (lo > 0 || hi < 0) { return; }
            continue;
        }
        const double a = lo / u[i], b = hi / u[i];
        t = std::max(t, std::min(a, b));
        t_end = std::min(t_end, std::max(a, b));
    }
    if (!(t < t_end)) { return; }
    int idx[3], step[3];
    double next[3], delta[3];
    for (int i = 0; i < 3; ++i) {
        const double x = (r[i] + u[i] * t - lower[i]) / spacing[i];
        idx[i] = std::clamp(static_cast<int>(std::floor(x)), 0, shape[i] - 1);
        step[i] = u[i] > 0 ? 1 : -1;
        delta[i] = u[i] == 0 ? INF : spacing[i] / std::fabs(u[i]);
        next[i] = u[i] == 0 ? INF : (lower[i] + spacing[i] * (idx[i] + (u[i] > 0 ? 1 : 0)) - r[i]) / u[i];
    }
    // a rounding error in the entry voxel only produces an empty first step
    while (true) {
        const int axis = next[0] < next[1] ? (next[0] < next[2] ? 0 : 2) : (next[1] < next[2] ? 1 : 2);
        const double end = std::min(next[axis], t_end);
        if (end > t) {
            if (!visit((idx[0] * shape[1] + idx[1]) * shape[2] + idx[2], t, end)) { return; }
            t = end;
        }
        if (next[axis] >= t_end) { return; }
        idx[axis] += step[axis];
        next[axis] += delta[axis];
        if (idx[axis] < 0 || idx[axis] >= shape[axis]) {
            if (!within) { return; }
            idx[axis] -= step[axis];
            next[axis] = INF;
        }
    }
}

}// namespace transport
