#pragma once

/*
 * A scene of ship meshes for the minimal example.
 *
 * Loads binary STL files, places each ship around the radar, and answers
 * the radar's ray queries with a small bounding-volume tree (BVH), so a
 * ray only tests the few triangles near it instead of all of them.
 *
 * Mesh frame (as the LOTUSim models): +X model axis, +Y left, +Z up,
 * z = 0 at the waterline. Radar frame: +X right, +Y up, -Z ahead.
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <fmcw_radar/IFmcwRadarScene.hpp>

namespace example {

using fmcw_radar::Ray;
using fmcw_radar::SurfaceHit;
using fmcw_radar::TargetBound;
using fmcw_radar::Vec3;

inline double dot(const Vec3& a, const Vec3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline Vec3 cross(const Vec3& a, const Vec3& b)
{
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}

// Horizontal unit vector at `deg` clockwise from straight ahead.
inline Vec3 heading(double deg)
{
    const double r = deg * 3.14159265358979323846 / 180.0;
    return {std::sin(r), 0.0, -std::cos(r)};
}

struct Ship {
    std::string name;   // matches a table in fmcw_radar/data/rcs_tables.json
    std::string stl;    // mesh file
    double rangeM;      // from the radar, along the sea
    double bearingDeg;  // clockwise from straight ahead
    double headingDeg;  // where the model's +X axis points, clockwise from ahead
};

class MeshScene : public fmcw_radar::IFmcwRadarScene {
public:
    MeshScene(const std::vector<Ship>& ships, double radarHeightM)
    {
        for (std::size_t s = 0; s < ships.size(); ++s) {
            addShip(ships[s], static_cast<int>(s), radarHeightM);
        }
        build();
    }

    std::vector<TargetBound> targetBounds() const override { return bounds_; }

    bool traceNearest(const Ray& ray, SurfaceHit& hit) const override
    {
        double best = ray.maxRangeM;
        int bestTri = -1;
        const Vec3 inv{1.0 / ray.direction.x, 1.0 / ray.direction.y, 1.0 / ray.direction.z};

        int stack[64];
        int top = 0;
        stack[top++] = 0;
        while (top > 0) {
            const Node& node = nodes_[stack[--top]];
            if (!boxHit(node, ray.origin, inv, best)) {
                continue;
            }
            if (node.count > 0) {  // leaf: test its triangles
                for (int i = node.first; i < node.first + node.count; ++i) {
                    const double t = triangleHit(tris_[i], ray);
                    if (t > 0.0 && t < best) {
                        best = t;
                        bestTri = i;
                    }
                }
            } else {
                stack[top++] = node.left;
                stack[top++] = node.left + 1;
            }
        }
        if (bestTri < 0) {
            return false;
        }

        const Tri& tri = tris_[bestTri];
        const ShipPose& ship = poses_[tri.ship];
        Vec3 n = cross(tri.v[1] - tri.v[0], tri.v[2] - tri.v[0]);
        n = n * (1.0 / std::sqrt(dot(n, n)));
        hit.distanceM = best;
        hit.position = ray.origin + ray.direction * best;
        hit.normal = dot(n, ray.direction) > 0.0 ? -n : n;  // face the radar
        hit.objectId = tri.ship;
        hit.modelName = ship.name;
        hit.modelForward = ship.forward;
        hit.modelPosition = ship.origin;
        return true;
    }

private:
    struct Tri {
        std::array<Vec3, 3> v;
        int ship;
    };
    struct Node {
        Vec3 lo, hi;
        int left{0};   // children at left and left + 1 (inner node)
        int first{0};  // triangles [first, first + count) (leaf)
        int count{0};
    };
    struct ShipPose {
        std::string name;
        Vec3 origin;   // model origin in the radar frame
        Vec3 forward;  // model +X axis in the radar frame
    };

    void addShip(const Ship& ship, int index, double radarHeightM)
    {
        // Model axes in the radar frame.
        const Vec3 ax = heading(ship.headingDeg);         // model +X
        const Vec3 ay = heading(ship.headingDeg - 90.0);  // model +Y (left)
        const Vec3 az{0.0, 1.0, 0.0};                     // model +Z (up)
        const Vec3 origin = heading(ship.bearingDeg) * ship.rangeM + Vec3{0.0, -radarHeightM, 0.0};
        poses_.push_back({ship.name, origin, ax});

        Vec3 lo{1e30, 1e30, 1e30}, hi{-1e30, -1e30, -1e30};
        for (const auto& local : readStl(ship.stl)) {
            Tri tri{{}, index};
            for (int k = 0; k < 3; ++k) {
                const Vec3& p = local[k];
                tri.v[k] = origin + ax * p.x + ay * p.y + az * p.z;
                lo = {std::min(lo.x, tri.v[k].x), std::min(lo.y, tri.v[k].y), std::min(lo.z, tri.v[k].z)};
                hi = {std::max(hi.x, tri.v[k].x), std::max(hi.y, tri.v[k].y), std::max(hi.z, tri.v[k].z)};
            }
            tris_.push_back(tri);
        }
        const Vec3 half = (hi - lo) * 0.5;
        bounds_.push_back({lo + half, std::sqrt(dot(half, half))});
    }

    // Binary STL: 80-byte header, count, then 50 bytes per triangle.
    static std::vector<std::array<Vec3, 3>> readStl(const std::string& path)
    {
        std::ifstream in(path, std::ios::binary);
        if (!in) {
            throw std::runtime_error("Could not open mesh: " + path);
        }
        char header[80];
        std::uint32_t count = 0;
        in.read(header, 80);
        in.read(reinterpret_cast<char*>(&count), 4);

        std::vector<std::array<Vec3, 3>> tris(count);
        char record[50];
        for (auto& tri : tris) {
            in.read(record, 50);
            float f[12];
            std::memcpy(f, record, sizeof f);  // normal, then three vertices
            for (int k = 0; k < 3; ++k) {
                tri[k] = {f[3 + 3 * k], f[4 + 3 * k], f[5 + 3 * k]};
            }
        }
        if (!in) {
            throw std::runtime_error("Mesh is not a binary STL: " + path);
        }
        return tris;
    }

    // Split triangles along the longest box side until 4 or fewer per leaf.
    void build()
    {
        nodes_.reserve(2 * tris_.size());
        nodes_.push_back({});
        split(0, 0, static_cast<int>(tris_.size()));
    }

    void split(int nodeIndex, int first, int count)
    {
        Vec3 lo{1e30, 1e30, 1e30}, hi{-1e30, -1e30, -1e30};
        for (int i = first; i < first + count; ++i) {
            for (const Vec3& p : tris_[i].v) {
                lo = {std::min(lo.x, p.x), std::min(lo.y, p.y), std::min(lo.z, p.z)};
                hi = {std::max(hi.x, p.x), std::max(hi.y, p.y), std::max(hi.z, p.z)};
            }
        }
        nodes_[nodeIndex].lo = lo;
        nodes_[nodeIndex].hi = hi;
        if (count <= 4) {
            nodes_[nodeIndex].first = first;
            nodes_[nodeIndex].count = count;
            return;
        }

        const Vec3 size = hi - lo;
        const int axis = size.x > size.y ? (size.x > size.z ? 0 : 2) : (size.y > size.z ? 1 : 2);
        const auto centre = [axis](const Tri& t) {
            const Vec3 c = t.v[0] + t.v[1] + t.v[2];
            return axis == 0 ? c.x : axis == 1 ? c.y : c.z;
        };
        const int half = count / 2;
        std::nth_element(tris_.begin() + first, tris_.begin() + first + half,
                         tris_.begin() + first + count,
                         [&](const Tri& a, const Tri& b) { return centre(a) < centre(b); });

        const int left = static_cast<int>(nodes_.size());
        nodes_[nodeIndex].left = left;
        nodes_.push_back({});
        nodes_.push_back({});
        split(left, first, half);
        split(left + 1, first + half, count - half);
    }

    // Slab test: does the ray enter the box before `maxT`?
    static bool boxHit(const Node& n, const Vec3& o, const Vec3& inv, double maxT)
    {
        double t0 = 0.0, t1 = maxT;
        const double lo[3] = {n.lo.x, n.lo.y, n.lo.z}, hi[3] = {n.hi.x, n.hi.y, n.hi.z};
        const double org[3] = {o.x, o.y, o.z}, iv[3] = {inv.x, inv.y, inv.z};
        for (int a = 0; a < 3; ++a) {
            double ta = (lo[a] - org[a]) * iv[a], tb = (hi[a] - org[a]) * iv[a];
            if (ta > tb) {
                std::swap(ta, tb);
            }
            t0 = std::max(t0, ta);
            t1 = std::min(t1, tb);
            if (t0 > t1) {
                return false;
            }
        }
        return true;
    }

    // Moller-Trumbore ray-triangle test: distance, or -1 for a miss.
    static double triangleHit(const Tri& tri, const Ray& ray)
    {
        const Vec3 e1 = tri.v[1] - tri.v[0], e2 = tri.v[2] - tri.v[0];
        const Vec3 p = cross(ray.direction, e2);
        const double det = dot(e1, p);
        if (std::abs(det) < 1e-12) {
            return -1.0;
        }
        const Vec3 s = ray.origin - tri.v[0];
        const double u = dot(s, p) / det;
        if (u < 0.0 || u > 1.0) {
            return -1.0;
        }
        const Vec3 q = cross(s, e1);
        const double v = dot(ray.direction, q) / det;
        if (v < 0.0 || u + v > 1.0) {
            return -1.0;
        }
        return dot(e2, q) / det;
    }

    std::vector<Tri> tris_;
    std::vector<Node> nodes_;
    std::vector<ShipPose> poses_;
    std::vector<TargetBound> bounds_;
};

}  // namespace example
