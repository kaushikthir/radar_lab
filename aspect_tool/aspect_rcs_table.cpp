/*
 * aspect_rcs_table: sigma(psi) table for one mesh, made by the EXT-SURF
 * model, so that aspect_rcs and surf agree on average brightness.
 *
 *     aspect_rcs_table RADAR.json MESH [--scale S] [--range M]
 *                      [--height M] [--step DEG]
 *
 * For each aspect psi (0 = bow towards the radar .. 180 = stern), the
 * mesh (Gazebo frame: x forward, y left, z up, z = 0 waterline) is put
 * at --range on boresight, the radar --height above the waterline, and
 * one full rotation is scanned twice with identical rays:
 *     P_surf  with scattering_model "surf" (settings from RADAR.json)
 *     P_1     with scattering_model "aspect_rcs", a flat 1 m^2 table
 * Then sigma(psi) = sum over azimuths P_surf / sum P_1 [m^2]: the RCS
 * aspect_rcs needs to return the same total power over the rotation.
 *
 * psf, noise, clutter are switched off. The result is
 * only as good as SURF, which is NOT calibrated.
 *
 * Prints JSON: [[deg, m2], ...] for radar.json "aspect_rcs.models".
 * Built against the src library (see CMakeLists.txt), not the lab copy.
 */

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

#include <gz/common/Mesh.hh>
#include <gz/common/MeshManager.hh>
#include <gz/common/SubMesh.hh>

#include "fmcw_radar/IFmcwRadarScene.hpp"
#include "fmcw_radar/config/ConfigLoader.hpp"
#include "fmcw_radar/fmcw_radar.hpp"

using fmcw_radar::Vec3;

namespace {

constexpr double kPi = 3.14159265358979323846;

double dot(const Vec3& a, const Vec3& b)
{
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

Vec3 cross(const Vec3& a, const Vec3& b)
{
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}

Vec3 normalised(const Vec3& v)
{
    const double n = std::sqrt(dot(v, v));
    return n > 0.0 ? v * (1.0 / n) : v;
}

struct Triangle {
    Vec3 a;
    Vec3 b;
    Vec3 c;
    int target;
};


std::vector<std::array<Vec3, 3>> meshTriangles(const std::string& path, Vec3 scale)
{
    const gz::common::Mesh* mesh = gz::common::MeshManager::Instance()->Load(path);
    if (mesh == nullptr) {
        throw std::runtime_error("could not load mesh " + path);
    }
    std::vector<std::array<Vec3, 3>> t;
    for (unsigned int s = 0; s < mesh->SubMeshCount(); ++s) {
        const auto sub = mesh->SubMeshByIndex(s).lock();
        if (!sub || sub->SubMeshPrimitiveType() != gz::common::SubMesh::TRIANGLES) {
            continue;
        }
        for (unsigned int i = 0; i + 2 < sub->IndexCount(); i += 3) {
            std::array<Vec3, 3> tri;
            for (int k = 0; k < 3; ++k) {
                const auto v = sub->Vertex(static_cast<unsigned int>(sub->Index(i + k)));
                tri[k] = {v.X() * scale.x, v.Y() * scale.y, v.Z() * scale.z};
            }
            t.push_back(tri);
        }
    }
    return t;
}

class BenchScene final : public fmcw_radar::IFmcwRadarScene {
public:
    explicit BenchScene(std::vector<Triangle> triangles)
        : triangles_(std::move(triangles))
    {
        // Bounding sphere per target (box centre, farthest vertex).
        int targets = 0;
        for (const Triangle& t : triangles_) {
            targets = std::max(targets, t.target + 1);
        }
        std::vector<Vec3> lo(targets, Vec3{1e300, 1e300, 1e300});
        std::vector<Vec3> hi(targets, Vec3{-1e300, -1e300, -1e300});
        for (const Triangle& t : triangles_) {
            for (const Vec3& v : {t.a, t.b, t.c}) {
                Vec3& l = lo[t.target];
                Vec3& h = hi[t.target];
                l = {std::min(l.x, v.x), std::min(l.y, v.y), std::min(l.z, v.z)};
                h = {std::max(h.x, v.x), std::max(h.y, v.y), std::max(h.z, v.z)};
            }
        }
        bounds_.resize(targets);
        for (int i = 0; i < targets; ++i) {
            bounds_[i].centre = (lo[i] + hi[i]) * 0.5;
        }
        for (const Triangle& t : triangles_) {
            for (const Vec3& v : {t.a, t.b, t.c}) {
                const Vec3 d = v - bounds_[t.target].centre;
                bounds_[t.target].radiusM =
                    std::max(bounds_[t.target].radiusM, std::sqrt(dot(d, d)));
            }
        }

        if (!triangles_.empty()) {
            order_.resize(triangles_.size());
            std::iota(order_.begin(), order_.end(), 0);
            build(0, order_.size());
        }
    }

    bool traceNearest(const fmcw_radar::Ray& ray, fmcw_radar::SurfaceHit& hit) const override
    {
        if (nodes_.empty()) {
            return false;
        }
        double best = ray.maxRangeM;
        int bestTriangle = -1;
        const Vec3 inverse{1.0 / ray.direction.x, 1.0 / ray.direction.y, 1.0 / ray.direction.z};
        int stack[128];
        int top = 0;
        stack[top++] = 0;
        while (top > 0) {
            const Node& node = nodes_[stack[--top]];
            if (!slab(node, ray.origin, inverse, best)) {
                continue;
            }
            if (node.count > 0) {
                for (std::size_t i = node.first; i < node.first + node.count; ++i) {
                    const double t = intersect(triangles_[order_[i]], ray);
                    if (t > 1e-6 && t < best) {
                        best = t;
                        bestTriangle = static_cast<int>(order_[i]);
                    }
                }
            } else {
                stack[top++] = node.left;
                stack[top++] = node.left + 1;
            }
        }
        if (bestTriangle < 0) {
            return false;
        }
        const Triangle& tri = triangles_[bestTriangle];
        hit = {};
        hit.distanceM = best;
        hit.position = ray.origin + ray.direction * best;
        Vec3 normal = normalised(cross(tri.b - tri.a, tri.c - tri.a));
        if (dot(normal, ray.direction) > 0.0) {
            normal = -normal;
        }
        hit.normal = normal;
        hit.modelId = tri.target;
        hit.objectId = tri.target;
        hit.modelForward = forward;
        hit.modelPosition = position;
        return true;
    }

    std::vector<fmcw_radar::TargetBound> targetBounds() const override
    {
        return bounds_;
    }

    std::vector<fmcw_radar::RayTraceResult> traceNearestBatch(
        const std::vector<fmcw_radar::Ray>& rays) const override
    {
        std::vector<fmcw_radar::RayTraceResult> results(rays.size());
        const unsigned threads = std::max(1u, std::thread::hardware_concurrency());
        std::atomic<std::size_t> next{0};
        std::vector<std::thread> pool;
        for (unsigned w = 0; w < threads; ++w) {
            pool.emplace_back([&] {
                for (std::size_t i; (i = next.fetch_add(1024)) < rays.size();) {
                    const std::size_t end = std::min(rays.size(), i + 1024);
                    for (; i < end; ++i) {
                        results[i].hit = traceNearest(rays[i], results[i].surfaceHit);
                    }
                }
            });
        }
        for (auto& t : pool) {
            t.join();
        }
        return results;
    }

    // Same for every hit: the target's bow and origin (radar frame).
    Vec3 forward;
    Vec3 position;

private:
    struct Node {
        Vec3 lo;
        Vec3 hi;
        int left{-1};
        std::size_t first{0};
        std::size_t count{0};
    };

    static double intersect(const Triangle& tri, const fmcw_radar::Ray& ray)
    {
        const Vec3 e1 = tri.b - tri.a;
        const Vec3 e2 = tri.c - tri.a;
        const Vec3 p = cross(ray.direction, e2);
        const double det = dot(e1, p);
        if (std::abs(det) < 1e-12) {
            return -1.0;
        }
        const double inv = 1.0 / det;
        const Vec3 s = ray.origin - tri.a;
        const double u = dot(s, p) * inv;
        if (u < 0.0 || u > 1.0) {
            return -1.0;
        }
        const Vec3 q = cross(s, e1);
        const double v = dot(ray.direction, q) * inv;
        if (v < 0.0 || u + v > 1.0) {
            return -1.0;
        }
        return dot(e2, q) * inv;
    }

    static bool slab(const Node& n, const Vec3& o, const Vec3& inv, double maxT)
    {
        double t0 = 0.0, t1 = maxT;
        const double lo[3] = {n.lo.x, n.lo.y, n.lo.z}, hi[3] = {n.hi.x, n.hi.y, n.hi.z};
        const double oo[3] = {o.x, o.y, o.z}, ii[3] = {inv.x, inv.y, inv.z};
        for (int k = 0; k < 3; ++k) {
            double a = (lo[k] - oo[k]) * ii[k], b = (hi[k] - oo[k]) * ii[k];
            if (a > b) {
                std::swap(a, b);
            }
            t0 = std::max(t0, a);
            t1 = std::min(t1, b);
            if (t0 > t1) {
                return false;
            }
        }
        return true;
    }

    int build(std::size_t first, std::size_t count)
    {
        const int index = static_cast<int>(nodes_.size());
        nodes_.push_back({});
        Vec3 lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
        for (std::size_t i = first; i < first + count; ++i) {
            const Triangle& t = triangles_[order_[i]];
            for (const Vec3& v : {t.a, t.b, t.c}) {
                lo = {std::min(lo.x, v.x), std::min(lo.y, v.y), std::min(lo.z, v.z)};
                hi = {std::max(hi.x, v.x), std::max(hi.y, v.y), std::max(hi.z, v.z)};
            }
        }
        nodes_[index].lo = lo;
        nodes_[index].hi = hi;
        if (count <= 4) {
            nodes_[index].first = first;
            nodes_[index].count = count;
            return index;
        }
        const Vec3 extent = hi - lo;
        const int axis = extent.x > extent.y ? (extent.x > extent.z ? 0 : 2)
                                             : (extent.y > extent.z ? 1 : 2);
        const std::size_t middle = first + count / 2;
        std::nth_element(
            order_.begin() + first, order_.begin() + middle, order_.begin() + first + count,
            [&](std::size_t a, std::size_t b) {
                const Triangle& ta = triangles_[a];
                const Triangle& tb = triangles_[b];
                const double ca = axis == 0 ? ta.a.x + ta.b.x + ta.c.x
                                 : axis == 1 ? ta.a.y + ta.b.y + ta.c.y
                                             : ta.a.z + ta.b.z + ta.c.z;
                const double cb = axis == 0 ? tb.a.x + tb.b.x + tb.c.x
                                 : axis == 1 ? tb.a.y + tb.b.y + tb.c.y
                                             : tb.a.z + tb.b.z + tb.c.z;
                return ca < cb;
            });
        // Children are stored next to each other: left, left + 1.
        const int left = static_cast<int>(nodes_.size());
        nodes_.push_back({});
        nodes_.push_back({});
        nodes_[index].left = left;
        buildInto(left, first, middle - first);
        buildInto(left + 1, middle, first + count - middle);
        return index;
    }

    void buildInto(int slot, std::size_t first, std::size_t count)
    {
        const int built = build(first, count);
        nodes_[slot] = nodes_[built];
        // The copy keeps the subtree; the original slot at 'built' is
        // left unused (small waste, simpler code).
    }

    std::vector<Triangle> triangles_;
    std::vector<fmcw_radar::TargetBound> bounds_;
    std::vector<std::size_t> order_;
    std::vector<Node> nodes_;
};

double rotationPower(const fmcw_radar::FmcwRadarConfig& config, const BenchScene& scene)
{
    const fmcw_radar::FmcwRadar radar(config);
    const fmcw_radar::RadarFrame frame = radar.scan(scene, fmcw_radar::RadarPose{}, 0.0);
    double total = 0.0;
    for (const auto& profile : frame.profiles) {
        total += std::accumulate(profile.bins.begin(), profile.bins.end(), 0.0);
    }
    return total;
}

}  // namespace

int main(int argc, char** argv)
{
    if (argc < 3) {
        std::fprintf(stderr, "usage: %s RADAR.json MESH [--scale S] [--range M] "
                             "[--height M] [--step DEG]\n", argv[0]);
        return 2;
    }

    double scale = 1.0, range = 300.0, height = 2.0, step = 5.0;
    for (int i = 3; i + 1 < argc; i += 2) {
        const std::string key = argv[i];
        const double value = std::atof(argv[i + 1]);
        if (key == "--scale") scale = value;
        else if (key == "--range") range = value;
        else if (key == "--height") height = value;
        else if (key == "--step") step = value;
        else { std::fprintf(stderr, "unknown option %s\n", key.c_str()); return 2; }
    }

    try {
        fmcw_radar::FmcwRadarConfig surf = fmcw_radar::loadRadarConfig(argv[1]);
        surf.scatteringModel = "surf";
        surf.measurement = {};
        surf.noise.model = "none";
        surf.clutter.model = "none";

        fmcw_radar::FmcwRadarConfig unit = surf;
        unit.scatteringModel = "aspect_rcs";
        unit.aspectRcs.defaultTable = {{0.0, 1.0}, {180.0, 1.0}};
        unit.aspectRcs.models.clear();

        const auto local = meshTriangles(argv[2], {scale, scale, scale});

        std::printf("[");
        for (double psiDeg = 0.0; psiDeg <= 180.0 + 1e-9; psiDeg += step) {
            const double psi = psiDeg * kPi / 180.0;
            // Radar frame: +X right, +Y up, -Z forward. Bow at aspect psi
            // points back towards the radar (+Z) turned by psi.
            const Vec3 bow{std::sin(psi), 0.0, std::cos(psi)};
            const Vec3 up{0.0, 1.0, 0.0};
            const Vec3 left = cross(up, bow);
            const Vec3 origin{0.0, -height, -range};

            std::vector<Triangle> triangles;
            triangles.reserve(local.size());
            for (const auto& tri : local) {
                Vec3 v[3];
                for (int k = 0; k < 3; ++k) {
                    v[k] = origin + bow * tri[k].x + left * tri[k].y + up * tri[k].z;
                }
                triangles.push_back({v[0], v[1], v[2], 0});
            }

            BenchScene scene(std::move(triangles));
            scene.forward = bow;
            scene.position = origin;

            const double sigma = rotationPower(surf, scene) / rotationPower(unit, scene);
            std::printf("%s[%g, %.4g]", psiDeg > 0.0 ? ", " : "", psiDeg, sigma);
            std::fflush(stdout);
        }
        std::printf("]\n");
    } catch (const std::exception& error) {
        std::fprintf(stderr, "error: %s\n", error.what());
        return 1;
    }
    return 0;
}
