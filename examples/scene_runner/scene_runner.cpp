/*
 * scene_runner: run the fmcw_radar library against a static scene of
 * meshes and simple shapes, without Gazebo, and save what it measures.
 *
 *     scene_runner SCENE.json OUTPUT_DIR
 *
 * Scene (JSON, comments allowed):
 *
 *   {
 *     "config": "path/to/radar.json",          // relative to the scene file
 *     "radar_height_m": 2.0,                  // above the sea (z = 0)
 *     "rotations": 1,
 *     "targets": [
 *       { "mesh": "path/to/model.dae", "scale": [1, 1, 1],
 *         "range_m": 100, "bearing_deg": 0, "heading_deg": 90, "z_m": 0 },
 *       { "box": [8, 3, 3.5], ... },             // length, width, height
 *       { "cylinder": [radius, height], ... },
 *       { "trihedral": edge_m, ... }              // corner reflector
 *     ]
 *   }
 *
 * Geometry: the radar sits at height h above a flat sea at z = 0.
 * Targets are placed by range and bearing (clockwise from the radar
 * bow) from the point on the sea below the radar; heading is the
 * target's bow direction, clockwise from the radar bow. Mesh frames
 * follow Gazebo: x forward, y left, z up, z = 0 at the waterline.
 * The sea itself is not a target (as in LOTUSim).
 *
 * Output: power_<k>.npy (float32 W, azimuths x bins), counts_<k>.npy
 * (uint8, the radar's 8-bit mapping) per rotation, and meta.json.
 */

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <memory>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

#include <gz/common/Mesh.hh>
#include <gz/common/MeshManager.hh>
#include <gz/common/SubMesh.hh>
#include <nlohmann/json.hpp>

#include "fmcw_radar/IFmcwRadarScene.hpp"
#include "fmcw_radar/config/ConfigLoader.hpp"
#include "fmcw_radar/fmcw_radar.hpp"
#include "fmcw_radar/output/IntensityMapping.hpp"

namespace fs = std::filesystem;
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

// ------------------------------------------------------------
// Shapes, in the target frame (x forward, y left, z up)
// ------------------------------------------------------------

void addQuad(std::vector<std::array<Vec3, 3>>& out, Vec3 p, Vec3 q, Vec3 r, Vec3 s)
{
    out.push_back({p, q, r});
    out.push_back({p, r, s});
}

std::vector<std::array<Vec3, 3>> boxTriangles(double l, double w, double h)
{
    const double x0 = -l / 2, x1 = l / 2, y0 = -w / 2, y1 = w / 2, z0 = 0, z1 = h;
    std::vector<std::array<Vec3, 3>> t;
    addQuad(t, {x0, y0, z0}, {x1, y0, z0}, {x1, y1, z0}, {x0, y1, z0});
    addQuad(t, {x0, y0, z1}, {x1, y0, z1}, {x1, y1, z1}, {x0, y1, z1});
    addQuad(t, {x0, y0, z0}, {x1, y0, z0}, {x1, y0, z1}, {x0, y0, z1});
    addQuad(t, {x0, y1, z0}, {x1, y1, z0}, {x1, y1, z1}, {x0, y1, z1});
    addQuad(t, {x0, y0, z0}, {x0, y1, z0}, {x0, y1, z1}, {x0, y0, z1});
    addQuad(t, {x1, y0, z0}, {x1, y1, z0}, {x1, y1, z1}, {x1, y0, z1});
    return t;
}

std::vector<std::array<Vec3, 3>> cylinderTriangles(double radius, double height)
{
    constexpr int segments = 72;
    std::vector<std::array<Vec3, 3>> t;
    for (int i = 0; i < segments; ++i) {
        const double a0 = 2 * kPi * i / segments, a1 = 2 * kPi * (i + 1) / segments;
        const Vec3 p0{radius * std::cos(a0), radius * std::sin(a0), 0};
        const Vec3 p1{radius * std::cos(a1), radius * std::sin(a1), 0};
        const Vec3 q0{p0.x, p0.y, height};
        const Vec3 q1{p1.x, p1.y, height};
        addQuad(t, p0, p1, q1, q0);
        t.push_back({Vec3{0, 0, height}, q0, q1});
    }
    return t;
}

// Three square plates meeting at the origin, opening towards -x
// (rotate with heading 180 to face a radar ahead of the target).
std::vector<std::array<Vec3, 3>> trihedralTriangles(double edge)
{
    std::vector<std::array<Vec3, 3>> t;
    const double e = edge;
    addQuad(t, {0, 0, 0}, {-e, 0, 0}, {-e, e, 0}, {0, e, 0});      // floor
    addQuad(t, {0, 0, 0}, {-e, 0, 0}, {-e, 0, e}, {0, 0, e});      // wall y = 0
    addQuad(t, {0, 0, 0}, {0, e, 0}, {0, e, e}, {0, 0, e});        // back x = 0
    for (auto& tri : t) {
        for (auto& v : tri) {
            v.y -= e / 2;  // centre across
        }
    }
    return t;
}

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

// ------------------------------------------------------------
// Scene in the radar frame (+X right, +Y up, -Z forward)
// ------------------------------------------------------------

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
        if (static_cast<std::size_t>(tri.target) < targets_.size()) {
            const TargetInfo& info = targets_[tri.target];
            hit.objectName = info.name;
            hit.modelName = info.name;
            hit.modelForward = info.forward;
            hit.modelPosition = info.origin;
            hit.velocity = info.velocity;
        }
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

    // Per target (index = Triangle::target), radar frame.
    struct TargetInfo {
        std::string name;
        Vec3 forward;   // unit bow direction
        Vec3 origin;    // model origin (waterline centre)
        Vec3 velocity;  // relative to the radar [m/s]
    };

    void setTargets(std::vector<TargetInfo> targets)
    {
        targets_ = std::move(targets);
    }

private:
    std::vector<TargetInfo> targets_;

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

// ------------------------------------------------------------
// Output
// ------------------------------------------------------------

template <typename T>
void writeNpy(const fs::path& path, const std::vector<T>& data, std::size_t rows,
              std::size_t cols, const char* descr)
{
    std::ostringstream header;
    header << "{'descr': '" << descr << "', 'fortran_order': False, 'shape': (" << rows
           << ", " << cols << "), }";
    std::string h = header.str();
    const std::size_t total = 10 + h.size() + 1;
    h.append((64 - total % 64) % 64, ' ');
    h.push_back('\n');
    std::ofstream out(path, std::ios::binary);
    out.write("\x93NUMPY\x01\x00", 8);
    const std::uint16_t length = static_cast<std::uint16_t>(h.size());
    out.write(reinterpret_cast<const char*>(&length), 2);
    out.write(h.data(), static_cast<std::streamsize>(h.size()));
    out.write(reinterpret_cast<const char*>(data.data()),
              static_cast<std::streamsize>(data.size() * sizeof(T)));
}

}  // namespace

// main: scene.json + radar.json in, radar images out.
//   1. read the command line
//   2. read the scene file and load the radar config into the library
//   3. build the world: load each target and move it into place
//   4. save the placed geometry (for checking / drawing)
//   5. run the radar: one library scan() per rotation, save the images
//   6. save a summary (meta.json)
// All radar physics happens inside radar.scan() in step 5; the rest is setup and saving.
int main(int argc, char** argv)
{
    // ---- 1. Command line: scene_runner SCENE.json OUTPUT_DIR ----
    if (argc != 3) {
        std::cerr << "usage: scene_runner SCENE.json OUTPUT_DIR\n";
        return 2;
    }
    try {
        const fs::path scenePath = fs::absolute(argv[1]);
        const fs::path outDir = argv[2];
        fs::create_directories(outDir);

        // ---- 2. Read the scene file and load the radar ----
        // resolve(): paths in scene.json may be relative to the scene file.
        std::ifstream sceneStream(scenePath);
        const nlohmann::json scene = nlohmann::json::parse(sceneStream, nullptr, true, true);
        const auto resolve = [&](const std::string& p) {
            const fs::path path(p);
            return path.is_absolute() ? path : (scenePath.parent_path() / path);
        };

        // The radar config (MAS10 or HALO20 values) goes into the library here.
        // This is the only place that decides which radar we are simulating.
        const fs::path configPath = resolve(scene.at("config").get<std::string>());
        fmcw_radar::FmcwRadarConfig config = fmcw_radar::loadRadarConfig(configPath.string());
        const fmcw_radar::FmcwRadar radar(config);
        const auto& loaded = radar.config();

        const double height = scene.value("radar_height_m", 2.0);
        const int rotations = scene.value("rotations", 1);

        std::vector<Triangle> triangles;
        std::vector<BenchScene::TargetInfo> targetInfo;
        nlohmann::json targetsMeta = nlohmann::json::array();
        int targetIndex = 0;

        // ---- 3. Build the world, one target at a time ----
        // For each target: (a) get its triangles in its own frame, (b) work out
        // where it sits and which way it faces, (c) move every triangle into the
        // radar's frame, (d) remember its name/direction for aspect_rcs.
        for (const auto& target : scene.at("targets")) {
            // (a) Triangles in the target's own frame: a mesh file (loaded with
            //     gz-common, the same loader as Gazebo) or a simple test shape.
            std::vector<std::array<Vec3, 3>> local;
            std::string kind;
            if (target.contains("mesh")) {
                const auto s = target.value("scale", std::vector<double>{1, 1, 1});
                local = meshTriangles(resolve(target.at("mesh").get<std::string>()).string(),
                                      {s[0], s[1], s[2]});
                kind = "mesh";
            } else if (target.contains("box")) {
                const auto b = target.at("box").get<std::vector<double>>();
                local = boxTriangles(b[0], b[1], b[2]);
                kind = "box";
            } else if (target.contains("cylinder")) {
                const auto c = target.at("cylinder").get<std::vector<double>>();
                local = cylinderTriangles(c[0], c[1]);
                kind = "cylinder";
            } else if (target.contains("trihedral")) {
                local = trihedralTriangles(target.at("trihedral").get<double>());
                kind = "trihedral";
            } else {
                throw std::runtime_error("target needs mesh, box, cylinder or trihedral");
            }

            // (b) Where the target sits (range, bearing from the radar) and which
            //     way its +X axis points (heading). Its waterline is at sea level.
            const double range = target.at("range_m").get<double>();
            const double bearing = target.value("bearing_deg", 0.0) * kPi / 180.0;
            const double heading = target.value("heading_deg", 0.0) * kPi / 180.0;
            const double zOffset = target.value("z_m", 0.0);

            // Radar frame: right +X, up +Y, forward -Z; sea at Y = -h.
            const Vec3 centre{range * std::sin(bearing), -height + zOffset,
                              -range * std::cos(bearing)};
            const Vec3 forward{std::sin(heading), 0.0, -std::cos(heading)};
            const Vec3 left{-std::cos(heading), 0.0, -std::sin(heading)};
            const Vec3 up{0.0, 1.0, 0.0};

            // (c) Move every triangle into place, tagged with this target's number.
            for (const auto& tri : local) {
                Triangle t;
                Vec3* corners[3] = {&t.a, &t.b, &t.c};
                for (int k = 0; k < 3; ++k) {
                    *corners[k] = centre + forward * tri[k].x + left * tri[k].y + up * tri[k].z;
                }
                t.target = targetIndex;
                triangles.push_back(t);
            }

            // (d) Remember the target: name (aspect_rcs looks up its RCS table by
            //     this), forward direction (gives the viewing angle), centre, and
            //     optional "speed_mps" along the bow (Doppler; the radar is still).
            targetInfo.push_back(
                {target.value("name", kind + "_" + std::to_string(targetIndex)),
                 forward,
                 centre,
                 forward * target.value("speed_mps", 0.0)});

            nlohmann::json meta = target;
            meta["kind"] = kind;
            meta["triangles"] = local.size();
            targetsMeta.push_back(meta);
            ++targetIndex;
        }

        // ---- 4. Save the placed geometry (triangles.npy) ----
        // One row per triangle: corners a b c (radar frame) and the target index.
        // Used to draw or check the scene, e.g. that a mesh loaded the right way up.
        {
            std::vector<float> geometry;
            geometry.reserve(triangles.size() * 10);
            for (const Triangle& t : triangles) {
                for (const Vec3& v : {t.a, t.b, t.c}) {
                    geometry.push_back(static_cast<float>(v.x));
                    geometry.push_back(static_cast<float>(v.y));
                    geometry.push_back(static_cast<float>(v.z));
                }
                geometry.push_back(static_cast<float>(t.target));
            }
            writeNpy(outDir / "triangles.npy", geometry, triangles.size(), 10, "<f4");
        }

        // ---- 5. Run the radar ----
        // BenchScene stands in for Gazebo: the library asks it "where does this
        // ray hit?" and it answers from the triangles built above.
        BenchScene benchScene(std::move(triangles));
        benchScene.setTargets(std::move(targetInfo));
        const fmcw_radar::IntensityMapping mapping(loaded.intensityMapping);

        fmcw_radar::SeaGeometry sea;
        sea.radarHeightM = height;

        nlohmann::json timing = nlohmann::json::array();
        std::size_t bins = 0;

        // One loop pass = one full turn of the antenna.
        for (int k = 0; k < rotations; ++k) {
            // THE radar calculation: the library picks rays, traces them through
            // BenchScene, applies RCS, antenna gain, the range equation, range
            // cells, range blur and (if on) noise. Returns one profile per azimuth.
            const double start = k / loaded.rotationRateHz;
            const auto t0 = std::chrono::steady_clock::now();
            const fmcw_radar::RadarFrame frame =
                radar.scan(benchScene, fmcw_radar::RadarPose{}, start, sea);
            const double ms = std::chrono::duration<double, std::milli>(
                                  std::chrono::steady_clock::now() - t0).count();

            // Save this rotation: power_NNN.npy = echo power in watts,
            // counts_NNN.npy = the radar's 8-bit image (azimuths x range cells).
            bins = frame.profiles.front().bins.size();
            std::vector<float> power;
            std::vector<std::uint8_t> counts;
            power.reserve(frame.profiles.size() * bins);
            counts.reserve(frame.profiles.size() * bins);
            for (const auto& profile : frame.profiles) {
                std::vector<std::uint8_t> c;
                mapping.toCounts(profile.bins, c);
                for (std::size_t b = 0; b < bins; ++b) {
                    power.push_back(static_cast<float>(profile.bins[b]));
                    counts.push_back(c[b]);
                }
            }
            char name[64];
            std::snprintf(name, sizeof name, "power_%03d.npy", k);
            writeNpy(outDir / name, power, frame.profiles.size(), bins, "<f4");
            std::snprintf(name, sizeof name, "counts_%03d.npy", k);
            writeNpy(outDir / name, counts, frame.profiles.size(), bins, "|u1");

            timing.push_back({{"wall_ms", ms},
                              {"rays", frame.timing.rayCount},
                              {"hits", frame.timing.hitCount},
                              {"intersect_ms", frame.timing.intersectionMs}});
            std::cout << "rotation " << k << ": " << frame.timing.rayCount << " rays, "
                      << frame.timing.hitCount << " hits, " << ms << " ms\n";
        }

        // ---- 6. Save a summary (meta.json): which config/scene, key settings,
        //         targets and timings, so the Python scripts can read the output.
        nlohmann::json meta;
        meta["scene"] = scenePath.string();
        meta["config"] = configPath.string();
        meta["config_name"] = loaded.name;
        meta["antenna"] = loaded.antennaModel;
        meta["psf"] = loaded.measurement.psf;
        meta["samples"] = {loaded.horizontalSamples, loaded.verticalSamples};
        meta["sampling_mode"] = loaded.samplingMode;
        meta["scattering"] = loaded.scatteringModel;
        meta["spans_deg"] = {loaded.horizontalSampleSpanDeg, loaded.verticalSampleSpanDeg};
        meta["azimuths"] = loaded.azimuthCount;
        meta["bins"] = bins;
        meta["bin_m"] = loaded.rangeBinSizeM;
        meta["db_offset"] = loaded.intensityMapping.dbOffset;
        meta["db_per_count"] = loaded.intensityMapping.dbPerCount;
        meta["radar_height_m"] = height;
        meta["targets"] = targetsMeta;
        meta["timing"] = timing;
        std::ofstream(outDir / "meta.json") << meta.dump(2);
    } catch (const std::exception& e) {
        // Anything that went wrong (bad config, missing mesh, ...) ends up here.
        std::cerr << "scene_runner: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
