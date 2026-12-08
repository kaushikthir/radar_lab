#pragma once

/*
 * A stand-in 3D engine: ships on a flat sea, and a raycast ("what does
 * this line hit first?"). The meshes and the ray tracing are Intel Embree's
 * (sudo apt install libembree-dev). No radar code: in your own setup,
 * your engine (Gazebo, Unity, ...) takes its place.
 *
 * World frame: +x right, +y up, -z ahead, in metres; the sea is y = 0.
 * Ship meshes (STL): +x towards the bow, +y left, +z up, z = 0 at the waterline.
 */

#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include <embree4/rtcore.h>

#include <fmcw_radar/FmcwRadarPrimitives.hpp>

namespace example {

using fmcw_radar::Vec3;

struct Ship {
    std::string name;  // e.g. "commando"
    Vec3 position;     // where it sits, on the sea
    Vec3 forward;      // where its bow points (unit, level)
    Vec3 centre;       // bounding sphere: centre
    double radiusM;    //                  and radius
};

struct RaycastHit {
    int shipIndex;  // into ships()
    double distanceM;
};

class World {
public:
    World()
    {
        device_ = rtcNewDevice(nullptr);
        if (device_ == nullptr) {
            throw std::runtime_error("Could not start Embree");
        }
        scene_ = rtcNewScene(device_);
    }

    ~World()
    {
        rtcReleaseScene(scene_);
        rtcReleaseDevice(device_);
    }

    World(const World&) = delete;             // owns the Embree scene
    World& operator=(const World&) = delete;

    // Load a ship from a binary STL and put it on the sea at (xM right, yM ahead),
    // its bow pointing headingDeg clockwise from ahead.
    void addShip(const std::string& name, const std::string& stlPath, double xM, double yM, double headingDeg)
    {
        // 1. Where the ship sits, and its axes as world directions.
        const Vec3 position{xM, 0.0, -yM};
        const Vec3 forward = directionOnSea(headingDeg);      // bow (mesh +x)
        const Vec3 left = directionOnSea(headingDeg - 90.0);  // left side (mesh +y)
        const Vec3 up{0.0, 1.0, 0.0};                         // up (mesh +z)

        // 2. Read the mesh and move every corner from the ship's frame into the world.
        std::vector<Vec3> placed;  // 3 corners per triangle
        for (const Triangle& triangle : readStl(stlPath)) {
            for (const Vec3& p : triangle) {
                placed.push_back(position + forward * p.x + left * p.y + up * p.z);
            }
        }

        // 3. Hand the triangles to Embree, as this ship's geometry in the world scene.
        RTCGeometry geometry = rtcNewGeometry(device_, RTC_GEOMETRY_TYPE_TRIANGLE);
        auto* corners = static_cast<float*>(rtcSetNewGeometryBuffer(
            geometry, RTC_BUFFER_TYPE_VERTEX, 0, RTC_FORMAT_FLOAT3, 3 * sizeof(float), placed.size()));
        auto* order = static_cast<unsigned*>(rtcSetNewGeometryBuffer(
            geometry, RTC_BUFFER_TYPE_INDEX, 0, RTC_FORMAT_UINT3, 3 * sizeof(unsigned), placed.size() / 3));
        for (std::size_t c = 0; c < placed.size(); ++c) {
            corners[3 * c + 0] = static_cast<float>(placed[c].x);
            corners[3 * c + 1] = static_cast<float>(placed[c].y);
            corners[3 * c + 2] = static_cast<float>(placed[c].z);
            order[c] = static_cast<unsigned>(c);  // triangle i = corners 3i, 3i+1, 3i+2
        }
        rtcCommitGeometry(geometry);
        rtcAttachGeometryByID(scene_, geometry, static_cast<unsigned>(ships_.size()));  // id = ship index
        rtcReleaseGeometry(geometry);  // the scene keeps it
        rtcCommitScene(scene_);

        // 4. What the world knows about the ship besides its triangles.
        Vec3 low{1e30, 1e30, 1e30}, high{-1e30, -1e30, -1e30};  // box around it
        for (const Vec3& p : placed) {
            low = {std::min(low.x, p.x), std::min(low.y, p.y), std::min(low.z, p.z)};
            high = {std::max(high.x, p.x), std::max(high.y, p.y), std::max(high.z, p.z)};
        }
        const Vec3 half = (high - low) * 0.5;
        ships_.push_back({name, position, forward, low + half, std::hypot(half.x, half.y, half.z)});
    }

    const std::vector<Ship>& ships() const { return ships_; }

    // First ship on the line from origin along direction (unit), within maxRangeM.
    std::optional<RaycastHit> raycast(const Vec3& origin, const Vec3& direction, double maxRangeM) const
    {
        RTCRayHit query{};
        query.ray.org_x = float(origin.x);
        query.ray.org_y = float(origin.y);
        query.ray.org_z = float(origin.z);
        query.ray.dir_x = float(direction.x);
        query.ray.dir_y = float(direction.y);
        query.ray.dir_z = float(direction.z);
        query.ray.tnear = 0.0f;
        query.ray.tfar = float(maxRangeM);
        query.ray.mask = 0xFFFFFFFFu;
        query.hit.geomID = RTC_INVALID_GEOMETRY_ID;

        rtcIntersect1(scene_, &query);

        if (query.hit.geomID == RTC_INVALID_GEOMETRY_ID) {
            return std::nullopt;  // hit nothing
        }
        return RaycastHit{static_cast<int>(query.hit.geomID), query.ray.tfar};  // which ship, how far
    }

private:
    using Triangle = std::array<Vec3, 3>;

    // 1 m arrow, flat on the sea, pointing headingDeg clockwise from ahead.
    static Vec3 directionOnSea(double headingDeg)
    {
        const double r = headingDeg * 3.14159265358979323846 / 180.0;
        return {std::sin(r), 0.0, -std::cos(r)};
    }

    // Binary STL: 80-byte header, triangle count, then 50 bytes per triangle.
    static std::vector<Triangle> readStl(const std::string& path)
    {
        std::ifstream in(path, std::ios::binary);
        if (!in) {
            throw std::runtime_error("Could not open mesh: " + path);
        }
        char header[80];
        std::uint32_t count = 0;
        in.read(header, 80);
        in.read(reinterpret_cast<char*>(&count), 4);

        std::vector<Triangle> triangles(count);
        char record[50];
        for (Triangle& corners : triangles) {
            in.read(record, 50);
            float f[12];
            std::memcpy(f, record, sizeof f);  // normal, then three corners
            for (int k = 0; k < 3; ++k) {
                corners[k] = {f[3 + 3 * k], f[4 + 3 * k], f[5 + 3 * k]};
            }
        }
        if (!in) {
            throw std::runtime_error("Mesh is not a binary STL: " + path);
        }
        return triangles;
    }

    RTCDevice device_;
    RTCScene scene_;
    std::vector<Ship> ships_;
};

}  // namespace example
