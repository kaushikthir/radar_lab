#pragma once

#include <cstddef>
#include <cstdint>
#include <optional>
#include <vector>
#include <string>

namespace fmcw_radar {

struct Vec3 {
    double x{0.0};
    double y{0.0};
    double z{0.0};

    Vec3 operator+(const Vec3& other) const
    {
        return {x + other.x, y + other.y, z + other.z};
    }

    Vec3 operator-(const Vec3& other) const
    {
        return {x - other.x, y - other.y, z - other.z};
    }

    Vec3 operator*(double scalar) const
    {
        return {x * scalar, y * scalar, z * scalar};
    }

    Vec3 operator-() const
    {
        return {-x, -y, -z};
    }
};

struct Ray {
    Vec3 origin;
    Vec3 direction;
    double maxRangeM{0.0};
};

// What one ray hit. Everything the radar reads; world frame.
struct SurfaceHit {
    double distanceM{0.0};

    // One id per vessel; required with aspect RCS (scan throws if < 0).
    std::int64_t objectId{-1};

    // RCS table lookup: instance name first, then asset name.
    std::string objectName;
    std::string modelName;

    // Vessel bow (unit); unset = table mean RCS.
    std::optional<Vec3> modelForward;

    // Vessel origin [m]: one aspect per vessel; unset = aspect along the ray.
    std::optional<Vec3> modelPosition;
};
/*
 * Result for one ray in a batched scene query.
 */
struct RayTraceResult {
    bool hit{false};
    SurfaceHit surfaceHit;
};

/*
 * The radar's placement in the world frame, the scene's frame:
 * +x east, +y up, -z north [m]. The only place the radar's position is given.
 */
struct RadarPose {
    Vec3 position;

    double yawRad{0.0};    // bow bearing, clockwise from north (-z)
    double pitchRad{0.0};  // beam tilt, + up
};

// One ray's angle off the beam centre, plus what the radar equation needs.
struct RayDirection {
    double azimuthOffsetRad{0.0};    // left/right of the spoke centre [rad]
    double elevationOffsetRad{0.0};  // up/down of the beam centre [rad]
    double weight{1.0};              // ray's share of the beam; all rays sum to 1
    double solidAngleSr{0.0};        // patch of beam this ray covers [sr]: d_az * d_el * cos(el)
};

/*
 * One spoke's output: the echo power along one beam direction.
 */
struct AzimuthProfile {
    std::size_t azimuthIndex{0};    // k in [0, azimuth_count): which spoke of the rotation
    double timestampSeconds{0.0};   // simulated time this spoke was scanned [s]
    double azimuthRad{0.0};         // beam azimuth, pose yaw included [rad]

    // bins[i] = echo power [W] in range cell [i dR, (i+1) dR),
    // dR = range_bin_size_m. ceil(max_range_m / dR) cells.
    std::vector<double> bins;
};

/*
 * Wall-clock cost of each pipeline stage for one scan.
 */
struct ScanTiming {
    double rayGenerationMs{0.0};
    double intersectionMs{0.0};
    double returnPowerMs{0.0};
    double measurementMs{0.0};
    double noiseMs{0.0};
    double clutterMs{0.0};
    double totalMs{0.0};
    std::size_t rayCount{0};
    std::size_t hitCount{0};
};

/*
 * The result of one scan call. It holds one profile per spoke scanned:
 *   scan()                      all azimuth_count spokes (a full rotation)
 *   scanAzimuths(first, count)  spokes first .. first + count - 1
 *                               (count = 1 gives a frame with one spoke)
 * profiles[j] is spoke first + j; use its azimuthIndex, not j, for the
 * spoke number. Read as a 2D table: profiles[j].bins[i] = power at
 * spoke j, range cell i.
 */
struct RadarFrame {
    double startTimestampSeconds{0.0};       // simulated time the rotation started [s]
    std::vector<AzimuthProfile> profiles;    // one per spoke, in azimuth order
    ScanTiming timing;                       // wall-clock cost of this call, ray/hit counts
};

}  // namespace fmcw_radar
