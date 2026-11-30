#pragma once

#include <cstddef>

#include "fmcw_radar/FmcwRadarConfig.hpp"
#include "fmcw_radar/FmcwRadarPrimitives.hpp"
#include "fmcw_radar/noise/INoiseModel.hpp"

namespace fmcw_radar {

/*
 * Where and when one spoke points: azimuth index k of the rotation.
 */
struct ScanStep {
    // k, in [0, azimuth_count).
    std::size_t index{0};

    // Beam azimuth = pose yaw + 2 pi k / azimuth_count [rad].
    double azimuthRad{0.0};

    // rotation start + k / (azimuth_count * rotation_rate_hz) [s].
    double timestampSeconds{0.0};
};

class ScanController {
public:
    explicit ScanController(const FmcwRadarConfig& config);

    ScanStep step(
        std::size_t azimuthIndex,
        const RadarPose& pose,
        double scanStartTime) const;

    NoiseContext noiseContext(const ScanStep& step) const;

private:
    const FmcwRadarConfig& config_;
};

}  // namespace fmcw_radar
