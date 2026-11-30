#pragma once

#include <cstdint>
#include <vector>

#include "fmcw_radar/FmcwRadarPrimitives.hpp"
#include "fmcw_radar/output/IMeasurementModel.hpp"

namespace fmcw_radar {

class IScatterModel;
class RadarEquation;
class DopplerRangeBias;

/*
 * One spoke's hits -> echoes {range, power, weight}.
 * Per hit: power from the radar equation, plus the Doppler range shift if on.
 * Misses give nothing.
 */
class EchoBuilder {
public:
    EchoBuilder(const RadarEquation& radarEquation,
                const IScatterModel& scattering,
                const DopplerRangeBias* doppler);  // null when off

    // directions[i], rays[i], hits[i] belong to the same ray.
    // The returned list is overwritten by the next call.
    std::vector<Echo>& build(const std::vector<BeamSample>& directions,
                             const std::vector<Ray>& rays,
                             const std::vector<RayTraceResult>& hits);

    // Aspect RCS only: true, and objects()[i] is the ship echo i came from.
    bool perTarget() const { return perTarget_; }
    const std::vector<std::int64_t>& objects() const { return objects_; }

private:
    const RadarEquation& radarEquation_;
    const DopplerRangeBias* doppler_;
    bool areaDensity_;  // "surf": each ray's RCS is for its own patch -> weight 1
    bool perTarget_;    // "aspect_rcs": one RCS per ship, shared over its rays

    std::vector<Echo> echoes_;
    std::vector<std::int64_t> objects_;
};

}  // namespace fmcw_radar
