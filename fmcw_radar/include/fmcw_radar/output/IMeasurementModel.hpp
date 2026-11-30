#pragma once

#include <vector>

#include "fmcw_radar/FmcwRadarPrimitives.hpp"

namespace fmcw_radar {

// Some received power at some range, ready to go into a range bin.
struct Echo {
    double rangeM{0.0};
    double receivedPowerW{0.0};

    // Binned power = receivedPowerW * sampleWeight.
    // 1 for per-area scattering ("surf"); the ray's share of the RCS for
    // whole-object scattering ("constant_rcs", "aspect_rcs").
    double sampleWeight{0.0};
};

// Echoes -> range bins of one spoke's profile (bins arrive zeroed).
class IMeasurementModel {
public:
    virtual ~IMeasurementModel() = default;

    virtual void process(AzimuthProfile& profile, const std::vector<Echo>& echoes) const = 0;
};

}  // namespace fmcw_radar
