#pragma once

#include "fmcw_radar/FmcwRadarPrimitives.hpp"

namespace fmcw_radar {

// Sea clutter added to one finished spoke profile.
// Reads the profile's own index, azimuth and time; seaLevelM is the sea's y.
class IClutterModel {
public:
    virtual ~IClutterModel() = default;

    virtual void apply(AzimuthProfile& profile, const RadarPose& pose, double seaLevelM) const = 0;
};

class NoClutter final : public IClutterModel {
public:
    void apply(AzimuthProfile&, const RadarPose&, double) const override {}
};

}  // namespace fmcw_radar
