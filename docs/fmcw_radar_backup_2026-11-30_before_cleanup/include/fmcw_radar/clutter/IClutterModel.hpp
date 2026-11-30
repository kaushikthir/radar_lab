#pragma once

#include "fmcw_radar/FmcwRadarPrimitives.hpp"

namespace fmcw_radar {

// EXT-CLUTTER: sea clutter added to one finished spoke profile.
// Reads the profile's own index, azimuth and time.
class IClutterModel {
public:
    virtual ~IClutterModel() = default;

    virtual void apply(AzimuthProfile& profile, const SeaGeometry& sea) const = 0;
};

class NoClutter final : public IClutterModel {
public:
    void apply(AzimuthProfile&, const SeaGeometry&) const override {}
};

}  // namespace fmcw_radar
