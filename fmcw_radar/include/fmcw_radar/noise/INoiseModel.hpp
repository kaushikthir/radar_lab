#pragma once

#include "fmcw_radar/FmcwRadarPrimitives.hpp"

namespace fmcw_radar {

// Receiver noise added to one finished spoke profile.
class INoiseModel {
public:
    virtual ~INoiseModel() = default;

    virtual void apply(AzimuthProfile& profile) const = 0;

    // Mean noise power per range bin [W]; 0 for no noise.
    virtual double meanPowerW() const { return 0.0; }
};

}  // namespace fmcw_radar
