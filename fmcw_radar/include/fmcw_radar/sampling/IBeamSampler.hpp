#pragma once

#include <vector>

#include "fmcw_radar/FmcwRadarPrimitives.hpp"

namespace fmcw_radar {

// Fixed ray directions used on every spoke (grid mode).
class IBeamSampler {
public:
    virtual ~IBeamSampler() = default;

    virtual const std::vector<RayDirection>& directions() const = 0;
};

}  // namespace fmcw_radar
