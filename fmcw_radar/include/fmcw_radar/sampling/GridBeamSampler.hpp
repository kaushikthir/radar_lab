#pragma once

#include <cstddef>
#include <vector>

#include "fmcw_radar/sampling/IBeamSampler.hpp"

namespace fmcw_radar {

class GridBeamSampler final : public IBeamSampler {
public:
    GridBeamSampler(
        double horizontalHalfSpanRad,
        double verticalHalfSpanRad,

        std::size_t horizontalSamples,
        std::size_t verticalSamples);

    const std::vector<RayDirection>& directions() const override;

private:
    std::vector<RayDirection> directions_;
};

}  // namespace fmcw_radar
