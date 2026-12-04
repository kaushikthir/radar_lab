#pragma once

#include "fmcw_radar/antenna/IAntennaPattern.hpp"

namespace fmcw_radar {

/*
 * Flat antenna (antenna.model "flat"): gain 1 everywhere in the ray window.
 *
 * Every ray inside the sampled beam sees the full boresight gain G;
 * the beam extent is set only by the sampling window. Beam shaping
 * is TabulatedAntennaPattern ("mas10_measured").
 */
class ConstantAntennaPattern final : public IAntennaPattern {
public:
    double powerGain(double azimuthOffsetRad, double elevationOffsetRad)
        const override
    {
        (void)azimuthOffsetRad;
        (void)elevationOffsetRad;
        return 1.0;
    }
};

}  // namespace fmcw_radar
