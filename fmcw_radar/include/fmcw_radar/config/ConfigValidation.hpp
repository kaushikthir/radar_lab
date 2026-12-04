#pragma once

#include "fmcw_radar/FmcwRadarConfig.hpp"

namespace fmcw_radar {

/*
 * Checks the config before any model is built. Throws
 * std::invalid_argument("Invalid radar config: <reason>") for an unknown
 * option or a combination that would give wrong output:
 *
 *   - combine "coherent" with psf "mas10_measured" (measured PSF has no phase)
 *   - combine "max" with any psf other than "none"
 *   - a flat antenna with a ray window wider than half its beamwidths
 *     (every extra ray would get full gain and widen the beam)
 */
FmcwRadarConfig resolveAndValidate(const FmcwRadarConfig& config);

}  // namespace fmcw_radar
