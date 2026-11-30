#pragma once

#include "fmcw_radar/FmcwRadarConfig.hpp"
#include "fmcw_radar/FmcwRadarPrimitives.hpp"
#include "fmcw_radar/antenna/IAntennaPattern.hpp"
#include "fmcw_radar/propagation/IPropagationModel.hpp"
#include "fmcw_radar/scattering/IScatterModel.hpp"

namespace fmcw_radar {

/*
 * The radar equation: received power of one ray hit.
 *
 *   Pr = Pt * G*g * L(R) * sigma * L(R) * Ae*g,     Ae = G * lambda^2 / (4 pi)
 *
 *   Pt     transmit power                 config transmit_power_w
 *   G      boresight gain                 config boresight_gain_linear
 *   g      antenna pattern for this ray   IAntennaPattern  (antenna.model)
 *   L(R)   one-way loss, 1/(4 pi R^2)     IPropagationModel (free space)
 *   sigma  RCS of this hit [m^2]          IScatterModel    (scattering_model)
 *   Ae     receive area of the antenna
 *
 * In free space this is Pt G^2 g^2 lambda^2 sigma / ((4 pi)^3 R^4).
 */
class RadarEquation {
public:
    RadarEquation(const FmcwRadarConfig& config,
                  const IAntennaPattern& antenna,
                  const IPropagationModel& propagation,
                  const IScatterModel& scattering);

    // Direct return of one ray's hit [W].
    double receivedPower(const Ray& ray, const SurfaceHit& hit, const RayDirection& direction) const;

    // Antenna pattern gain g in a ray direction (offsets from boresight).
    double antennaGain(const RayDirection& direction) const;

private:
    const FmcwRadarConfig& config_;
    const IAntennaPattern& antenna_;
    const IPropagationModel& propagation_;
    const IScatterModel& scattering_;
    double receiveAreaM2_;  // Ae
};

}  // namespace fmcw_radar
