#include <fmcw_radar/math/RadarMath.hpp>
#include <fmcw_radar/response/RadarEquation.hpp>

namespace fmcw_radar {

RadarEquation::RadarEquation(const FmcwRadarConfig& config,
                             const IAntennaPattern& antenna,
                             const IPropagationModel& propagation,
                             const IScatterModel& scattering)
    : config_(config), antenna_(antenna), propagation_(propagation), scattering_(scattering)
{
    const double lambda = math::wavelengthM(config_.carrierFrequencyHz);
    receiveAreaM2_ = config_.boresightGainLinear * lambda * lambda / (4.0 * math::PI);
}

double RadarEquation::antennaGain(const RayDirection& direction) const
{
    return antenna_.powerGain(direction.azimuthOffsetRad, direction.elevationOffsetRad);
}

double RadarEquation::receivedPower(const Ray& ray, const SurfaceHit& hit, const RayDirection& direction) const
{
    const double R = hit.distanceM;
    if (R <= 0.0 || R > config_.maxRangeM) {
        return 0.0;
    }

    const double f = config_.carrierFrequencyHz;
    const double Pt = config_.transmitPowerW;
    const double G = config_.boresightGainLinear;
    const double g = antennaGain(direction);
    const double L = propagation_.oneWayFactor(R, f);
    const double sigma = scattering_.radarCrossSectionM2(
        {hit, ray.direction, -ray.direction, f, R, direction.solidAngleSr, ray.origin});

    const double atTarget = Pt * G * g * L;        // power density at the hit [W/m^2]
    const double backAtRadar = atTarget * sigma * L;  // power density back at the radar [W/m^2]
    return backAtRadar * receiveAreaM2_ * g;        // received [W]
}

}  // namespace fmcw_radar
