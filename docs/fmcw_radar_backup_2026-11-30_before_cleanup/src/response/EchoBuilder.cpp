#include "fmcw_radar/response/EchoBuilder.hpp"

#include "fmcw_radar/response/RadarEquation.hpp"
#include "fmcw_radar/scattering/IScatterModel.hpp"
#include "fmcw_radar/signal/DopplerRangeBias.hpp"

namespace fmcw_radar {

EchoBuilder::EchoBuilder(const RadarEquation& radarEquation,
                         const IScatterModel& scattering,
                         const DopplerRangeBias* doppler)
    : radarEquation_(radarEquation),
      doppler_(doppler),
      areaDensity_(scattering.isAreaDensity()),
      perTarget_(scattering.isPerTarget())
{
}

std::vector<Echo>& EchoBuilder::build(const std::vector<BeamSample>& directions,
                                      const std::vector<Ray>& rays,
                                      const std::vector<RayTraceResult>& hits)
{
    echoes_.clear();
    objects_.clear();

    for (std::size_t i = 0; i < rays.size(); ++i) {
        if (!hits[i].hit) {
            continue;
        }
        const SurfaceHit& hit = hits[i].surfaceHit;

        Echo echo;
        echo.rangeM = hit.distanceM;
        echo.receivedPowerW = radarEquation_.receivedPower(rays[i], hit, directions[i]);
        echo.sampleWeight = areaDensity_ ? 1.0 : directions[i].weight;
        // EXT-DOPPLER: moves the bin, not the power.
        echo.rangeOffsetM = doppler_ ? doppler_->offsetM(hit.velocity, rays[i].direction) : 0.0;

        echoes_.push_back(echo);
        if (perTarget_) {
            objects_.push_back(hit.objectId);
        }
    }
    return echoes_;
}

}  // namespace fmcw_radar
