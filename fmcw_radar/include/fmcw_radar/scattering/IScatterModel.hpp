#pragma once

#include "fmcw_radar/FmcwRadarPrimitives.hpp"

namespace fmcw_radar {

/*
 * Everything a scattering model may need about one ray hit.
 */
struct ScatterQuery {
    const SurfaceHit& hit;

    Vec3 incidentDirection;
    Vec3 returnDirection;

    double frequencyHz{0.0};

    double rangeM{0.0};

    // Solid angle the ray's beam sample represents [sr].
    double sampleSolidAngleSr{0.0};

    // Radar position, in the same frame as the hit (the pose's).
    Vec3 radarPosition;
};

class IScatterModel {
public:
    virtual ~IScatterModel() = default;

    /*
     * Radar cross section [m^2] contributed by this one ray.
     */
    virtual double radarCrossSectionM2(const ScatterQuery& query) const = 0;

    /*
     * True when radarCrossSectionM2() gives the RCS of the whole target
     * (aspect RCS). Each ray is then weighted by w_i / sum w_j over the
     * rays that hit the same object in that azimuth (lit review
     * eq. 5.18), so the target returns its full RCS whatever its ray
     * count, while each ray keeps its own range and antenna gain.
     */
    virtual bool isPerTarget() const
    {
        return false;
    }
};

}  // namespace fmcw_radar
