#pragma once

#include "fmcw_radar/scattering/IScatterModel.hpp"

namespace fmcw_radar {

/*
 * Reference model: every ray that hits carries the same RCS, weighted by
 * its share of the beam.
 *
 * A target that only partly fills the ray window returns RCS x (fraction
 * of the window it covers), so small targets fall off faster than R^-4.
 * Use aspect_rcs for vessels.
 */
class ConstantRcsScatter final : public IScatterModel {
public:
    explicit ConstantRcsScatter(double rcsM2);

    double radarCrossSectionM2(const ScatterQuery& query) const override;

private:
    double rcsM2_;
};

}  // namespace fmcw_radar
