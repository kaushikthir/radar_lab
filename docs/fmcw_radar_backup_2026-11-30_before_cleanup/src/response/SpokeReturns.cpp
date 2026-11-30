#include "fmcw_radar/response/SpokeReturns.hpp"

#include <algorithm>
#include <cmath>
#include <functional>

#include "fmcw_radar/math/RadarMath.hpp"
#include "fmcw_radar/response/RadarReturnModel.hpp"
#include "fmcw_radar/scattering/IScatterModel.hpp"
#include "fmcw_radar/signal/DopplerRangeBias.hpp"

namespace fmcw_radar {

// See ScanFlags (SpokeReturns.hpp) for what each field does.
ScanFlags resolveScanFlags(const FmcwRadarConfig& config, const IScatterModel& scattering)
{
    ScanFlags flags;

    // What kind of RCS the scatter model gives:
    //   "surf"          RCS per m^2 of surface (areaDensity)
    //   "constant_rcs"  one fixed RCS, each ray carries its sample-weight
    //                   share of it (neither flag)
    //   "aspect_rcs"    one RCS per ship from its angle table, shared
    //                   over that ship's rays (perTarget)
    flags.areaDensity = scattering.isAreaDensity();
    flags.perTarget = scattering.isPerTarget();

    // LAB-GROUND is on only if there is something to call ground.
    flags.ground = config.ground.enabled && !config.ground.objectNames.empty();

    // Spreading only for non-coherent accumulation.
    flags.groundSpread = flags.ground && config.ground.spread &&
                         config.measurement.accumulation != "coherent";

    // dB -> linear.
    flags.groundGamma = std::pow(10.0, config.ground.gammaDb / 10.0);

    flags.footprint = config.footprintSpread;

    // The slot grid only sums power and drops object ids, so it needs
    // weight-1 contributions (area density) and no per-object sharing.
    flags.footprintSlots = flags.footprint && flags.areaDensity && !flags.perTarget;

    return flags;
}

SpokeReturns::SpokeReturns(const FmcwRadarConfig& config,
                           const ScanFlags& flags,
                           const IScatterModel& scattering,
                           const RadarReturnModel& returnModel,
                           const DopplerRangeBias* doppler,
                           const IFmcwRadarScene& scene,
                           const RadarPose& pose,
                           std::size_t expectedContributions)
    : config_(config),
      flags_(flags),
      scattering_(scattering),
      returnModel_(returnModel),
      doppler_(doppler),
      scene_(scene),
      pose_(pose),
      slots_(config.rangeBinSizeM, config.maxRangeM, flags.footprintSlots)  // no storage unless footprintSlots
{
    // About one contribution per beam sample. Spreading can make more;
    // the vector then grows once and keeps that size for later spokes.
    contributions_.reserve(expectedContributions);
}

/*
 * One spoke: every hit of its beam samples -> contributions_. clear()
 * keeps the capacity, so after the first spoke this doesn't allocate.
 */
std::vector<RangeContribution>& SpokeReturns::collect(const SpokeView& spoke)
{
    contributions_.clear();
    objects_.clear();

    // LAB-FOOTPRINT checks each ray against its neighbours in this spoke.
    if (flags_.footprint) {
        neighbours_.index(spoke.samples, spoke.firstRay);
    }

    // One pass over this spoke's beam samples; misses contribute nothing.
    for (std::size_t s = 0; s < spoke.samples.size(); ++s) {
        if (spoke.traces[spoke.firstRay + s].hit) {
            addHit(spoke, s);
        }
    }

    // footprintSlots: footprint pieces went into the slot grid, not
    // contributions_. Emit one contribution per used slot now, after the
    // per-hit ones. No objects_ entries are needed: slots are never used
    // with perTarget.
    slots_.flushInto(contributions_);  // nothing unless footprintSlots
    return contributions_;
}

/*
 * Beam sample s of this spoke hit something. Works out the hit's power
 * and appends one or more contributions (steps 1-4 in SpokeReturns.hpp).
 */
void SpokeReturns::addHit(const SpokeView& spoke, std::size_t s)
{
    // Sample s of this spoke is ray / trace firstRay + s of the batch.
    const BeamSample& sample = spoke.samples[s];
    const Ray& ray = spoke.rays[spoke.firstRay + s];
    const SurfaceHit& hit = spoke.traces[spoke.firstRay + s].surfaceHit;

    // 1. Received power of this ray's hit. {power, no span, one piece}
    //    unless LAB-GROUND changes it below.
    GroundReturn ret{returnModel_.calculate(ray, hit, spoke.gains[s], sample.solidAngleSr), 0.0, 1};

    // 2. LAB-GROUND: constant gamma instead of the scatter model, and
    //    possibly a range span to spread over (ret.pieces > 1). Constant
    //    gamma is a per-area model, so it only replaces another per-area
    //    model (areaDensity). Object names are matched per hit.
    if (flags_.ground && flags_.areaDensity && isGround(hit.objectName)) {
        ret = groundReturn(ray, hit, sample, ret.powerW);
    }

    // 3. EXT-DOPPLER: shifts the bin the power lands in, nothing else.
    const double rangeOffsetM = doppler_ ? doppler_->offsetM(hit.velocity, ray.direction) : 0.0;

    // 4a. LAB-FOOTPRINT, unless ground spread already split this hit.
    //     A footprint of one piece falls through to the common case.
    if (flags_.footprint && ret.pieces == 1) {
        computeFootprint(spoke, ray, hit, sample);
        if (footprint_.size() > 1) {
            addFootprint(ret.powerW, rangeOffsetM, sample, hit);
            return;
        }
    }

    // 4b. LAB-GROUND spread.
    if (ret.pieces > 1) {
        addGroundSpread(ret, hit.distanceM, rangeOffsetM, sample, hit);
        return;
    }

    // 4c. The common case: the whole return at the hit range.
    RangeContribution c{hit.distanceM, ret.powerW, flags_.areaDensity ? 1.0 : sample.weight};
    c.rangeOffsetM = rangeOffsetM;
    add(c, hit);
}

/*
 * LAB-GROUND: a hit on a named ground object. Returns its power with
 * constant gamma and, with groundSpread, the range span to spread over.
 */
SpokeReturns::GroundReturn SpokeReturns::groundReturn(const Ray& ray, const SurfaceHit& hit,
                                                      const BeamSample& sample, double powerW) const
{
    const double rangeM = hit.distanceM;

    // Constant gamma, sigma = gamma R^2 Omega, in place of the scatter
    // model's sigma (which the return model already applied).
    //
    // Power goes up in step with sigma, so instead of redoing the radar
    // equation, just scale the power: P_ground = P * sigma_ground / sigma_model.
    // This asks the scatter model for its sigma a second time. If that
    // sigma is 0, the power stays 0.
    const double modelRcs = scattering_.radarCrossSectionM2(
        {hit, ray.direction, -ray.direction, config_.carrierFrequencyHz, rangeM, sample.solidAngleSr});
    const double groundRcs = flags_.groundGamma * rangeM * rangeM * sample.solidAngleSr;

    GroundReturn ret{modelRcs > 0.0 ? powerW * groundRcs / modelRcs : 0.0, 0.0, 1};

    // No spreading without the switch, or when the sample has no known
    // elevation spacing (step 0, so there is no span to compute).
    if (!flags_.groundSpread || !(sample.elevationStepRad > 0.0)) {
        return ret;
    }

    // The elevation step covers R dE / tan(psi) of ground.
    //
    // Why: the ray stands for a thin slice of elevation angles, dE wide.
    // At range R that slice is R*dE tall. Landing on the ground at grazing
    // angle psi (the angle between the ray and the ground), it smears
    // along the ground, and the range it covers is R*dE / tan(psi). The
    // shallower the angle, the longer the smear. psi comes from the hit's
    // surface normal. tan(psi) has a floor of 1e-4 and the span is capped
    // at ground.max_spread_m, so very shallow hits don't spread forever.
    const double sinPsi = math::grazingSin(hit.normal, ray.direction);
    const double tanPsi = sinPsi / std::sqrt(std::max(1e-12, 1.0 - sinPsi * sinPsi));
    ret.spanM = std::min(config_.ground.maxSpreadM,
                         rangeM * sample.elevationStepRad / std::max(tanPsi, 1e-4));
    // Spread only if it covers more than one range bin: pieces every half
    // bin (at most 400). Otherwise pieces stays 1 and the hit lands at R.
    if (ret.spanM > config_.rangeBinSizeM) {
        ret.pieces = std::min<std::size_t>(
            400, static_cast<std::size_t>(std::ceil(ret.spanM / (0.5 * config_.rangeBinSizeM))));
    }
    return ret;
}

/*
 * LAB-FOOTPRINT: fills footprint_ with the range pieces this ray's patch
 * of directions covers on the hit surface. The geometry is in
 * footprintPieces (Footprint.hpp). This only gathers its inputs.
 */
void SpokeReturns::computeFootprint(const SpokeView& spoke, const Ray& ray,
                                    const SurfaceHit& hit, const BeamSample& sample)
{
    // The ray's absolute direction: spoke azimuth (yaw included) plus the
    // sample's offset, and platform pitch plus the elevation offset.
    const double rayAzimuth = spoke.step.azimuthRad + sample.azimuthOffsetRad;
    const double rayElevation = pose_.pitchRad + sample.elevationOffsetRad;

    // Extra rays footprintPieces may trace to find where the surface ends.
    // traceRange(da, de) traces one probe at (da, de) from this ray and
    // returns its hit range, or -1 on a miss. Probes go through
    // scene_.traceNearest one at a time, outside the batch: up to 7 per
    // half-patch.
    const std::function<double(double, double)> traceRange =
        [&](double da, double de) -> double {
            Ray probe = ray;
            probe.direction = math::directionFromAngles(rayAzimuth + da, rayElevation + de);
            SurfaceHit probeHit;
            return scene_.traceNearest(probe, probeHit) ? probeHit.distanceM : -1.0;
        };

    footprintPieces(hit.normal,
                    rayAzimuth,
                    rayElevation,
                    sample.azimuthStepRad,
                    sample.elevationStepRad,
                    hit.distanceM,
                    ray.maxRangeM,
                    config_.rangeBinSizeM,
                    config_.footprintMaxPieces,
                    flags_.areaDensity,                         // shares carry power (true) or location only
                    neighbours_.around(sample, spoke.traces),  // hit ranges of the 4 adjacent samples
                    traceRange,
                    footprint_);
}

/*
 * LAB-FOOTPRINT: one contribution per footprint piece (or into the slots
 * with footprintSlots). Each piece has a share, the part of the hit it
 * gets:
 *   - "surf" (areaDensity): the share scales the power, and the weight is
 *     1. Shares include (R / R_piece)^2, because a nearer piece of surface
 *     gives more power, so they need not add up to 1.
 *   - whole-object RCS: shares add up to 1 and go into the weight
 *     (sample.weight * share). The power is only moved around in range.
 */
void SpokeReturns::addFootprint(double powerW, double rangeOffsetM,
                                const BeamSample& sample, const SurfaceHit& hit)
{
    if (flags_.footprintSlots) {
        // Offset folded into the slot range; slot contributions carry none.
        for (const FootprintPiece& piece : footprint_) {
            slots_.add(piece.rangeM + rangeOffsetM, powerW * piece.share);
        }
        return;
    }

    for (const FootprintPiece& piece : footprint_) {
        RangeContribution c{piece.rangeM,
                            flags_.areaDensity ? powerW * piece.share : powerW,
                            flags_.areaDensity ? 1.0 : sample.weight * piece.share};
        c.rangeOffsetM = rangeOffsetM;
        add(c, hit);
    }
}

// LAB-GROUND spread: equal shares at the centres of `pieces` equal steps
// over [R - span/2, R + span/2].
// Power is split as powerW / pieces. The weight is the same as an
// unspread hit (1 here, since ground needs area density).
void SpokeReturns::addGroundSpread(const GroundReturn& ret, double rangeM, double rangeOffsetM,
                                   const BeamSample& sample, const SurfaceHit& hit)
{
    const auto pieces = static_cast<double>(ret.pieces);
    for (std::size_t k = 0; k < ret.pieces; ++k) {
        RangeContribution c{rangeM - 0.5 * ret.spanM + (static_cast<double>(k) + 0.5) * ret.spanM / pieces,
                            ret.powerW / pieces,
                            flags_.areaDensity ? 1.0 : sample.weight};
        c.rangeOffsetM = rangeOffsetM;
        add(c, hit);
    }
}

// Every path that emits a contribution goes through here (except the slot
// flush), so objects_ stays index-aligned with contributions_ for
// normaliseWeightsPerObject.
void SpokeReturns::add(const RangeContribution& c, const SurfaceHit& hit)
{
    contributions_.push_back(c);
    if (flags_.perTarget) {
        objects_.push_back(hit.objectId);
    }
}

// LAB-GROUND: is this scene object one of ground.object_names? A linear
// search over a short list, by exact name.
bool SpokeReturns::isGround(const std::string& objectName) const
{
    const std::vector<std::string>& names = config_.ground.objectNames;
    return std::find(names.begin(), names.end(), objectName) != names.end();
}

}  // namespace fmcw_radar
