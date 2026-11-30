#include "fmcw_radar/fmcw_radar.hpp"

#include <chrono>
#include <cstdint>
#include <fmcw_radar/config/ConfigLoader.hpp>
#include <fmcw_radar/config/ConfigValidation.hpp>
#include <fmcw_radar/factory/ModelFactory.hpp>
#include <fmcw_radar/output/RangeBinner.hpp>
#include <fmcw_radar/math/RadarMath.hpp>
#include <fmcw_radar/response/RadarReturnModel.hpp>
#include <fmcw_radar/sampling/TargetedSampler.hpp>
#include <fmcw_radar/scan/BeamGeometry.hpp>
#include <fmcw_radar/scan/ScanController.hpp>
#include <fmcw_radar/signal/DopplerRangeBias.hpp>
#include <fmcw_radar/path/MultipathTracer.hpp>
#include <fmcw_radar/scattering/IScatterModel.hpp>
#include <algorithm>
#include <cmath>
#include <functional>
#include <stdexcept>
#include <unordered_map>
#include <utility>
#include <vector>

namespace fmcw_radar {

namespace {

using Clock = std::chrono::steady_clock;

double millisecondsSince(Clock::time_point start)
{
    return std::chrono::duration<double, std::milli>(Clock::now() - start)
        .count();
}

/*
 * LAB-FOOTPRINT (lab only): the range pieces one ray's patch of directions
 * covers on the plane of the triangle it hit.
 *
 * The ray stands for the directions azimuth +- da/2, elevation +- de/2.
 * Each of those directions meets the hit plane at
 *     R_p = R (n . d) / (n . d_p)
 * (exact for a flat surface).
 *
 * Interpolate, never extrapolate: a half-patch (one side of one axis) is
 * spread only if the neighbouring ray on that side, already traced, hit
 * where the plane predicts (within max(one range cell, 1 % of R)). Then the
 * surface is known to continue at least to that neighbour, and the
 * half-patch, which reaches only half-way to it, lies on it. Otherwise
 * (the surface ends, something blocks it, the neighbour missed, or the
 * facet is small, e.g. a leaf) the half is not assumed. If that half would
 * span less than half a range cell it stays at R, as without this switch.
 * If it would span more (ground at its far end, or in front of a wall), the
 * real edge is found by tracing: up to 7 extra rays bisect between the hit
 * and the half-patch edge, and the half is spread only up to where the
 * surface stops. Directions past the edge belong to whatever the probe at
 * the half-patch edge hit: that share goes to the probe's range (nothing
 * if it missed, e.g. past the end of the ground). No confirmed or traced side gives one piece at R
 * with share 1, bit for bit the old behaviour.
 *
 * Per axis the patch is a uniform spread over the confirmed part plus a
 * point at the centre carrying the rest; the 2-D pieces are the product.
 * Uniform steps are chosen so pieces are at most maxSpacingM apart even at
 * the far end of the spread. Share per piece: (R / R_p)^2 x axis weights
 * for area-density scattering (sigma ~ R^2 Omega, P ~ sigma / R^4); for
 * whole-object RCS only the location is spread (shares renormalised to 1).
 */
struct FootprintPiece {
    double rangeM;
    double share; //share is the fraction of one ray's echo power that the ray's footprint spreading assigns to one range piece.
};

// -1 means invalid. 
struct FootprintNeighbours {
    double azimuthLow{-1.0},
           azimuthHigh{-1.0}, 
           elevationLow{-1.0}, 
           elevationHigh{-1.0};
};

//each ray contains a footprint (the patch of ground it is responsible for), this determines how much recieved power goes into each distance (range cell)
void footprintPieces(
    const Vec3& normal, //tilt of surface
    double azimuthRad, //direction of ray
    double elevationRad, //direction of ray
    double azimuthStepRad, //gap to the next ray (sideways)
    double elevationStepRad, //gap to the next ray (up down)
    double rangeM, //distance of ray hit
    double maxRangeM, //furthest the radar can see (drop the pieces beyond it)
    double rangeBinM, //range cell width (config file)
    std::size_t maxPieces, //max slices a footprint can be cut into
    bool areaDensity,
    const FootprintNeighbours& neighbours,
    const std::function<double(double, double)>& traceRange,
    std::vector<FootprintPiece>& out)
{
    out.clear();

    const double nLen = std::sqrt(normal.x * normal.x + normal.y * normal.y + normal.z * normal.z);
    const Vec3 d0 = math::directionFromAngles(azimuthRad, elevationRad);
    const double c = nLen > 0.0 ? (normal.x * d0.x + normal.y * d0.y + normal.z * d0.z) / nLen : 0.0;

    // Hit range on the plane of the direction (azimuth +oh da, elevation + de); -1 if none.
    const auto rangeAt = [&](double da, double de) -> double {
        const Vec3 d = math::directionFromAngles(azimuthRad + da, elevationRad + de);
        const double s = (normal.x * d.x + normal.y * d.y + normal.z * d.z) / nLen;
        if (!(s * c > 0.0)) {
            return -1.0;
        }
        const double r = rangeM * c / s;
        return r <= maxRangeM ? r : -1.0;
    };

    // Does the neighbour one full step away sit on the plane?
    const auto confirmed = [&](double da, double de, double observed) {
        if (!(observed > 0.0)) {
            return false;
        }
        const double predicted = rangeAt(da, de);
        return predicted > 0.0 &&
               std::abs(observed - predicted) <= std::max(rangeBinM, 0.01 * predicted);
    };

    // One axis: confirmed interval [lo, hi] (0 on an unconfirmed side), then
    // the (offset, weight) samples along it.
    // offset along the axis; weight; fixedRangeM > 0: a sliver that hit another surface there
    struct AxisSample { double offset; double weight; double fixedRangeM; };
    const auto axisSamples = [&](bool azimuthAxis, double step, double lowObserved,
                                 double highObserved, std::vector<AxisSample>& samples) {
        samples.clear();
        std::vector<AxisSample> others;
        double lo = 0.0, hi = 0.0, centre = 0.0;
        if (step > 0.0 && nLen > 0.0 && std::abs(c) > 0.0) {
            const auto at = [&](double t) { return azimuthAxis ? rangeAt(t, 0.0) : rangeAt(0.0, t); };
            double lastTrace = -1.0;
            const auto onPlane = [&](double t) {
                const double r = azimuthAxis ? traceRange(t, 0.0) : traceRange(0.0, t);
                lastTrace = r;
                const double p = at(t);
                return r > 0.0 && p > 0.0 && std::abs(r - p) <= std::max(rangeBinM, 0.01 * p);
            };
            // One side (sign -1 / +1): how far the half-patch is on the surface.
            const auto side = [&](double sign, double observed) -> double {
                if (azimuthAxis ? confirmed(sign * step, 0.0, observed) : confirmed(0.0, sign * step, observed)) {
                    return 0.5 * step;
                }
                const double edge = at(sign * 0.5 * step);
                const bool wide = !(edge > 0.0) || std::abs(edge - rangeM) > 0.5 * rangeBinM;
                if (!wide || !traceRange) {
                    centre += 0.5;            // narrow: stays at R, as without the switch
                    return 0.0;
                }
                if (onPlane(sign * 0.5 * step)) {
                    return 0.5 * step;
                }
                const double otherRange = lastTrace;   // what the half-patch edge really hits
                double in = 0.0, outside = 0.5 * step;
                for (int k = 0; k < 6; ++k) {
                    const double mid = 0.5 * (in + outside);
                    (onPlane(sign * mid) ? in : outside) = mid;
                }
                if (otherRange > 0.0) {
                    others.push_back({0.0, (0.5 * step - in) / step, otherRange});
                }
                return in;
            };
            lo = -side(-1.0, lowObserved);
            hi = side(1.0, highObserved);
            // Pieces at most half a cell apart even where R_p changes fastest:
            // on a plane dR/dt at the far end is (R_far / R_near) x the mean.
            if (hi > lo) {
                const double rLo = at(lo), rHi = at(hi);
                if (rLo > 0.0 && rHi > 0.0) {
                    const double span = std::abs(rHi - rLo);
                    const double ratio = std::max(rLo, rHi) / std::max(std::min(rLo, rHi), 1e-9);
                    const double n = std::max(1.0, std::ceil(span * ratio / (0.5 * rangeBinM)));
                    const double f = (hi - lo) / step;
                    if (n > 1.0 || centre + f < 1.0) {
                        for (int k = 0; k < static_cast<int>(n); ++k) {
                            samples.push_back({lo + (k + 0.5) * (hi - lo) / n, f / n, -1.0});
                        }
                        if (centre > 0.0) {
                            samples.push_back({0.0, centre, -1.0});
                        }
                        samples.insert(samples.end(), others.begin(), others.end());
                        return;
                    }
                }
            }
            if (centre < 1.0) {
                // traced sides with (almost) no extent on this surface
                const double f = (hi - lo) / step;
                samples.push_back({0.5 * (lo + hi), centre + f, -1.0});
                samples.insert(samples.end(), others.begin(), others.end());
                return;
            }
        }
        samples.push_back({0.0, 1.0, -1.0});
    };

    std::vector<AxisSample> alongE, alongA;
    axisSamples(false, elevationStepRad, neighbours.elevationLow, neighbours.elevationHigh, alongE);
    axisSamples(true, azimuthStepRad, neighbours.azimuthLow, neighbours.azimuthHigh, alongA);

    if (alongE.size() * alongA.size() <= 1) {
        out.push_back({rangeM, 1.0});
        return;
    }

    // Cap: thin the longer axis (weights merged pairwise) until under maxPieces.
    const auto thin = [](std::vector<AxisSample>& v) {
        std::vector<AxisSample> t;
        std::size_t k = 0;
        for (; k + 1 < v.size() && v[k].fixedRangeM < 0.0 && v[k + 1].fixedRangeM < 0.0 &&
               v[k + 1].offset != 0.0; k += 2) {
            const double w = v[k].weight + v[k + 1].weight;
            t.push_back({(v[k].offset * v[k].weight + v[k + 1].offset * v[k + 1].weight) / w, w, -1.0});
        }
        for (; k < v.size(); ++k) {
            t.push_back(v[k]);
        }
        v.swap(t);
    };
    while (alongE.size() * alongA.size() > maxPieces &&
           std::max(alongE.size(), alongA.size()) > 2) {
        thin(alongE.size() >= alongA.size() ? alongE : alongA);
    }

    double total = 0.0;
    for (const AxisSample& e : alongE) {
        for (const AxisSample& a : alongA) {
            const double r = e.fixedRangeM > 0.0 ? e.fixedRangeM
                           : a.fixedRangeM > 0.0 ? a.fixedRangeM
                           : (e.offset == 0.0 && a.offset == 0.0) ? rangeM
                           : rangeAt(a.offset, e.offset);
            if (!(r > 0.0)) {
                continue;
            }
            const double w = e.weight * a.weight;
            const double share = areaDensity ? w * (rangeM / r) * (rangeM / r) : w;
            out.push_back({r, share});
            total += share;
        }
    }

    if (out.empty()) {
        out.push_back({rangeM, 1.0});
        return;
    }
    if (!areaDensity) {
        for (FootprintPiece& piece : out) {
            piece.share /= total;
        }
    }
}

/*
 * w_i <- w_i / sum of w_j over the contributions from the same object
 * (objects[i]). A handful of objects per azimuth, so a flat list.
 */
// 
void normaliseWeightsPerObject(
    std::vector<RangeContribution>& contributions, // one echo at one range in the current spoke?
    const std::vector<std::int64_t>& objects,
    std::vector<std::pair<std::int64_t, double>>& sums)
{
    sums.clear();

// sum is a vector of doubles. sumFor: u give an objectID and it gives you the object's running total.
    const auto sumFor = [&sums](std::int64_t object) -> double& {
        for (auto& entry : sums) {
            //entry.first is the first num of the pair, so an int. (OBJECT_ID, OBJECT_TOTAL)
            if (entry.first == object) {
                return entry.second;
            }
        }
        return sums.emplace_back(object, 0.0).second;
    };

    for (std::size_t i = 0; i < contributions.size(); ++i) {
        sumFor(objects[i]) += contributions[i].sampleWeight;
    }

    for (std::size_t i = 0; i < contributions.size(); ++i) {
        const double total = sumFor(objects[i]);
        contributions[i].sampleWeight =
            total > 0.0 ? contributions[i].sampleWeight / total : 0.0;
    }
}

}  // namespace

// ============================================================
// ASSEMBLE RADAR
// ============================================================

FmcwRadar::FmcwRadar(const std::string& configFile)
    : FmcwRadar(loadRadarConfig(configFile))
{
}

FmcwRadar::FmcwRadar(const FmcwRadarConfig& config)
    : config_(resolveAndValidate(config))
{
    antenna_ = makeAntennaPattern(config_);
    propagation_ = makePropagationModel(config_);
    scattering_ = makeScatterModel(config_);
    sampler_ = makeBeamSampler(config_);
    noise_ = makeNoiseModel(config_);
    clutter_ = makeClutterModel(config_, *antenna_);
    measurement_ = makeMeasurementModel(config_);

    if (config_.doppler.enabled) {
        doppler_ = std::make_unique<DopplerRangeBias>(config_);
    }

    if (config_.multipath.enabled) {
        multipath_ = std::make_unique<MultipathTracer>(config_, *antenna_);
    }

    /*
     * The antenna gain of a beam sample depends only on its offset
     * from boresight, so it is evaluated once rather than per ray.
     */
    const std::vector<BeamSample>& beamSamples = sampler_->samples();
    sampleGains_.reserve(beamSamples.size());

    for (const BeamSample& sample : beamSamples) {
        sampleGains_.push_back(antenna_->powerGain(
            sample.azimuthOffsetRad,
            sample.elevationOffsetRad));
        windowSolidAngleSr_ += sample.solidAngleSr;
    }
}

FmcwRadar::~FmcwRadar() = default;
FmcwRadar::FmcwRadar(FmcwRadar&&) noexcept = default;
FmcwRadar& FmcwRadar::operator=(FmcwRadar&&) noexcept = default;

// ============================================================
// RADAR BRAIN
// ============================================================

RadarFrame FmcwRadar::scan(
    const IFmcwRadarScene& scene, //the 3D world  -------> IMPROPER INTERFACE BAD DESIGN, EXPECTS EXTERNAL PROGRAMME TO EXTEND THIS TO ACCOMODATE SCENE GEOMETRY
    const RadarPose& pose, // the xyz and pitch and roll
    double timestampSeconds, //time when rotation starts, each spoke gets its own timestamp. 
    const SeaGeometry& sea) const // used by clutter generator? same info as radarpose  <--- BAD DESIGN, QUIET INCONSISTENCY
{
    return scanAzimuths(
        scene,
        pose,
        timestampSeconds,
        0,
        config_.azimuthCount,
        sea);
}

RadarFrame FmcwRadar::scanAzimuths(
    const IFmcwRadarScene& scene, //give scan access to a scene that exists somewhere else
    const RadarPose& pose,
    double rotationStartSeconds,
    std::size_t firstAzimuth,
    std::size_t count,
    const SeaGeometry& sea) const
{
    if (firstAzimuth > config_.azimuthCount ||
        count > config_.azimuthCount - firstAzimuth) {
        throw std::out_of_range("Azimuth range exceeds azimuth_count");
    }

    const Clock::time_point scanStart = Clock::now();

    const std::size_t endAzimuth = firstAzimuth + count;

    ScanController scanController(config_);
    BeamGeometry beamGeometry(config_);
    RadarReturnModel returnModel(config_, *propagation_, *scattering_);
    RangeBinner rangeBinner(config_);

    RadarFrame frame;
    frame.startTimestampSeconds = rotationStartSeconds;
    frame.profiles.reserve(count);

    const std::vector<BeamSample>& gridSamples = sampler_->samples();

    /*
     * Ray samples per azimuth: the fixed grid, or targeted rays over
     * the scene's targets (when it reports them).
     */
    std::vector<TargetBound> bounds;
    if (config_.samplingMode == "targeted") {
        bounds = scene.targetBounds();
    }
    const bool targeted = !bounds.empty();

    SamplingWindow window;
    window.halfAzimuthRad = math::degToRad(config_.horizontalSampleSpanDeg);
    window.halfElevationRad = math::degToRad(config_.verticalSampleSpanDeg);
    window.gridAzimuthStepRad =
        2.0 * window.halfAzimuthRad / static_cast<double>(config_.horizontalSamples);
    window.gridElevationStepRad =
        2.0 * window.halfElevationRad / static_cast<double>(config_.verticalSamples);
    window.solidAngleSr = windowSolidAngleSr_;

    std::vector<std::vector<BeamSample>> azimuthSamples;
    std::vector<std::vector<double>> azimuthGains;

    /*
     * Area-density scattering already scales each ray by the area it
     * covers; target-level RCS is shared out by the sample weights.
     */
    const bool areaDensity = scattering_->isAreaDensity();

    /*
     * EXT-ASPECT: whole-target RCS, shared by w_i / sum w_j over the rays
     * that hit the same object in this azimuth (lit review eq. 5.18).
     */
    const bool perTarget = scattering_->isPerTarget();
    std::vector<std::int64_t> contributionObjects;
    std::vector<std::pair<std::int64_t, double>> objectWeights;

    /*
     * LAB-GROUND (lab only): surfaces named as ground get constant-gamma
     * brightness and have each hit spread over the ground its ray covers
     * (see GroundConfig). Off unless ground.enabled.
     */
    const GroundConfig& groundConfig = config_.ground;
    const bool groundOn = groundConfig.enabled && !groundConfig.objectNames.empty();
    const double groundGamma = std::pow(10.0, groundConfig.gammaDb / 10.0);
    const bool groundSpread = groundOn && groundConfig.spread &&
                              config_.measurement.accumulation != "coherent";
    const auto isGround = [&groundConfig](const std::string& name) {
        return std::find(groundConfig.objectNames.begin(), groundConfig.objectNames.end(),
                         name) != groundConfig.objectNames.end();
    };

    // LAB-FOOTPRINT (lab only): spread each hit over the range its ray patch covers.
    const bool footprintOn = config_.footprintSpread;
    std::vector<FootprintPiece> footprint;
    // Directions quantised to 1e-8 rad (the samplers compute neighbours' angles
    // as centre +- step, equal to well below that).
    const auto angleKey = [](double azimuth, double elevation) -> std::uint64_t {
        const auto qa = static_cast<std::uint64_t>(static_cast<std::uint32_t>(std::llround(azimuth * 1e8)));
        const auto qe = static_cast<std::uint64_t>(static_cast<std::uint32_t>(std::llround(elevation * 1e8)));
        return (qa << 32) | qe;
    };
    std::unordered_map<std::uint64_t, std::size_t> sampleAt;

    /*
     * Footprint pieces (area-density scattering) are summed per spoke on a
     * grid of kFootprintSubBins slots per range cell before the range blur:
     * each slot keeps its exact total power and its power-weighted mean range,
     * so the blur runs once per slot instead of once per piece. Hits that stay
     * one piece skip the grid.
     */
    constexpr std::size_t kFootprintSubBins = 4;
    const double slotM = config_.rangeBinSizeM / static_cast<double>(kFootprintSubBins);
    const auto slotCount = static_cast<std::size_t>(
        std::ceil(config_.maxRangeM / slotM)) + 1;
    std::vector<double> slotPower;
    std::vector<double> slotRangePower;
    std::vector<std::size_t> slotsUsed;
    if (footprintOn && areaDensity && !perTarget) {
        slotPower.assign(slotCount, 0.0);
        slotRangePower.assign(slotCount, 0.0);
    }

    /*
     * First generate the whole radar scan.
     *
     * This lets an accelerated scene backend process all rays
     * as one batch rather than receiving 219,600 separate calls.
     */
    Clock::time_point stageStart = Clock::now();

    std::vector<ScanStep> steps;
    std::vector<AzimuthProfile> profiles;
    std::vector<Ray> rays;

    steps.reserve(count);
    profiles.reserve(count);
    rays.reserve(targeted ? count * 1024 : count * gridSamples.size());

    for (std::size_t azimuthIndex = firstAzimuth; azimuthIndex < endAzimuth;
         ++azimuthIndex) {
        const ScanStep step =
            scanController.step(azimuthIndex, pose, rotationStartSeconds);

        steps.push_back(step);

        profiles.push_back(
            rangeBinner.makeProfile(step.azimuthRad, step.timestampSeconds));
        profiles.back().azimuthIndex = azimuthIndex;

        if (targeted) {
            azimuthSamples.push_back(
                targetedSamples(bounds, step.azimuthRad, pose.pitchRad, window,
                                config_.targetRaySpacingM,
                                config_.maxTargetedRaysPerAzimuth));
            std::vector<double>& gains = azimuthGains.emplace_back();
            gains.reserve(azimuthSamples.back().size());
            for (const BeamSample& sample : azimuthSamples.back()) {
                gains.push_back(antenna_->powerGain(
                    sample.azimuthOffsetRad, sample.elevationOffsetRad));
            }
        }

        for (const BeamSample& sample :
             targeted ? azimuthSamples.back() : gridSamples) {
            rays.push_back(beamGeometry.makeRay(pose, step.azimuthRad, sample));
        }
    }

    frame.timing.rayGenerationMs = millisecondsSince(stageStart);
    frame.timing.rayCount = rays.size();

    stageStart = Clock::now();

    std::vector<RayTraceResult> traceResults = scene.traceNearestBatch(rays);

    frame.timing.intersectionMs = millisecondsSince(stageStart);

    if (traceResults.size() != rays.size()) {
        throw std::runtime_error(
            "Scene batch result count does not match radar ray count");
    }

    /*
     * EXT-MPATH: bounce chains and sea-mirror returns, per profile. Rays
     * that reach the sea first lose their direct hit here.
     */
    std::vector<std::vector<RangeContribution>> multipathReturns;

    if (multipath_) {
        std::vector<MultipathTracer::PrimaryRay> primary;
        primary.reserve(rays.size());

        for (std::size_t local = 0; local < count; ++local) {
            const std::vector<BeamSample>& beamSamples =
                targeted ? azimuthSamples[local] : gridSamples;
            const std::vector<double>& gains =
                targeted ? azimuthGains[local] : sampleGains_;

            for (std::size_t s = 0; s < beamSamples.size(); ++s) {
                primary.push_back({local, steps[local].azimuthRad, gains[s],
                                   beamSamples[s].weight, beamSamples[s].solidAngleSr});
            }
        }

        const double seaHeight = sea.radarHeightM > 0.0
                                     ? sea.radarHeightM
                                     : config_.multipath.seaRadarHeightM;

        multipathReturns.resize(count);
        multipath_->trace(scene, pose, seaHeight, returnModel, areaDensity, rays,
                          traceResults, primary, multipathReturns);
    }

    /*
     * Convert the geometry hits into received radar power
     * and then form the range measurement.
     */
    std::size_t rayIndex = 0;
    std::vector<RangeContribution> rangeContributions;
    rangeContributions.reserve(gridSamples.size());

    for (std::size_t azimuthIndex = firstAzimuth; azimuthIndex < endAzimuth;
         ++azimuthIndex) {
        AzimuthProfile& profile = profiles[azimuthIndex - firstAzimuth];
        const ScanStep& step = steps[azimuthIndex - firstAzimuth];

        stageStart = Clock::now();

        rangeContributions.clear();
        contributionObjects.clear();

        const std::size_t local = azimuthIndex - firstAzimuth;
        const std::vector<BeamSample>& beamSamples =
            targeted ? azimuthSamples[local] : gridSamples;
        const std::vector<double>& gains =
            targeted ? azimuthGains[local] : sampleGains_;

        // LAB-FOOTPRINT: this spoke's samples by direction, to find each ray's neighbours.
        const std::size_t spokeFirstRay = rayIndex;
        sampleAt.clear();
        if (footprintOn) {
            for (std::size_t k = 0; k < beamSamples.size(); ++k) {
                sampleAt.emplace(angleKey(beamSamples[k].azimuthOffsetRad,
                                          beamSamples[k].elevationOffsetRad), k);
            }
        }

        for (std::size_t sampleIndex = 0; sampleIndex < beamSamples.size();
             ++sampleIndex) {
            const BeamSample& sample = beamSamples[sampleIndex];
            const Ray& ray = rays[rayIndex];
            const double antennaGain = gains[sampleIndex];
            const RayTraceResult& traceResult = traceResults[rayIndex];

            double receivedPower = 0.0;

            if (traceResult.hit) {
                receivedPower = returnModel.calculate(
                    ray,
                    traceResult.surfaceHit,
                    antennaGain,
                    sample.solidAngleSr);

                const SurfaceHit& hit = traceResult.surfaceHit;
                const double rangeM = hit.distanceM;
                std::size_t pieces = 1;
                double spanM = 0.0;

                if (groundOn && areaDensity && isGround(hit.objectName)) {
                    const Vec3& n = hit.normal;
                    const Vec3& d = ray.direction;
                    const double nLen = std::sqrt(n.x * n.x + n.y * n.y + n.z * n.z);
                    const double dLen = std::sqrt(d.x * d.x + d.y * d.y + d.z * d.z);
                    // sin(grazing) = |n . d| for unit vectors
                    const double sinPsi = (nLen > 0.0 && dLen > 0.0)
                        ? std::clamp(std::abs(n.x * d.x + n.y * d.y + n.z * d.z) / (nLen * dLen), 1e-4, 1.0)
                        : 1.0;

                    // constant gamma: sigma = gamma d^2 Omega, in place of the scatter model
                    const double modelRcs = scattering_->radarCrossSectionM2(
                        {hit, ray.direction, {-ray.direction.x, -ray.direction.y, -ray.direction.z},
                         config_.carrierFrequencyHz, rangeM, sample.solidAngleSr});
                    const double groundRcs = groundGamma * rangeM * rangeM * sample.solidAngleSr;
                    receivedPower = modelRcs > 0.0 ? receivedPower * groundRcs / modelRcs : 0.0;

                    if (groundSpread && sample.elevationStepRad > 0.0) {
                        const double tanPsi = sinPsi / std::sqrt(std::max(1e-12, 1.0 - sinPsi * sinPsi));
                        spanM = std::min(groundConfig.maxSpreadM,
                                         rangeM * sample.elevationStepRad / std::max(tanPsi, 1e-4));
                        if (spanM > config_.rangeBinSizeM) {
                            pieces = std::min<std::size_t>(
                                400, static_cast<std::size_t>(std::ceil(spanM / (0.5 * config_.rangeBinSizeM))));
                        }
                    }
                }

                const double rangeOffset =
                    doppler_ ? doppler_->offsetM(hit.velocity, ray.direction) : 0.0;

                if (footprintOn && pieces == 1) {
                    const auto neighbourRange = [&](double da, double de) -> double {
                        const auto it = sampleAt.find(angleKey(sample.azimuthOffsetRad + da,
                                                               sample.elevationOffsetRad + de));
                        if (it == sampleAt.end()) {
                            return -1.0;
                        }
                        const RayTraceResult& other = traceResults[spokeFirstRay + it->second];
                        return other.hit ? other.surfaceHit.distanceM : -1.0;
                    };
                    FootprintNeighbours neighbours;
                    neighbours.azimuthLow = neighbourRange(-sample.azimuthStepRad, 0.0);
                    neighbours.azimuthHigh = neighbourRange(sample.azimuthStepRad, 0.0);
                    neighbours.elevationLow = neighbourRange(0.0, -sample.elevationStepRad);
                    neighbours.elevationHigh = neighbourRange(0.0, sample.elevationStepRad);
                    const double rayAzimuth = step.azimuthRad + sample.azimuthOffsetRad;
                    const double rayElevation = pose.pitchRad + sample.elevationOffsetRad;
                    const std::function<double(double, double)> traceRange =
                        [&](double da, double de) -> double {
                            Ray probe = ray;
                            probe.direction = math::directionFromAngles(rayAzimuth + da, rayElevation + de);
                            SurfaceHit probeHit;
                            return scene.traceNearest(probe, probeHit) ? probeHit.distanceM : -1.0;
                        };
                    footprintPieces(hit.normal,
                                    step.azimuthRad + sample.azimuthOffsetRad,
                                    pose.pitchRad + sample.elevationOffsetRad,
                                    sample.azimuthStepRad,
                                    sample.elevationStepRad,
                                    rangeM,
                                    ray.maxRangeM,
                                    config_.rangeBinSizeM,
                                    config_.footprintMaxPieces,
                                    areaDensity,
                                    neighbours,
                                    traceRange,
                                    footprint);
                }

                if (footprintOn && pieces == 1 && footprint.size() > 1 && areaDensity && !perTarget) {
                    for (const FootprintPiece& piece : footprint) {
                        const double binRange = piece.rangeM + rangeOffset;
                        const double power = receivedPower * piece.share;
                        if (!(binRange >= 0.0) || !(power > 0.0)) {
                            continue;
                        }
                        const auto slot = static_cast<std::size_t>(binRange / slotM);
                        if (slot >= slotCount) {
                            continue;
                        }
                        if (slotPower[slot] == 0.0) {
                            slotsUsed.push_back(slot);
                        }
                        slotPower[slot] += power;
                        slotRangePower[slot] += power * binRange;
                    }
                } else if (footprintOn && pieces == 1 && footprint.size() > 1) {
                    for (const FootprintPiece& piece : footprint) {
                        rangeContributions.push_back(
                            {piece.rangeM,
                             areaDensity ? receivedPower * piece.share : receivedPower,
                             areaDensity ? 1.0 : sample.weight * piece.share});
                        rangeContributions.back().rangeOffsetM = rangeOffset;

                        if (perTarget) {
                            contributionObjects.push_back(hit.objectId);
                        }
                    }
                } else for (std::size_t piece = 0; piece < pieces; ++piece) {
                    const double pieceRange = pieces == 1
                        ? rangeM
                        : rangeM - 0.5 * spanM + (static_cast<double>(piece) + 0.5) * spanM / static_cast<double>(pieces);
                    rangeContributions.push_back(
                        {pieceRange,
                         receivedPower / static_cast<double>(pieces),
                         areaDensity ? 1.0 : sample.weight});
                    rangeContributions.back().rangeOffsetM = rangeOffset;

                    if (perTarget) {
                        contributionObjects.push_back(hit.objectId);
                    }
                }
            }


            ++rayIndex;
        }

        if (!slotsUsed.empty()) {
            std::sort(slotsUsed.begin(), slotsUsed.end());
            for (const std::size_t slot : slotsUsed) {
                rangeContributions.push_back(
                    {slotRangePower[slot] / slotPower[slot], slotPower[slot], 1.0});
                slotPower[slot] = 0.0;
                slotRangePower[slot] = 0.0;
            }
            slotsUsed.clear();
        }

        if (multipath_) {
            const std::vector<RangeContribution>& bounced = multipathReturns[local];
            rangeContributions.insert(
                rangeContributions.end(), bounced.begin(), bounced.end());
        }

        if (perTarget) {
            normaliseWeightsPerObject(
                rangeContributions, contributionObjects, objectWeights);
        }

        frame.timing.hitCount += rangeContributions.size();
        frame.timing.returnPowerMs += millisecondsSince(stageStart);

        stageStart = Clock::now();
        measurement_->process(profile, rangeContributions);
        frame.timing.measurementMs += millisecondsSince(stageStart);

        // Lit review Sec. 6.1: PSF -> noise + clutter -> intensity mapping.
        stageStart = Clock::now();
        clutter_->apply(
            profile,
            {step.index, step.timestampSeconds, step.azimuthRad, sea});
        frame.timing.clutterMs += millisecondsSince(stageStart);

        stageStart = Clock::now();
        noise_->apply(profile, scanController.noiseContext(step));
        frame.timing.noiseMs += millisecondsSince(stageStart);

        frame.profiles.push_back(std::move(profile));
    }

    frame.timing.totalMs = millisecondsSince(scanStart);

    return frame;
}

// ============================================================
// CONFIG ACCESS
// ============================================================

const FmcwRadarConfig& FmcwRadar::config() const
{
    return config_;
}

double FmcwRadar::noiseFloorW() const
{
    return noise_->meanPowerW();
}

}  // namespace fmcw_radar
