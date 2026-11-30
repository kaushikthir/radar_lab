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
#include <stdexcept>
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
 * w_i <- w_i / sum of w_j over the contributions from the same object
 * (objects[i]). A handful of objects per azimuth, so a flat list.
 */
void normaliseWeightsPerObject(
    std::vector<RangeContribution>& contributions,
    const std::vector<std::int64_t>& objects,
    std::vector<std::pair<std::int64_t, double>>& sums)
{
    sums.clear();

    const auto sumFor = [&sums](std::int64_t object) -> double& {
        for (auto& entry : sums) {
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
    const IFmcwRadarScene& scene,
    const RadarPose& pose,
    double timestampSeconds,
    const SeaGeometry& sea) const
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
    const IFmcwRadarScene& scene,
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

                for (std::size_t piece = 0; piece < pieces; ++piece) {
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
