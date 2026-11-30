#include "fmcw_radar/fmcw_radar.hpp"

#include <chrono>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <utility>
#include <vector>

#include <fmcw_radar/antenna/IAntennaPattern.hpp>
#include <fmcw_radar/clutter/IClutterModel.hpp>
#include <fmcw_radar/config/ConfigLoader.hpp>
#include <fmcw_radar/config/ConfigValidation.hpp>
#include <fmcw_radar/factory/ModelFactory.hpp>
#include <fmcw_radar/math/RadarMath.hpp>
#include <fmcw_radar/noise/INoiseModel.hpp>
#include <fmcw_radar/response/RadarEquation.hpp>
#include <fmcw_radar/sampling/IBeamSampler.hpp>
#include <fmcw_radar/sampling/TargetedSampler.hpp>
#include <fmcw_radar/scattering/IScatterModel.hpp>

/*
 * The radar's main loop. Per spoke:
 *   1. plan    azimuth, timestamp, empty range bins
 *   2. rays    fan of directions around the beam centre
 *   3. trace   host scene returns each ray's nearest hit
 *   4. echoes  radar equation per hit -> {range, power, weight}
 *   5. bins    echoes added into the spoke's range bins
 * Then clutter and noise on every spoke.
 *
 * Frame: +X right, +Y up, -Z forward. Azimuth clockwise from forward.
 *
 * Types:
 *   RayDirection    one ray's angle off the beam centre (+ weight, solid angle)
 *   Echo            power at a range. Binned power = power * weight
 *                   (weight 1 for surf, the ray's RCS share otherwise)
 *   AzimuthProfile  one spoke: index, azimuth, time, bins[i] = W in cell i
 *   RadarFrame      one scan call: a profile per spoke, plus timing
 *
 * Tags: EXT-* = lit review extension (radar.json switch).
 *   EXT-SURF     RCS per m^2          EXT-PSF       range blur
 *   EXT-ANT      measured antenna     EXT-CLUTTER   sea clutter
 *   aspect RCS   one RCS per ship, from an angle table
 */

namespace fmcw_radar {

namespace {

using Clock = std::chrono::steady_clock;

double millisecondsSince(Clock::time_point start)
{
    return std::chrono::duration<double, std::milli>(Clock::now() - start).count();
}

// Debug timing only. lap(x) adds the time since the last lap to x.
class Stopwatch {
public:
    void lap(double& sinkMs)
    {
        sinkMs += millisecondsSince(last_);
        last_ = Clock::now();
    }

private:
    Clock::time_point last_{Clock::now()};
};

// Aspect RCS: a ship's RCS is for the whole ship, so its echoes' weights are
// rescaled to sum to 1 (else more rays = brighter ship). objects[i] is the
// ship echo i came from.
void shareRcsPerObject(std::vector<Echo>& echoes,
                       const std::vector<std::int64_t>& objects,
                       std::vector<std::pair<std::int64_t, double>>& sums)
{
    sums.clear();

    // Running weight total of one object (added on first use).
    const auto sumFor = [&sums](std::int64_t object) -> double& {
        for (auto& entry : sums) {
            if (entry.first == object) {
                return entry.second;
            }
        }
        return sums.emplace_back(object, 0.0).second;
    };

    for (std::size_t i = 0; i < echoes.size(); ++i) {
        sumFor(objects[i]) += echoes[i].sampleWeight;
    }
    for (std::size_t i = 0; i < echoes.size(); ++i) {
        const double total = sumFor(objects[i]);
        echoes[i].sampleWeight = total > 0.0 ? echoes[i].sampleWeight / total : 0.0;
    }
}

}  // namespace

// ============================================================
// BUILD THE RADAR (once)
// ============================================================

FmcwRadar::FmcwRadar(const std::string& configFile)
    : FmcwRadar(loadRadarConfig(configFile))
{
}

// Validate the config, then build the models.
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

    // Grid's total solid angle; targeted ray weights are scaled to it.
    for (const RayDirection& direction : sampler_->directions()) {
        gridSolidAngleSr_ += direction.solidAngleSr;
    }
}

FmcwRadar::~FmcwRadar() = default;
FmcwRadar::FmcwRadar(FmcwRadar&&) noexcept = default;
FmcwRadar& FmcwRadar::operator=(FmcwRadar&&) noexcept = default;

// ============================================================
// SCAN (once per rotation)
// ============================================================

RadarFrame FmcwRadar::scan(
    const IFmcwRadarScene& scene, //the 3D world  ------->  questionable DESIGN, EXPECTS EXTERNAL PROGRAMME TO EXTEND THIS TO ACCOMODATE SCENE GEOMETRY
    const RadarPose& pose, // the xyz and pitch and roll
    double timestampSeconds, //time when rotation starts, each spoke gets its own timestamp.
    const SeaGeometry& sea) const // used by clutter generator? same info as radarpose  <--- BAD DESIGN, QUIET INCONSISTENCY
{
    return scanAzimuths(scene, pose, timestampSeconds, 0, config_.azimuthCount, sea);
}

/*
 * For each spoke:
 *   1. plan it          direction, time, empty bins
 *   2. make its rays    grid, or aimed at the scene's targets
 *   3. trace them       the host says what each ray hit
 *   4. hits -> echoes   radar equation per hit
 *   5. echoes -> bins   one row of the image
 * Then clutter and noise on every row.
 */
RadarFrame FmcwRadar::scanAzimuths(
    const IFmcwRadarScene& scene,
    const RadarPose& pose,
    double rotationStartSeconds,
    std::size_t firstAzimuth,
    std::size_t count,
    const SeaGeometry& sea) const
{
    if (firstAzimuth > config_.azimuthCount || count > config_.azimuthCount - firstAzimuth) {
        throw std::out_of_range("Azimuth range exceeds azimuth_count");
    }

    const Clock::time_point scanStart = Clock::now();  // wall clock, timing only

    // Output: one profile per spoke, plus timing.
    RadarFrame frame;
    frame.startTimestampSeconds = rotationStartSeconds;
    frame.profiles.reserve(count);

    // Pr per hit: bundles Pt, G, Ae + antenna, propagation, scattering.
    const RadarEquation radarEquation(config_, *antenna_, *propagation_, *scattering_);

    // Echo weights: surf = 1 per ray; aspect RCS = ship's RCS shared over its echoes.
    const bool surf = scattering_->isAreaDensity();
    const bool aspectRcs = scattering_->isPerTarget();
    std::vector<std::pair<std::int64_t, double>> objectWeights;  // aspect RCS scratch

    // Targeted mode: spheres to aim rays at. Empty -> fixed grid (or grid mode).
    const std::vector<TargetBound> targets =
        config_.samplingMode == "targeted" ? scene.targetBounds() : std::vector<TargetBound>{};

    // Beam box per spoke (±2.7° x ±8°): targeted rays stay inside it, no sparser than the grid.
    SamplingWindow window;
    window.halfAzimuthRad = math::degToRad(config_.horizontalSampleSpanDeg);
    window.halfElevationRad = math::degToRad(config_.verticalSampleSpanDeg);
    window.gridAzimuthStepRad = 2.0 * window.halfAzimuthRad / static_cast<double>(config_.horizontalSamples);
    window.gridElevationStepRad = 2.0 * window.halfElevationRad / static_cast<double>(config_.verticalSamples);
    window.solidAngleSr = gridSolidAngleSr_;

    const double N = static_cast<double>(config_.azimuthCount);           // 400 spokes per rotation
    const double rotationPeriod = 1.0 / config_.rotationRateHz;           // 0.5 s per rotation
    const std::size_t binCount =
        static_cast<std::size_t>(std::ceil(config_.maxRangeM / config_.rangeBinSizeM));  // 6452

    // Per spoke k: plan -> rays -> trace -> echoes -> bins.
    for (std::size_t k = firstAzimuth; k < firstAzimuth + count; ++k) {
        Stopwatch watch;

        // 1. Plan: the spoke's output row.
        AzimuthProfile spoke;
        spoke.azimuthIndex = k;
        spoke.azimuthRad = pose.yawRad + 2.0 * math::PI * static_cast<double>(k) / N;  // where the beam points
        spoke.timestampSeconds = rotationStartSeconds + rotationPeriod * static_cast<double>(k) / N;  // when spoke k is taken
        spoke.bins.assign(binCount, 0.0);  // empty range bins, filled in step 5

        // 2. Rays: spread around the beam centre to cover the beam.
        //    2a. angles off the centre: aimed at ships (targeted) or the fixed 55x81 grid


        // One ray's angle off the beam centre, plus what the radar equation needs.
        // struct RayDirection {
        //     double azimuthOffsetRad;    // left/right of the spoke centre [rad]
        //     double elevationOffsetRad;  // up/down of the beam centre [rad]
        //     double weight;              // ray's share of a target; all rays sum to 1 (constant/aspect RCS)
        //     double solidAngleSr;        // patch of beam this ray covers [sr]: d_az * d_el * cos(el)
        // };


        std::vector<RayDirection> targeted;  // this spoke's aimed angles (targeted mode only)
        if (!targets.empty()) {
            targeted = targetedDirections(targets, spoke.azimuthRad, pose.pitchRad, window,
                                       config_.targetRaySpacingM, config_.maxTargetedRaysPerAzimuth);
        }
        const std::vector<RayDirection>& directions = targets.empty() ? sampler_->directions() : targeted;

        //    2b. one ray per angle: from the radar, at centre + angle, out to max range
        std::vector<Ray> rays;
        rays.reserve(directions.size());
        for (const RayDirection& direction : directions) {
            Ray ray;
            ray.origin = pose.position;
            ray.direction = math::directionFromAngles(spoke.azimuthRad + direction.azimuthOffsetRad,
                                                      pose.pitchRad + direction.elevationOffsetRad);
            ray.maxRangeM = config_.maxRangeM;
            rays.push_back(ray);
        }
        frame.timing.rayCount += rays.size();
        watch.lap(frame.timing.rayGenerationMs);

        // 3. Trace: host returns each ray's nearest hit. hits[i] belongs to rays[i].
        std::vector<RayTraceResult> hits = scene.traceNearestBatch(rays);
        if (hits.size() != rays.size()) {
            throw std::runtime_error("Scene batch result count does not match radar ray count");
        }
        watch.lap(frame.timing.intersectionMs);

        // 4. Echoes: one per hit {range, Pr, weight}.
        std::vector<Echo> echoes;
        std::vector<std::int64_t> objects;  // aspect RCS: ship of each echo
        for (std::size_t i = 0; i < rays.size(); ++i) {
            if (!hits[i].hit) {
                continue;  // miss: no echo
            }
            const SurfaceHit& hit = hits[i].surfaceHit;

            // Fill this hit's echo.
            Echo echo;
            echo.rangeM = hit.distanceM;
            echo.receivedPowerW = radarEquation.receivedPower(rays[i], hit, directions[i]);
            echo.sampleWeight = surf ? 1.0 : directions[i].weight;

            echoes.push_back(echo);
            if (aspectRcs) {
                objects.push_back(hit.objectId);
            }
        }
        if (aspectRcs) {  // rescale weights so each ship sums to 1
            shareRcsPerObject(echoes, objects, objectWeights);
        }
        frame.timing.hitCount += echoes.size();  // counts echoes
        watch.lap(frame.timing.returnPowerMs);

        // 5. Bins: adds power x weight into spoke.bins, with PSF blur if set.
        measurement_->process(spoke, echoes);
        watch.lap(frame.timing.measurementMs);

        frame.profiles.push_back(std::move(spoke));  // finished row
    }

    // After all spokes: add sea clutter, then noise, to every row's bins.
    Stopwatch watch;
    for (AzimuthProfile& profile : frame.profiles) {
        clutter_->apply(profile, sea);
    }
    watch.lap(frame.timing.clutterMs);
    for (AzimuthProfile& profile : frame.profiles) {
        noise_->apply(profile);
    }
    watch.lap(frame.timing.noiseMs);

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
