#include "fmcw_radar/fmcw_radar.hpp"

#include <chrono>
#include <cstdint>
#include <fmcw_radar/config/ConfigLoader.hpp>
#include <fmcw_radar/config/ConfigValidation.hpp>
#include <fmcw_radar/factory/ModelFactory.hpp>
#include <fmcw_radar/output/RangeBinner.hpp>
#include <fmcw_radar/math/RadarMath.hpp>
#include <fmcw_radar/response/RadarReturnModel.hpp>
#include <fmcw_radar/response/SpokeReturns.hpp>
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

/*
 * Tags used in comments across the library:
 *   EXT-...  a model extension from the lit review (Tables 4-5, Sec. 5.3),
 *            switched on in radar.json.
 *   LAB-...  lab-only experiment, not in the LOTUSim src copy.
 *
 *   RCS            radar cross section: how big an object looks to the
 *                  radar, in m^2. sigma0 is RCS per m^2 of surface.
 *   EXT-SURF       "surf" scattering: every surface gives RCS per m^2,
 *                  brightest where it faces the radar (eq. 47-48).
 *   aspect RCS     "aspect_rcs" scattering: each ship has one RCS, read
 *                  from a table by the angle the radar sees it from
 *                  (bow-on, side-on, ...), and shared over the rays that
 *                  hit it (eq. 5.17-5.18). Used instead of EXT-SURF.
 *   EXT-ANT        measured antenna pattern (e.g. "mas10_estimated").
 *   EXT-DOPPLER    a moving target's echo lands slightly off in range
 *                  (FMCW range-Doppler coupling). Moves the bin, not the
 *                  power.
 *   EXT-MPATH      multipath: echoes that bounce off the sea or other
 *                  objects on the way out or back.
 *   EXT-WEATHER    rain/fog loss along the path.
 *   EXT-PHASE      keep each echo's carrier phase, -4 pi R / lambda.
 *   EXT-COHERENT   add echoes with their phase, so they can cancel or
 *                  reinforce (speckle). Needs EXT-PHASE.
 *   EXT-PSF        range blur: how one point target spreads over range
 *                  bins (e.g. the measured MAS10 response).
 *   EXT-CLUTTER    sea clutter, added to the finished range profile. The
 *                  sea itself is not ray traced.
 *   LAB-GROUND     named ground objects get a fixed brightness (constant
 *                  gamma) and can have each hit spread over range.
 *   LAB-FOOTPRINT  each hit is spread over the range its ray's patch of
 *                  surface covers.
 */

namespace fmcw_radar {

namespace {

using Clock = std::chrono::steady_clock;

double millisecondsSince(Clock::time_point start)
{
    return std::chrono::duration<double, std::milli>(Clock::now() - start)
        .count();
}

/*
 * Times consecutive stages: lap(sink) adds the time since the previous
 * lap (or construction) to sink.
 */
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

/*
 * w_i <- w_i / sum of w_j over the contributions from the same object
 * (objects[i]). A handful of objects per azimuth, so a flat list.
 *
 * contributions: everything SpokeReturns::collect produced for the current
 * spoke. Each entry is one piece of one ray's echo at one range. It is one
 * per hit normally, or several when footprint or ground spreading split
 * the hit. objects[i] is the scene object entry i came from.
 * sums: scratch buffer, cleared on entry.
 *
 * Afterwards the weights of each object's entries sum to 1, so an object
 * contributes its whole-target RCS once, however many rays hit it.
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

/*
 * Step 2 of a scan: hand every ray to the host's ray tracer in one call.
 * traces[i] is the nearest hit of rays[i].
 */
std::vector<RayTraceResult> traceAllRays(const IFmcwRadarScene& scene,
                                         const std::vector<Ray>& rays)
{
    std::vector<RayTraceResult> traces = scene.traceNearestBatch(rays);

    if (traces.size() != rays.size()) {
        throw std::runtime_error(
            "Scene batch result count does not match radar ray count");
    }

    return traces;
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

/*
 * Spoke: one azimuth step of the rotation, i.e. one radial line on the
 * PPI ("spoke" is the marine-radar word). The antenna lobe it fires is
 * the beam (BeamSample, BeamGeometry), sampled by many rays. Each spoke
 * produces one AzimuthProfile.
 */
struct FmcwRadar::Spoke {
    ScanStep step;            // azimuth index, beam azimuth, timestamp
    AzimuthProfile profile;   // the output range bins, filled in step 4
    std::size_t firstRay{0};  // its first ray in SpokeBatch::rays / traces
};

/*
 * What a scan call generates up front: the spokes, their beam samples,
 * and every ray as one batch for the scene backend.
 */
struct FmcwRadar::SpokeBatch {
    std::vector<Spoke> spokes;

    // Grid: every spoke uses the radar's fixed samples and gains (one
    // pattern of offsets around boresight, made at construction).
    // Targeted: each spoke has its own samples, aimed at the scene's
    // target bounds, and its own gains.
    // samples(k) / gains(k) hide which one is in use.
    bool targeted{false};
    const std::vector<BeamSample>* gridSamples{nullptr};
    const std::vector<double>* gridGains{nullptr};
    std::vector<std::vector<BeamSample>> perSpokeSamples;
    std::vector<std::vector<double>> perSpokeGains;

    // Every ray of every spoke, in spoke order, and the nearest hit of
    // each (traces[i] belongs to rays[i]).
    std::vector<Ray> rays;
    std::vector<RayTraceResult> traces;

    // EXT-MPATH: bounce and sea-mirror returns per spoke; empty when off.
    std::vector<std::vector<RangeContribution>> multipath;

    const std::vector<BeamSample>& samples(std::size_t k) const
    {
        return targeted ? perSpokeSamples[k] : *gridSamples;
    }

    const std::vector<double>& gains(std::size_t k) const
    {
        return targeted ? perSpokeGains[k] : *gridGains;
    }
};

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

/*
 * The tools one scan call needs, built once at the start of the call and
 * dropped at the end. SpokeReturns keeps references to flags and
 * returnModel, so a ScanTools is built in place and never copied or moved.
 */
struct FmcwRadar::ScanTools {
    ScanTools(const FmcwRadarConfig& config,
              const IPropagationModel& propagation,
              const IScatterModel& scattering,
              const DopplerRangeBias* doppler,
              const IFmcwRadarScene& scene,
              const RadarPose& pose,
              std::size_t raysPerSpoke)
        : flags(resolveScanFlags(config, scattering)),
          scanController(config),
          returnModel(config, propagation, scattering),
          returns(config, flags, scattering, returnModel, doppler, scene, pose, raysPerSpoke)
    {
    }

    ScanTools(const ScanTools&) = delete;
    ScanTools& operator=(const ScanTools&) = delete;

    // Which optional features are on (footprint, ground, per-target RCS...).
    // Only flags.perTarget is used in this file; see SpokeReturns.hpp.
    const ScanFlags flags;

    // Spoke k -> its azimuth and timestamp (ScanStep), and the noise context.
    const ScanController scanController;

    // The radar equation for one hit: propagation loss x scatter model RCS.
    const RadarReturnModel returnModel;

    // Turns one spoke's hits into echoes {range, power, weight}.
    // Called once per spoke; reuses its buffers.
    SpokeReturns returns;

    // Scratch for normaliseWeightsPerObject (aspect RCS), reused per spoke.
    std::vector<std::pair<std::int64_t, double>> objectWeights;
};

/*
 * One rotation, or part of one, in four steps:
 *
 *   1. make every ray of every spoke            generateSpokes()
 *   2. ask the host what each ray hits          traceAllRays()
 *   3. add sea/bounce echoes (EXT-MPATH, opt.)  traceMultipath()
 *   4. per spoke: hits -> echoes -> range bins  finishSpoke()
 *
 * Steps 1-2 work on all spokes at once so the host can trace every ray in
 * one batch (threads/GPU). Step 4 then goes back through the spokes one
 * by one, each reading its own slice of the ray and hit lists.
 */
RadarFrame FmcwRadar::scanAzimuths(
    const IFmcwRadarScene& scene, //give scan access to a scene that exists somewhere else
    const RadarPose& pose,
    double rotationStartSeconds, //simulated time
    std::size_t firstAzimuth,
    std::size_t count,
    const SeaGeometry& sea) const
{
    checkAzimuthRange(firstAzimuth, count);

    const Clock::time_point scanStart = Clock::now();  // wall clock, for timing only

    RadarFrame frame;
    frame.startTimestampSeconds = rotationStartSeconds;
    frame.profiles.reserve(count);
    
    //bundle scan reated settings into an objct
    ScanTools tools(config_, *propagation_, *scattering_, doppler_.get(),
                    scene, pose, sampler_->samples().size());

    const std::vector<TargetBound> bounds = targetBoundsFor(scene);

    //ignore, for debug  
    Stopwatch watch;

    // 1. Every spoke: direction, time, empty bins, and its fan of rays.
    SpokeBatch batch = generateSpokes(bounds, pose, rotationStartSeconds,
                                      firstAzimuth, count, tools.scanController);
    watch.lap(frame.timing.rayGenerationMs);
    frame.timing.rayCount = batch.rays.size();

    // 2. The host's nearest hit for every ray (traces[i] belongs to rays[i]).
    batch.traces = traceAllRays(scene, batch.rays);
    watch.lap(frame.timing.intersectionMs);

    // 3. EXT-MPATH: sea-mirror and bounce echoes. Does nothing when off.
    traceMultipath(scene, pose, sea, tools.returnModel, batch);

    // 4. Each spoke's hits become one filled row of range bins.
    for (std::size_t k = 0; k < batch.spokes.size(); ++k) {
        frame.profiles.push_back(finishSpoke(k, batch, tools, sea, frame.timing));
    }

    frame.timing.totalMs = millisecondsSince(scanStart);

    return frame;
}

void FmcwRadar::checkAzimuthRange(std::size_t firstAzimuth, std::size_t count) const
{
    if (firstAzimuth > config_.azimuthCount ||
        count > config_.azimuthCount - firstAzimuth) {
        throw std::out_of_range("Azimuth range exceeds azimuth_count");
    }
}

/*
 * Targeted sampling aims each spoke's rays at the scene's targets
 * (bounding spheres) instead of the fixed grid. Empty when the mode is
 * "grid" or the scene reports no targets; generateSpokes then uses the grid.
 */
std::vector<TargetBound> FmcwRadar::targetBoundsFor(const IFmcwRadarScene& scene) const
{
    if (config_.samplingMode != "targeted") {
        return {};
    }
    return scene.targetBounds();
}

/*
 * Step 4 for spoke k: its hits -> echoes {range, power} -> its range bins,
 * then clutter and noise. Returns the finished row (AzimuthProfile).
 */
AzimuthProfile FmcwRadar::finishSpoke(
    std::size_t k,
    SpokeBatch& batch,
    ScanTools& tools,
    const SeaGeometry& sea,
    ScanTiming& timing) const
{
    Spoke& spoke = batch.spokes[k];
    Stopwatch watch;

    // 4a. Direct hits of this spoke's rays -> echoes. collect() runs the
    //     radar equation (RadarReturnModel::calculate) on every hit.
    const SpokeView thisSpoke{spoke.step,
                              batch.samples(k),
                              batch.gains(k),
                              batch.rays,
                              batch.traces,
                              spoke.firstRay};
    std::vector<RangeContribution>& echoes = tools.returns.collect(thisSpoke);

    // 4b. EXT-MPATH: this spoke's bounce and sea-mirror echoes from step 3.
    if (multipath_) {
        echoes.insert(echoes.end(), batch.multipath[k].begin(), batch.multipath[k].end());
    }

    // 4c. Aspect RCS: a ship's table RCS is for the whole ship, so share it
    //     over the rays that hit it (else more rays = brighter ship).
    //     Multipath is never on with aspect_rcs (config check), so echoes
    //     and objects() have the same length.
    if (tools.flags.perTarget) {
        normaliseWeightsPerObject(echoes, tools.returns.objects(), tools.objectWeights);
    }
    timing.hitCount += echoes.size();
    watch.lap(timing.returnPowerMs);

    // 4d. Echoes -> range bins (with the range blur / PSF when configured).
    measurement_->process(spoke.profile, echoes);
    watch.lap(timing.measurementMs);

    // 4e. Sea clutter, then receiver noise, added to the bins.
    ClutterContext clutterContext;
    clutterContext.azimuthIndex = spoke.step.index;
    clutterContext.timestampSeconds = spoke.step.timestampSeconds;
    clutterContext.azimuthRad = spoke.step.azimuthRad;
    clutterContext.sea = sea;
    clutter_->apply(spoke.profile, clutterContext);
    watch.lap(timing.clutterMs);

    noise_->apply(spoke.profile, tools.scanController.noiseContext(spoke.step));
    watch.lap(timing.noiseMs);

    return std::move(spoke.profile);
}

FmcwRadar::SpokeBatch FmcwRadar::generateSpokes(
    const std::vector<TargetBound>& bounds,
    const RadarPose& pose,
    double rotationStartSeconds,
    std::size_t firstAzimuth,
    std::size_t count,
    const ScanController& scanController) const
{
    SpokeBatch batch;
    batch.targeted = !bounds.empty();
    batch.gridSamples = &sampler_->samples();
    batch.gridGains = &sampleGains_;

    // Targeted rays cover the scene's targets within the grid's window.
    SamplingWindow window;
    window.halfAzimuthRad = math::degToRad(config_.horizontalSampleSpanDeg);
    window.halfElevationRad = math::degToRad(config_.verticalSampleSpanDeg);
    window.gridAzimuthStepRad =
        2.0 * window.halfAzimuthRad / static_cast<double>(config_.horizontalSamples);
    window.gridElevationStepRad =
        2.0 * window.halfElevationRad / static_cast<double>(config_.verticalSamples);
    window.solidAngleSr = windowSolidAngleSr_;

    const RangeBinner rangeBinner(config_);
    const BeamGeometry beamGeometry(config_);

    batch.spokes.reserve(count);
    batch.rays.reserve(batch.targeted ? count * 1024 : count * batch.gridSamples->size());

    for (std::size_t k = 0; k < count; ++k) {
        const std::size_t azimuthIndex = firstAzimuth + k;

        Spoke& spoke = batch.spokes.emplace_back();
        spoke.step = scanController.step(azimuthIndex, pose, rotationStartSeconds);
        spoke.profile = rangeBinner.makeProfile(spoke.step.azimuthRad, spoke.step.timestampSeconds);
        spoke.profile.azimuthIndex = azimuthIndex;
        spoke.firstRay = batch.rays.size();

        if (batch.targeted) {
            const std::vector<BeamSample>& samples = batch.perSpokeSamples.emplace_back(
                targetedSamples(bounds, spoke.step.azimuthRad, pose.pitchRad, window,
                                config_.targetRaySpacingM, config_.maxTargetedRaysPerAzimuth));
            std::vector<double>& gains = batch.perSpokeGains.emplace_back();
            gains.reserve(samples.size());
            for (const BeamSample& sample : samples) {
                gains.push_back(antenna_->powerGain(sample.azimuthOffsetRad, sample.elevationOffsetRad));
            }
        }

        for (const BeamSample& sample : batch.samples(k)) {
            batch.rays.push_back(beamGeometry.makeRay(pose, spoke.step.azimuthRad, sample));
        }
    }

    return batch;
}

void FmcwRadar::traceMultipath(
    const IFmcwRadarScene& scene,
    const RadarPose& pose,
    const SeaGeometry& sea,
    const RadarReturnModel& returnModel,
    SpokeBatch& batch) const
{
    if (!multipath_) {
        return;
    }

    std::vector<MultipathTracer::PrimaryRay> primary;
    primary.reserve(batch.rays.size());

    for (std::size_t k = 0; k < batch.spokes.size(); ++k) {
        const std::vector<BeamSample>& samples = batch.samples(k);
        const std::vector<double>& gains = batch.gains(k);
        for (std::size_t s = 0; s < samples.size(); ++s) {
            primary.push_back({k, batch.spokes[k].step.azimuthRad, gains[s],
                               samples[s].weight, samples[s].solidAngleSr});
        }
    }

    const double seaHeightM = sea.radarHeightM > 0.0
                                  ? sea.radarHeightM
                                  : config_.multipath.seaRadarHeightM;

    batch.multipath.resize(batch.spokes.size());
    multipath_->trace(scene, pose, seaHeightM, returnModel, scattering_->isAreaDensity(),
                      batch.rays, batch.traces, primary, batch.multipath);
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