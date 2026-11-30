#pragma once

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

#include "fmcw_radar/FmcwRadarConfig.hpp"
#include "fmcw_radar/FmcwRadarPrimitives.hpp"
#include "fmcw_radar/IFmcwRadarScene.hpp"
#include "fmcw_radar/output/IMeasurementModel.hpp"
#include "fmcw_radar/response/Footprint.hpp"
#include "fmcw_radar/scan/ScanController.hpp"

namespace fmcw_radar {

class IScatterModel;
class RadarReturnModel;
class DopplerRangeBias;

/*
 * ScanFlags: a few yes/no settings that control how one ray hit becomes
 * range contributions (echo power at a range). They come from the config
 * and the scatter model. resolveScanFlags works them out once per scan,
 * so nothing re-reads the config for every hit.
 *
 * The name is misleading: none of this is about scanning. Only perTarget
 * is used outside SpokeReturns.
 *
 * What a contribution means: the measurement model adds
 *     receivedPowerW * sampleWeight
 * into the range bin at rangeM. sampleWeight is how much that ray counts.
 * These flags decide the power, the weight, and whether one hit is split
 * over several ranges.
 *
 * Tags (EXT-MPATH, LAB-GROUND, ...) are explained at the top of
 * fmcw_radar.cpp.
 */
struct ScanFlags {
    // Does the scatter model give RCS per square metre of surface
    // (sigma0)? True for "surf".
    // true:  each ray's power is already for its own patch of surface,
    //        so each ray counts in full: sampleWeight = 1.
    // false: the model gives one RCS for the whole object ("constant_rcs",
    //        "aspect_rcs"), so each ray gets only its share of it:
    //        sampleWeight = BeamSample::weight (the weights of one beam
    //        add up to 1).
    bool areaDensity{false};

    // Aspect RCS ("aspect_rcs") only. The RCS is for the whole ship. A ship
    // hit by more rays must not look brighter, so after collect() the
    // weights of all rays that hit the same object in this spoke are
    // rescaled to add up to 1:
    //     w_i <- w_i / (sum of w_j over that object)   (lit review eq. 5.18)
    // For this, SpokeReturns records which object each contribution came
    // from (objects()).
    bool perTarget{false};

    // LAB-GROUND. On when ground is enabled and some objects are named as
    // ground. Hits on those objects ignore the scatter model and use a
    // fixed ground brightness instead ("constant gamma"):
    //     sigma = gamma * R^2 * Omega   (R = range, Omega = ray's solid angle)
    // Only used with "surf" (areaDensity). With the other models it is set
    // but has no effect.
    bool ground{false};

    // LAB-GROUND. Spread each ground hit evenly over the range its ray
    // covers on the ground, instead of putting it all at one range. This
    // hides the rings that fixed ray tilts leave on flat ground. Off with
    // coherent accumulation (a smeared echo has no single phase).
    bool groundSpread{false};

    // LAB-GROUND. The ground brightness gamma, converted from dB to a
    // plain ratio. A number, not a switch.
    double groundGamma{0.0};

    // LAB-FOOTPRINT (footprint_spread). Each ray stands for a small patch
    // of directions, and on a slanted surface that patch covers a range of
    // distances. Spread the hit over that range instead of one point (see
    // footprintPieces in Footprint.hpp). Not used on a ground hit that
    // groundSpread already spread.
    bool footprint{false};

    // LAB-FOOTPRINT speed-up, on when footprint && areaDensity && !perTarget.
    // Instead of one contribution per footprint piece (there can be many),
    // pieces are added into small range slots for the spoke and sent on as
    // one contribution per slot at the end of collect(). A slot only keeps
    // a power total, so it needs sampleWeight = 1 (areaDensity) and can't
    // remember which object a piece came from (so not with perTarget).
    bool footprintSlots{false};
};

ScanFlags resolveScanFlags(const FmcwRadarConfig& config, const IScatterModel& scattering);

/*
 * SpokeView: what collect() needs to see of one spoke.
 *
 * rays and traces hold every ray of the whole scan, all spokes one after
 * another. This spoke's rays start at firstRay. Its beam sample s matches
 * rays[firstRay + s], traces[firstRay + s] (that ray's hit, if any) and
 * gains[s] (antenna gain in that sample's direction).
 */
struct SpokeView {
    const ScanStep& step;
    const std::vector<BeamSample>& samples;
    const std::vector<double>& gains;           // antenna power gain per sample
    const std::vector<Ray>& rays;               // whole batch
    const std::vector<RayTraceResult>& traces;  // whole batch
    std::size_t firstRay;                       // this spoke's first ray in rays/traces
};

/*
 * SpokeReturns: for one spoke, turns the rays that hit something into a
 * list of RangeContributions (power at a range). The measurement model
 * then bins that list into the spoke's range profile. One SpokeReturns is
 * made per scan; collect() is called once per spoke. Multipath echoes are
 * not made here; scanAzimuths adds them afterwards.
 *
 * For each ray that hit something (addHit); misses add nothing:
 *   1. Power: RadarReturnModel::calculate, the radar equation for this
 *      hit, with the antenna gain and solid angle of the ray's sample.
 *   2. LAB-GROUND: if the hit is on a ground object, swap in the fixed
 *      ground brightness and work out how much range the ray covers.
 *   3. EXT-DOPPLER: if the object moves, shift which range bin the echo
 *      lands in. The power is unchanged.
 *   4. Put the power into range. The first rule that applies wins:
 *      - LAB-FOOTPRINT, and the ray's patch covers more than one range
 *        piece: one contribution per piece (or into the slots);
 *      - LAB-GROUND spread over more than one range bin: equal shares
 *        across that span;
 *      - otherwise: one contribution at the hit range.
 *
 * ScanFlags explains each switch.
 *
 * Its buffers are reused from spoke to spoke. It only holds references,
 * so everything passed to the constructor must stay alive while it's used.
 */
class SpokeReturns {
public:
    SpokeReturns(const FmcwRadarConfig& config,
                 const ScanFlags& flags,
                 const IScatterModel& scattering,
                 const RadarReturnModel& returnModel,
                 const DopplerRangeBias* doppler,  // null when off
                 const IFmcwRadarScene& scene,
                 const RadarPose& pose,
                 std::size_t expectedContributions);

    // This spoke's contributions. The returned buffer is overwritten by
    // the next collect() call.
    std::vector<RangeContribution>& collect(const SpokeView& spoke);

    // perTarget only: objects()[i] is the scene object id that
    // contribution i came from. Empty otherwise.
    const std::vector<std::int64_t>& objects() const { return objects_; }

private:
    // One hit's power and how many range pieces it splits into. Without
    // LAB-GROUND this is just {return-model power, 0, 1}.
    struct GroundReturn {
        double powerW;       // received power of the whole hit [W]
        double spanM;        // LAB-GROUND spread: range covered on the ground [m]
        std::size_t pieces;  // 1: not spread, lands at the hit range
    };

    // Beam sample s of this spoke hit something: steps 1-4 above.
    void addHit(const SpokeView& spoke, std::size_t s);

    GroundReturn groundReturn(const Ray& ray, const SurfaceHit& hit,
                              const BeamSample& sample, double powerW) const;

    // LAB-FOOTPRINT: fills footprint_ with the pieces of the ray's patch.
    void computeFootprint(const SpokeView& spoke, const Ray& ray,
                          const SurfaceHit& hit, const BeamSample& sample);

    void addFootprint(double powerW, double rangeOffsetM,
                      const BeamSample& sample, const SurfaceHit& hit);

    void addGroundSpread(const GroundReturn& ret, double rangeM, double rangeOffsetM,
                         const BeamSample& sample, const SurfaceHit& hit);

    // Appends c, and with perTarget the hit's object id to objects_.
    void add(const RangeContribution& c, const SurfaceHit& hit);

    bool isGround(const std::string& objectName) const;

    const FmcwRadarConfig& config_;
    const ScanFlags& flags_;
    const IScatterModel& scattering_;
    const RadarReturnModel& returnModel_;
    const DopplerRangeBias* doppler_;
    const IFmcwRadarScene& scene_;
    const RadarPose& pose_;

    // LAB-FOOTPRINT: pieces of the hit being processed (reused per hit).
    std::vector<FootprintPiece> footprint_;

    // LAB-FOOTPRINT: this spoke's samples indexed by direction, so a ray's
    // already-traced neighbours can confirm the surface continues.
    SpokeNeighbours neighbours_;

    // footprintSlots: per-spoke range grid, flushed at the end of collect().
    FootprintSlotGrid slots_;

    // What collect() returns, and the object of each entry (perTarget).
    std::vector<RangeContribution> contributions_;
    std::vector<std::int64_t> objects_;
};

}  // namespace fmcw_radar
