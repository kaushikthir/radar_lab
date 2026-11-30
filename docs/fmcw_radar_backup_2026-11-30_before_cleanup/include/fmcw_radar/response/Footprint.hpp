#pragma once

#include <cstddef>
#include <cstdint>
#include <functional>
#include <unordered_map>
#include <vector>

#include "fmcw_radar/FmcwRadarPrimitives.hpp"
#include "fmcw_radar/output/IMeasurementModel.hpp"

// LAB-FOOTPRINT: spread one ray's hit over the range its patch of
// surface covers. Used by EchoBuilder.

namespace fmcw_radar {

/*
 * The range pieces one ray's patch of directions covers on the surface it
 * hit (treated as flat). A side of the patch is only spread if the
 * neighbouring ray on that side hit the same surface, or probe rays
 * (traceRange) show where the surface ends. Nothing confirmed: one piece
 * at the hit range with share 1, same as footprint off.
 *
 * share: per-area scattering ("surf") gets (R / R_piece)^2 x patch fraction,
 * so nearer pieces get more power; whole-object RCS only moves the power
 * (shares sum to 1).
 */
struct FootprintPiece {
    double rangeM;
    double share;  // fraction of the ray's power at this range
};

// Hit ranges of the 4 neighbouring rays; -1 = missed or no neighbour.
struct FootprintNeighbours {
    double azimuthLow{-1.0};
    double azimuthHigh{-1.0};
    double elevationLow{-1.0};
    double elevationHigh{-1.0};
};

void footprintPieces(
    const Vec3& normal,
    double azimuthRad,
    double elevationRad,
    double azimuthStepRad,
    double elevationStepRad,
    double rangeM,
    double maxRangeM,
    double rangeBinM,
    std::size_t maxPieces,
    bool areaDensity,
    const FootprintNeighbours& neighbours,
    const std::function<double(double, double)>& traceRange,
    std::vector<FootprintPiece>& out);

// Finds a ray's already-traced neighbours in the same spoke (by direction).
class SpokeNeighbours {
public:
    void index(const std::vector<BeamSample>& samples);

    FootprintNeighbours around(const BeamSample& sample,
                               const std::vector<RayTraceResult>& traces) const;

private:
    // Hit range of the sample at (da, de) from this one; -1 if none or a miss.
    double rangeAt(const BeamSample& sample, double da, double de,
                   const std::vector<RayTraceResult>& traces) const;

    static std::uint64_t key(double azimuth, double elevation);

    std::unordered_map<std::uint64_t, std::size_t> sampleAt_;
};

// Speed-up for "surf": footprint pieces summed into 4 slots per range bin,
// then sent on as one echo per slot.
class FootprintSlotGrid {
public:
    static constexpr std::size_t kSubBins = 4;

    // enabled == false: no storage; add() must then not be called.
    FootprintSlotGrid(double rangeBinSizeM, double maxRangeM, bool enabled);

    // binRangeM includes the Doppler offset; out-of-range or empty pieces are dropped.
    void add(double binRangeM, double powerW);

    // One echo per used slot, in range order; empties the grid.
    void flushInto(std::vector<Echo>& out);

private:
    double slotM_;
    std::size_t slotCount_;
    std::vector<double> power_;
    std::vector<double> rangePower_;
    std::vector<std::size_t> used_;
};

}  // namespace fmcw_radar
