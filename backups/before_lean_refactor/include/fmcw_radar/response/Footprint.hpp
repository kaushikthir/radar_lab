#pragma once

#include <cstddef>
#include <cstdint>
#include <functional>
#include <unordered_map>
#include <vector>

#include "fmcw_radar/FmcwRadarPrimitives.hpp"
#include "fmcw_radar/output/IMeasurementModel.hpp"

/*
 * LAB-FOOTPRINT (lab only, not in src/): spreading one ray's hit over the
 * range its patch of directions covers. Used by SpokeReturns.
 */

namespace fmcw_radar {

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

/*
 * One spoke's beam samples keyed by direction, so the already-traced
 * neighbours of a ray (one sample step away) can be found. Directions are
 * quantised to 1e-8 rad: the samplers compute neighbours' angles as
 * centre +- step, equal to well below that.
 */
class SpokeNeighbours {
public:
    void index(const std::vector<BeamSample>& samples, std::size_t firstRay);

    FootprintNeighbours around(const BeamSample& sample,
                               const std::vector<RayTraceResult>& traces) const;

private:
    // Hit range of the sample at (da, de) from this one; -1 if none or a miss.
    double rangeAt(const BeamSample& sample, double da, double de,
                   const std::vector<RayTraceResult>& traces) const;

    static std::uint64_t key(double azimuth, double elevation);

    std::unordered_map<std::uint64_t, std::size_t> sampleAt_;
    std::size_t firstRay_{0};
};

/*
 * Area-density footprint pieces summed per spoke on a grid of kSubBins
 * slots per range cell before the range blur. Each slot keeps its exact
 * total power and its power-weighted mean range, so the blur runs once
 * per slot instead of once per piece.
 */
class FootprintSlotGrid {
public:
    static constexpr std::size_t kSubBins = 4;

    // enabled == false: no storage; add() must then not be called.
    FootprintSlotGrid(double rangeBinSizeM, double maxRangeM, bool enabled);

    // binRangeM includes the Doppler offset; out-of-range or empty pieces are dropped.
    void add(double binRangeM, double powerW);

    // One contribution per used slot, in range order; empties the grid.
    void flushInto(std::vector<RangeContribution>& out);

private:
    double slotM_;
    std::size_t slotCount_;
    std::vector<double> power_;
    std::vector<double> rangePower_;
    std::vector<std::size_t> used_;
};

}  // namespace fmcw_radar
