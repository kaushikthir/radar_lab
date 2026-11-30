#include "fmcw_radar/response/Footprint.hpp"

#include <algorithm>
#include <cmath>

#include "fmcw_radar/math/RadarMath.hpp"

namespace fmcw_radar {

// ============================================================
// FOOTPRINT PIECES (see Footprint.hpp)
// ============================================================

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

// ============================================================
// SPOKE NEIGHBOURS
// ============================================================

void SpokeNeighbours::index(const std::vector<BeamSample>& samples, std::size_t firstRay)
{
    sampleAt_.clear();
    firstRay_ = firstRay;
    for (std::size_t k = 0; k < samples.size(); ++k) {
        sampleAt_.emplace(key(samples[k].azimuthOffsetRad, samples[k].elevationOffsetRad), k);
    }
}

FootprintNeighbours SpokeNeighbours::around(const BeamSample& sample,
                                            const std::vector<RayTraceResult>& traces) const
{
    FootprintNeighbours n;
    n.azimuthLow = rangeAt(sample, -sample.azimuthStepRad, 0.0, traces);
    n.azimuthHigh = rangeAt(sample, sample.azimuthStepRad, 0.0, traces);
    n.elevationLow = rangeAt(sample, 0.0, -sample.elevationStepRad, traces);
    n.elevationHigh = rangeAt(sample, 0.0, sample.elevationStepRad, traces);
    return n;
}

double SpokeNeighbours::rangeAt(const BeamSample& sample, double da, double de,
                                const std::vector<RayTraceResult>& traces) const
{
    const auto it = sampleAt_.find(key(sample.azimuthOffsetRad + da,
                                       sample.elevationOffsetRad + de));
    if (it == sampleAt_.end()) {
        return -1.0;
    }
    const RayTraceResult& other = traces[firstRay_ + it->second];
    return other.hit ? other.surfaceHit.distanceM : -1.0;
}

std::uint64_t SpokeNeighbours::key(double azimuth, double elevation)
{
    const auto qa = static_cast<std::uint64_t>(static_cast<std::uint32_t>(std::llround(azimuth * 1e8)));
    const auto qe = static_cast<std::uint64_t>(static_cast<std::uint32_t>(std::llround(elevation * 1e8)));
    return (qa << 32) | qe;
}

// ============================================================
// FOOTPRINT SLOT GRID
// ============================================================

FootprintSlotGrid::FootprintSlotGrid(double rangeBinSizeM, double maxRangeM, bool enabled)
    : slotM_(rangeBinSizeM / static_cast<double>(kSubBins)),
      slotCount_(static_cast<std::size_t>(std::ceil(maxRangeM / slotM_)) + 1)
{
    if (enabled) {
        power_.assign(slotCount_, 0.0);
        rangePower_.assign(slotCount_, 0.0);
    }
}

void FootprintSlotGrid::add(double binRangeM, double powerW)
{
    if (!(binRangeM >= 0.0) || !(powerW > 0.0)) {
        return;
    }
    const auto slot = static_cast<std::size_t>(binRangeM / slotM_);
    if (slot >= slotCount_) {
        return;
    }
    if (power_[slot] == 0.0) {
        used_.push_back(slot);
    }
    power_[slot] += powerW;
    rangePower_[slot] += powerW * binRangeM;
}

void FootprintSlotGrid::flushInto(std::vector<RangeContribution>& out)
{
    std::sort(used_.begin(), used_.end());
    for (const std::size_t slot : used_) {
        out.push_back({rangePower_[slot] / power_[slot], power_[slot], 1.0});
        power_[slot] = 0.0;
        rangePower_[slot] = 0.0;
    }
    used_.clear();
}

}  // namespace fmcw_radar
