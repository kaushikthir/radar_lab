#include <algorithm>
#include <cmath>
#include <fmcw_radar/output/DirectRangeMeasurement.hpp>
#include <stdexcept>

namespace fmcw_radar {

DirectRangeMeasurement::DirectRangeMeasurement(const FmcwRadarConfig& config)
    : rangeBinSizeM_(config.rangeBinSizeM)
    , maxRangeM_(config.maxRangeM)
{
    if (!(rangeBinSizeM_ > 0.0)) {
        throw std::invalid_argument("range_bin_size_m must be positive");
    }

    const std::string& rule = config.measurement.accumulation;

    if (rule == "sum") {
        accumulation_ = Accumulation::Sum;
    } else if (rule == "max") {
        accumulation_ = Accumulation::Max;
    } else {
        throw std::invalid_argument(
            "Unsupported measurement accumulation: " + rule +
            " (expected \"sum\" or \"max\")");
    }
}

void DirectRangeMeasurement::process(
    AzimuthProfile& profile,
    const std::vector<Echo>& echoes) const
{
    std::fill(profile.bins.begin(), profile.bins.end(), 0.0);

    for (const Echo& echo : echoes) {
        const double powerW =
            echo.receivedPowerW * echo.sampleWeight;

        if (!std::isfinite(echo.rangeM) || echo.rangeM < 0.0 ||
            echo.rangeM > maxRangeM_ || !std::isfinite(powerW) ||
            !(powerW > 0.0)) {
            continue;
        }

        const double binRangeM = echo.rangeM;

        if (!(binRangeM >= 0.0)) {
            continue;
        }

        const std::size_t bin =
            static_cast<std::size_t>(std::floor(binRangeM / rangeBinSizeM_));

        if (bin >= profile.bins.size()) {
            continue;
        }

        double& cell = profile.bins[bin];

        if (accumulation_ == Accumulation::Sum) {
            cell += powerW;
        } else {
            cell = std::max(cell, powerW);
        }
    }
}

}  // namespace fmcw_radar
