#include <fmcw_radar/antenna/ConstantAntennaPattern.hpp>
#include <fmcw_radar/antenna/TabulatedAntennaPattern.hpp>
#include <fmcw_radar/clutter/SeaClutter.hpp>
#include <fmcw_radar/factory/ModelFactory.hpp>
#include <fmcw_radar/math/RadarMath.hpp>
#include <fmcw_radar/noise/NoNoise.hpp>
#include <fmcw_radar/noise/ThermalNoise.hpp>
#include <fmcw_radar/output/DirectRangeMeasurement.hpp>
#include <fmcw_radar/propagation/FreeSpacePropagation.hpp>
#include <fmcw_radar/sampling/GridBeamSampler.hpp>
#include <fmcw_radar/scattering/AspectRcsScatter.hpp>
#include <fmcw_radar/scattering/ConstantRcsScatter.hpp>
#include <fmcw_radar/signal/FmcwRangeProcessor.hpp>
#include <stdexcept>

namespace fmcw_radar {

std::unique_ptr<IAntennaPattern> makeAntennaPattern(
    const FmcwRadarConfig& config)
{
    if (config.antennaModel == "flat") {
        return std::make_unique<ConstantAntennaPattern>();
    }

    if (config.antennaModel == "mas10_measured") {
        return std::make_unique<TabulatedAntennaPattern>(
            TabulatedAntennaPattern::mas10Estimated());
    }

    throw std::runtime_error(
        "Unsupported antenna model: " + config.antennaModel);
}

std::unique_ptr<IPropagationModel> makePropagationModel(
    const FmcwRadarConfig& /*config*/)
{
    return std::make_unique<FreeSpacePropagation>();
}

std::unique_ptr<IScatterModel> makeScatterModel(const FmcwRadarConfig& config)
{
    if (config.scatteringModel == "constant_rcs") {
        return std::make_unique<ConstantRcsScatter>(config.constantRcsM2);
    }

    if (config.scatteringModel == "aspect_rcs") {
        return std::make_unique<AspectRcsScatter>(config.aspectRcs);
    }

    throw std::runtime_error(
        "Unsupported scattering model: " + config.scatteringModel);
}

std::unique_ptr<IBeamSampler> makeBeamSampler(const FmcwRadarConfig& config)
{
    return std::make_unique<GridBeamSampler>(
        math::degToRad(config.horizontalSampleSpanDeg),

        math::degToRad(config.verticalSampleSpanDeg),

        config.horizontalSamples,

        config.verticalSamples);
}

std::unique_ptr<INoiseModel> makeNoiseModel(const FmcwRadarConfig& config)
{
    if (config.noise.model == "none") {
        return std::make_unique<NoNoise>();
    }

    if (config.noise.model == "thermal") {
        return std::make_unique<ThermalNoise>(config.noise.meanPowerW, config.noise.seed);
    }

    throw std::runtime_error("Unsupported noise model: " + config.noise.model);
}

std::unique_ptr<IClutterModel> makeClutterModel(
    const FmcwRadarConfig& config,
    const IAntennaPattern& antenna)
{
    if (config.clutter.model == "none") {
        return std::make_unique<NoClutter>();
    }

    if (config.clutter.model == "sea_git") {
        return std::make_unique<SeaClutter>(config, antenna);
    }

    throw std::runtime_error(
        "Unsupported clutter model: " + config.clutter.model);
}

std::unique_ptr<IMeasurementModel> makeMeasurementModel(
    const FmcwRadarConfig& config)
{
    // No range spread and no coherent sum: plain cells. Otherwise the range processor.
    const MeasurementConfig& measurement = config.measurement;

    if (measurement.psf == "none" && measurement.accumulation != "coherent") {
        return std::make_unique<DirectRangeMeasurement>(config);
    }

    return std::make_unique<FmcwRangeProcessor>(config);
}

}  // namespace fmcw_radar
