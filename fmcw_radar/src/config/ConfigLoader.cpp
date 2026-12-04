#include <fmcw_radar/config/ConfigLoader.hpp>

#include <filesystem>
#include <fstream>
#include <nlohmann/json.hpp>
#include <stdexcept>
#include <string>

/*
 * Reads configs/radar.json into FmcwRadarConfig. Every block has the
 * same shape: a "model" switch, then the settings of each option under
 * that option's name. Keys left out keep their defaults
 * (FmcwRadarConfig.hpp), except the ones read with at().
 */

namespace fmcw_radar {

namespace {

using json = nlohmann::json;

json readJson(const std::filesystem::path& path, const std::string& what)
{
    std::ifstream input(path);
    if (!input) {
        throw std::runtime_error("Could not open " + what + ": " + path.string());
    }
    // Comments (// and /* */) are allowed so the files can document themselves.
    return json::parse(input, nullptr, true, true);
}

// The block `key` of `parent`, or an empty object when it is absent.
const json& block(const json& parent, const char* key)
{
    static const json empty = json::object();
    return parent.contains(key) ? parent.at(key) : empty;
}

AspectRcsConfig::Table readTable(const json& rows)
{
    AspectRcsConfig::Table table;
    for (const auto& row : rows) {
        table.emplace_back(row.at(0).get<double>(), row.at(1).get<double>());
    }
    return table;
}

// rcs_tables.json: {"default": {"table": [...]}, "models": {"<name>": {"table": [...]}}}
void readRcsTables(const std::filesystem::path& path, AspectRcsConfig& aspect)
{
    const json tables = readJson(path, "RCS tables");

    if (tables.contains("default")) {
        aspect.defaultTable = readTable(tables.at("default").at("table"));
    }
    for (const auto& item : block(tables, "models").items()) {
        aspect.models[item.key()] = readTable(item.value().at("table"));
    }
}

}  // namespace

FmcwRadarConfig loadRadarConfig(const std::string& filename)
{
    const std::filesystem::path configPath(filename);
    const json j = readJson(configPath, "radar config");

    if (j.contains("simulation_assumptions") || j.contains("numerical_sampling")) {
        throw std::runtime_error(
            "Old radar config layout in " + filename +
            ": convert it to the layout in fmcw_radar/configs/radar.json");
    }

    FmcwRadarConfig config;
    config.name = j.value("name", std::string{});

    // sensor (MAS10 hardware, all required)
    const json& sensor = j.at("sensor");
    config.carrierFrequencyHz = sensor.at("carrier_frequency_hz").get<double>();
    config.maxRangeM = sensor.at("max_range_m").get<double>();
    config.rangeBinSizeM = sensor.at("range_cell_m").get<double>();
    config.azimuthCount = sensor.at("spokes_per_rotation").get<std::size_t>();
    config.rotationRateHz = sensor.at("rotation_rate_hz").get<double>();
    config.transmitPowerW = sensor.at("transmit_power_w").get<double>();
    config.boresightGainLinear = sensor.at("boresight_gain").get<double>();

    // antenna
    const json& antenna = block(j, "antenna");
    config.antennaModel = antenna.value("model", config.antennaModel);
    config.horizontalBeamwidthDeg =
        antenna.value("horizontal_beamwidth_deg", config.horizontalBeamwidthDeg);
    config.verticalBeamwidthDeg =
        antenna.value("vertical_beamwidth_deg", config.verticalBeamwidthDeg);

    // rays
    const json& rays = block(j, "rays");
    config.samplingMode = rays.value("mode", config.samplingMode);
    if (rays.contains("window_half_span_deg")) {
        const auto& span = rays.at("window_half_span_deg");
        config.horizontalSampleSpanDeg = span.at(0).get<double>();
        config.verticalSampleSpanDeg = span.at(1).get<double>();
    }
    const json& targeted = block(rays, "targeted");
    config.targetRaySpacingM = targeted.value("spacing_m", config.targetRaySpacingM);
    config.maxTargetedRaysPerAzimuth =
        targeted.value("max_rays_per_spoke", config.maxTargetedRaysPerAzimuth);
    const json& grid = block(rays, "grid");
    if (grid.contains("count")) {
        config.horizontalSamples = grid.at("count").at(0).get<std::size_t>();
        config.verticalSamples = grid.at("count").at(1).get<std::size_t>();
    }

    // scattering
    const json& scattering = block(j, "scattering");
    config.scatteringModel = scattering.value("model", config.scatteringModel);
    config.constantRcsM2 =
        block(scattering, "constant_rcs").value("rcs_m2", config.constantRcsM2);
    const json& aspect = block(scattering, "aspect_rcs");
    if (aspect.contains("tables")) {
        // Relative to the folder of radar.json.
        std::filesystem::path tables = aspect.at("tables").get<std::string>();
        if (tables.is_relative()) {
            tables = configPath.parent_path() / tables;
        }
        readRcsTables(tables, config.aspectRcs);
    }

    // range
    const json& range = block(j, "range");
    config.measurement.psf = range.value("psf", config.measurement.psf);
    config.measurement.accumulation = range.value("combine", config.measurement.accumulation);
    config.measurement.phase = config.measurement.accumulation == "coherent";
    const json& waveform = block(range, "hann_waveform");
    config.waveform.bandwidthHz = waveform.value("bandwidth_hz", config.waveform.bandwidthHz);
    config.waveform.chirpDurationS =
        waveform.value("chirp_duration_s", config.waveform.chirpDurationS);
    config.waveform.fftSize = waveform.value("fft_size", config.waveform.fftSize);

    // noise
    const json& noise = block(j, "noise");
    config.noise.model = noise.value("model", config.noise.model);
    const json& thermal = block(noise, "thermal");
    config.noise.meanPowerW = thermal.value("mean_power_w", config.noise.meanPowerW);
    config.noise.seed = thermal.value("seed", config.noise.seed);

    // clutter
    const json& clutter = block(j, "clutter");
    ClutterConfig& c = config.clutter;
    c.model = clutter.value("model", c.model);
    const json& git = block(clutter, "sea_git");
    c.seaState = git.value("sea_state", c.seaState);
    c.polarisation = git.value("polarisation", c.polarisation);
    c.windFromDeg = git.value("wind_from_deg", c.windFromDeg);
    c.distribution = git.value("distribution", c.distribution);
    c.kShape = git.value("k_shape", c.kShape);
    c.textureCellM = git.value("texture_cell_m", c.textureCellM);
    c.textureDriftMps = git.value("texture_drift_mps", c.textureDriftMps);
    c.seed = git.value("seed", c.seed);

    // output
    const json& output = block(j, "output");
    config.intensityMapping.dbPerCount =
        output.value("db_per_count", config.intensityMapping.dbPerCount);
    config.intensityMapping.dbOffset =
        output.value("db_offset", config.intensityMapping.dbOffset);

    return config;
}

}  // namespace fmcw_radar
