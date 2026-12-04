#pragma once

#include <cstddef>
#include <cstdint>
#include <map>
#include <string>
#include <utility>
#include <vector>

/*
 * The radar settings, as read from configs/radar.json by ConfigLoader.
 * Defaults equal the MAS10 baseline in that file. configs/README.md
 * explains every key.
 */

namespace fmcw_radar {

// Receiver noise: "none" or "thermal" (exponential power per range cell).
struct NoiseConfig {
    std::string model{"none"};
    double meanPowerW{5.2e-19};  // mean noise power per cell [W]
    std::uint64_t seed{1};       // fixed seed = repeatable noise
};

// Statistical sea clutter: "none" or "sea_git" (see clutter/SeaClutter.hpp).
struct ClutterConfig {
    std::string model{"none"};
    double seaState{3.0};            // Douglas sea state 1..6
    std::string polarisation{"H"};   // "H" or "V"
    double windFromDeg{0.0};         // bearing the wind blows from [deg]
    std::string distribution{"k"};   // "k" (compound K) or "rayleigh"
    double kShape{0.5};              // K shape: smaller = spikier
    double textureCellM{10.0};       // texture correlation length [m]
    double textureDriftMps{3.0};     // texture drift speed downwind [m/s]
    std::uint64_t seed{2};
};

// Aspect RCS: one RCS per vessel, from a table sigma(aspect).
struct AspectRcsConfig {
    using Table = std::vector<std::pair<double, double>>;  // {aspect deg 0..180, RCS m^2}

    // For any vessel not listed in `models`. Placeholder, not calibrated.
    Table defaultTable{{0.0, 100.0}, {180.0, 100.0}};

    // By Gazebo model (instance) name first, then asset name.
    std::map<std::string, Table> models;
};

// Linear FMCW chirp. Only used by the Hann range spread (psf "hann").
struct WaveformConfig {
    double bandwidthHz{967072445.1612903};
    double chirpDurationS{1.0e-4};
    std::size_t fftSize{8192};
};

// How echoes become range cells.
struct MeasurementConfig {
    std::string psf{"mas10_measured"};  // "mas10_measured", "hann" or "none"
    std::string accumulation{"sum"};    // "sum", "max" or "coherent"
    bool phase{false};                  // set by the loader: true for "coherent"
};

// Power to 8-bit counts: count = (10 log10 P - dbOffset) / dbPerCount, clamped 0..255.
struct IntensityMappingConfig {
    double dbPerCount{0.5};   // unconfirmed
    double dbOffset{-192.0};  // placeholder until calibrated
};

struct FmcwRadarConfig {
    std::string name;

    // sensor
    double carrierFrequencyHz{76.5e9};
    double maxRangeM{1000.0};
    double rangeBinSizeM{0.155};
    std::size_t azimuthCount{400};       // spokes per rotation
    double rotationRateHz{2.0};
    double transmitPowerW{3.8e-4};       // EIRP / gain
    double boresightGainLinear{1047.0};  // 30.2 dBi

    // antenna: "mas10_measured" or "flat"
    std::string antennaModel{"mas10_measured"};
    double horizontalBeamwidthDeg{1.8};
    double verticalBeamwidthDeg{16.0};

    // rays: "targeted" or "grid"
    std::string samplingMode{"targeted"};
    double horizontalSampleSpanDeg{2.7};  // window half-spans
    double verticalSampleSpanDeg{8.0};
    double targetRaySpacingM{0.1};
    std::size_t maxTargetedRaysPerAzimuth{10000};
    std::size_t horizontalSamples{55};    // grid ray count
    std::size_t verticalSamples{81};

    // scattering: "aspect_rcs" or "constant_rcs"
    std::string scatteringModel{"aspect_rcs"};
    AspectRcsConfig aspectRcs;
    double constantRcsM2{10.0};

    // range
    MeasurementConfig measurement;
    WaveformConfig waveform;

    NoiseConfig noise;
    ClutterConfig clutter;
    IntensityMappingConfig intensityMapping;
};

}  // namespace fmcw_radar
