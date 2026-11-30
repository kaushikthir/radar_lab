#pragma once

#include <memory>
#include <string>
#include <vector>

#include "fmcw_radar/FmcwRadarConfig.hpp"
#include "fmcw_radar/FmcwRadarPrimitives.hpp"
#include "fmcw_radar/IFmcwRadarScene.hpp"
#include "fmcw_radar/output/IMeasurementModel.hpp"

namespace fmcw_radar {

class IAntennaPattern;
class IPropagationModel;
class IScatterModel;
class IBeamSampler;
class INoiseModel;
class IClutterModel;
class RadarEquation;

class FmcwRadar {
public:
    explicit FmcwRadar(const std::string& configFile);
    explicit FmcwRadar(const FmcwRadarConfig& config);
    ~FmcwRadar();

    FmcwRadar(FmcwRadar&&) noexcept;
    FmcwRadar& operator=(FmcwRadar&&) noexcept;
    FmcwRadar(const FmcwRadar&) = delete;
    FmcwRadar& operator=(const FmcwRadar&) = delete;

    // One full rotation. sea: radar height above the sea (0 = no sea clutter).
    RadarFrame scan(const IFmcwRadarScene& scene,
                    const RadarPose& pose,
                    double timestampSeconds,
                    const SeaGeometry& sea = SeaGeometry{}) const;

    // Spokes [firstAzimuth, firstAzimuth + count) of the rotation starting at
    // rotationStartSeconds. scan() calls this for all spokes.
    RadarFrame scanAzimuths(const IFmcwRadarScene& scene,
                            const RadarPose& pose,
                            double rotationStartSeconds,
                            std::size_t firstAzimuth,
                            std::size_t count,
                            const SeaGeometry& sea = SeaGeometry{}) const;

    const FmcwRadarConfig& config() const;

    // Mean receiver noise power per range bin [W]; 0 without noise.
    double noiseFloorW() const;

private:
    FmcwRadarConfig config_;

    // Models, picked from the config by ModelFactory.
    std::unique_ptr<IAntennaPattern> antenna_;
    std::unique_ptr<IPropagationModel> propagation_;
    std::unique_ptr<IScatterModel> scattering_;
    std::unique_ptr<IBeamSampler> sampler_;
    std::unique_ptr<INoiseModel> noise_;
    std::unique_ptr<IClutterModel> clutter_;
    std::unique_ptr<IMeasurementModel> measurement_;

    // Total solid angle of the grid directions (targeted ray weights use it).
    double gridSolidAngleSr_{0.0};
};

}  // namespace fmcw_radar
