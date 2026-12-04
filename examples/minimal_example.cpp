/*
 * Minimal example: three ship meshes, one rotation, no Gazebo.
 *
 *     minimal_example [path/to/radar.json]
 *
 * What it shows:
 *   1. a scene is anything that answers "what does this ray hit?"
 *      (IFmcwRadarScene). MeshScene (mesh_scene.hpp) does it for STL ships.
 *   2. FmcwRadar reads radar.json and scans one full rotation.
 *   3. the frame is 400 spokes x 6,452 range cells of power [W];
 *      IntensityMapping turns power into the MAS10's 8-bit counts.
 *
 * Each ship's name picks its RCS table in fmcw_radar/data/rcs_tables.json.
 */

#include <cmath>
#include <cstdio>
#include <vector>

#include <fmcw_radar/fmcw_radar.hpp>
#include <fmcw_radar/output/IntensityMapping.hpp>

#include "mesh_scene.hpp"

using namespace fmcw_radar;

int main(int argc, char** argv)
{
    const char* configPath = argc > 1 ? argv[1] : FMCW_RADAR_DEFAULT_CONFIG;
    const std::string ships_dir = FMCW_RADAR_SHIPS_DIR;

    //   name        mesh                              range   bearing  heading
    const std::vector<example::Ship> ships = {
        {"commando", ships_dir + "/commando.stl", 150.0, 0.0, 90.0},   // small boat ahead
        {"pha", ships_dir + "/pha.stl", 350.0, 300.0, 0.0},            // to the left
        {"fremm", ships_dir + "/fremm.stl", 600.0, 60.0, 135.0},       // frigate to the right
    };
    const double radarHeightM = 10.0;  // above the sea

    try {
        const FmcwRadar radar(configPath);
        const example::MeshScene scene(ships, radarHeightM);
        const RadarPose pose;  // at the origin, facing ahead (-Z)

        const RadarFrame frame = radar.scan(scene, pose, /*timestampSeconds=*/0.0);

        const FmcwRadarConfig& config = radar.config();
        const IntensityMapping counts(config.intensityMapping);
        const double degPerSpoke = 360.0 / static_cast<double>(config.azimuthCount);

        std::printf("config  %s\n", config.name.c_str());
        std::printf("frame   %zu spokes x %zu cells, %zu rays, %.0f ms\n\n", frame.profiles.size(),
                    frame.profiles.front().bins.size(), frame.timing.rayCount, frame.timing.totalMs);
        std::printf("%-9s %-16s %-16s %11s %8s\n", "ship", "placed at", "strongest cell", "power", "count");

        // Strongest cell near each ship: within 5 spokes, and within its size in range.
        const std::vector<TargetBound> bounds = scene.targetBounds();
        for (std::size_t s = 0; s < ships.size(); ++s) {
            const example::Ship& ship = ships[s];
            const double reach = bounds[s].radiusM;
            const auto first = static_cast<std::size_t>(std::max(0.0, ship.rangeM - reach) / config.rangeBinSizeM);
            const auto last = static_cast<std::size_t>((ship.rangeM + reach) / config.rangeBinSizeM);
            const long centreSpoke = std::lround(ship.bearingDeg / degPerSpoke);

            double peakW = 0.0;
            std::size_t peakSpoke = 0, peakCell = 0;
            for (long k = centreSpoke - 5; k <= centreSpoke + 5; ++k) {
                const AzimuthProfile& spoke = frame.profiles[(k + 400) % 400];
                for (std::size_t i = first; i <= last && i < spoke.bins.size(); ++i) {
                    if (spoke.bins[i] > peakW) {
                        peakW = spoke.bins[i];
                        peakSpoke = spoke.azimuthIndex;
                        peakCell = i;
                    }
                }
            }
            std::printf("%-9s %5.0f m %4.0f deg %5.0f m %5.1f deg %6.1f dBW %4u/255\n", ship.name.c_str(),
                        ship.rangeM, ship.bearingDeg, (peakCell + 0.5) * config.rangeBinSizeM,
                        peakSpoke * degPerSpoke, 10.0 * std::log10(peakW),
                        static_cast<unsigned>(counts.toCount(peakW)));
        }
    } catch (const std::exception& error) {
        std::fprintf(stderr, "minimal_example: %s\n", error.what());
        return 1;
    }
    return 0;
}
