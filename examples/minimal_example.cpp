/*
 * Minimal example: three ship meshes, one rotation, no Gazebo.
 *
 *     minimal_example [path/to/radar.json]
 *
 * What it shows, i.e. how to wire the radar to a 3D engine:
 *   1. the engine: World (world.hpp), a stand-in built on Embree, holds the
 *      ships and can raycast. Yours would be Gazebo, Unity, ...
 *   2. the plug: WorldScene (world_scene.hpp) answers the radar's ray
 *      questions (IFmcwRadarScene) with the engine's raycast.
 *   3. the radar: FmcwRadar reads radar.json and scans one rotation through
 *      the plug, from its pose (10 m above the sea).
 *   The frame is 400 spokes x 6,452 range cells of power [W];
 *   IntensityMapping turns power into the MAS10's 8-bit counts.
 *
 * Each ship's name picks its RCS table in fmcw_radar/data/rcs_tables.json.
 */

#include <cmath>
#include <cstdio>
#include <vector>

#include <fmcw_radar/fmcw_radar.hpp>
#include <fmcw_radar/output/IntensityMapping.hpp>

#include "world.hpp"
#include "world_scene.hpp"

using namespace fmcw_radar;

int main(int argc, char** argv)
{
    const char* configPath = argc > 1 ? argv[1] : FMCW_RADAR_DEFAULT_CONFIG;
    const std::string ships_dir = FMCW_RADAR_SHIPS_DIR;

    struct Placement {
        const char* name;
        double xM, yM;      // on the sea: right of and ahead of the radar
        double headingDeg;  // model +x axis, clockwise from ahead
    };
    //  name         x [m]    y [m]   heading
    const std::vector<Placement> ships = {
        {"commando",    0.0,   150.0,  90.0},   // small boat ahead
        {"pha",      -303.11,  175.0,   0.0},   // to the left
        {"fremm",     519.62,  300.0, 135.0},   // frigate to the right
    };

    try {
        // 1. The engine: ships on the sea.
        example::World world;
        for (const Placement& ship : ships) {
            world.addShip(ship.name, ships_dir + "/" + ship.name + ".stl", ship.xM, ship.yM, ship.headingDeg);
        }

        // 2. The plug: lets the radar ask the world what its rays hit.
        const example::WorldScene scene(world);

        // 3. The radar, 10 m above the sea, facing ahead: scan one rotation.
        const FmcwRadar radar(configPath);
        RadarPose pose;
        pose.position = {0.0, 10.0, 0.0};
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
            const Placement& ship = ships[s];
            const double rangeM = std::hypot(ship.xM, ship.yM);  // where the radar should see it
            const double bearingDeg = std::fmod(std::atan2(ship.xM, ship.yM) * 180.0 / M_PI + 360.0, 360.0);

            const double reach = bounds[s].radiusM;
            const auto first = static_cast<std::size_t>(std::max(0.0, rangeM - reach) / config.rangeBinSizeM);
            const auto last = static_cast<std::size_t>((rangeM + reach) / config.rangeBinSizeM);
            const long centreSpoke = std::lround(bearingDeg / degPerSpoke);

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
            std::printf("%-9s %5.0f m %4.0f deg %5.0f m %5.1f deg %6.1f dBW %4u/255\n", ship.name,
                        rangeM, bearingDeg, (peakCell + 0.5) * config.rangeBinSizeM,
                        peakSpoke * degPerSpoke, 10.0 * std::log10(peakW),
                        static_cast<unsigned>(counts.toCount(peakW)));
        }
    } catch (const std::exception& error) {
        std::fprintf(stderr, "minimal_example: %s\n", error.what());
        return 1;
    }
    return 0;
}
