#pragma once

/*
 * The plug between the radar and a 3D engine (here the stand-in World).
 *
 * The radar asks a scene three questions (IFmcwRadarScene):
 *   targetBounds()  where are the targets?        -> each ship's bounding sphere
 *   traceNearest()  what does this ray hit first? -> the engine's raycast
 *   seaLevelM()     where is the water?           -> y of the sea (sea clutter)
 * For your own engine, this is the file you rewrite.
 *
 * It keeps a reference, so the world must outlive it.
 */

#include <optional>
#include <vector>

#include <fmcw_radar/IFmcwRadarScene.hpp>

#include "world.hpp"

namespace example {

class WorldScene : public fmcw_radar::IFmcwRadarScene {
public:
    explicit WorldScene(const World& world) : world_(world) {}

    // Where are the targets? The radar aims extra rays at these spheres.
    std::vector<fmcw_radar::TargetBound> targetBounds() const override
    {
        std::vector<fmcw_radar::TargetBound> spheres;
        for (const Ship& ship : world_.ships()) {
            spheres.push_back({ship.centre, ship.radiusM});
        }
        return spheres;
    }

    // Where is the water? This world's sea is y = 0.
    std::optional<double> seaLevelM() const override
    {
        return 0.0;
    }

    // What does this ray hit first? Ask the engine, then copy its answer into the radar's SurfaceHit.
    bool traceNearest(const fmcw_radar::Ray& ray, fmcw_radar::SurfaceHit& hit) const override
    {
        const std::optional<RaycastHit> result = world_.raycast(ray.origin, ray.direction, ray.maxRangeM);
        if (!result) {
            return false;
        }
        const Ship& ship = world_.ships()[result->shipIndex];

        hit.distanceM = result->distanceM;  // range
        hit.objectId = result->shipIndex;   // which ship
        hit.modelName = ship.name;          // picks its RCS table
        hit.modelPosition = ship.position;  // with modelForward: the aspect angle
        hit.modelForward = ship.forward;
        return true;
    }

private:
    const World& world_;
};

}  // namespace example
