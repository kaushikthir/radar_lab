#include <algorithm>
#include <cmath>
#include <fmcw_radar/math/RadarMath.hpp>
#include <stdexcept>

namespace fmcw_radar::math {

double degToRad(double degrees)
{
    return degrees * PI / 180.0;
}

double wavelengthM(double frequencyHz)
{
    if (frequencyHz <= 0.0) {
        throw std::runtime_error("Frequency must be positive");
    }

    return SPEED_OF_LIGHT_MPS / frequencyHz;
}

Vec3 directionFromAngles(double azimuthRad, double elevationRad)
{
    const double cosElevation = std::cos(elevationRad);

    return {
        cosElevation * std::sin(azimuthRad),

        std::sin(elevationRad),

        -cosElevation * std::cos(azimuthRad)};
}

double grazingSin(const Vec3& normal, const Vec3& direction)
{
    const Vec3& n = normal;
    const Vec3& d = direction;
    const double nLen = std::sqrt(n.x * n.x + n.y * n.y + n.z * n.z);
    const double dLen = std::sqrt(d.x * d.x + d.y * d.y + d.z * d.z);
    return (nLen > 0.0 && dLen > 0.0)
        ? std::clamp(std::abs(n.x * d.x + n.y * d.y + n.z * d.z) / (nLen * dLen), 1e-4, 1.0)
        : 1.0;
}

}  // namespace fmcw_radar::math
