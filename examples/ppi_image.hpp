#pragma once

/*
 * Draws one radar frame as a PPI (top-down radar picture) and saves it as
 * a greyscale PNG. Radar at the centre, straight ahead is up. Each pixel
 * shows the 8-bit count (0 black, 255 white) of the brightest range cell
 * it covers. Faint rings every 200 m.
 *
 * No image library needed: the PNG is written uncompressed.
 */

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <string>
#include <vector>

#include <fmcw_radar/FmcwRadarPrimitives.hpp>
#include <fmcw_radar/output/IntensityMapping.hpp>

namespace example {

namespace png {

inline std::uint32_t crc32(const std::uint8_t* data, std::size_t n, std::uint32_t crc = 0xffffffffu)
{
    for (std::size_t i = 0; i < n; ++i) {
        crc ^= data[i];
        for (int k = 0; k < 8; ++k) {
            crc = (crc >> 1) ^ (0xedb88320u & (0u - (crc & 1u)));
        }
    }
    return crc;
}

inline void put32(std::vector<std::uint8_t>& out, std::uint32_t v)
{
    for (int s = 24; s >= 0; s -= 8) {
        out.push_back(static_cast<std::uint8_t>(v >> s));
    }
}

inline void chunk(std::ofstream& file, const char* type, const std::vector<std::uint8_t>& data)
{
    std::vector<std::uint8_t> out;
    put32(out, static_cast<std::uint32_t>(data.size()));
    out.insert(out.end(), type, type + 4);
    out.insert(out.end(), data.begin(), data.end());
    put32(out, ~crc32(out.data() + 4, out.size() - 4));
    file.write(reinterpret_cast<const char*>(out.data()), static_cast<std::streamsize>(out.size()));
}

// Greyscale 8-bit PNG, pixels row by row.
inline void writeGrey(const std::string& path, int width, int height, const std::vector<std::uint8_t>& pixels)
{
    std::vector<std::uint8_t> raw;  // each row: filter byte 0, then the pixels
    for (int y = 0; y < height; ++y) {
        raw.push_back(0);
        raw.insert(raw.end(), pixels.begin() + y * width, pixels.begin() + (y + 1) * width);
    }

    std::vector<std::uint8_t> z{0x78, 0x01};  // zlib stream of uncompressed blocks
    for (std::size_t pos = 0; pos < raw.size(); pos += 65535) {
        const auto n = static_cast<std::uint16_t>(std::min<std::size_t>(65535, raw.size() - pos));
        z.push_back(pos + n == raw.size() ? 1 : 0);
        z.insert(z.end(), {static_cast<std::uint8_t>(n), static_cast<std::uint8_t>(n >> 8),
                           static_cast<std::uint8_t>(~n), static_cast<std::uint8_t>((~n) >> 8)});
        z.insert(z.end(), raw.begin() + pos, raw.begin() + pos + n);
    }
    std::uint32_t a = 1, b = 0;  // Adler-32
    for (std::uint8_t byte : raw) {
        a = (a + byte) % 65521;
        b = (b + a) % 65521;
    }
    put32(z, (b << 16) | a);

    std::vector<std::uint8_t> header;
    put32(header, static_cast<std::uint32_t>(width));
    put32(header, static_cast<std::uint32_t>(height));
    header.insert(header.end(), {8, 0, 0, 0, 0});  // 8-bit greyscale

    std::ofstream file(path, std::ios::binary);
    const std::uint8_t signature[8] = {0x89, 'P', 'N', 'G', '\r', '\n', 0x1a, '\n'};
    file.write(reinterpret_cast<const char*>(signature), 8);
    chunk(file, "IHDR", header);
    chunk(file, "IDAT", z);
    chunk(file, "IEND", {});
}

}  // namespace png

// One frame as a PPI, `radiusM` from the centre to the edge, `sizePx` square.
inline void savePpi(const std::string& path, const fmcw_radar::RadarFrame& frame,
                    const fmcw_radar::IntensityMapping& counts, double cellM,
                    double radiusM = 700.0, int sizePx = 1000)
{
    const double pi = 3.14159265358979323846;
    const double metresPerPx = 2.0 * radiusM / sizePx;
    const std::size_t spokes = frame.profiles.size();
    std::vector<std::uint8_t> pixels(static_cast<std::size_t>(sizePx) * sizePx, 0);

    for (int py = 0; py < sizePx; ++py) {
        for (int px = 0; px < sizePx; ++px) {
            const double x = (px + 0.5 - sizePx / 2.0) * metresPerPx;  // right
            const double y = (sizePx / 2.0 - py - 0.5) * metresPerPx;  // ahead
            const double r = std::hypot(x, y);
            if (r > radiusM) {
                continue;
            }
            std::uint8_t& pixel = pixels[static_cast<std::size_t>(py) * sizePx + px];

            const double ring = std::fmod(r, 200.0);
            if (ring < metresPerPx) {
                pixel = 40;  // range ring
            }

            double az = std::atan2(x, y);  // clockwise from ahead
            if (az < 0.0) {
                az += 2.0 * pi;
            }
            const auto& bins = frame.profiles[static_cast<std::size_t>(az / (2.0 * pi) * spokes) % spokes].bins;

            // Brightest cell this pixel covers.
            const auto first = static_cast<std::size_t>(std::max(0.0, r - metresPerPx / 2) / cellM);
            const auto last = static_cast<std::size_t>((r + metresPerPx / 2) / cellM);
            double peakW = 0.0;
            for (std::size_t i = first; i <= last && i < bins.size(); ++i) {
                peakW = std::max(peakW, bins[i]);
            }
            pixel = std::max(pixel, counts.toCount(peakW));
        }
    }
    png::writeGrey(path, sizePx, sizePx, pixels);
}

}  // namespace example
