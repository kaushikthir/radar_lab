# radar_lab: the fmcw_radar library plus examples (not a colcon package).
#
#   cmake -S ~/lotusim_ws/radar_lab -B ~/lotusim_ws/radar_lab/build -DCMAKE_BUILD_TYPE=Release
#   cmake --build ~/lotusim_ws/radar_lab/build -j
#   ~/lotusim_ws/radar_lab/build/minimal_example
cmake_minimum_required(VERSION 3.16)
project(radar_lab LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

add_subdirectory(fmcw_radar)

# Minimal example: three ship meshes, one rotation. Needs Embree (sudo apt install libembree-dev).
find_package(embree 4 REQUIRED)
add_executable(minimal_example examples/minimal_example.cpp)
target_link_libraries(minimal_example PRIVATE fmcw_radar::fmcw_radar embree)
target_compile_definitions(minimal_example PRIVATE
    FMCW_RADAR_DEFAULT_CONFIG="${CMAKE_CURRENT_SOURCE_DIR}/fmcw_radar/configs/radar.json"
    FMCW_RADAR_SHIPS_DIR="${CMAKE_CURRENT_SOURCE_DIR}/assets/ships")

# Tests: config, validation, RCS tables, range law, noise, baseline output.
#   cmake --build build && ./build/radar_tests     (or: cd build && ctest)
enable_testing()
add_executable(radar_tests fmcw_radar/tests/radar_tests.cpp)
target_link_libraries(radar_tests PRIVATE fmcw_radar::fmcw_radar)
target_compile_definitions(radar_tests PRIVATE
    FMCW_RADAR_CONFIG_DIR="${CMAKE_CURRENT_SOURCE_DIR}/fmcw_radar/configs")
add_test(NAME radar_tests COMMAND radar_tests WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
