# cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j && ./build/minimal_example
cmake_minimum_required(VERSION 3.16)
project(radar_lab LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

add_subdirectory(fmcw_radar)

# Needs libembree-dev
find_package(embree 4 REQUIRED)
add_executable(minimal_example examples/minimal_example.cpp)
target_link_libraries(minimal_example PRIVATE fmcw_radar::fmcw_radar embree)
target_compile_definitions(minimal_example PRIVATE
    FMCW_RADAR_DEFAULT_CONFIG="${CMAKE_CURRENT_SOURCE_DIR}/fmcw_radar/configs/radar.json"
    FMCW_RADAR_SHIPS_DIR="${CMAKE_CURRENT_SOURCE_DIR}/assets/ships")
