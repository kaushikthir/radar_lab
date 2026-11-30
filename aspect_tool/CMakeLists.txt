# aspect_tool: sigma(psi) tables for EXT-ASPECT, built against the SRC
# radar library (the lab's fmcw_radar/ copy has no aspect_rcs).
#
#   cmake -S ~/lotusim_ws/radar_lab/aspect_tool -B ~/lotusim_ws/radar_lab/aspect_tool/build -DCMAKE_BUILD_TYPE=Release
#   cmake --build ~/lotusim_ws/radar_lab/aspect_tool/build -j
#   aspect_tool/build/aspect_rcs_table RADAR.json MESH.dae [--range 300] [--height 2] [--step 5]
cmake_minimum_required(VERSION 3.16)
project(aspect_tool LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

add_subdirectory(
    $ENV{HOME}/lotusim_ws/src/LOTUSim/systems/sensors/fmcw_radar_sensor/src/fmcw_radar
    fmcw_radar_src)

find_package(gz-common5 REQUIRED COMPONENTS graphics)
find_package(Threads REQUIRED)

add_executable(aspect_rcs_table aspect_rcs_table.cpp)
target_link_libraries(aspect_rcs_table
    PRIVATE fmcw_radar::fmcw_radar gz-common5::graphics Threads::Threads)

# DT_RPATH (not RUNPATH) beats the ROS LD_LIBRARY_PATH, so the freshly
# built src library loads, not the older installed one (ABI crash).
target_link_options(aspect_rcs_table PRIVATE -Wl,--disable-new-dtags)

add_executable(canonical_rcs canonical_rcs.cpp)
target_link_libraries(canonical_rcs
    PRIVATE fmcw_radar::fmcw_radar gz-common5::graphics Threads::Threads)
target_link_options(canonical_rcs PRIVATE -Wl,--disable-new-dtags)
