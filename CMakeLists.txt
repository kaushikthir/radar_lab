# radar_lab: offline bench for the fmcw_radar library (not a colcon package).
#
#   cmake -S ~/lotusim_ws/radar_lab -B ~/lotusim_ws/radar_lab/build -DCMAKE_BUILD_TYPE=Release
#   cmake --build ~/lotusim_ws/radar_lab/build -j
cmake_minimum_required(VERSION 3.16)
project(radar_lab LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

add_subdirectory(fmcw_radar)

find_package(gz-common5 REQUIRED COMPONENTS graphics)
find_package(nlohmann_json REQUIRED)
find_package(Threads REQUIRED)

add_executable(radar_bench bench/radar_bench.cpp)
target_link_libraries(radar_bench
    PRIVATE fmcw_radar::fmcw_radar gz-common5::graphics nlohmann_json::nlohmann_json
            Threads::Threads)

# Unit tests and the bit-exact regression check, from the src package's
# test folder (one copy of the tests), run against this lab library.
#   cmake --build build --target lab_tests && (cd build && ./lab_tests && ./lab_regression)
set(SRC_PACKAGE $ENV{HOME}/lotusim_ws/src/LOTUSim/systems/sensors/fmcw_radar_sensor)
find_package(GTest QUIET)

if(GTest_FOUND)
    add_executable(lab_tests
        ${SRC_PACKAGE}/test/test_fmcw_radar.cpp
        ${SRC_PACKAGE}/test/test_extensions.cpp)
    target_link_libraries(lab_tests PRIVATE fmcw_radar::fmcw_radar GTest::gtest_main)
    target_compile_definitions(lab_tests PRIVATE
        FMCW_RADAR_SOURCE_CONFIG_DIR="${CMAKE_CURRENT_SOURCE_DIR}/fmcw_radar/configs")

    add_executable(lab_regression ${SRC_PACKAGE}/test/test_regression.cpp)
    target_link_libraries(lab_regression PRIVATE fmcw_radar::fmcw_radar GTest::gtest_main)
    target_compile_definitions(lab_regression PRIVATE
        FMCW_RADAR_SOURCE_CONFIG_DIR="${CMAKE_CURRENT_SOURCE_DIR}/fmcw_radar/configs"
        FMCW_RADAR_TEST_DATA_DIR="${SRC_PACKAGE}/test/data")
endif()
