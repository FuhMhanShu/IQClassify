cmake_minimum_required(VERSION 3.10)
project(IQClassify
    VERSION 1.0.0
    DESCRIPTION "Modulationsklassifikation von Pulsen in IQ-Signalen"
    LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()

option(IQCLASSIFY_BUILD_TESTS "Testsuite von IQClassify bauen" ON)

# Statische Bibliothek. PocketFFT (header-only, third_party) ist die
# einzige Abhaengigkeit und wird privat in src/Dsp.cpp eingebunden.
add_library(IQClassify STATIC
    src/BandExtractor.cpp
    src/Channelizer.cpp
    src/Classifier.cpp
    src/Demodulator.cpp
    src/Dsp.cpp
    src/FeatureExtractor.cpp
    src/PulseSegmenter.cpp
    src/SymbolSync.cpp)

target_include_directories(IQClassify
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:include>
    PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/third_party/pocketfft)

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(IQClassify PRIVATE -Wall -Wextra)
endif()

if(IQCLASSIFY_BUILD_TESTS)
    enable_testing()
    add_executable(iqclassify_tests
        tests/SignalGenerator.cpp
        tests/test_main.cpp)
    target_include_directories(iqclassify_tests PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/tests)
    target_link_libraries(iqclassify_tests PRIVATE IQClassify)
    add_test(NAME iqclassify_tests COMMAND iqclassify_tests)

    # Qualitaets-/Stresstestsuite: Szenarienmatrix mit Mindesttrefferquoten
    # je Familie (Konfusionsmatrix, Lokalisierungsfehler, Invarianten).
    # Siehe docs/TESTSZENARIEN.md.
    add_executable(iqclassify_quality
        tests/SignalGenerator.cpp
        tests/test_quality.cpp)
    target_include_directories(iqclassify_quality PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/tests)
    target_link_libraries(iqclassify_quality PRIVATE IQClassify)
    add_test(NAME iqclassify_quality COMMAND iqclassify_quality)

    # Konsistenz der gepflegten Quellenlisten: CMakeLists.txt und die drei
    # .pro-Dateien werden gegen den tatsaechlichen Inhalt von src/ und
    # include/iqclassify/ geprueft. Genau dieser Abgleich fehlte, als
    # tests/IQClassifyQuality.pro die Quellen SymbolSync.cpp und
    # Demodulator.cpp nicht mehr listete: CMake und CI blieben gruen, nur der
    # qmake-Build brach beim Linken ab. Siehe cmake/check_project_files.cmake.
    add_test(NAME iqclassify_project_files
             COMMAND ${CMAKE_COMMAND} -DROOT=${CMAKE_CURRENT_SOURCE_DIR}
                     -P ${CMAKE_CURRENT_SOURCE_DIR}/cmake/check_project_files.cmake)
endif()

# Generator fuer die README-Bilder (docs/images/*.png), aus dem Repo-Root:
#   ./build/iqclassify_readme_images
option(IQCLASSIFY_BUILD_TOOLS "README-Bildgenerator bauen" ON)
if(IQCLASSIFY_BUILD_TOOLS)
    add_executable(iqclassify_readme_images
        tools/readme_images.cpp
        tests/SignalGenerator.cpp)
    target_include_directories(iqclassify_readme_images PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/tools
        ${CMAKE_CURRENT_SOURCE_DIR}/tests)
    target_link_libraries(iqclassify_readme_images PRIVATE IQClassify)

    # Performance-Benchmark: ./build/iqclassify_benchmark
    add_executable(iqclassify_benchmark
        tools/benchmark.cpp
        tests/SignalGenerator.cpp)
    target_include_directories(iqclassify_benchmark PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/tools
        ${CMAKE_CURRENT_SOURCE_DIR}/tests)
    target_link_libraries(iqclassify_benchmark PRIVATE IQClassify)
endif()

# Installations-Support (optional)
include(GNUInstallDirs)
install(TARGETS IQClassify ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR})
install(DIRECTORY include/iqclassify DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
