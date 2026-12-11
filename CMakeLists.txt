cmake_minimum_required(VERSION 3.10)

# Versionsnummer an genau einer Stelle. Sie wird von
# cmake/check_project_files.cmake gegen include/iqclassify/Version.hpp
# geprueft, damit Header und Paket nicht auseinanderlaufen (der qmake-Build
# liest nur den Header, der CMake-Build nur diese Datei).
set(IQCLASSIFY_VERSION 1.1.0)

project(IQClassify
    VERSION ${IQCLASSIFY_VERSION}
    DESCRIPTION "Modulationsklassifikation von Pulsen in IQ-Signalen"
    LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()

option(IQCLASSIFY_BUILD_TESTS "Testsuite von IQClassify bauen" ON)

# Reproduzierbare Numerik: keine FP-Kontraktion (a*b+c als FMA). Muss vor
# allen Zielen stehen (add_compile_options gilt nur fuer danach angelegte
# Ziele) und fuer Bibliothek, Tests und Werkzeuge gleichermassen gelten -
# Soll und Ist sollen auf derselben Numerik beruhen. An Konsumenten wird die
# Regel nicht vererbt: deren Rechnung ist ihre Sache.
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    add_compile_options(-ffp-contract=off)
endif()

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
    src/SymbolSync.cpp
    src/StreamingClassifier.cpp)

# Namensraum-Alias, damit Konsumenten (auch per add_subdirectory) immer
# denselben Zielnamen schreiben: IQClassify::IQClassify. Ohne Alias muesste
# ein Unterprojekt gegen den nackten Zielnamen linken und wuerde bei einem
# spaeteren find_package-Bezug brechen.
add_library(IQClassify::IQClassify ALIAS IQClassify)

target_include_directories(IQClassify
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:include>)

# third_party ist SYSTEM-Include: Warnungen aus fremdem Code (pocketfft)
# sollen nicht als Warnungen dieses Projekts erscheinen. Das ist die
# Voraussetzung dafuer, dass die strenge Warnliste unten praktikabel bleibt.
#
# Bewusst ein eigener Aufruf: das Schluesselwort SYSTEM muss *vor* dem
# Sichtbarkeitsbereich stehen (target_include_directories(<ziel> [SYSTEM]
# <INTERFACE|PUBLIC|PRIVATE> ...)). In einem gemeinsamen Aufruf wuerde es sonst
# als Include-Verzeichnis interpretiert und landete als ".../SYSTEM" in der
# oeffentlichen Schnittstelle der Bibliothek.
target_include_directories(IQClassify SYSTEM PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/third_party/pocketfft)

# Die C++17-Anforderung wird an Konsumenten *vererbt*. CMAKE_CXX_STANDARD
# oben gilt nur fuer Ziele in diesem Verzeichnis; ein Konsument, der sein Ziel
# woanders definiert, wuerde sonst mit dem Compiler-Default (C++14 oder
# aelter) uebersetzen und an den Headern scheitern.
target_compile_features(IQClassify PUBLIC cxx_std_17)

# Numerik: Floating-Point-Kontraktion ausdruecklich AUS.
#
# Die Klassifikation entscheidet an Schwellen, die gegen simulierte Pulse
# kalibriert sind. Eine kontrahierte Auswertung (a*b+c als FMA) liefert ein
# anderes Ergebnis als eine getrennte, und zwar an genau den Stellen, an denen
# eine Entscheidung knapp ist. GCC schaltet die Kontraktion in -std=c++17 von
# sich aus ab, Clang nicht (-ffp-contract=on ist dort Default) - ohne diese
# Zeile haengen einzelne Entscheidungen also vom Compiler ab. Das Ziel ist
# reproduzierbare, compilerunabhaengige Auswertung nach IEEE-754.
#
# Achtung: add_compile_options gilt nur fuer Ziele, die *danach* angelegt
# werden. Die Regel steht deshalb oben, vor add_library - sie muss auch fuer
# src/ gelten. Genau das war sie eine Weile nicht: sie stand hinter
# add_library, die Bibliothek wurde also weiter mit dem Compiler-Standard
# (-ffp-contract=fast bei gcc, =on bei clang) gebaut, waehrend die Testziele
# die Regel hatten. Der CI-Job compiler-parity fand den Unterschied in den
# RRC-Koeffizienten von rrcTaps (4 von 33 Taps im letzten Bit).

option(IQCLASSIFY_WARNINGS_AS_ERRORS
       "Warnungen der Bibliothek als Fehler behandeln (CI)" OFF)

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    # Strenge Warnliste fuer die *Bibliothek*. Sie steht bewusst nur am Ziel
    # IQClassify und nicht global: die Test- und Werkzeugziele verwenden
    # printf-Idiome (float wird in variadischen Argumenten zu double
    # erweitert) und C-Casts, die hier als Fehler nichts bringen wuerden.
    #
    # -Wuseless-cast und -Wnull-dereference fehlen absichtlich: beide melden
    # im dritten Header (pocketfft) Faelle, die erst nach dem Inlining in
    # unseren Uebersetzungseinheiten sichtbar werden - auch als
    # SYSTEM-Include. In src/ gibt es nach dem Aufraeumen keinen Fall mehr,
    # ein Gate wuerde also nur fremden Code bewerten.
    target_compile_options(IQClassify PRIVATE
        -Wall -Wextra -Wshadow -Wcast-qual -Wdouble-promotion -Wformat=2
        -Wduplicated-cond -Wduplicated-branches -Wlogical-op
        -Wnon-virtual-dtor -Woverloaded-virtual
        -Wzero-as-null-pointer-constant)
    if(IQCLASSIFY_WARNINGS_AS_ERRORS)
        target_compile_options(IQClassify PRIVATE -Werror)
    endif()
endif()

if(IQCLASSIFY_BUILD_TESTS)
    enable_testing()

    # Anzahl der Rauschrealisierungen je Testlauf. Die Suiten laufen ueber
    # mehrere unabhaengige, reproduzierbare Rauschzuege, weil ein einzelner
    # Zug bei Detektoren an der Schwelle nur eine Stichprobe ist (Details in
    # tools/suite_realizations.sh und docs/TESTSZENARIEN.md). In Debug-,
    # Sanitizer- oder Coverage-Builds ist die Suite ein Vielfaches langsamer;
    # dort laesst sich der Aufwand mit -DIQCLASSIFY_TEST_REALIZATIONS=4
    # reduzieren; dann greift nur die Obergrenze der gepoolten Ausfallquote,
    # nicht die Regel gegen systematische Ausfaelle.
    set(IQCLASSIFY_TEST_REALIZATIONS 8 CACHE STRING
        "Anzahl der Rauschrealisierungen je Testlauf (>= 8 fuer die Regel
         'kein Fall darf systematisch scheitern')")
    set(IQCLASSIFY_SUITE_RUNNER
        sh ${CMAKE_CURRENT_SOURCE_DIR}/tools/suite_realizations.sh)

    add_executable(iqclassify_tests
        tests/SignalGenerator.cpp
        tests/test_main.cpp)
    target_include_directories(iqclassify_tests PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/tests)
    target_link_libraries(iqclassify_tests PRIVATE IQClassify::IQClassify)
    # Nicht das nackte Binary, sondern die Auswertung ueber mehrere
    # Realisierungen: kein Fall darf systematisch scheitern, und die gepoolte
    # Ausfallquote bleibt unter der Obergrenze (tools/suite_realizations.sh).
    add_test(NAME iqclassify_tests
             COMMAND ${IQCLASSIFY_SUITE_RUNNER}
                     --runs ${IQCLASSIFY_TEST_REALIZATIONS}
                     -- $<TARGET_FILE:iqclassify_tests>)

    # Qualitaets-/Stresstestsuite: Szenarienmatrix mit Mindesttrefferquoten
    # je Familie (Konfusionsmatrix, Lokalisierungsfehler, Invarianten).
    # Siehe docs/TESTSZENARIEN.md.
    add_executable(iqclassify_quality
        tests/SignalGenerator.cpp
        tests/test_quality.cpp)
    target_include_directories(iqclassify_quality PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/tests)
    target_link_libraries(iqclassify_quality PRIVATE IQClassify::IQClassify)
    # Familienquoten ueber mehrere Realisierungen poolen: eine Mindestquote
    # gilt fuer die gepoolte Quote, nicht fuer eine einzelne Stichprobe.
    add_test(NAME iqclassify_quality
             COMMAND ${IQCLASSIFY_SUITE_RUNNER} --families --runs 4
                     -- $<TARGET_FILE:iqclassify_quality>)

    # Fehler des Test-Runners selbst werden ohne probabilistische Signale
    # geprueft: unvollstaendige Logs und Prozessabbruch sind harte Fehler.
    add_test(NAME iqclassify_suite_runner
             COMMAND sh ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_suite_realizations.sh)

    # Konsistenz der gepflegten Quellenlisten: CMakeLists.txt und die drei
    # .pro-Dateien werden gegen den tatsaechlichen Inhalt von src/ und
    # include/iqclassify/ geprueft, dazu die Versionsnummer im Header gegen
    # set(IQCLASSIFY_VERSION) oben. Genau dieser Abgleich fehlte, als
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
    target_link_libraries(iqclassify_readme_images PRIVATE IQClassify::IQClassify)

    # Streaming CLI fuer rohe IQ-Dateien und SigMF-Daten.
    add_executable(iqclassify_iq tools/classify_iq.cpp)
    target_link_libraries(iqclassify_iq PRIVATE IQClassify::IQClassify)
    if(IQCLASSIFY_BUILD_TESTS)
        find_package(PythonInterp 3 QUIET)
        if(PYTHONINTERP_FOUND)
            add_test(NAME iqclassify_python_adapter
                     COMMAND ${PYTHON_EXECUTABLE}
                         ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_python_adapter.py
                         $<TARGET_FILE:iqclassify_iq>)
        endif()
    endif()

    # Performance-Benchmark: ./build/iqclassify_benchmark
    add_executable(iqclassify_benchmark
        tools/benchmark.cpp
        tests/SignalGenerator.cpp)
    target_include_directories(iqclassify_benchmark PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/tools
        ${CMAKE_CURRENT_SOURCE_DIR}/tests)
    target_link_libraries(iqclassify_benchmark PRIVATE IQClassify::IQClassify)

    # Diagnose der Compiler-Abhaengigkeit (tools/diag_signals.cpp): gibt fuer
    # die bekannten Grenzfaelle Eingabe-Pruefsumme und Entscheidung mit voller
    # Praezision aus, damit sich GCC- und Clang-Lauf diffen lassen. Siehe
    # docs/TESTSZENARIEN.md, Abschnitt "Compilerabhaengigkeit".
    add_executable(iqclassify_diag_signals
        tools/diag_signals.cpp
        tests/SignalGenerator.cpp)
    target_include_directories(iqclassify_diag_signals PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/tools
        ${CMAKE_CURRENT_SOURCE_DIR}/tests)
    target_link_libraries(iqclassify_diag_signals PRIVATE IQClassify::IQClassify)
endif()

# ---------------------------------------------------------------------------
# Installation und find_package-Support
#
#   cmake --install build --prefix /usr/local
#
# Danach findet ein Konsument die Bibliothek mit
#
#   find_package(IQClassify 1.1 REQUIRED)
#   target_link_libraries(myapp PRIVATE IQClassify::IQClassify)
#
# Das exportierte Ziel traegt Include-Verzeichnis und C++17-Anforderung, eine
# eigene Konfiguration im Konsumenten ist nicht noetig. Der Sinn der
# Export-Datei: ohne sie muesste jeder Konsument die Bibliothek als
# Unterprojekt einbinden (add_subdirectory) und deren Include-Pfade von Hand
# setzen - genau die Kopplung, die zu falsch gesetzten Standards und
# fehlenden Pfaden fuehrt.
# ---------------------------------------------------------------------------
include(GNUInstallDirs)
include(CMakePackageConfigHelpers)

# INCLUDES DESTINATION fehlt bewusst: der Include-Pfad steht schon als
# $<INSTALL_INTERFACE:include> am Ziel, ein zweiter Eintrag wuerde den Pfad
# in der exportierten Datei verdoppeln.
install(TARGETS IQClassify
        EXPORT IQClassifyTargets
        ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR})
install(DIRECTORY include/iqclassify
        DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})

install(EXPORT IQClassifyTargets
        FILE IQClassifyTargets.cmake
        NAMESPACE IQClassify::
        DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/IQClassify)

# Versionsdatei fuer find_package(IQClassify 1.1): gleiche Major-Version gilt
# als kompatibel (Semantic Versioning, siehe include/iqclassify/Version.hpp).
write_basic_package_version_file(
    "${CMAKE_CURRENT_BINARY_DIR}/IQClassifyConfigVersion.cmake"
    VERSION ${PROJECT_VERSION}
    COMPATIBILITY SameMajorVersion)

configure_package_config_file(
    "${CMAKE_CURRENT_SOURCE_DIR}/cmake/IQClassifyConfig.cmake.in"
    "${CMAKE_CURRENT_BINARY_DIR}/IQClassifyConfig.cmake"
    INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/IQClassify)

install(FILES
        "${CMAKE_CURRENT_BINARY_DIR}/IQClassifyConfig.cmake"
        "${CMAKE_CURRENT_BINARY_DIR}/IQClassifyConfigVersion.cmake"
        DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/IQClassify)
