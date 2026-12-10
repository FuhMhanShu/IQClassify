# IQClassify - qmake-Projektdatei der Qualitaetsmatrix (Stresstestsuite).
#
#   qmake IQClassifyQuality.pro && make && ./iqclassify_quality
#
# Prueft Szenariofamilien ueber Raster und Seeds (Pulsketten, kurze Pulse,
# Frequenzdichte, Pegel, Oversampling/Rolloff, Lokalisierung, Spektral-
# raender, Low-SNR, Invarianten, Fehlalarme, Pfadaequivalenz) und erzwingt
# je Familie eine Mindestquote. Siehe docs/TESTSZENARIEN.md.
#
# Kompiliert die Bibliotheksquellen direkt hinein (kein Link-Schritt gegen
# eine zuvor gebaute Bibliothek noetig). Deshalb muessen hier *alle*
# Bibliotheksquellen stehen - auch solche, die diese Suite nicht direkt
# aufruft: Classifier.cpp referenziert Symbole aus SymbolSync.cpp
# (sanitizeSlice, estimateSymbolsRobust, rsLineFull, ...) und Demodulator.cpp,
# ein fehlender Eintrag faellt erst beim Linken auf. Der CMake-Test
# `iqclassify_project_files` prueft diese Liste gegen src/ und
# include/iqclassify/ und meldet fehlende oder veraltete Eintraege
# (cmake/check_project_files.cmake).

TARGET      = iqclassify_quality
TEMPLATE    = app
CONFIG     += console c++17
CONFIG     -= app_bundle
QT         -= core gui

HEADERS += \
    SignalGenerator.hpp \
    ../include/iqclassify/iqclassify.hpp \
    ../include/iqclassify/Version.hpp \
    ../include/iqclassify/Types.hpp \
    ../include/iqclassify/Config.hpp \
    ../include/iqclassify/Dsp.hpp \
    ../include/iqclassify/PulseSegmenter.hpp \
    ../include/iqclassify/BandExtractor.hpp \
    ../include/iqclassify/Channelizer.hpp \
    ../include/iqclassify/FeatureExtractor.hpp \
    ../include/iqclassify/ModulationParams.hpp \
    ../include/iqclassify/SymbolSync.hpp \
    ../include/iqclassify/Classifier.hpp \
    ../include/iqclassify/StreamingClassifier.hpp \
    ../third_party/pocketfft/pocketfft_hdronly.h

SOURCES += \
    SignalGenerator.cpp \
    test_quality.cpp \
    ../src/Dsp.cpp \
    ../src/PulseSegmenter.cpp \
    ../src/BandExtractor.cpp \
    ../src/Channelizer.cpp \
    ../src/FeatureExtractor.cpp \
    ../src/Classifier.cpp \
    ../src/Demodulator.cpp \
    ../src/SymbolSync.cpp \
    ../src/StreamingClassifier.cpp

# Numerik: keine Floating-Point-Kontraktion (a*b+c als FMA). GCC schaltet
# sie in -std=c++17 von sich aus ab, Clang nicht; ohne diese Zeile haengen
# knappe Schwellenentscheidungen vom Compiler ab. Siehe CMakeLists.txt.
gcc|clang {
    QMAKE_CXXFLAGS += -ffp-contract=off
}

INCLUDEPATH += . ../include ../third_party/pocketfft
