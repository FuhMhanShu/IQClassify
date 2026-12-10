# IQClassify - qmake-Projektdatei fuer die statische Bibliothek.
#
#   qmake IQClassify.pro && make          # Bibliothek bauen
#   (cd tests && qmake IQClassifyTests.pro && make && ./iqclassify_tests)
#
# Reine C++17-Bibliothek ohne Qt-Modulabhaengigkeit.

TARGET      = IQClassify
TEMPLATE    = lib
CONFIG     += staticlib
CONFIG     += c++17
QT         -= core gui

HEADERS += \
    include/iqclassify/iqclassify.hpp \
    include/iqclassify/Version.hpp \
    include/iqclassify/Types.hpp \
    include/iqclassify/Config.hpp \
    include/iqclassify/Dsp.hpp \
    include/iqclassify/PulseSegmenter.hpp \
    include/iqclassify/BandExtractor.hpp \
    include/iqclassify/Channelizer.hpp \
    include/iqclassify/FeatureExtractor.hpp \
    include/iqclassify/ModulationParams.hpp \
    include/iqclassify/SymbolSync.hpp \
    include/iqclassify/Classifier.hpp \
    include/iqclassify/StreamingClassifier.hpp \
    third_party/pocketfft/pocketfft_hdronly.h

SOURCES += \
    src/Dsp.cpp \
    src/PulseSegmenter.cpp \
    src/BandExtractor.cpp \
    src/Channelizer.cpp \
    src/FeatureExtractor.cpp \
    src/Classifier.cpp \
    src/Demodulator.cpp \
    src/SymbolSync.cpp \
    src/StreamingClassifier.cpp

# Numerik: keine Floating-Point-Kontraktion (a*b+c als FMA). GCC schaltet
# sie in -std=c++17 von sich aus ab, Clang nicht; ohne diese Zeile haengen
# knappe Schwellenentscheidungen vom Compiler ab. Siehe CMakeLists.txt.
gcc|clang {
    QMAKE_CXXFLAGS += -ffp-contract=off
}

INCLUDEPATH += include third_party/pocketfft
