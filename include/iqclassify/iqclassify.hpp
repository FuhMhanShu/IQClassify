// IQClassify - Schirmheader: bindet die komplette Bibliothek ein.
//
//   #include "iqclassify/iqclassify.hpp"
//   iqclassify::ClassifierConfig cfg;               // Schwellwerte
//   iqclassify::ModulationClassifier clf(cfg);
//   auto pulses = clf.classify(iq.data(), iq.size());
//
// Versionskennung: IQCLASSIFY_VERSION_STRING (siehe Version.hpp).

#pragma once

#include "Config.hpp"
#include "ModulationParams.hpp"
#include "Types.hpp"
#include "Version.hpp"
#include "PulseSegmenter.hpp"
#include "BandExtractor.hpp"
#include "Channelizer.hpp"
#include "FeatureExtractor.hpp"
#include "Classifier.hpp"
#include "StreamingClassifier.hpp"
