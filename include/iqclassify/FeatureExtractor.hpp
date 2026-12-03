// IQClassify - Merkmalsextraktion und zeitliche Crops.
//
// Merkmale eines Basisband-Slices: Hoellkurvenstatistik (CV, PAPR,
// fenstergemitteltes PAPR - jeweils ueber den ganzen Crop und ueber den
// Puls-Support, siehe Features::cvCore), Traegerkohaerenz, momentane Frequenz (gepoolt
// um den Resttraeger), Chirp-Fit (hoellkurven^2-gewichtet, mittlere
// 80 % des Pulses), Dwell-Statistik und die dominanten f_inst-Moden
// (Histogramm der hohen Hoellkurve).

#pragma once

#include <cstddef>
#include <utility>
#include <vector>

#include "Config.hpp"
#include "Dsp.hpp"
#include "Types.hpp"

namespace iqclassify {

// Merkmalsvektor eines Pulses (Stufe 1/2 arbeiten darauf).
struct Features {
    std::size_t n = 0;
    double fc = 0.0;
    double bw = 0.0;
    std::size_t bandBins = 0;
    double snrDb = 0.0;
    double flatDb = 0.0;

    std::vector<double> env;    // Hoellkurve |y|
    std::vector<double> ph;     // kontinuierliche Phase ohne
                                // Resttraeger (f.ph entspricht der
                                // akkumulierten Phase)
    std::vector<double> finst;  // momentane Frequenz (n-1 Werte),
                                // Resttraeger entfernt
    // geglaettete Momentanfrequenz (gleitendes Mittel ueber ~n/32 Samples):
    // robust gegen Ausreisser/Entpackungsfehler bei stark verrauschtem
    // f_inst; Chirp-Fits laufen auf dieser Kurve.
    std::vector<double> finstSm;
    double residF = 0.0;        // entfernte Resttraegerfrequenz
    double carrCoh = 0.0;        // |mean(z)| / mean(|z|)
    double cv = 0.0;
    double paprDb = 0.0;
    double paprWDb = 0.0;
    // Polsterungsrobuste Huellkurvenmasse. Der Crop ist bewusst gepolstert
    // (Sicherheitsrand, Blockraster der Segmentierung); diese Polsterung ist
    // Stille/Rauschen und bei kurzen Pulsen ein grosser Anteil des Crops.
    // CV/PAPR ueber den ganzen Crop wachsen dadurch mit der relativen
    // Polsterbreite und nicht mit der Modulation (ein 200-Sample-QPSK-Puls
    // sah wie OFDM aus). Die "Core"-Werte werden daher nur auf dem
    // Puls-Support gemessen: zusammenhaengender Bereich oberhalb 25 % des
    // Crop-Maximums (dieselbe Definition wie die feine Zeitlage
    // startSampleFine/numSamplesFine). Der Support ist laengen- und
    // polsterunabhaengig, damit sind die OFDM-Gates
    // (paprDbCore/cvCore) fuer jede Pulslaenge vergleichbar.
    double cvCore = 0.0;
    double paprDbCore = 0.0;
    double paprWDbCore = 0.0;
    std::size_t coreLen = 0;
    double chirpR2 = 0.0;
    // Anteil der Inlier am Chirp-Fit (gewichtete Masse) = Stuetzmasse der
    // Geraden. Hoch (0.8..1.0) auch bei Stoerungen (Phasenspruenge,
    // Einbrueche, Notches: sie wiegen nur wenige Prozent der Masse), niedrig,
    // wenn die Gerade nur einen Teil des Pulses erklaert. Achtung: FSK2,
    // Treppen und OFDM haben ebenfalls ~1.0 (die MAD-Skala des robusten Fits
    // nimmt die Zwei-Lagen-Streuung als normal an) - diese Signale trennt das
    // R^2 (chirpR2), nicht der Inlieranteil.
    double chirpInlierFrac = 0.0;
    double chirpSweep = 0.0;      // Hub relativ zur Bandbreite
    double chirpSweepAbs = 0.0;   // Hub absolut (cycles/sample) — fuer den
                                   // Fall, dass das Band die ganze Segment-
                                   // Breite umfasst (Fallback-Band)
    // Steigung des robusten Geradenfits an f_inst in cycles/sample^2. Wird
    // fuer die Traegerdrift-Entzerrung gebraucht (ClassifierConfig::
    // driftEqualize): ein Oszillator, der waehrend des Pulses einschwingt,
    // oder die Doppler-Rate eines bewegten Ziels erzeugen genau diese
    // lineare Frequenzrampe. Sie ist *kein* Chirp, solange der Hub klein
    // gegen die belegte Bandbreite bleibt.
    double chirpSlope = 0.0;
    // gefalteter Chirp (V-Form von f_inst, z. B. P3-Code nach Faltung):
    // R^2 der beiden linearen Haelften (min) und Gesamthub relativ zur BW.
    double chirpFoldR2 = 0.0;
    double chirpFoldInlierFrac = 0.0;  // min. Inlieranteil beider Haelften
    double chirpFoldSweep = 0.0;
    double chirpFoldSweepAbs = 0.0;
    double dwell = 0.0;
    double dwellThr = 0.0;
    int nfreqModes = 0;
    double modeConc = 0.0;
};

Features extractFeatures(const std::vector<std::complex<double>>& y,
                         double fc, double bw, std::size_t bandBins,
                         double snrDb, double flatDb,
                         const ClassifierConfig& cfg);

// Zeitliche On/Off-Crops eines Band-Slices (mehrere Pulse koennen sich ein
// Frequenzband teilen). Liefert [i0, i1)-Indizes in y.
std::vector<std::pair<std::size_t, std::size_t>> timeCrops(
    const std::vector<std::complex<double>>& y, const ClassifierConfig& cfg);

}  // namespace iqclassify
