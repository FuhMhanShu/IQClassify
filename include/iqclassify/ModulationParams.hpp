// IQClassify - Modulationsparameter und Demodulationsergebnis.
//
// Dieses Modul beantwortet zwei Fragen zu einem bereits erkannten Puls:
//
//   1. "Welche Modulationsparameter hat der Puls?"  -> ModulationParams
//      (Traegerfrequenz/-phase, Symboltakt, Konstellationsordnung,
//      Frequenzhub bei FSK, CP-Laenge bei OFDM, Chirp-/Code-Parameter,
//      SNR/MER/EVM, IQ-Imbalance). Gefuellt von
//      ModulationClassifier::analyzeParameters().
//
//   2. "Welche Symbole und Bits stecken im Puls?"   -> DemodResult
//      (entzerrte Symbole, ideale Entscheidungspunkte, Konstellations-
//      indizes und Gray-codierte Bits). Gefuellt von
//      ModulationClassifier::demodulate().
//
// Konventionen (identisch zu Types.hpp): alle Frequenzen sind auf die
// Abtastrate normiert (fs = 1), fraktionale Frequenzen sind zyklisch in
// [0,1); Sample-Zeitpositionen sind Indizes in den IQ-Puffer; Winkel sind in
// rad. Die Zeitachse eines Ergebnisses beginnt am samplegenauen Pulsanfang
// startSample (= PulseResult::startSampleFine): Slice-Sample 0 entspricht
// startSample, Symbol k dem Sample
//     startSample + timingOffset + k * sps .
//
// Siehe docs/DEMODULATION.md fuer die Herleitung, die Grenzen und die
// Bit-/Gray-Konventionen.

#pragma once

#include <complex>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

#include "Types.hpp"

namespace iqclassify {

// Parameter eines FSK-Pulses (FSK2). Die beiden Toene liegen symmetrisch um
// die Pulsmitte; der Hub ist der halbe Tonabstand.
struct FskParams {
    bool valid = false;
    double sps = 0.0;              // Samples pro Symbol
    double symbolRateNorm = 0.0;   // 1/sps (Symbol/s / fs)
    double timingOffset = 0.0;     // Zeitpunkt des ersten Symbolrasters in
                                   // [0, sps), relativ zu startSample
    std::size_t numSymbols = 0;    // Anzahl ausgewerteter Symbole
    double toneLowNorm = 0.0;      // unterer Ton, relativ zur Pulsmitte
                                   // (fraktional, vorzeichenbehaftet)
    double toneHighNorm = 0.0;     // oberer Ton, relativ zur Pulsmitte
    double deviationNorm = 0.0;    // Hub = (toneHigh - toneLow)/2
    double toneSpacingNorm = 0.0;  // toneHigh - toneLow (2*Hub)
    double separationDb = 0.0;     // Ton-Trennschaerfe
                                   // 20*log10(Hub / RMS-Abweichung der
                                   // Symbolfrequenzen von ihrem Ton)
};

// Parameter eines OFDM-Pulses aus der zyklischen Praefix-Korrelation.
struct OfdmParams {
    bool valid = false;
    std::size_t fftSize = 0;         // Nutzteillaenge N in Samples
    std::size_t cpLen = 0;           // zyklisches Praefix G in Samples
    std::size_t symbolPeriod = 0;    // N + G
    double subcarrierSpacingNorm = 0.0;  // 1/N (fraktional)
    double cpRatio = 0.0;            // G / N
    double numSymbols = 0.0;         // Nutzlaenge / (N + G), fraktional
    double cpPeak = 0.0;             // normierte CP-Autokorrelation [0,1]
    // Ergebnisse der Untertraeger-Analyse (docs/DEMODULATION.md, 4.2):
    std::size_t ofdmSymbols = 0;         // ausgewertete OFDM-Symbole
    std::size_t activeSubcarriers = 0;   // belegte Untertraeger
    int subcarrierOrder = 0;             // Ordnung je Untertraeger
                                         // (0 = nicht bestimmbar)
};

// Saemtliche geschaetzten Parameter eines erkannten Pulses. Nicht jede
// Modulation fuellt jedes Feld; die typabhaengigen Bloecke (fsk, ofdm,
// chirp, frank, pcode, barker) sind nur fuer ihre Modulationsart gueltig
// (jeweils valid == true).
struct ModulationParams {
    bool valid = false;            // Parameter vollstaendig geschaetzt
    ModulationType type = ModulationType::Unknown;

    // ---- Lage im Puffer
    std::size_t startSample = 0;   // PulseResult::startSampleFine
    std::size_t numSamples = 0;    // PulseResult::numSamplesFine
    // Einschwingphase am Pulsanfang (Settling): Symbole/Samples, die vor dem
    // ersten Nutz-Symbol liegen (siehe DemodResult).
    std::size_t transientSymbols = 0;
    std::size_t transientSamples = 0;

    // ---- Traeger
    // Absolute Traegerfrequenz des Pulses, zyklisch in [0,1). Bei
    // konstellationsbasierten Verfahren ist sie um die Phasenambiguitaet
    // (siehe DemodResult) bestimmt; bei FSK ist es die Mittenfrequenz
    // zwischen den beiden Toenen.
    double carrierFreqNorm = 0.0;
    // Traegerphase am Slice-Anfang (startSample), rad, in [-pi, pi).
    // Konvention: die Phase, um die das empfangene Signal gedreht werden
    // muss, damit es auf dem idealen Konstellationsraster liegt (also die
    // Phase des zu entfernenden Resttraegers am Pulsanfang).
    double carrierPhaseAtStart = 0.0;
    // Resttraeger relativ zur Mittenfrequenz des detektierten Bandes
    // (carrierFreqNorm - PulseResult::centerFreqRefined), fraktional.
    // Positiv = der Puls liegt oberhalb der Bandmitte.
    double freqOffsetNorm = 0.0;

    // ---- Symboltakt (konstellations-/codebasiert; 0 bei CW/Chirp/OFDM)
    double sps = 0.0;              // Samples pro Symbol
    double symbolRateNorm = 0.0;   // 1/sps (Symbol/s / fs)
    double timingOffset = 0.0;     // Zeitpunkt des ersten Symbols relativ zu
                                   // startSample, in [0, sps)
    std::size_t numSymbols = 0;    // Anzahl ausgewerteter Symbole/Chips

    // ---- Konstellation
    int order = 0;                 // M: 2/4/16/64/256 (CW: 1, FSK2: 2,
                                   // Radar-Codes: Code-Ordnung)
    int bitsPerSymbol = 0;         // log2(M) (0 = keine Bit-Zuordnung)

    // ---- Pegel und Band
    double amplitudeRms = 0.0;     // RMS-Amplitude des Pulses (Eingangsskala)
    double powerDb = 0.0;          // 20*log10(amplitudeRms), dBFS-nah
    double bandwidthNorm = 0.0;    // belegte Bandbreite (PulseResult)
    double excessBandwidth = 0.0;  // bandwidthNorm/symbolRateNorm - 1
                                   // (RRC-Rolloff-Obergrenze; 0 wenn keine
                                   // Symbolrate)

    // ---- Qualitaet
    double snrDb = 0.0;            // SNR aus der Detektion (PulseResult)
    double evmRmsPercent = 0.0;    // EVM (RMS, bezogen auf mittlere
                                   // Symbolleistung; 0 = perfekt)
    double merDb = 0.0;            // Modulationsfehlerverhaeltnis
                                   // 10*log10(P_Signal/P_Fehler)
    double snrSymbolDb = merDb;    // SNR-Schaetzung aus den Symbolen
                                   // (gleich MER; bei FSK: separationDb)

    // ---- Hardware-Diagnose
    double dcOffsetNorm = 0.0;     // |Mittelwert des Slices| / RMS-Amplitude
    bool iqImbalanceValid = false; // nur fuer eigentliche Konstellationen
                                   // (QPSK, QAM16/64/256) und N >= 64
    double iqGainImbalanceDb = 0.0;  // 20*log10((1+|beta|)/(1-|beta|)):
                                     // I/Q-Verstaerkungsfehler in dB
    double iqQuadratureErrorDeg = 0.0;  // Quadraturfehler in Grad
                                        // (2*arg(beta))

    // ---- Typabhaengige Parameter
    FskParams fsk;
    OfdmParams ofdm;
    ChirpParams chirp;             // Chirp
    FrankParams frank;             // FrankCode
    PcodeParams pcode;             // PCode
    BarkerParams barker;           // BarkerCode
};

// Optionen der Demodulation.
struct DemodOptions {
    // Aufloesung der Phasenambiguitaet: 0..(ambiguityCandidates-1). Das
    // Ergebnis wird vor der Entscheidung um ambiguityIndex * ambiguityStepRad
    // gedreht. Ohne bekannten Referenzsymbol-/Pilotensatz ist die absolute
    // Phasenlage nicht aus den Daten bestimmbar (die Konstellationen sind
    // symmetrisch: BPSK pi, QPSK/QAM pi/2) - siehe docs/DEMODULATION.md.
    int ambiguityIndex = 0;
    // Entscheidungsrueckgekoppelte Nachregelung (Resttraeger, Phase,
    // Verstaerkung) ueber den ganzen Puls; false = nur die Grobschaetzung.
    bool decisionDirected = true;
    // Maximale Iterationen der Nachregelung.
    int maxIterations = 5;
    // Symbole mit einer Abweichung groesser diesem Winkel werden als
    // Ausreisser aus der Phasen-/Frequenzschaetzung entfernt (robuste
    // Regression). rad.
    double outlierRad = 0.45;
    // Konstellationsordnung der OFDM-Untertraeger (4, 16 oder 64), 0 =
    // automatisch. Die Ordnung ist aus dem Puls allein nicht eindeutig
    // bestimmbar, weil die Gitter quadratischer QAM ineinander verschachtelt
    // sind (die Punkte von 16-QAM liegen auf dem 64-QAM-Gitter); die
    // Automatik nimmt deshalb die kleinste Ordnung, die die Beobachtung
    // erklaert (4 -> 16 -> 64), mit einer Toleranz aus dem geschaetzten
    // Rauschabstand. Wer die Ordnung kennt, setzt sie und spart die Suche.
    // 256 wird nie automatisch gewaehlt.
    int ofdmSubcarrierOrder = 0;
    // Einschwingphase am Pulsanfang erkennen und verwerfen (Voreinstellung
    // an). Ein realer Puls schwingt ein, bevor er Nutzdaten traegt; die
    // betroffenen Symbole werden nicht geliefert, sondern in
    // DemodResult::transientSymbols gezaehlt. Abschalten nur fuer
    // Laborvergleiche (idealisierte Signale ohne Settling).
    bool detectTransient = true;
};

// Ergebnis einer Demodulation. Die Bitfolge ist die Verkettung der
// bitsPerSymbol Bits eines jeden Symbols (MSB zuerst). Gray-Konventionen:
//   BPSK:  Bit 0 = Phase 0 (+1), Bit 1 = Phase pi (-1).
//   QPSK:  Bit 0 = I-Zweig (0 bei +1, 1 bei -1), Bit 1 = Q-Zweig.
//   QAM:   je Zweig b = log2(sqrt(M)) Bits, Gray-codiert ueber den
//          aufsteigenden Levelindex; I-Bits vor Q-Bits.
//   FSK2:  Bit 0 = unterer Ton, Bit 1 = oberer Ton.
//   Barker/BPSK-Chips: Bit 0 = +1, Bit 1 = -1.
struct DemodResult {
    bool valid = false;
    ModulationType type = ModulationType::Unknown;

    std::size_t startSample = 0;   // Slice-Anfang im Puffer
    std::size_t numSamples = 0;    // Slice-Laenge

    double sps = 0.0;              // Samples pro Symbol/Chip
    double symbolRateNorm = 0.0;   // 1/sps
    // Zeitpunkt des ersten Nutz-Symbols relativ zu startSample, in
    // [0, sps). Symbol k (und seine Bits) liegt bei
    //     startSample + timingOffset + k * sps .
    double timingOffset = 0.0;
    // Einschwingphase am Pulsanfang: Anzahl der Symbole, die als Settling
    // verworfen wurden. Ein realer Puls schwingt ein (AGC, Filtergruppe,
    // Synthesizer/PLL); in dieser Zeit traegt er keine Nutzdaten. Die
    // gelieferten Symbole/Bits beginnen deshalb NACH dieser Phase, und
    // startSample + transientSamples ist der Beginn der Nutzdaten.
    std::size_t transientSymbols = 0;
    std::size_t transientSamples = 0;

    double carrierFreqNorm = 0.0;      // Traeger, zyklisch [0,1)
    double carrierPhaseAtStart = 0.0;  // Traegerphase am Slice-Anfang, rad

    int order = 0;                 // Konstellationsordnung M
    int bitsPerSymbol = 0;         // log2(M)
    int ambiguityCandidates = 1;   // 1 (eindeutig), 2 (BPSK), 4 (QPSK/QAM)
    double ambiguityStepRad = 0.0; // Rotationsschritt der Ambiguitaetsgruppe
    int ambiguityIndex = 0;        // verwendeter Kandidat

    // Entzerrte Empfangssymbole (auf mittlere Leistung 1 normiert,
    // Resttraeger entfernt, Phase ausgerichtet), ideale Entscheidungspunkte
    // und Konstellationsindizes (0..M-1, Gray-Reihenfolge).
    std::vector<std::complex<double>> symbols;
    std::vector<std::complex<double>> decisions;
    std::vector<int> symbolIndex;
    // Demodulierte Bits (MSB zuerst je Symbol, Gray-codiert).
    std::vector<std::uint8_t> bits;

    // FSK2: Frequenz je Symbol (fraktional, relativ zur Pulsmitte) und
    // Tonentscheidung (0 = unterer Ton, 1 = oberer Ton).
    std::vector<double> symbolFreqs;
    std::vector<int> fskTone;

    // OFDM: Rasterparameter. Die Ergebnisvektoren (symbols/decisions/
    // symbolIndex/subcarrierIndex/bits) sind symbolweise gefuellt - je
    // OFDM-Symbol alle belegten Untertraeger in aufsteigender Frequenz.
    // symbolIndex ist auch bei OFDM der Konstellationsindex; der Traeger
    // steht in subcarrierIndex (vorzeichenbehaftet, 0 = Bandmitte des
    // Slices). sps ist die OFDM-Symboldauer N + G in Samples.
    std::size_t fftSize = 0;         // N in Samples
    std::size_t cpLen = 0;           // G in Samples
    std::size_t numSubcarriers = 0;  // belegte Untertraeger
    std::size_t numOfdmSymbols = 0;  // ausgewertete OFDM-Symbole
    std::vector<int> subcarrierIndex;

    double evmRmsPercent = 0.0;    // EVM (RMS) in Prozent
    double merDb = 0.0;            // Modulationsfehlerverhaeltnis in dB
    double snrEstDb = 0.0;         // SNR-Schaetzung aus den Symbolen

    // Fehlerfreie Bitanzahl ist ohne Referenz nicht bestimmbar; die
    // mittlere Zuverlaessigkeit je Symbol liefert confidence (0..1,
    // aus dem Abstand zur Entscheidungsgrenze relativ zur Rauschstreuung).
    double confidence = 0.0;
};

// Textform der Parameter fuer Logging/Diagnose (mehrzeilig, stabil
// formatiert; nuetzlich fuer Beispielausgaben in Tutorials).
std::string toString(const ModulationParams& p);
std::string toString(const DemodResult& d);

}  // namespace iqclassify
