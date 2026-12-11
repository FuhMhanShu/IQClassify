// IQClassify - Stufe 1 (grobe Klasse) und Stufe 2 (Modulationsart).
//
// Stufe 1 ordnet jeden (Band, Zeitcrop)-Abschnitt einer groben Klasse zu:
//   Tone                -> unmodulierter Traeger
//   FrequencyModulated  -> Chirp / FSK
//   PhaseModulated      -> PSK / QAM (konstellationsbasiert)
//   NoiseLike           -> OFDM-artig flaechiges Signal
//
// Stufe 2 entscheidet innerhalb der Klasse: OFDM ueber zyklisches
// Praefix (Autokorrelationsspitze + Talreinheit + Halbseiten-
// Konsistenz), PSK ueber Symboltiming, Resttraeger (z^4-Kohaerenz),
// Phasenfaltung und Kumulanten, QAM-Ordnung ueber einen rotations-
// invarianten Rasterfit der analytischen Levelgitter.

#pragma once

#include <cstddef>
#include <vector>

#include "BandExtractor.hpp"
#include "Channelizer.hpp"
#include "Config.hpp"
#include "FeatureExtractor.hpp"
#include "ModulationParams.hpp"
#include "Types.hpp"

namespace iqclassify {

class ModulationClassifier {
public:
    explicit ModulationClassifier(const ClassifierConfig& cfg)
        : cfg_(cfg) {}

    // Klassifiziert alle Pulse im IQ-Puffer. Rueckgabe: ein Ergebnis je
    // erkanntem Puls, zeitlich sortiert.
    std::vector<PulseResult> classify(const std::complex<double>* iq,
                                      std::size_t n) const;

    // Komfortvariante fuer float-Eingaenge (interne Rechnung bleibt
    // in Doppelpraezision, wie in der Validierungsreferenz).
    std::vector<PulseResult> classifyF(const std::complex<float>* iq,
                                      std::size_t n) const;

    // Liefert den Basisband-Slice eines bereits klassifizierten Pulses
    // aus dem IQ-Puffer (zum Wiederfinden des Pulses im Signal):
    // Zeitfenster [startSampleFine, startSampleFine + numSamplesFine),
    // Bandpass um centerFreqRefined mit bandwidthNorm. Rueckgabe[k]
    // entspricht iq[startSampleFine + k], frequenzverschoben auf die
    // Mittenfrequenz des Pulses (Rueckverschiebung mit
    // e^{+j*2pi*centerFreqRefined*k}). Nullzeiger/leere Eingabe oder ein
    // Puls ausserhalb des Puffers liefern ein leeres Ergebnis.
    std::vector<std::complex<double>> extractPulse(
        const std::complex<double>* iq, std::size_t n,
        const PulseResult& pulse) const;

    // float-Variante von extractPulse.
    std::vector<std::complex<float>> extractPulseF(
        const std::complex<float>* iq, std::size_t n,
        const PulseResult& pulse) const;

    // PSK-Puls phasenrichtig aufsynchronisieren: Traegerfrequenz/-phase am
    // Pulsanfang (startSampleFine), Symboltakt (sps, timingOffset) und die
    // derotierten Symbole. Batch-Schaetzung ueber den ganzen Puls, daher
    // kein Einschwingvorgang eines Clock-Synchronizers. Nur fuer BPSK/QPSK.
    PskSync synchronizePsk(const std::complex<double>* iq, std::size_t n,
                           const PulseResult& pulse) const;
    PskSync synchronizePskF(const std::complex<float>* iq, std::size_t n,
                            const PulseResult& pulse) const;

    // Alle Parameter eines erkannten Chirp-Pulses (Anfang/Ende, Frequenz
    // am Anfang/Ende, Hub, Steigung, Richtung, R^2, SNR). Nur fuer Chirp.
    ChirpParams analyzeChirp(const std::complex<double>* iq, std::size_t n,
                             const PulseResult& pulse) const;
    ChirpParams analyzeChirpF(const std::complex<float>* iq, std::size_t n,
                              const PulseResult& pulse) const;

    // Alle Parameter eines erkannten Frank-Code-Pulses (polyphase
    // Radar-Code): Ordnung M, Code-Laenge N = M^2, Chip-Rate, Mittenfrequenz,
    // belegtes Band, SNR, R^2 der Stufen-Mitten und die geschaetzten
    // Code-Phasen (N Werte). Nur fuer FrankCode.
    FrankParams analyzeFrank(const std::complex<double>* iq, std::size_t n,
                             const PulseResult& pulse) const;
    FrankParams analyzeFrankF(const std::complex<float>* iq, std::size_t n,
                              const PulseResult& pulse) const;

    // Parameter eines erkannten P1/P2-Codes (polyphase Radar-Code):
    // Subtyp (1 = P1, 2 = P2), Ordnung M, Code-Laenge M^2, Chip-Rate,
    // Code-Phasen und RMS-Fehler gegen das Phasen-Gesetz. Nur fuer PCode.
    PcodeParams analyzePcode(const std::complex<double>* iq, std::size_t n,
                             const PulseResult& pulse) const;
    PcodeParams analyzePcodeF(const std::complex<float>* iq, std::size_t n,
                              const PulseResult& pulse) const;

    // Parameter eines erkannten Barker-Codes (BPSK-Puls): Laenge (7/11/13),
    // +/-1-Chipfolge, Wiederholungen, Chip-Rate (sps), Traeger. Nur fuer
    // BarkerCode.
    BarkerParams analyzeBarker(const std::complex<double>* iq, std::size_t n,
                               const PulseResult& pulse) const;
    BarkerParams analyzeBarkerF(const std::complex<float>* iq, std::size_t n,
                                const PulseResult& pulse) const;

    // Symbol-Schnittstelle fuer PSK, Barker (BPSK-Chips) und FSK: liefert
    // Symboltakt und Symbole bzw. Frequenz/Ton-Entscheidung pro Symbol (FSK2).
    // Fuer andere Modulationen ist valid == false.
    SymbolStream extractSymbols(const std::complex<double>* iq, std::size_t n,
                                const PulseResult& pulse) const;
    SymbolStream extractSymbolsF(const std::complex<float>* iq, std::size_t n,
                                 const PulseResult& pulse) const;

    // Modulationsparameter eines erkannten Pulses: Traegerfrequenz/-phase,
    // Symboltakt (sps, Rate, Timing), Konstellationsordnung, Pegel,
    // SNR/MER/EVM, IQ-Imbalance/DC-Offset sowie die typabhaengigen Bloecke
    // (FSK-Toene, OFDM-CP/FFT-Laenge, Chirp-, Frank-, P-Code- und
    // Barker-Parameter). Die Modulationsart stammt aus dem PulseResult
    // (Stufe 2); fuer ModulationType::Unknown ist valid == false.
    ModulationParams analyzeParameters(const std::complex<double>* iq,
                                       std::size_t n,
                                       const PulseResult& pulse) const;
    ModulationParams analyzeParametersF(const std::complex<float>* iq,
                                        std::size_t n,
                                        const PulseResult& pulse) const;

    // Komfortvariante: Parameter fuer alle Pulse aus classify() (gleiche
    // Reihenfolge wie die uebergebene Pulsliste, ein Eintrag je Puls).
    std::vector<ModulationParams> analyzeAll(
        const std::complex<double>* iq, std::size_t n,
        const std::vector<PulseResult>& pulses) const;
    std::vector<ModulationParams> analyzeAllF(
        const std::complex<float>* iq, std::size_t n,
        const std::vector<PulseResult>& pulses) const;

    // Robuste Demodulation eines erkannten Pulses: entzerrte Symbole,
    // ideale Entscheidungspunkte, Konstellationsindizes und die Bits
    // (MSB zuerst, Gray-codiert; Konventionen in ModulationParams.hpp).
    //
    // Unterstuetzte Arten und ihr Ergebnis:
    //   BPSK, QPSK, QAM16/64/256, BarkerCode: Symbole + Bits (order 2/4/16/
    //       64/256, bitsPerSymbol 1/2/4/6/8; BarkerCode wird als BPSK
    //       demoduliert).
    //   FSK2: Tonentscheidung je Symbol (`fskTone`, `symbolFreqs`) und Bits
    //       (order 2, bitsPerSymbol 1).
    //   OFDM: eindimensionale Bitfolge ueber das Zeit-Frequenz-Raster
    //       (symbolweise, je Symbol alle belegten Untertraeger aufsteigend;
    //       Traeger in `subcarrierIndex`, Aufloesung der 8-fachen
    //       Frequenzachsen-/Phasenambiguitaet ueber
    //       `DemodOptions::ambiguityIndex`).
    //
    // Fuer Unmodulated (CW), Chirp, FrankCode und PCode ist `valid == false`:
    // diese Arten haben keine bitweis definierte Modulation. Ihre Parameter
    // liefert `analyzeParameters` (bzw. `analyzeChirp`/`analyzeFrank`/
    // `analyzePcode`); `demodulate` bricht dort bewusst ohne Ergebnis ab.
    //
    // Die Demodulation ist batchweise und robust gegen Amplitude,
    // Traegerrest, Phase und Timing; eine Einschwingphase am Pulsanfang wird
    // erkannt und in `transientSymbols`/`transientSamples` gemeldet, nicht
    // als Nutzdaten ausgegeben (siehe docs/DEMODULATION.md).
    DemodResult demodulate(const std::complex<double>* iq, std::size_t n,
                           const PulseResult& pulse,
                           const DemodOptions& opts = DemodOptions{}) const;
    DemodResult demodulateF(const std::complex<float>* iq, std::size_t n,
                            const PulseResult& pulse,
                            const DemodOptions& opts = DemodOptions{}) const;

    // Gruppiert Pulse nach den bestehenden Burst-Toleranzen, unabhaengig
    // von burstFuse. Liefert PRI, PRF, Jitter, Dauer und Duty Cycle.
    std::vector<BurstParams> analyzeBursts(
        const std::vector<PulseResult>& pulses) const;

    const ClassifierConfig& config() const { return cfg_; }

private:
    // Legacy-Pfad (cfg.channelize == false): Zeitsegmentierung, dann
    // Banddetektion je Segment, Extraktion und Analyse - seriell und ohne
    // Dezimierung. Referenzpfad fuer den Vergleich mit dem Standardpfad.
    std::vector<PulseResult> classifyLegacy(const ClassifierConfig& cfg,
                                            const std::complex<double>* iq,
                                            std::size_t n) const;
    // Verarbeitet einen extrahierten Basisband-Slice (ein Band/Kanal) inkl.
    // zeitlicher Crops; segA ist der absolute Segmentanfang auf der
    // Originalrate, timeMul skaliert nur die lokalen Zeitkoordinaten;
    // fcGlobal/bwLocal liefern Mittenfrequenz (global) und Bandbreite
    // (lokale Rate) fuer Merkmale und Ergebnis.
    void processSlice(const ClassifierConfig& cfg,
                      const std::vector<std::complex<double>>& sliceY,
                      std::size_t segA, double fcGlobal, double bwLocal,
                      std::size_t bandBins, double snrDb, double flatDb,
                      const std::vector<double>& psdDb, const Band& band,
                      std::size_t detNft, std::size_t timeMul,
                      std::vector<PulseResult>& results) const;
    // Standardpfad: Zeitsegmentierung auf dem ganzen Puffer, Banddetektion je
    // Segment, dann je (Segment, Band) Extraktion des Basisband-Slices,
    // optionale Dezimierung auf die Band-Nyquistrate und die Stufen 1/2 -
    // parallel ueber threads/parallelMinSamples. Alle Zeit- und
    // Frequenzangaben werden in die Koordinaten des Originalsignals
    // zurueckgerechnet.
    std::vector<PulseResult> classifyChannelized(const ClassifierConfig& cfg,
                                                 const std::complex<double>* iq,
                                                 std::size_t n) const;

    // Spektrale Nachsuche ohne breitbandiges Energie-Gate. Ergaenzt nur
    // noch nicht erkannte Zeit-Frequenz-Regionen.
    void recoverWeakSignals(const std::complex<double>* iq, std::size_t n,
                            std::vector<PulseResult>& results) const;

    ClassifierConfig cfg_;
};

}  // namespace iqclassify
