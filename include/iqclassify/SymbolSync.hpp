// IQClassify - interne Symbol-Synchronisation (Implementierungsdetail).
//
// Dieser Header sammelt die batchweisen Schaetzer, die sowohl der
// Klassifikator (Stufe 1/2) als auch die Parameter-/Demodulations-API
// (ModulationParams.hpp, src/Demodulator.cpp) verwenden. Damit gibt es
// genau eine Implementierung der Symboltakt-, Traeger- und CP-Schaetzung;
// eine Aenderung wirkt an allen Stellen gleich.
//
// Alle Funktionen sind zustandslos (kein PLL, kein Clock-Synchronizer) und
// arbeiten ueber den ganzen Puls ("batchweise"). Deshalb gibt es keinen
// Einschwingvorgang: die Symbole am Pulsanfang sind sofort korrekt. Der
// Preis ist, dass eine Frequenzdrifting innerhalb des Pulses nur als
// Mittelwert gesehen wird (siehe docs/DEMODULATION.md).
//
// Anwender binden diesen Header nicht direkt ein, sondern
// iqclassify.hpp (oeffentliche API: ModulationClassifier).

#pragma once

#include <cstddef>
#include <utility>
#include <vector>

#include "Config.hpp"
#include "Dsp.hpp"
#include "FeatureExtractor.hpp"

namespace iqclassify {
namespace detail {

// Evidenz eines zyklischen Praefixes (OFDM): normierter Autokorrelationswert
// rho beim Lag tau, Kontrast gegen die Lag-Nachbarschaft, Einzigartigkeit
// (Spitze gegen zweitgroesste Spitze), Talreinheit im Lagfenster um die
// Spitze und die Breite des Peaks auf halber Hoehe. Die CP-Laenge folgt
// NICHT aus der Peakbreite (der Peak ist scharf, weil nur die Praefixkopie
// beitraegt), sondern aus der Hoehe: rho ~ G/(N+G). Siehe
// src/Demodulator.cpp (ofdmParams).
struct CpEvidence {
    double rho = 0.0;
    long tau = 0;
    double contrast = 0.0;
    double singularity = 0.0;
    double clean = 0.0;
    double plateau = 0.0;
};

// Sucht den CP-Peak der normalisierten zyklischen Autokorrelation. Der
// Rueckgabewert tau ist die Nutzteillaenge (FFT-Laenge) in Samples,
// plateau die CP-Laenge (Halbwertsbreite des Peaks).
CpEvidence cpAutocorrPeak(const std::vector<cd>& y,
                          const ClassifierConfig& cfg);

// Halbseiten-Konsistenz: derselbe CP-Lag muss in beiden Haelften des Slices
// gefunden werden (Schutz gegen Zufallsspitzen auf kurzen Crops).
bool cpHalfConsistency(const std::vector<cd>& y, const ClassifierConfig& cfg,
                       double rho, long tau);

// Symbolratenlinie im zyklischen Spektrum der Huellkurvenleistung
// (env2 = |y|^2). Rueckgabe: {Rate als fraktionale Frequenz, Prominenz der
// Linie gegen den Median ihres Suchbereichs}. (0, prom) = keine Linie.
// bw ist die Bandbreite des Pulses (fraktional); daraus folgen die Grenzen
// des K-Bereichs (K = Rate * nft). nftOverride > 0 erzwingt eine
// FFT-Laenge (feineres Raster fuer sehr kurze Pulse).
std::pair<double, double> rsFromCyclic(const std::vector<double>& env2,
                                       std::size_t n, double bw,
                                       std::size_t nftOverride = 0,
                                       double bwDivLo = 1.5,
                                       double bwDivHi = 1.05,
                                       double promGate = 0.0);

// Vollsuche der Ratenlinie in einem reellen Signal ohne Huellkurvenstruktur
// (z. B. |Delta f_inst| bei FSK). Suchbereich K in [12*nft/n, 0.625*nft].
std::pair<double, double> rsLineFull(const std::vector<double>& v);

// Augenoeffnung: Abtastphase in [0, sps), die die mittlere Symbolenergie
// maximiert (Maximum der ueber alle Symbolpositionen gemittelten Leistung,
// parabolisch verfeinert).
double eyeOffset(const std::vector<double>& env, std::size_t n, double sps);

// Symbolgitter (fraktionale Symbolrate + Abtastphase). valid == false,
// wenn keine Rate gefunden wurde oder zu wenige Symbole vorhanden sind.
// sps ist die Symbolrate als Samples/Symbol (nicht gerundet), off die
// Abtastphase in [0, sps).
struct SymbolGrid {
    bool valid = false;
    double sps = 0.0;
    double off = 0.0;
};

SymbolGrid estimateSymbolGrid(const Features& f, const ClassifierConfig& cfg);

// Symbolpositionen (ganzzahlige Sampleindizes) auf dem geschaetzten
// Gitter; leer, wenn keine Rate gefunden wurde oder zu wenige Symbole
// vorhanden sind. Fuer die Demodulation wird stattdessen
// estimateSymbolGrid() mit fraktionaler Abtastung verwendet (die
// Rundung auf ganze Samples kostet EVM, siehe docs/DEMODULATION.md).
std::vector<std::size_t> estimateSymbolsRobust(const Features& f,
                                               const ClassifierConfig& cfg);

// Resttraeger aus dem z^4-Spektrum: Rueckgabe {Frequenz pro Symbol,
// Kohaerenz der Linie}. Fuer BPSK/QPSK/QAM ist das z^4-Spektrum bei einem
// Vielfachen der Symbolrate konzentriert; die Linie liegt beim vierfachen
// Resttraeger.
std::pair<double, double> carrierFromSymbols(const std::vector<cd>& s);

// Symbolabtastung mit Empfangs-Root-Raised-Cosine (Rolloff mfAlpha, Laenge
// mfSpan Symbole) an den uebergebenen Positionen. Symbole ohne volle
// Filterunterstuetzung (Crop-Raender) sowie Pseudosymbole unterhalb des
// Amplitudengates mfMinRel werden verworfen.
std::vector<cd> mfSymbols(const std::vector<cd>& y,
                          const std::vector<std::size_t>& idx,
                          const ClassifierConfig& cfg);

// Haertung: nicht-endliche Samples (NaN/Inf) eines Slices als Null behandeln.
void sanitizeSlice(std::vector<cd>& y);

}  // namespace detail
}  // namespace iqclassify
