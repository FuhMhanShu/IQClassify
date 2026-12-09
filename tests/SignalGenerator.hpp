// IQClassify - deterministische Testsignale fuer die Klassifikator-Testsuite.
//
// Die Generatoren entsprechen der Parameterwelt der Validierungsreferenz
// (RRC-Pulsformung alpha 0.25, FSK-Tonabstand 1/8, OFDM nfft 256, cp 64,
// Chirp-Hub 0.20). Alle Zufallsanteile laufen ueber std::mt19937 mit
// festen Seeds; die Suite ist dadurch voll reproduzierbar.

#pragma once

#include <complex>
#include <cstddef>
#include <random>
#include <vector>

namespace iqtest {

using cd = std::complex<double>;

// PSK mit M Phasenlagen (M = 2 -> BPSK, M = 4 -> QPSK).
// ---- Deterministische Zufallsgroessen ------------------------------------
//
// Die Standardverteilungen (`std::normal_distribution`,
// `std::uniform_real_distribution`, `std::uniform_int_distribution`) sind in
// der C++-Norm *nicht* festgelegt: Algorithmus, Bitverbrauch und der
// Zwillings-Cache einer Normalverteilung sind Implementierungsdetail. Zwei
// libstdc++-Versionen erzeugen damit fuer denselben Seed verschiedene
// "20-dB-Rauschsignale" - und die Klassifikation entscheidet an Schwellen.
// Genau das war messbar: derselbe Testfall ergab mit einem neueren libstdc++
// andere Pulszahlen als mit dem aelteren.
//
// Die Helfer unten leiten alle Zufallsgroessen aus den *standardisierten*
// Ausgaben von std::mt19937 ab (53 Bit Genauigkeit aus zwei Ziehungen) und
// rechnen nur mit elementaren Operationen. Damit sind die Testsignale ueber
// Bibliotheks- und Compilerversionen reproduzierbar; Voraussetzung ist
// lediglich eine IEEE-754-konforme Auswertung ohne FP-Kontraktion (die
// Builddateien setzen -ffp-contract=off).
//
// Verbrauchte Ziehungen je Aufruf: uniform01/uniformRange 2, uniformInt 1,
// normalSample 2. Wer die Reihenfolge aendert, aendert alle Testdaten.
double uniform01(std::mt19937& rng);                       // [0,1)
double uniformRange(std::mt19937& rng, double a, double b); // [a,b)
int uniformInt(std::mt19937& rng, int lo, int hi);          // [lo,hi] inkl.
double normalSample(std::mt19937& rng);                     // N(0,1)

// ---- Rauschrealisierungen -------------------------------------------------
//
// Ein Testfall mit Rauschen ist eine *Stichprobe*: bei 6 dB SNR entscheidet
// der Klassifikator an Schwellen, und dieselbe Szene kann mit einem anderen
// Rauschzug anders ausgehen. Wer die Schwellen auf genau einen Zug
// kalibriert, kalibriert auf Zufall - die Suite "passt" dann fuer einen
// bestimmten Zufallsstrom und kippt bei jedem anderen (beobachtet: ~20 von
// 477 Faellen, sobald der Strom sich aendert).
//
// Deshalb ist der Zufallsstrom umschaltbar: `setRealization(r)` mischt eine
// Realisierungsnummer bijektiv in jede Ziehung (splitmix64, also weiterhin
// exakt gleichverteilt). Realisierung 0 ist der Referenzstrom und bleibt
// bitgleich zu einem Lauf ohne Umschaltung; r > 0 liefert eine unabhaengige,
// aber genauso reproduzierbare Stichprobe derselben Szene.
//
// Ein einzelner Lauf bleibt damit deterministisch (gut fuer Fehlersuche),
// und die Suite kann ueber mehrere Realisierungen ausgewertet werden
// (tools/suite_realizations.sh), damit Grenzfaelle nicht auf einem
// gluecklichen Zufallsstrom beruhen.
void setRealization(unsigned realization);
unsigned realization();

// Wertet `--realization N` bzw. `--realization=N` aus der Kommandozeile aus
// und setzt die Realisierung. Rueckgabe: die gesetzte Realisierung (0, wenn
// das Argument fehlt). Unbekannte Argumente bleiben unberuehrt.
unsigned applyRealizationFromArgs(int argc, char** argv);

std::vector<cd> genPsk(std::mt19937& rng, int m, std::size_t nsym, int sps,
                       double alpha = 0.25);

// Wie genPsk, meldet zusaetzlich den gesendeten Konstellationsindex je
// Symbol in der Konvention der Bibliothek (Bit 0 = +1 bei BPSK; bei QPSK
// Index = 2*bI + bQ mit bI = (Re < 0), bQ = (Im < 0)). Damit lassen sich
// Bitfehlerraten der Demodulation pruefen, ohne die Bit-Zuordnung der
// Bibliothek zu verwenden.
std::vector<cd> genPskSymbols(std::mt19937& rng, int m, std::size_t nsym,
                              int sps, std::vector<int>& indexOut,
                              double alpha = 0.25);

// Quadraturamplitude (16/64/256), gleichverteilig ueber das Levelgitter.
std::vector<cd> genQam(std::mt19937& rng, int m, std::size_t nsym, int sps,
                       double alpha = 0.25);

// Wie genQam, meldet zusaetzlich den Levelindex je Zweig (iI, iQ) ueber
// indexOut = iI*side + iQ (side = sqrt(m), Levelindex 0 = kleinster Pegel).
std::vector<cd> genQamSymbols(std::mt19937& rng, int m, std::size_t nsym,
                              int sps, std::vector<int>& indexOut,
                              double alpha = 0.25);

// 2-FSK mit Tonabstand sep (fraktional zur Abtastrate).
std::vector<cd> genFsk2(std::mt19937& rng, std::size_t nsym, int sps,
                        double sep = 1.0 / 8.0);

// Wie genFsk2, meldet zusaetzlich die gesendeten Bits (0 = unterer Ton,
// 1 = oberer Ton).
std::vector<cd> genFsk2Bits(std::mt19937& rng, std::size_t nsym, int sps,
                            std::vector<int>& bitsOut, double sep = 1.0 / 8.0);

// Linearer Chirp ueber die Bandbreite bw (fraktional).
std::vector<cd> genChirp(std::size_t nsamp, double bw, bool up = true);

// Frank-Code der Ordnung M (polyphase Radar-Code, Laenge N = M^2 Chips):
// Chip (i,j), i,j = 0..M-1, hat die Phase 2*pi*i*j/M; jedes Chip wird mit
// sps Samples RRC-geformt (alpha). Die Momentanfrequenz bildet eine Treppe
// mit M Stufen der Laenge M*sps (Stufenhub 1/(M*sps) fraktional).
std::vector<cd> genFrank(std::mt19937& rng, int m, int sps,
                         double alpha = 0.25);

// P-Code (polyphase Radar-Code, Lewis-Kretschmer), p = 1..4:
//   P1: Laenge M^2, Phase(m,n) = -(pi/M)(M-2m)(M-2n)
//   P2: Laenge M^2, Phase(m,n) = -(pi/M)(M-2m)(M-2n-1)
//   P3: Laenge M,   Phase(m)   =  (pi/M) m^2          (Chirp-artig)
//   P4: Laenge M,   Phase(m)   =  (pi/M) m^2 - pi m   (Chirp-artig)
// Chips RRC-geformt mit sps Samples (alpha). P1/P2 bilden wie der Frank-Code
// eine Frequenz-Treppe, P3/P4 sind lineare Chirps.
std::vector<cd> genPcode(std::mt19937& rng, int p, int m, int sps,
                         double alpha = 0.25);

// Barker-Code der Laenge len (2,3,4,5,7,11,13) als BPSK-Puls: Chips +/-1
// nach der Barker-Folge, repeats Perioden, RRC-geformt mit sps Samples.
std::vector<cd> genBarker(std::mt19937& rng, int len, int sps,
                          int repeats = 1, double alpha = 0.25);

// Bekannte Barker-Folgen (+1/-1), Index = Laenge.
const std::vector<int>& barkerSeq(int len);

// Unmodulierter Traeger (CW) mit Zufallsphase.
std::vector<cd> genCw(std::mt19937& rng, std::size_t nsamp);

// Amplitudenschwankende Variante eines Pulses (Huellkurve multipliziert,
// anschliessend auf mittlere Leistung 1 normiert):
//   mode 0: Zufallsamplitude pro Sample in [1-depth, 1] (depth z. B. 0.7)
//   mode 1: langsamer Sinus-Fade zwischen 1-depth und 1
//   mode 2: Gauss'scher Einbruch in der Pulsmitte um den Faktor (1-depth)
std::vector<cd> applyEnv(const std::vector<cd>& sig, int mode, double depth,
                         std::mt19937& rng);

// OFDM: nfft Nutztraeger, cp Samples zyklisches Praefix, nsym Symbole,
// load Anteil belegter Traeger (symmetrisch um DC, QPSK-Beladung).
std::vector<cd> genOfdm(std::mt19937& rng, int nfft, int cp, int nsym,
                        double load = 1.0);

// OFDM mit BEKANNTER Untertraegerbelegung - Gegenstueck zur Demodulation.
//
// order ist die Konstellationsordnung je Untertraeger (4, 16 oder 64) in
// denselben Konventionen wie src/Demodulator.cpp:
//   order 4:     Punkt e^(j*(pi/4 + index*pi/2))  (OFDM-QPSK auf der Diagonale)
//   order 16/64: quadratisches Gitter, index = iI*side + iQ, side = sqrt(order),
//                Punkt = scale*((2iI-side+1) + j*(2iQ-side+1)),
//                scale = sqrt(3/(2*(side^2-1))) (mittlere Leistung 1).
//
// outPoints erhaelt die idealen Punkte in der Reihenfolge der Symbole im
// Demodulationsergebnis (OFDM-Symbol fuer OFDM-Symbol, Untertraeger
// aufsteigend), outBins optional die belegten Untertraeger
// (vorzeichenbehaftet, aufsteigend). Damit kann ein Test die empfangenen
// Entscheidungen gegen die gesendeten Punkte pruefen.
std::vector<cd> genOfdmOrder(std::mt19937& rng, int nfft, int cp, int nsym,
                             double load, int order,
                             std::vector<cd>& outPoints,
                             std::vector<int>* outBins = nullptr);

// Einschwingphase (Settling) am Pulsanfang - der Praxisfall.
//
// Ein realer Puls beginnt nicht mit Nutzdaten: AGC und Filtergruppe schwingen
// ein (Amplitude), und der Synthesizer laeuft noch (Resttraeger klingt ab).
// settleSymbols Symbole lang wird deshalb
//   * die Amplitude von (1 - depth) linear auf 1 hochgezogen und
//   * ein Resttraeger fSettleNorm mit exponentiell abklingender Zeitkonstante
//     tauSymbols Symbolen aufgepraegt (Phasen-Settling).
// depth = 0.8 bedeutet also -14 dB Pegel im ersten Symbol, ansteigend.
// Alle anderen Parameter bleiben unveraendert, damit die Symbole ab dem Ende
// der Einschwingphase exakt die gesendeten sind.
std::vector<cd> applyTransient(const std::vector<cd>& sig, int sps,
                               int settleSymbols, double depth,
                               double fSettleNorm, double tauSymbols);

// ---- Stoerungen auf einem Puls (fuer die Robustheitstests) -------------
//
// Alle Helfer arbeiten auf dem bereits geformten Puls und sind so gebaut,
// dass sie die Stoerung reproduzierbar (fester Seed) und physikalisch
// nachvollziehbar einbringen.
//
// Platzierung: die Stoerfenster liegen auf einem gejitterten Raster und
// ueberlappen sich daher nie. Nur so ist ein Szenario eindeutig beschreibbar
// ("drei Notches à 160 Samples" = 480 Samples Ausfall, nicht zufaellig 500
// oder 320) und die Gesamtlaenge der Stoerung steht in Bezug zur
// Aussetzer-Bruecke der Pipeline (segBridgeSamples/cropBridgeSamples).
// Passen nicht alle Fenster disjunkt in das Signal, werden die ueberzaehligen
// verworfen.

// Phasen-Entpackungsspruenge: an `count` Stellen (gejittertes Raster)
// springt die Phase um 1.1..1.9*pi (Betrag zufaellig) und bleibt um diesen
// Betrag versetzt. Der Unwrap der Pipeline kann einen Sprung > pi nicht
// aufloesen und legt ihn falsch aus -> in der Momentanfrequenz entsteht ein
// Ein-Sample-Ausreisser von etwa +-1 Zyklus/Sample. Das ist der
// Normalfall bei niedrigem SNR, bei ADC-Dropouts und bei sehr steilen
// Sweeps.
std::vector<cd> addPhaseSlips(std::mt19937& rng, const std::vector<cd>& sig,
                              int count);

// Amplituden-Einbrueche (Notches): `count` Fenster der Laenge `width`
// werden auf `depth` (linear, z. B. 0.01 = -40 dB) gedaempft. Dort ist die
// Phase Zufall; in der Momentanfrequenz entstehen kurze Ausreisserbloecke.
// Entspricht Interferenz-Ausloeschung, Fading-Notch oder einem
// DC-Blocker-Einschwingvorgang.
std::vector<cd> applyNotches(std::mt19937& rng, const std::vector<cd>& sig,
                             int count, double depth, int width);

// Komplette Aussetzer (Dropouts): `count` Fenster der Laenge `width` werden
// auf exakt null gesetzt. Die Huellkurve faellt bis auf den Rauschboden;
// ohne Aussetzer-Bruecke zerfaellt der Puls in Fragmente.
std::vector<cd> addHoles(std::mt19937& rng, const std::vector<cd>& sig,
                         int count, int width);

// Frequenz-Einbrueche: in `count` Fenstern der Laenge `width` laeuft die
// Phase rueckwaerts (Momentanfrequenz springt um -dip und wieder zurueck).
// Ein "Einbruch" in der f_inst-Kurve, wie ihn z. B. ein Kerbfilter oder
// eine kurze Stoerung im Band erzeugt. Weil die Momentanfrequenz dabei
// kurzzeitig weit ausserhalb des Sweep-Bandes liegt, entsteht im Spektrum
// ein kurzer Nebenanteil - genau der Fall, der ohne Nachbearbeitung als
// zweiter "Puls" (Chirp/Unknown) gemeldet wurde.
std::vector<cd> addFreqDips(std::mt19937& rng, const std::vector<cd>& sig,
                            int count, double dip, int width);

// Oszillator-Phasenrauschen als Random Walk mit Schrittweite sigma (rad).
// Erzeugt eine stark verrauschte Momentanfrequenz, ohne die Huellkurve zu
// veraendern (reine Phasenstoerung).
std::vector<cd> addPhaseNoise(std::mt19937& rng, const std::vector<cd>& sig,
                              double sigma);

// ---- Stoerungen aus Hardware und Kanal (Haertung) ----------------------
//
// Die Helfer unten modellieren Effekte, die in realen Empfaengern und
// Kanaelen auftreten und die *Struktur* des Signals veraendern - im
// Unterschied zu den Stocrungen oben, die nur die Momentanfrequenz oder die
// Huellkurve treffen. Alle sind deterministisch (fester Seed bzw. rein
// deterministisch) und auf mittlere Leistung 1 normiert, damit die SNR-Angabe
// des Recorders ihre Bedeutung behaelt.

// ADC-Clipping: Betrag hart auf `crest` mal den Effektivwert begrenzt.
// Physikalisch: Aussteuerung des ADC/Verstaerkers. `crest` 1.0 entspricht
// 0 dB Crest-Faktor (zerstoert jede Mehrpegel-Modulation), 4..6 ist der
// uebliche Arbeitspunkt (PAPR der Modulationsarten liegt bei 4..11 dB).
// Die Leistung sinkt durch das Clipping; das Signal wird danach wieder auf
// 1 normiert (das Clipping selbst bleibt als nichtlineare Verzerrung).
std::vector<cd> clipPulse(const std::vector<cd>& sig, double crest);

// Verstaerker-Kompression (AM/AM): r -> r / (1 + (r/rSat)^2)^(1/2p) mit
// p = 2. `drive` skaliert die Aussteuerung vor der Kennlinie (1 = linearer
// Arbeitspunkt, 3 = deutliche Kompression). Erzeugt zusaetzlich AM/PM-freie
// Intermodulation, also Spektralwachstum (Splatter).
std::vector<cd> compressPulse(const std::vector<cd>& sig, double drive);

// Impulsstoerung: `count` kurze Spitzen der Laenge `width` (Default 4
// Samples) mit dem `amp`-fachen Effektivwert, Vorzeichen zufaellig.
// Physikalisch: Zuendsstoerung, ESD, Schaltnetzteil - breitbandige
// Kurzzeitimpulse, die den Rauschboden kurz anheben.
std::vector<cd> addImpulses(std::mt19937& rng, const std::vector<cd>& sig,
                            int count, double amp, int width = 4);

// In-Band-Tonstoerer: unmodulierter Traeger bei `fc` (fraktional, relativ
// zum Basisband) mit `relDb` unter der Pulsleistung, ueberlagert.
// Physikalisch: Nachbarkanal, Interferenz, Spiegelfrequenz.
std::vector<cd> addToneInterferer(const std::vector<cd>& sig, double fc,
                                  double relDb, std::mt19937& rng);

// IQ-Imbalance (direkte Konversion): Amplitudenfehler `gainDb` zwischen I
// und Q und Quadraturfehler `phaseRad`. Erzeugt ein Spiegelsignal bei -f.
// Physikalisch: nicht ideale 90-Grad-Hybridkoppler und Verstaerkerpaare.
std::vector<cd> applyIqImbalance(const std::vector<cd>& sig, double gainDb,
                                 double phaseRad);

// ADC-Quantisierung auf `bits` Binaerstufen (gleichmaessiges Raster ueber
// +-1.5 Effektivwerte). Physikalisch: zu wenige Bita in der Digitalisierung;
// 3 Bit zerstoert die Konstellation, 6 Bit ist praktisch verlustfrei.
std::vector<cd> quantizePulse(const std::vector<cd>& sig, int bits);

// Mehrwegeempfang: ein Echosample um `delay` Samples verzoegert mit `relDb`
// (negativ = schwaecher) addiert. Physikalisch: Boden-/Wandreflexion.
// Der Puls wird dadurch nicht laenger als das Maximum beider Kopien.
std::vector<cd> addMultipath(const std::vector<cd>& sig, int delay,
                            double relDb);

// Linearer Traegerdrift: die Phase laeuft zusaetzlich mit einer Rampe,
// gesamter Frequenzhub `drift` (cycles/sample) ueber den Puls.
// Physikalisch: Oszillator-Warmlauf/Drift. Bei `drift` in der Groessenordnung
// des Chirp-Hubs sieht eine PSK/QAM-Modulation fuer den Klassifizierer wie
// ein Chirp aus - genau diese Verwechslungsgefahr wird getestet.
std::vector<cd> applyFreqDrift(const std::vector<cd>& sig, double drift);

// Frequenzverschiebung um fc (fraktional, Vorzeichen wie die Referenz).
std::vector<cd> mix(const std::vector<cd>& sig, double fc);

// Additives weisses Gaussrauschen auf ein Signal mit 1 mittlerer Leistung.
std::vector<cd> noised(std::mt19937& rng, const std::vector<cd>& sig,
                       double snrDb);

// IQ-Strom-Recorder: platziert Pulse (sequenziell oder ueberlagert) und
// fuelle Zwischenraeume mit schwachem Schweberausch.
class Recorder {
public:
    static constexpr std::size_t kAtEnd =
        static_cast<std::size_t>(-1);

    explicit Recorder(double silenceSigma = 0.008)
        : sigma_(silenceSigma) {}

    // Verschiebt die Saat der Rauschzuege. Jeder Recorder zieht sein Rauschen
    // aus einer festen Saat (silence: 1234, Puls: 999) - innerhalb eines Laufs
    // bekaemen sonst alle Szenen denselben Rauschzug. Fuer Quotentests
    // (Monte-Carlo ueber mehrere Zuege) wird die Saat je Zug verschoben.
    void setSeedBase(unsigned base) { seedBase_ = base; }

    void silence(std::size_t nsamp);

    // Fuegt einen Puls bei fc und SNR snrDb hinzu; at gibt die absolute
    // Startposition an (kAtEnd: anhaengen am Ende).
    void add(const std::vector<cd>& sig, double fc, double snrDb,
             std::size_t at = kAtEnd);

    const std::vector<cd>& buffer() const { return buf_; }

private:
    std::vector<cd> buf_;
    double sigma_;
    int silenceCount_ = 0;
    int pulseCount_ = 0;
    unsigned seedBase_ = 0;
};

}  // namespace iqtest
