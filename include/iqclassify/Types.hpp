// IQClassify - Modulationsklassifikation von Pulsen in IQ-Signalen.
//
// Oeffentliche Basistypen: Modulationsart, grobe Klasse und Ergebnisstruktur
// eines klassifizierten Pulses. Alle Frequenzen sind auf die Abtastrate
// normiert (fs = 1); Frequenzen werden als fraktionale Frequenz relativ zum
// Mittelpunkt des erfassten Bandes bzw. als [0,1)-antizyklische Position im
// Spektrum angegeben.

#pragma once

#include <complex>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace iqclassify {

// Feinklassifikation (Stufe 2)
enum class ModulationType : std::uint8_t {
    Unknown = 0,      // nicht entscheidbar (zu wenig SNR / Struktur)
    Unmodulated = 1,  // unmodulierter Traeger (CW)
    BPSK = 2,
    QPSK = 3,
    FSK2 = 4,
    Chirp = 5,
    OFDM = 6,
    QAM16 = 7,
    QAM64 = 8,
    QAM256 = 9,
    FrankCode = 10,  // polyphase Frank-Code (Radar): Treppe der
                     // Momentanfrequenz mit M Stufen (Ordnung M, Laenge M^2)
    PCode = 11,      // P1/P2-Code (polyphase Radar-Code, Lewis-Kretschmer):
                     // ebenfalls Frequenz-Treppe (M x M Chips), Phasen-Gesetz
                     // -(pi/M)(M-2i)(M-2j); P3/P4 (Chirp-artig) erscheinen
                     // als Chirp
    BarkerCode = 12, // BPSK-Puls mit Barker-Code (Laenge 7/11/13, ggf.
                     // wiederholt): binäre Phasenfolge mit idealer
                     // aperiodischer Autokorrelation
};

// Grobklassifikation (Stufe 1)
enum class CoarseClass : std::uint8_t {
    Unknown = 0,           // (interner Fehlwert)
    Tone = 1,              // tonartig -> Unmodulated-Pfad
    FrequencyModulated,    // Chirp / FSK
    PhaseModulated,        // PSK / QAM (konstellationsbasiert)
    NoiseLike,             // flaechig, hohes PAPR -> OFDM
};

// Konvertierung der Aufzaehlung in Text (Diagnose / Logging).
const char* toString(ModulationType t);
const char* toString(CoarseClass c);

// Ergebnis eines erkannten und klassifizierten Pulses.
struct PulseResult {
    std::size_t startSample = 0;   // erstes Sample des Pulses im Puffer
    std::size_t numSamples = 0;   // Pulslaenge in Samples
    float centerFreqNorm = 0.0f;  // Bandmitte, fraktional, in [0,1) (zyklisch)
    float bandwidthNorm = 0.0f;   // Bandbreite inkl. Masken-Waechter, fraktional
    float snrDb = 0.0f;           // geschaetzte Spektraldichte-SNR des Pulses

    // Feine Lage des Pulses im IQ-Puffer (zum Wiederfinden):
    // startSampleFine/numSamplesFine sind samplegenau (Huellkurven-Schwelle
    // im Crop), centerFreqRefined ist die Sub-Bin-Mittenfrequenz
    // (leistungsgewichteter Schwerpunkt des In-Band-PSD), zyklisch [0,1).
    // Umrechnung: t = startSampleFine / fs, f = centerFreqRefined * fs.
    std::size_t startSampleFine = 0;  // samplegenauer Pulsbeginn im Puffer
    std::size_t numSamplesFine = 0;   // samplegenaue Pulslaenge
    double centerFreqRefined = 0.0;   // Sub-Bin-Mittenfrequenz, zyklisch [0,1)
    CoarseClass coarse = CoarseClass::Unknown;   // Stufe-1-Entscheidung
    ModulationType modulation = ModulationType::Unknown;  // Stufe-2-Entscheidung

    // ---- Entscheidungsscore (Bewertung der Stufe-2-Entscheidung)
    //
    // WICHTIG - Semantik: `confidence` ist *keine* kalibrierte
    // Wahrscheinlichkeit. Der Wert entsteht in den Zweigen von Stufe 2 als
    // von Hand gebauter, monotoner Score aus Evidenzgroessen (Phasenfaltung,
    // Kumulantenabstand, QAM-Levelabstand, Chirp-R^2 ...) und ist deshalb nur
    // *ordinal* zu lesen: "0.90 ist besser belegt als 0.60". Ein Wert von
    // 0.90 bedeutet nicht "90 % Trefferwahrscheinlichkeit".
    //
    // Eine echte Kalibrierung (Reliabilitaetskurve Score -> Trefferquote)
    // braucht eine Messung gegen Wahrheit; die gemessene Tabelle steht in
    // docs/METHODOLOGY.md (Abschnitt "Entscheidungsscore"). Dort ist auch
    // dokumentiert, dass die Skala je Klasse unterschiedlich steil ist
    // (QAM-Scores liegen systematisch niedriger als Chirp-Scores).
    float confidence = 0.0f;      // ordinaler Score der Stufe-2-Entscheidung

    // Derselbe Score *vor* den Empfaenger-Korrekturen (Drift/Echo). Weicht er
    // von `confidence` ab, hat eine Korrektur die Entscheidung getragen -
    // genau das will ein Nutzer wissen, der "erkannt" von "nach Korrektur
    // erkannt" unterscheiden muss.
    float confidenceRaw = 0.0f;

    // ---- Angewandte Empfaenger-Korrekturen
    //
    // Diese Schalter protokollieren, welche Empfaengerstufe das Signal
    // *veraendert* hat, bevor die Merkmale berechnet wurden. Sie sind damit
    // auch ein Qualitaetsmass des Empfangszustands: bei einem sauberen Puls
    // bleiben alle drei false. Fuer eine nachgelagerte Auswertung ist der
    // Unterschied wesentlich, weil die Korrekturen selbst Fehler einbringen
    // koennen (eine falsch angewandte Echo-Entzerrung beschaedigt den Puls).
    bool correctionDrift = false;        // Traegerdrift-Autofokus (lineare
                                         // Frequenzrampe entfernt)
    bool correctionEcho = false;         // Mehrweg-Entzerrung (geometrische
                                         // Reihe zu einem erkannten Echo)
    bool correctionImageReject = false;  // IQ-Bildkorrektur in der
                                         // QAM-Ordnungsbestimmung

    // ---- Burst-Fusion (Mehrpuls-Auswertung)
    //
    // Ein Burst eines Senders besteht aus mehreren Pulsen mit gleicher
    // Mittenfrequenz und gleicher Bandbreite. Jeder Puls ist eine eigene,
    // verrauschte Beobachtung derselben Modulationsart; die Fusion fasst sie
    // zusammen. Dokumentierte Grenze: die Fusion hilft gegen *zufaellige*
    // (rauschgetriebene) Fehler, nicht gegen *systematische*
    // Verwechslungen - sieht ein Puls aus wie ein Chirp, sehen alle so aus,
    // und eine Mehrheit bestaetigt dann den falschen Befund.
    //
    // Die Fusion veraendert die Einzelentscheidung bewusst *nicht*
    // (modulation/confidence bleiben die Messung des einzelnen Pulses); sie
    // stellt das Fusionsergebnis daneben. So bleibt nachvollziehbar, was
    // gemessen und was daraus geschlossen wurde. Ein Puls, der der Mehrheit
    // widerspricht, wird als ambiguous markiert.
    std::size_t burstIndex = 0;    // Gruppenindex (Ausgabereihenfolge, 0-basiert)
    std::size_t burstCount = 1;    // Anzahl Pulse in dieser Gruppe
    ModulationType burstModulation = ModulationType::Unknown;  // Fusionsergebnis
    float burstConfidence = 0.0f;  // Anteil der Evidenz des Fusionsergebnisses
                                   // an der Gesamtevidenz der Gruppe [0,1]

    // Entscheidung als unsicher markiert. Gesetzt, wenn der Score unter
    // ClassifierConfig::ambiguousMinConf liegt *oder* eine Korrektur die
    // Entscheidung getragen hat - beides bedeutet, dass die Entscheidung
    // nicht auf direkt gemessener, unveraenderter Evidenz beruht. Ein
    // Empfaenger mit Rueckfallpfad (z. B. erneuter Sync-Versuch, Weitergabe
    // an einen Operateur) kann daran anknuepfen, ohne die Scores selbst
    // interpretieren zu muessen.
    bool ambiguous = false;

    // Diagnosemerkmale (Stufe-1-/Stufe-2-Zwischengroessen, see docs/API.md)
    float envelopeCv = 0.0f;       // Variationskoeffizient der Hoellkurve
    float paprWindowedDb = 0.0f;   // PAPR, Fensterlaenge 16
    // Dieselben Masse, gemessen nur auf dem Puls-Support (Bereich oberhalb
    // 25 % des Crop-Maximums, also ohne die Polsterung des Crops). Sie sind
    // laengen- und polsterunabhaengig und tragen die OFDM-Entscheidung: ein
    // OFDM-Signal hat eine komplexe Gauss-Verteilung der Huellkurve
    // (CV ~0.5, PAPR ~8-10 dB), PSK/QAM mit RRC-Formung deutlich weniger.
    float envelopeCvCore = 0.0f;   // CV auf dem Puls-Support
    float paprCoreDb = 0.0f;       // PAPR auf dem Support (ohne Fensterung)
    float paprWindowedCoreDb = 0.0f;  // fenstergemitteltes PAPR auf dem Support
    float chirpR2 = 0.0f;          // Chirp-Fitbestimmtheitsmass (auf Inliern)
    float chirpInliers = 0.0f;     // Anteil der Inlier am robusten Chirp-Fit
                                   // [0,1] = Stuetzmasse der Geraden; hoch
                                   // (0.8..1.0) auch bei Stoerungen, niedrig,
                                   // wenn die Gerade nur einen Teil des
                                   // Pulses erklaert
    float chirpSweep = 0.0f;       // Chirp-Hub relativ zur Bandbreite
    float dwellFraction = 0.0f;   // Anteil der Samples mit hohem |f_inst|
    int freqModes = 0;             // Anzahl dominanter f_inst-Moden
    float spectralFlatnessDb = 0.0f; // Standardabweichung der in-band-PSD
    std::size_t bandBins = 0;      // Breite des detektierten Bandes (FFT-Bins)
    // Detektion aus der spektralen Nachsuche; Zeitgrenzen sind bei
    // geringer SNR nur grob geschaetzt. Kein kalibrierter Klassenscore.
    bool weakSignalDetection = false;
    bool correctionFading = false; // langsame Verstaerkungsschwankung korrigiert
    // Streaming: Pulse ohne ausreichenden Kontext an einem Fensterende
    // werden markiert, statt Vollstaendigkeit zu versprechen.
    bool truncated = false;
};

// Zeitstatistik einer Frequenz-/Bandbreiten-Gruppe. Keine eindeutige
// Senderidentitaet: zwei Emitter mit denselben Parametern sind untrennbar.
// Alle Zeitwerte in Originalsamples, PRF in Pulsen pro Sample.
struct BurstParams {
    std::size_t burstIndex = 0;
    std::size_t pulseCount = 0;
    std::size_t firstSample = 0;
    std::size_t lastSampleExclusive = 0;
    double meanWidthSamples = 0.0;
    double meanPriSamples = 0.0;
    double medianPriSamples = 0.0;
    double minPriSamples = 0.0;
    double maxPriSamples = 0.0;
    double priJitterSamples = 0.0; // Populations-Standardabweichung
    double prfNorm = 0.0;         // 1 / meanPriSamples
    double dutyCycle = 0.0;       // Vereinigung der Pulszeiten / Beobachtung
    bool priValid = false;        // >= 2 nicht ueberlappende Pulse
    bool incomplete = false;      // mindestens ein abgeschnittener Puls
    std::vector<std::size_t> priSamples; // Intervalle fuer Stagger-Analyse
};

// Export ohne externe Abhaengigkeiten; normierte Frequenzen, absolute
// Sampleindizes, ordinaler Score. Nicht-endliche Werte -> JSON null.
std::string pulsesToJson(const std::vector<PulseResult>& pulses);
std::string pulsesToCsv(const std::vector<PulseResult>& pulses);

// PSK-Synchronisation eines erkannten PSK-Pulses. Alle Schaetzungen sind
// batchweise ueber den ganzen Puls (Spektrallinien + gewichtete Regression),
// es gibt keine Regelschleife (kein PLL/Clock-Synchronizer) und damit keinen
// Einschwingvorgang; die Symbole am Pulsanfang sind sofort korrekt.
struct PskSync {
    bool valid = false;
    double sps = 0.0;                  // Samples pro Symbol
    double timingOffset = 0.0;         // erste Symbolzeit relativ zu
                                       // startSampleFine, in [0, sps)
    double carrierFreqNorm = 0.0;      // Traegerfrequenz des Pulses, zyklisch [0,1)
    double carrierPhaseAtStart = 0.0;  // Traegerphase am Pulsanfang
                                       // (startSampleFine), rad, auf das M-PSK-
                                       // Raster aufgeloest (Restambiguität 2pi/M)
    double snrDb = 0.0;
    std::vector<std::complex<double>> symbols;  // derotierte, normierte Symbole
};

// Alle Parameter eines erkannten Chirp-Pulses.
struct ChirpParams {
    bool valid = false;
    std::size_t startSample = 0;   // Pulsanfang im Puffer (startSampleFine)
    std::size_t numSamples = 0;    // Pulslaenge (numSamplesFine)
    double fStartNorm = 0.0;       // Frequenz am Pulsanfang, zyklisch [0,1)
    double fEndNorm = 0.0;         // Frequenz am Pulsende, zyklisch [0,1)
    double centerFreqNorm = 0.0;   // Mittenfrequenz
    double bandwidthNorm = 0.0;    // |fEnd - fStart| (Hub)
    double slopeNorm = 0.0;        // Frequenzhub pro Sample^2 (Vorzeichen =
                                   // Richtung; in Hz/s: slopeNorm * fs^2)
    double snrDb = 0.0;
    double r2 = 0.0;               // Bestimmtheitsmass des linearen Chirp-Fits
    bool up = true;                // true = aufwaerts, false = abwaerts
};

// Alle Parameter eines erkannten Frank-Code-Pulses (polyphase Radar-Code).
struct FrankParams {
    bool valid = false;
    std::size_t startSample = 0;   // Pulsanfang im Puffer (startSampleFine)
    std::size_t numSamples = 0;    // Pulslaenge (numSamplesFine)
    int order = 0;                 // Ordnung M (Code-Laenge N = M^2)
    std::size_t codeLength = 0;    // N = M^2
    double chipRateNorm = 0.0;     // Chip-Rate fraktional (1/(sps_chip))
    double centerFreqNorm = 0.0;   // Mittenfrequenz des Pulses, zyklisch [0,1)
    double bandwidthNorm = 0.0;    // belegtes Band (Sweep der Treppe)
    double snrDb = 0.0;
    double r2 = 0.0;               // R^2 der Stufen-Mitten gegen Stufen-Index
    std::vector<double> codePhases;  // geschaetzte Code-Phasen, N Werte in
                                     // [0, 2pi), Chip k = i*M+j -> Phase
                                     // ~ 2*pi*i*j/M (mod 2pi)
};

// Parameter eines erkannten P1/P2-Codes (polyphase Radar-Code).
struct PcodeParams {
    bool valid = false;
    int subtype = 0;               // 1 = P1, 2 = P2
    std::size_t startSample = 0;
    std::size_t numSamples = 0;
    int order = 0;                 // M (Laenge M^2)
    std::size_t codeLength = 0;    // M^2
    double chipRateNorm = 0.0;
    double centerFreqNorm = 0.0;
    double bandwidthNorm = 0.0;
    double snrDb = 0.0;
    double r2 = 0.0;               // R^2 der Stufen-Mitten
    double lawErr = 0.0;           // RMS-Phasenfehler gegen das Phasen-Gesetz
    std::vector<double> codePhases;  // geschaetzte Code-Phasen, N Werte [0,2pi)
};

// Parameter eines erkannten Barker-Codes (BPSK-Puls mit Barker-Folge).
struct BarkerParams {
    bool valid = false;
    int length = 0;                // Code-Laenge (7, 11, 13)
    std::vector<int> code;         // +/-1 je Chip
    int repeats = 0;               // erkannte Perioden-Wiederholungen
    double sps = 0.0;              // Samples pro Chip
    double carrierFreqNorm = 0.0;  // Traeger [0,1)
    double carrierPhaseAtStart = 0.0;
    double snrDb = 0.0;
};

// Symbol-Schnittstelle fuer PSK-, Barker- und FSK-Pulse (Symbolextraktion).
// PSK (BPSK/QPSK und Barker-Chips): symbols gefuellt (derotiert auf das
// M-PSK-Raster, carrierFreqNorm/carrierPhaseAtStart synchronisieren den
// Pulsanfang).
// FSK (FSK2): symbolFreqs gefuellt (Mittenfrequenz pro Symbol relativ zur
// Pulsmitte) und fskTone (0/1-Entscheidung je Symbol).
struct SymbolStream {
    bool valid = false;
    ModulationType type = ModulationType::Unknown;
    double sps = 0.0;                  // Samples pro Symbol
    double timingOffset = 0.0;         // erste Symbolzeit relativ zu startSampleFine
    double carrierFreqNorm = 0.0;      // PSK: Traeger [0,1); FSK: Pulsmitte
    double carrierPhaseAtStart = 0.0;  // PSK: Phase am Pulsanfang (rad)
    std::vector<std::complex<double>> symbols;  // PSK: Symbole
    std::vector<double> symbolFreqs;            // FSK: Frequenz pro Symbol
    std::vector<int> fskTone;                   // FSK2: Ton 0/1 pro Symbol
};

}  // namespace iqclassify
