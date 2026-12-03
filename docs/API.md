# Programmierschnittstelle (API)

Namespace `iqclassify`. Schirmheader:

    #include "iqclassify/iqclassify.hpp"

## Aufzählungen

    enum class ModulationType : std::uint8_t {
        Unknown,        // nicht entscheidbar (zu wenig SNR/Struktur)
        Unmodulated,    // unmodulierter Träger (CW)
        BPSK, QPSK, FSK2, Chirp, OFDM,
        QAM16, QAM64, QAM256,
        FrankCode,      // polyphase Frank-Code (Radar), Ordnung M
        PCode,          // P1/P2-Code (polyphase Radar-Code); P3/P4 -> Chirp
        BarkerCode      // BPSK-Puls mit Barker-Folge 7/11/13 (ggf. wiederholt)
    };

    enum class CoarseClass : std::uint8_t {
        Unknown,            // interner Fehlwert
        Tone,               // tonartig
        FrequencyModulated, // Chirp / FSK
        PhaseModulated,     // PSK / QAM
        NoiseLike           // flächig, hohes PAPR (OFDM-Gruppe)
    };

Diagnosetexte: `const char* toString(ModulationType)`,
`const char* toString(CoarseClass)`.

## PulseResult

Ergebnis je erkanntem Puls:

| Feld | Typ | Bedeutung |
|---|---|---|
| startSample | size_t | erstes Sample des Pulses im Puffer (Blockraster) |
| numSamples | size_t | Pulslänge in Samples (Blockraster) |
| startSampleFine | size_t | samplegenauer Pulsbeginn im Puffer (Wiederfinden) |
| numSamplesFine | size_t | samplegenaue Pulslänge (Wiederfinden) |
| centerFreqNorm | float | Bandmitte auf dem FFT-Raster, fraktional, zyklisch in [0,1) |
| centerFreqRefined | double | Sub-Bin-Mittenfrequenz (In-Band-Schwerpunkt), zyklisch in [0,1) |
| bandwidthNorm | float | Bandbreite inkl. Masken-Wächter, fraktional; physikalisch auf (0,1] begrenzt |
| snrDb | float | geschätzte Spektraldichte-SNR des Pulses |
| coarse | CoarseClass | Stufe-1-Entscheidung |
| modulation | ModulationType | Stufe-2-Entscheidung |
| confidence | float | Konfidenz der Stufe-2-Entscheidung in [0,1] |
| envelopeCv | float | Variationskoeffizient der Hüllkurve (ganzer Crop inkl. Polsterung) |
| paprWindowedDb | float | PAPR, Fensterlänge 16 (ganzer Crop) |
| envelopeCvCore | float | CV der Hüllkurve auf dem Puls-Support (ohne Crop-Polsterung) |
| paprCoreDb | float | PAPR auf dem Puls-Support, ungefenstert (trägt die OFDM-Entscheidung) |
| paprWindowedCoreDb | float | fenstergemitteltes PAPR auf dem Puls-Support |
| chirpR2 | float | Chirp-Fit-Bestimmtheitsmaß |
| chirpSweep | float | Chirp-Hub relativ zur Bandbreite |
| dwellFraction | float | Anteil der Samples mit hohem |f_inst| |
| freqModes | int | Anzahl dominanter f_inst-Moden |
| spectralFlatnessDb | float | Standardabweichung der in-band-PSD |
| bandBins | size_t | Breite des detektierten Bandes (FFT-Bins) |

Die `*Core`-Merkmale werden nur auf dem Puls-Support gemessen (zusammenhängender
Bereich oberhalb 25 % des Crop-Maximums, dieselbe Definition wie
`startSampleFine`/`numSamplesFine`). Sie sind damit unabhängig von der
Crop-Polsterung und von der Pulslänge; die OFDM-Entscheidung beruht auf
ihnen (ein OFDM-Signal hat eine komplexe Gauß-Verteilung der Hüllkurve:
CV ≈ 0.5, PAPR ≈ 8–11 dB). Ein Vergleich der beiden Merkmalspaare
(`envelopeCv`/`paprWindowedDb` gegen `envelopeCvCore`/`paprCoreDb`) zeigt,
wie viel der Crop-Polsterung zuzurechnen ist; bei langen Pulsen sind sie
nahezu gleich.

## ModulationClassifier

    class ModulationClassifier {
    public:
        explicit ModulationClassifier(const ClassifierConfig& cfg);
        std::vector<PulseResult> classify(const std::complex<double>* iq,
                                          std::size_t n) const;
        std::vector<PulseResult> classifyF(const std::complex<float>* iq,
                                           std::size_t n) const;
        std::vector<std::complex<double>> extractPulse(
            const std::complex<double>* iq, std::size_t n,
            const PulseResult& pulse) const;
        std::vector<std::complex<float>> extractPulseF(
            const std::complex<float>* iq, std::size_t n,
            const PulseResult& pulse) const;
        PskSync synchronizePsk(const std::complex<double>* iq, std::size_t n,
                               const PulseResult& pulse) const;
        PskSync synchronizePskF(const std::complex<float>* iq, std::size_t n,
                                const PulseResult& pulse) const;
        ChirpParams analyzeChirp(const std::complex<double>* iq, std::size_t n,
                                 const PulseResult& pulse) const;
        ChirpParams analyzeChirpF(const std::complex<float>* iq, std::size_t n,
                                  const PulseResult& pulse) const;
        SymbolStream extractSymbols(const std::complex<double>* iq,
                                    std::size_t n,
                                    const PulseResult& pulse) const;
        SymbolStream extractSymbolsF(const std::complex<float>* iq,
                                     std::size_t n,
                                     const PulseResult& pulse) const;
        ModulationParams analyzeParameters(const std::complex<double>* iq,
                                           std::size_t n,
                                           const PulseResult& pulse) const;
        ModulationParams analyzeParametersF(const std::complex<float>* iq,
                                            std::size_t n,
                                            const PulseResult& pulse) const;
        std::vector<ModulationParams> analyzeAll(
            const std::complex<double>* iq, std::size_t n,
            const std::vector<PulseResult>& pulses) const;
        std::vector<ModulationParams> analyzeAllF(
            const std::complex<float>* iq, std::size_t n,
            const std::vector<PulseResult>& pulses) const;
        DemodResult demodulate(const std::complex<double>* iq, std::size_t n,
                               const PulseResult& pulse,
                               const DemodOptions& opts = DemodOptions{}) const;
        DemodResult demodulateF(const std::complex<float>* iq, std::size_t n,
                                const PulseResult& pulse,
                                const DemodOptions& opts = DemodOptions{}) const;
        const ClassifierConfig& config() const;
    };

- `classify` / `classifyF` durchsuchen den gesamten Puffer und liefern ein
  Ergebnis je erkanntem Puls, zeitlich sortiert.
- Härtung: Nullzeiger und Länge 0 liefern ein leeres Ergebnis. Nicht
  endliche Samples (NaN, Inf) werden an jeder Stelle der Pipeline als
  Ausfall (Null) behandelt und vergiften dadurch weder FFT-Fenster noch
  Statistiken; ein einzelner NaN-Dropout verhält sich wie eine kurze
  Schweigephase im Puls (siehe docs/METHODOLOGY.md, Abschnitt Härtung).
- Die Methoden sind `const` und thread-sicher, solange jeder Thread eine
  eigene Instanz nutzt (PocketFFT-Plancache ist global und
  thread-sicher ab modifizierten Versionen; Aufrufe erfolgen
  single-threaded).
- `classifyF` konvertiert die Eingabe nach double; die interne Rechnung
  bleibt doppelpräzise.
- Lokalisierung (Wiederfinden im IQ-Signal): jedes `PulseResult` trägt
  neben dem groben Blockraster-Fenster (`startSample`/`numSamples`) das
  samplegenaue Zeitfenster (`startSampleFine`/`numSamplesFine`) und die
  Sub-Bin-Mittenfrequenz (`centerFreqRefined`). Umrechnung in
  physikalische Einheiten: `t = startSampleFine / fs`,
  `f = centerFreqRefined * fs` (zyklisch; negative Frequenzen erscheinen
  als Werte nahe 1).
- `extractPulse`/`extractPulseF` liefern den Basisband-Slice eines
  klassifizierten Pulses aus dem Puffer: Zeitfenster
  `[startSampleFine, startSampleFine + numSamplesFine)`, Bandpass um
  `centerFreqRefined` mit `bandwidthNorm`. `slice[k]` entspricht
  `iq[startSampleFine + k]`, frequenzverschoben auf die Pulsmitte
  (Rückverschiebung: `slice[k] * e^{+j*2pi*centerFreqRefined*k}`).
  Nullzeiger, leere Eingabe oder ein Puls außerhalb des Puffers liefern
  ein leeres Ergebnis.

## Analyse-API (PSK-Synchronisation, Chirp-Parameter, Symbole)

Drei Methoden verfeinern einen bereits klassifizierten Puls. Alle nehmen
den Originalpuffer plus das `PulseResult` und liefern bei Erfolg
`valid == true`; bei falscher Modulationsart, Nullzeiger oder zu kurzem
Puls ist das Ergebnis definiert `invalid`.

`PskSync synchronizePsk(F)` — nur für BPSK/QPSK. Synchronisiert den Puls
phasenrichtig auf seinen Anfang: Batch-Schätzung über den gesamten Puls
(Symbolratenlinie + RRC-Matched-Filter + Träger-Faltung z^M), daher kein
Einschwingvorgang ("Einschwingheizen") eines Clock-Synchronizers.

| Feld | Bedeutung |
|---|---|
| sps | Samples pro Symbol (fein, z. B. 8.000) |
| timingOffset | erste Symbolzeit relativ zu `startSampleFine`, in [0, sps) |
| carrierFreqNorm | Trägerfrequenz des Pulses, zyklisch in [0,1) |
| carrierPhaseAtStart | Trägerphase am Pulsanfang (`startSampleFine`), rad, auf das M-PSK-Raster aufgelöst (Restambiguität 2π/M) |
| snrDb | geschätzte SNR des Pulses |
| symbols | derotierte, normierte Symbole (Betrag ~1, auf das M-PSK-Raster gedreht) |

`ChirpParams analyzeChirp(F)` — nur für Chirp. Lineare Regression der
Momentanfrequenz über den Puls (hüllkurven²-gewichtet).

| Feld | Bedeutung |
|---|---|
| startSample / numSamples | Pulsfenster (`startSampleFine`/`numSamplesFine`) |
| fStartNorm / fEndNorm | Frequenz am Pulsanfang/-ende, zyklisch in [0,1) |
| centerFreqNorm | Mittenfrequenz (fStart+fEnd)/2 |
| bandwidthNorm | Hub |fEnd-fStart| |
| slopeNorm | Frequenzhub pro Sample (Vorzeichen = Richtung; in Hz/s: slopeNorm * fs²) |
| snrDb, r2 | SNR und Bestimmtheitsmaß des Chirp-Fits |
| up | true = aufwärts, false = abwärts |

`SymbolStream extractSymbols(F)` — Symbol-Schnittstelle für die spätere
Symbolgewinnung; PSK-Signale liefern `symbols` (wie `synchronizePsk`),
FSK2 liefert `symbolFreqs` (Momentanfrequenz pro Symbolzentrum) und
`fskTone` (Ton-Entscheidung 0/1). `type` ist BPSK/QPSK bzw. FSK2.

| Feld | Bedeutung |
|---|---|
| sps / timingOffset | Symboltakt und erste Symbolzeit relativ zu `startSampleFine` |
| carrierFreqNorm | PSK: Träger [0,1); FSK2: Pulsmitte |
| carrierPhaseAtStart | PSK: Trägerphase am Pulsanfang (rad); FSK2: 0 |
| symbols | PSK: derotierte Symbole |
| symbolFreqs / fskTone | FSK2: Frequenz bzw. Ton (0/1) pro Symbol |

## Channelizer (spektrale Kanalisierung)

Erster Pipelineschritt: das Spektrum wird in Kanäle zerlegt, die sich **nicht
gleichverteilt, sondern um die detektierten Energiebereiche** legen — eine
Banddetektion auf dem ganzen Puffer findet die Energiebereiche, und um jeden
Bereich wird ein Kanal gelegt (zentriert auf dessen leistungsgewichteten
Schwerpunkt, so breit wie der Bereich inkl. Waechter).

    class Channelizer {
    public:
        struct Channel {
            std::vector<std::complex<double>> y;  // Kanal-Basisband
            double centerNorm;   // Kanalmitte, zyklisch [0,1) der Originalrate
            double widthNorm;    // Kanalbreite inkl. Waechter (Originalrate)
            Band band;           // Kanalband in nft-Bin-Koordinaten
            std::size_t nft;     // FFT-Laenge des Puffers
            std::size_t decimate;// Resample-Faktor des Kanals
        };
        std::vector<Channel> channelize(const std::complex<double>* iq,
                                        std::size_t n,
                                        std::size_t decimate = 1) const;
        Channel extract(const std::complex<double>* iq, std::size_t n,
                        const Band& band, std::size_t nft,
                        std::size_t decimate = 1) const;
        static std::vector<std::complex<double>> resample(
            const std::vector<std::complex<double>>& y, std::size_t D);
    };

- `channelize` liefert alle Kanäle: jeder Kanal ist extrahiert (Bandpass per
  FFT-Maske + IFFT), auf seine Mitte heruntergemischt und optional resamplet.
  `decimate` wird pro Kanal auf `floor(1/Kanalbreite)` begrenzt (Nyquist).
- `extract` liefert einen einzelnen Kanal; `resample` ist der Anti-Alias-
  Tiefpass (Hann-Sinc) + Dezimierung (symmetrisch, zero delay).
- Bei `decimate = D` hat `ch.y` die Länge `ceil(n/D)`; `ch.y[m]` entspricht
  `iq[m*D]`, frequenzverschoben auf `ch.centerNorm`. Umkehrung:
  `iq[m*D] ≈ ch.y[m] * e^{+j*2pi*centerNorm*m*D}`.
- `ModulationClassifier::classify` nutzt dieselbe Kanalisierung intern als
  ersten Schritt (`ClassifierConfig::channelize`, Default an) und rechnet
  alle Ergebnisse in die Koordinaten des Originalsignals zurück
  (Zeit ×D, Frequenz = Kanalmitte + lokal/D zyklisch). Mit
  `channelDecimate > 1` werden die Kanäle in `classify` vor der
  Merkmalsextraktion dezimiert (sample-basierte Schwellwerte werden skaliert,
  Ergebnisse zurückgerechnet).

- Sehr kurze Pulse (~180 Samples, z. B. 13 BPSK-Bit bei sps=8): Das
  Upsampling sitzt auf dem extrahierten Basisband-Slice in `processSlice`
  (`ClassifierConfig::upsample`: 0 = automatisch fuer Slice < 1024 Samples,
  1 = aus, >1 = fester Faktor; Zeiten der Ergebnisse werden /U gerechnet,
  Frequenzen bleiben in der Originalrate). Kombiniert mit
  `ClassifierConfig::shortPulseProfile()` (feinere Segmentierung,
  `minPulseLen=96`, `timingMinSyms=8`, angepasste Symbolratensuche) werden
  solche Pulse zuverlaessig detektiert und lokalisiert (Test 20).

- `analyzeFrank(iq, n, pulse)` liefert fuer `FrankCode`-Pulse alle Parameter:
  Ordnung `order` (M), `codeLength` (N = M^2), `chipRateNorm` (Chip-Rate
  fraktional), `centerFreqNorm`, `bandwidthNorm`, `snrDb`, `r2` (R^2 der
  Stufen-Mitten gegen den Stufen-Index) und `codePhases` (N geschaetzte
  Code-Phasen in [0, 2pi), Chip k = i*M+j mit Phase ~ 2*pi*i*j/M).
  `analyzeFrankF` ist die float-Variante. Fuer andere Modulationen ist
  `valid == false`.
- `analyzePcode(iq, n, pulse)` liefert fuer `PCode`-Pulse (P1/P2) alle
  Parameter: `subtype` (1 = P1, 2 = P2), `order` (M), `codeLength` (N = M^2),
  `chipRateNorm`, `centerFreqNorm`, `bandwidthNorm`, `snrDb`, `r2` (R^2 der
  Stufen-Mitten), `lawErr` (RMS-Phasenfehler gegen das Phasen-Gesetz) und
  `codePhases` (N Werte in [0, 2pi), Chip k = i*M+j). Erkennung: Treppe der
  Momentanfrequenz plus Matched-Filter-Vergleich der Phasen-Gesetze
  (Frank/P1/P2); P3/P4 werden als `Chirp` klassifiziert.
  `analyzePcodeF` ist die float-Variante.
- `analyzeBarker(iq, n, pulse)` liefert fuer `BarkerCode`-Pulse: `length`
  (7/11/13), `code` (+/-1 je Chip), `repeats` (erkannte Perioden), `sps`
  (Samples pro Chip), `carrierFreqNorm`, `snrDb`. Erkennung: Barker-Match
  direkt auf dem Slice (Symboltakt fein gesucht, alle Rotationen/Vorzeichen).
  `analyzeBarkerF` ist die float-Variante.

## Modulationsparameter und Demodulation

Die vollstaendige Beschreibung (Herleitung, Robustheit, Grenzen, Tutorial)
steht in [DEMODULATION.md](DEMODULATION.md).

    struct FskParams {          // FSK2
        bool valid;
        double sps, symbolRateNorm, timingOffset;
        std::size_t numSymbols;
        double toneLowNorm, toneHighNorm;    // Toene relativ zur Pulsmitte
        double deviationNorm, toneSpacingNorm;
        double separationDb;                 // Ton-Trennschaerfe
    };

    struct OfdmParams {         // OFDM
        bool valid;
        std::size_t fftSize, cpLen, symbolPeriod;
        double subcarrierSpacingNorm, cpRatio;
        double numSymbols;                   // Nutzlaenge / (N + G)
        double cpPeak;                       // normierte CP-Korrelation
    };

    struct ModulationParams {
        bool valid;
        ModulationType type;
        std::size_t startSample, numSamples;
        double carrierFreqNorm, carrierPhaseAtStart, freqOffsetNorm;
        double sps, symbolRateNorm, timingOffset;
        std::size_t numSymbols;
        int order, bitsPerSymbol;
        double amplitudeRms, powerDb, bandwidthNorm, excessBandwidth;
        double snrDb, evmRmsPercent, merDb, snrSymbolDb;
        double dcOffsetNorm;
        bool iqImbalanceValid;
        double iqGainImbalanceDb, iqQuadratureErrorDeg;
        FskParams fsk;  OfdmParams ofdm;
        ChirpParams chirp;  FrankParams frank;  PcodeParams pcode;
        BarkerParams barker;
    };

    struct DemodOptions {
        int ambiguityIndex = 0;       // 0..candidates-1
        bool decisionDirected = true; // robuste Nachregelung
        int maxIterations = 5;
        double outlierRad = 0.45;     // Ausreisser-Mindestschwelle
    };

    struct DemodResult {
        bool valid;
        ModulationType type;
        std::size_t startSample, numSamples;
        double sps, symbolRateNorm, timingOffset;
        double carrierFreqNorm, carrierPhaseAtStart;
        int order, bitsPerSymbol;
        int ambiguityCandidates, ambiguityIndex;
        double ambiguityStepRad;
        std::vector<std::complex<double>> symbols;    // entzerrt (Leistung 1)
        std::vector<std::complex<double>> decisions;  // ideale Punkte
        std::vector<int> symbolIndex;                 // Gray-Index je Symbol
        std::vector<std::uint8_t> bits;               // MSB zuerst, Gray
        std::vector<double> symbolFreqs;              // FSK2
        std::vector<int> fskTone;                     // FSK2
        double evmRmsPercent, merDb, snrEstDb;
        double confidence;                            // Heuristik 1 - EVM
    };

- `analyzeParameters` liefert fuer **jede** Modulationsart einen Parametersatz.
  Die typabhaengigen Bloecke (`fsk`, `ofdm`, `chirp`, `frank`, `pcode`,
  `barker`) sind nur fuer ihre Art `valid`; die gemeinsamen Felder
  (Traeger, Symboltakt, Ordnung, Pegel, SNR/MER/EVM, IQ-Diagnose) werden
  fuer alle Arten gefuellt, soweit sie definiert sind (CW/Chirp/OFDM/Codes
  haben z. B. `symbolRateNorm == 0`).
- `analyzeAll` ist die Komfortvariante fuer eine Pulsliste aus `classify`
  (gleiche Reihenfolge, ein Eintrag je Puls).
- `demodulate` unterstuetzt `BPSK`, `QPSK`, `QAM16`, `QAM64`, `QAM256`,
  `FSK2` und `BarkerCode` und liefert entzerrte Symbole, Entscheidungen,
  Konstellationsindizes und die Bits (Gray-Konventionen in
  [DEMODULATION.md](DEMODULATION.md), Abschnitt 3.1). Fuer `Unmodulated`,
  `Chirp`, `OFDM`, `FrankCode` und `PCode` ist `valid == false`.
- Zeitbezug: Symbol `k` liegt bei
  `startSample + timingOffset + k * sps`; `bits` enthaelt
  `bitsPerSymbol` Bits je Symbol in der Reihenfolge von `symbolIndex`.
  `carrierFreqNorm * fs` ist die absolute Traegerfrequenz.
- Die absolute Phase ist bei allen unterstuetzten Konstellationen
  symmetrisch (BPSK: pi, QPSK/QAM: pi/2). `DemodOptions::ambiguityIndex`
  waehlt den Kandidaten; `ambiguityCandidates`/`ambiguityStepRad` berichten
  die Gruppe.
- Robustheit: Amplitudenskalierung beliebig (Normierung je Puls),
  Resttraeger bis Bruchteile der Symbolrate, beliebige konstante Phase,
  Symboltakt untersample-genau geschaetzt, robuste Regression gegen
  Ausreisser (Dropouts, Fading-Einbrueche). Kein Einschwingvorgang.
- Haertung: Nullzeiger/leere Eingabe liefern ein leeres/invalides Ergebnis;
  `ModulationType::Unknown` ist immer ungueltig; NaN/Inf-Samples wirken wie
  Ausfaelle (der Puls bleibt analysierbar).
- Grenzen: Rand-Symbole eines Pulses (Fensterung), OFDM ohne Bitausgabe,
  sehr kurze Pulse (< ~30 Symbole) bei der Ratenschaetzung, QAM256 erst ab
  ~30 dB SNR. Details in [DEMODULATION.md](DEMODULATION.md), Abschnitt 8.

Beispiel:

    const auto pulses = clf.classifyF(iq.data(), iq.size());
    for (const auto& p : pulses) {
        const auto pm = clf.analyzeParametersF(iq.data(), iq.size(), p);
        const auto dm = clf.demodulateF(iq.data(), iq.size(), p);
        std::printf("%s: Rs=%.6f fs, M=%d, MER=%.1f dB, %zu Bits\n",
                    iqclassify::toString(pm.type), pm.symbolRateNorm,
                    pm.order, pm.merDb, dm.bits.size());
    }

## ClassifierConfig

Alle Schwellwerte der Referenzvalidierung, gruppiert wie in
docs/METHODOLOGY.md (Kanalisierung, Parallelverarbeitung (`threads`: 0 =
automatisch, 1 = seriell), Pulssegmentierung, Banddetektion, SNR/Stufe 1,
OFDM-Präfix, Symboltiming, Phasenanalyse, QAM-Ordnung). Jedes Feld ist
in include/Config.hpp individuell kommentiert. Standardwerte entsprechen der
validierten Kalibrierung; Änderungen erfordern eine erneute Validierung
gegen die Testsuite.

## Beispiel

    #include "iqclassify/iqclassify.hpp"
    #include <vector>

    std::vector<std::complex<float>> iq = /* Abtaststrom, fs = 1 */;

    iqclassify::ClassifierConfig cfg;          // Defaults = Kalibrierung
    iqclassify::ModulationClassifier clf(cfg);

    for (const auto& p : clf.classifyF(iq.data(), iq.size())) {
        std::printf("Pulse @%zu: %s (SNR %.1f dB, Konfidenz %.2f)\n",
                    p.startSample,
                    iqclassify::toString(p.modulation),
                    p.snrDb, p.confidence);
        // Puls zeitlich/frequenztechnisch wiederfinden:
        std::printf("  fein: Samples [%zu, %zu), f = %.6f * fs\n",
                    p.startSampleFine,
                    p.startSampleFine + p.numSamplesFine,
                    p.centerFreqRefined);
        auto slice = clf.extractPulseF(iq.data(), iq.size(), p);
        // slice[k] == iq[startSampleFine + k], auf die Pulsmitte verschoben
    }

## Schwellwerte anpassen

- Schwaches SNR-Regime: Default minSnrDb = 2 dB deckt Detektion ab ~2 dB
  (CW/Chirp) bzw. ~3-4 dB (breitbandige PSK/QAM) ab. Noch darunter:
  minSnrDb weiter senken, gleichzeitig tCpPeak/tRsProm herabsetzen und
  die QAM-Dichte-Fallback-Schwelle qamDenseSnr an das reale SNR-Regime
  anpassen.
- Kürzere Pulse als 400 Samples: minPulseLen senken und die Testsuite
  um derartige Szenarien erweitern (die Kalibrierung gilt für die
  getesteten Pulslängen).
- Andere Oversamplingfaktoren: Der Symboltiming-Kandidatenbereich ist
  generisch (1.6..n/12 Samples/Symbol); die Kalibrierung prüfte 4/8/16.
