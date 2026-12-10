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
| confidence | float | **Ordinaler** Entscheidungsscore der Stufe-2-Entscheidung in [0,1]. *Keine* kalibrierte Wahrscheinlichkeit: der Wert ist ein von Hand gebauter, monotoner Score aus Evidenzgroessen. "0.90" heisst "besser belegt als 0.60", nicht "90 % Trefferwahrscheinlichkeit". Die gemessene Zuordnung Score -> Trefferquote (nicht monoton!) steht in [METHODOLOGY.md](METHODOLOGY.md) |
| confidenceRaw | float | derselbe Score **vor** den Empfaenger-Korrekturen. Weicht nur ab, wenn eine Korrektur die Entscheidung getragen hat |
| correctionDrift | bool | Traegerdrift-Autofokus hat das Signal ersetzt |
| correctionEcho | bool | Mehrweg-Entzerrung hat das Signal ersetzt (Opt-in) |
| correctionImageReject | bool | IQ-Bildkorrektur hat in der QAM-Ordnungsbestimmung gegriffen |
| ambiguous | bool | Entscheidung schwach belegt: Score < `ambiguousMinConf` **oder** eine Korrektur wurde angewandt |
| burstIndex | size_t | Gruppenindex der Burst-Fusion (Ausgabereihenfolge, 0-basiert) |
| burstCount | size_t | Anzahl Pulse in dieser Gruppe (1 = Einzelpuls) |
| burstModulation | ModulationType | score-gewichtetes Fusionsergebnis der Gruppe (auch bei `burstCount == 1` gesetzt: dann die eigene Entscheidung) |
| burstConfidence | float | Anteil der Gewinner-Evidenz an der Gesamtsevidenz der Gruppe in [0,1]; 1.0 = einstimmig |
| envelopeCv | float | Variationskoeffizient der Hüllkurve (ganzer Crop inkl. Polsterung) |
| paprWindowedDb | float | PAPR, Fensterlänge 16 (ganzer Crop) |
| envelopeCvCore | float | CV der Hüllkurve auf dem Puls-Support (ohne Crop-Polsterung) |
| paprCoreDb | float | PAPR auf dem Puls-Support, ungefenstert (trägt die OFDM-Entscheidung) |
| paprWindowedCoreDb | float | fenstergemitteltes PAPR auf dem Puls-Support |
| chirpR2 | float | Chirp-Fit-Bestimmtheitsmaß (auf den Inliern des robusten Fits) |
| chirpInliers | float | Stützmasse des robusten Chirp-Fits in [0,1]: hoch (0.8–1.0) auch bei Störungen, niedrig, wenn die Gerade nur einen Teil des Pulses erklärt |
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
  Die Energie-Segmentierung berücksichtigt auch den letzten, ggf. kürzeren
  Block des Puffers; dessen Leistung wird durch seine tatsächliche
  Sampleanzahl geteilt.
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
  Die Bandmaske liegt auf dem FFT-Bin-Raster, die Mischfrequenz dagegen
  exakt auf `centerFreqRefined` (auch zwischen zwei FFT-Bins).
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
Symbolgewinnung; PSK-Signale liefern `symbols` (wie `synchronizePsk`).
Bei Barker-Codes werden die BPSK-Chips synchronisiert; der Rückgabetyp
bleibt `BarkerCode`. FSK2 liefert `symbolFreqs` (Momentanfrequenz pro
Symbolzentrum) und `fskTone` (Ton-Entscheidung 0/1). `type` ist BPSK/QPSK, BarkerCode bzw. FSK2.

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
- `ModulationClassifier::classify` arbeitet intern kanalweise: je Zeitsegment
  werden die belegten Bänder detektiert und jedes (Segment, Band) als eigener
  Kanal extrahiert, auf die Bandmitte gemischt und bei `channelDecimate > 1`
  auf die Nyquistrate dezimiert (sample-basierte Schwellwerte werden skaliert,
  alle Ergebnisse in die Koordinaten des Originalsignals zurückgerechnet:
  Zeit = absoluter Segmentbeginn + lokale Zeit ×D, Frequenz = Bandmitte +
  lokal/D zyklisch). `channelize = false`
  schaltet auf den seriellen Referenzpfad ohne Dezimierung; beide Pfade
  liefern dieselben Ergebnisse (docs/TESTSZENARIEN.md).
- Die Banddetektion läuft **je Segment**, nicht auf dem ganzen Puffer: der
  Rauschboden des jeweiligen Ausschnitts ist die Referenz. Eine Detektion über
  den ganzen Puffer wäre für kurze Pulse im langen Puffer die falsche
  Bezugsgröße.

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
        std::size_t transientSymbols, transientSamples;  // Einschwingphase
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
        int ambiguityIndex = 0;       // 0..candidates-1 (OFDM: 8)
        int ofdmSubcarrierOrder = 0;  // OFDM: 4/16/64, 0 = automatisch
        bool decisionDirected = true; // robuste Nachregelung
        int maxIterations = 5;
        double outlierRad = 0.45;     // Ausreisser-Mindestschwelle
        bool detectTransient = true;  // Einschwingphase erkennen/verwerfen
    };

    struct DemodResult {
        bool valid;
        ModulationType type;
        std::size_t startSample, numSamples;
        std::size_t transientSymbols, transientSamples;  // Einschwingphase
        double sps, symbolRateNorm, timingOffset;
        double carrierFreqNorm, carrierPhaseAtStart;
        int order, bitsPerSymbol;
        int ambiguityCandidates, ambiguityIndex;
        double ambiguityStepRad;
        std::vector<std::complex<double>> symbols;    // entzerrt (Leistung 1)
        std::vector<std::complex<double>> decisions;  // ideale Punkte
        std::vector<int> symbolIndex;
        std::vector<int> subcarrierIndex;   // OFDM: Traeger je Symbol
        std::size_t fftSize, cpLen;         // OFDM: N, G
        std::size_t numSubcarriers;         // OFDM: belegte Traeger
        std::size_t numOfdmSymbols;         // OFDM: ausgewertete Symbole                 // Gray-Index je Symbol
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
  `FSK2`, `BarkerCode` und `OFDM` und liefert entzerrte Symbole,
  Entscheidungen, Konstellationsindizes und die Bits (Gray-Konventionen in
  [DEMODULATION.md](DEMODULATION.md), Abschnitt 3.1). Fuer `Unmodulated`,
  `Chirp`, `FrankCode` und `PCode` ist `valid == false`.
- Einschwingphase: der Demodulator geht davon aus, dass ein Puls am Anfang
  einlaeuft (AGC, Filtergruppe, Synthesizer) und erst danach Nutzdaten
  traegt. Die betroffenen Symbole werden **nicht** geliefert, sondern in
  `transientSymbols`/`transientSamples` gezaehlt (OFDM: ganze Zeilen).
  Abschalten mit `DemodOptions::detectTransient = false`.
- Zeitbezug: Symbol `k` liegt bei
  `startSample + transientSamples + timingOffset + k * sps`; `bits` enthaelt
  `bitsPerSymbol` Bits je Symbol in der Reihenfolge von `symbolIndex`.
  `carrierFreqNorm * fs` ist die absolute Traegerfrequenz.
- Die absolute Phase ist bei allen unterstuetzten Konstellationen
  symmetrisch (BPSK: pi, QPSK/QAM: pi/2). `DemodOptions::ambiguityIndex`
  waehlt den Kandidaten; `ambiguityCandidates`/`ambiguityStepRad` berichten
  die Gruppe.
- Robustheit: Amplitudenskalierung beliebig (Normierung je Puls),
  Resttraeger bis Bruchteile der Symbolrate, beliebige konstante Phase,
  Symboltakt untersample-genau geschaetzt, robuste Regression gegen
  Ausreisser (Dropouts, Fading-Einbrueche). Die Schaetzung hat keinen
  eigenen Einschwingvorgang; die Einschwingphase des Signals wird erkannt
  und verworfen (siehe oben).
- Haertung: Nullzeiger/leere Eingabe liefern ein leeres/invalides Ergebnis;
  `ModulationType::Unknown` ist immer ungueltig; NaN/Inf-Samples wirken wie
  Ausfaelle (der Puls bleibt analysierbar). Die Float- und Double-Varianten
  von `analyzeParameters` und `demodulate` liefern bei Nullzeiger oder
  Laenge 0 dieselben invaliden Ergebnisse einschliesslich der uebergebenen
  Puls-Metadaten.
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
docs/METHODOLOGY.md (kanalweise Verarbeitung, Pulssegmentierung,
Banddetektion, SNR/Stufe 1, OFDM-Präfix, Symboltiming, Phasenanalyse,
QAM-Ordnung, Nachbearbeitung). Jedes Feld ist in include/Config.hpp
individuell kommentiert. Standardwerte entsprechen der validierten
Kalibrierung; Änderungen erfordern eine erneute Validierung gegen die
Testsuite.

Parallelverarbeitung: `threads` (0 = automatisch min(hardware_concurrency, 8),
1 = seriell) greift ab `parallelMinSamples` Pufferlänge (Default 32768,
konfigurierbar). Die Schwelle ist maschinenabhängig — auf einem Kern, in einem
Container mit CPU-Quota oder auf einer Plattform mit teuren Thread-Starts ist
serielle Verarbeitung schneller. Die Ergebnisse sind unabhängig von der
Threadzahl identisch und in derselben Reihenfolge (geprüft in der Hauptsuite,
Abschnitt „API-Parität und Schalter“).

Für gestörte Pulse (Aussetzer, Einbrüche, Notches) sind zusätzlich
diese Felder relevant:

| Feld | Default | Wirkung |
|---|---|---|
| `segBridgeSamples` | 256 | Physikalische Lücke, bis zu der zwei Energie­segmente als **ein** Puls gelten (Blanking/Dropout) |
| `cropBridgeSamples` | 256 | Dasselbe auf Crop-Ebene; **gleiche Länge und gleiche Definition** wie `segBridgeSamples`, sonst zerfällt ein Puls in der Stufe mit der kürzeren Brücke |
| `chirpBandBridge` | true | Sweep-Brücke der Banddetektion: ein monoton durchgestimmter Sweep bleibt ein Band, auch wenn ein Aussetzer eine Frequenzlücke hinterlässt |
| `chirpBridgeBlocks` / `chirpBridgeMono` / `chirpBridgeSpanFrac` / `chirpBridgeStepFrac` / `chirpBridgeTolFrac` | 16 / 0.70 / 0.02 / 0.50 / 0.02 | Kriterien der Zeit-Frequenz-Trajektorie (Blöcke, Anteil gleichsinniger Schritte, Mindestdrift, max. Einzelschritt, Toleranz) |
| `nestedSuppress` / `nestedSuppressDb` / `nestedMaxLenFrac` / `nestedOverlapFrac` | true / 2.0 / 0.25 / 0.80 | Entfernt transiente Neben­emissionen (Splatter eines Frequenz-Einbruchs): leiser, höchstens ein Viertel so lang und im Zeitfenster des starken Pulses |
| `tChirpInliers` | 0.70 | Mindest-Stützmasse des robusten Chirp-Fits |
| `tChirpR2` | 0.55 | Mindest-R² des robusten Chirp-Fits |
| `despike` / `despikeWin` / `despikeRatio` / `despikeMaxRun` / `despikeFloorDb` | true / 4 / 3.0 / 8 / 6.0 | Impuls-Begrenzer vor der Banddetektion: interpoliert I/Q ueber kurze Ausreisser (<= `despikeMaxRun` Samples) linear zwischen den Nachbarn. Repariert Zuend-/ESD-Impulse und erhaelt Betrag und Phase. Greift nicht bei Plateaus (Clipping), an Pulsflanken und in reinem Rauschen |
| `twinSuppress` / `twinOverlapFrac` / `twinBandOverlapFrac` / `twinConfGap` | true / 0.80 / 0.25 / 0.30 | Entfernt zeitgleiche Doppeldetektionen desselben Emitters (gleiche Zeitlage, ueberlappende Frequenzlage, Konfidenzabstand >= `twinConfGap`). Echte zeitgleiche Emitter in getrennten Baendern bleiben erhalten |
| `twinSliverFrac` / `twinSliverSnrDb` | 0.25 / 6.0 | Zweites, asymmetrisches Zwillingskriterium fuer **Splatter-Splitter**: belegt der schwaechere Partner hoechstens `twinSliverFrac` der Bandbreite des starken und liegt er mindestens `twinSliverSnrDb` unter ihm, faellt er auch ohne Konfidenzabstand weg (das Umschalt-Splatter einer FSK trennt die Konfidenz nicht, weil beide Detektionen aus demselben Puls stammen). Der breite, starke Puls bleibt in jedem Fall stehen |
| `driftEqualize` / `autofocusMinConf` / `driftMinSweep` / `driftMaxSweep` / `driftMaxBwFrac` / `autofocusGain` | true / 0.45 / 0.0002 / 0.008 / 0.5 / 0.02 | Traegerdrift-Autofokus als Rueckfall: findet eine lineare Frequenzrampe ueber die zyklische Kohaerenz und entfernt sie, wenn das Ergebnis unbefriedigend ist (Unknown oder Score < `autofocusMinConf`). `driftMinSweep`/`driftMaxSweep` begrenzen den Hub, `driftMaxBwFrac` koppelt ihn an die Bandbreite (ein Chirp darf nicht entzerrt werden), `autofocusGain` verlangt einen messbaren Kohaerenzgewinn |
| `tCyc2` / `tCyc2Low` / `tCyc4` / `tCycK42Min` | 0.55 / 0.35 / 0.50 / 1.2 | Zyklostationaere Evidenz (Q_2/Q_4): BPSK bei Q_2 > `tCyc2` und k42 > `tCycK42Min`; QPSK bei Q_2 < `tCyc2Low` und Q_4 > `tCyc4` und konstanter Huellkurve. Die Auswertung laeuft bedarfsgesteuert (nur wenn sie die Entscheidung aendern kann) - siehe METHODOLOGY |
| `echoEqualize` / `echoMaxDelay` / `echoMinDelay` / `echoMinRho` / `echoMaxRho` / `echoCoherenceGap` / `echoCandidates` / `echoTaps` | **false** / 64 / 3 / 0.30 / 0.52 / 1.0 / 3 / 6 | Mehrweg-Entzerrung (**Opt-in**, standardmaessig aus: gemessen 27 % Laufzeit ohne messbaren Gewinn). Sucht lokale Maxima der Autokorrelation ausserhalb der Kohaerenzlaenge (`echoCoherenceGap`/B) mit `echoMinRho` <= rho <= `echoMaxRho` (obere Schranke aus der Zwei-Pfad-Algebra: |c|/(1+|c|^2) <= 0.5) und entzerrt mit der geometrischen Reihe `1/(1+c*z^-d)` ueber `echoTaps` Glieder; bis zu `echoCandidates` Kandidaten werden nach Modellwahl probiert |
| `qamImageReject` / `qamImageMinAlpha` / `qamClipModel` / `qamClipPercentileScale` | true / 0.12 / **false** / 1.15 | IQ-Bildkorrektur der QAM-Ordnungsbestimmung (widely-lineare Dekorrelation `alpha = E[y^2]/(2E|y|^2)`). `qamClipModel` (Begrenzungsmodell) ist gemessen schaedlich und deshalb aus - siehe METHODOLOGY |
| `threads` / `parallelMinSamples` | 0 / 32768 | Parallelverarbeitung der (Segment, Band)-Paare: `threads` 0 = automatisch min(hardware_concurrency, 8), 1 = seriell; sie greift ab `parallelMinSamples` Pufferlaenge. Ergebnisse und Reihenfolge sind threadzahl-unabhaengig (Testabschnitt 19). Auf einem Kern oder im Container mit CPU-Quota ist seriell schneller |
| `ambiguousMinConf` | 0.40 | Marke fuer `PulseResult::ambiguous` (Score darunter = schwach belegt). Gemessen trennt sie 56 % von 100 % Trefferquote |
| `burstFuse` / `burstFreqTol` / `burstBwTol` | true / 0.01 / 0.25 | Burst-Fusion: gruppiert Pulse gleicher Mittenfrequenz (zyklischer Abstand) und Bandbreite und fusioniert ihre Entscheidungen score-gewichtet (`burst*`-Felder). Aendert die Einzelentscheidung nicht |

## Version und Paket

    #include "iqclassify/Version.hpp"      // im Schirmheader enthalten

    IQCLASSIFY_VERSION_MAJOR / _MINOR / _PATCH   // 1 / 1 / 0
    IQCLASSIFY_VERSION_STRING                    // "1.1.0"
    IQCLASSIFY_VERSION_CODE                      // 10100 (MAJOR*10000+MINOR*100+PATCH)
    IQCLASSIFY_VERSION_CODE_OF(1, 1, 0)          // Vergleichswert

Geprüft wird die Konsistenz an zwei Stellen: der Compiler (`static_assert` in
der Testsuite) und der CTest `iqclassify_project_files`, der die Nummer gegen
`set(IQCLASSIFY_VERSION ...)` in `CMakeLists.txt` abgleicht.

Einbindung: `find_package(IQClassify 1.1 REQUIRED)` und
`target_link_libraries(app PRIVATE IQClassify::IQClassify)`; das Ziel bringt
Include-Pfad und C++17-Anforderung mit. Alle Varianten (Unterprojekt, qmake,
ohne Buildsystem) und die Stolpersteine: [EINBAU.md](EINBAU.md).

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

## Robuster Empfaengerpfad (optional)

```cpp
auto cfg = iqclassify::ClassifierConfig::robustReceiverProfile();
iqclassify::ModulationClassifier clf(cfg);
auto pulses = clf.classify(iq.data(), iq.size());
```

Der vorhandene Standard bleibt unveraendert. Das Profil aktiviert
`weakSignalSearch` und `adaptiveFading`, einzeln abschaltbar. Die
spektrale Nachsuche durchsucht auch Zeitbereiche ohne Ueberschreiten
der breitbandigen Energieschwelle, mit zyklischen Frequenzbaendern und
lokaler zeitlicher Rauschreferenz. `weakSignalDetection` markiert dieses
Ergebnis. Bei fehlender hinreichender Klassenevidenz ist `Unknown`
ein gueltiges Detektionsergebnis; `ambiguous` ist in diesem Pfad immer
gesetzt. `confidence` bleibt ein ordinaler Entscheidungsscore, keine
Wahrscheinlichkeit. `correctionFading` vermerkt einen tatsaechlich
benutzten AGC-Entscheidungspfad (auch dann ist `ambiguous` gesetzt).
`truncated` weist auf fehlenden Kontext am Rand hin.

Die SNR des Ergebnisses ist weiterhin eine **spektraldichtebezogene**
In-Band-Schaetzung, nicht die SNR des gesamten Aufzeichnungsbandes.
Die neue Suche arbeitet in 1024-Sample-Kacheln, verlangt Evidenz in
mindestens zwei benachbarten Kacheln und wertet nur vollstaendige
Kacheln aus. Zeit- und Bandbreitenwerte sind deshalb Schaetzungen; ein
kurzer Puls oder eine Emission mit >80 % Fensterbelegung kann
uebersehen werden. Starke, spektral ueberlappende Emitter sind nicht
allgemein voneinander trennbar. Eine garantierte Modulationsklasse bei
negativer SNR, insbesondere breitbandiger oder sehr kurzer Pulse,
gibt es nicht.

## Kontinuierliche IQ-Verarbeitung

```cpp
#include "iqclassify/iqclassify.hpp"

auto cfg = iqclassify::ClassifierConfig::robustReceiverProfile();
iqclassify::StreamingConfig window;
window.windowSamples = 65536;
window.overlapSamples = 32768;
iqclassify::StreamingClassifier stream(cfg, window);

// Je empfangenem Block (double; pushF fuer float):
auto pulses = stream.push(samples, sampleCount);
// Nach Ende des Stroms:
auto remaining = stream.flush();
stream.reset(); // vor Beginn einer neuen Aufnahme
```

Eine Instanz je chronologischem IQ-Strom. Aufrufe sind durch Mutex
geschuetzt; die Reihenfolge der Bloecke muss der Aufrufer sicherstellen.
Die Einteilung der Eingabebloecke beeinflusst das Analysefensterraster
nicht. Alle Sampleindizes sind absolut seit dem letzten `reset`.
`push` liefert erst nach Befuellen eines Fensters bzw. je Fensterschritt
Ergebnisse. Der gespiegelte Ringpuffer benoetigt exakt zwei Fenster
komplexe Doubles; `bufferedSamples()` meldet die logisch gespeicherten
Samples. Ergebnisse werden ueber das Zentrum des zeitlichen Supports
einem Fenster zugeordnet; stark ueberlappende, frequenznahe Messungen
werden fensteruebergreifend dedupliziert. Die Ausgabe ist keine
garantiert identische Batch-Ausgabe, da Rauschboden und Merkmale auf
unterschiedlichen Beobachtungsfenstern beruhen. Ein Wechsel der
Fenstergroesse aendert damit die Schaetzung; Ueberlappung so waehlen,
dass der halbe Ueberlapp mindestens die erwartete halbe maximale
Pulsdauer plus Sicherheitsrand abdeckt. Laengere Pulse koennen fehlen
oder fragmentiert sein; randberuehrende Messungen sind `truncated`.
`flush()` schliesst den Strom ab, ist wiederholbar leer; spaetere
`push` ohne `reset` werfen `logic_error`. Ungueltige Fenster und
Nullzeiger mit positiver Laenge werden abgewiesen.

## Burst-Zeitparameter und Export

```cpp
auto bursts = clf.analyzeBursts(pulses); // auch fuer gesammelte Stream-Ergebnisse
auto json = iqclassify::pulsesToJson(pulses);
auto csv = iqclassify::pulsesToCsv(pulses);
```

Die Gruppierung nutzt dieselben zyklischen Frequenz-/Bandbreitentoleranzen
wie die Burst-Fusion, unabhaengig von `burstFuse`. Sie ist eine
Aehnlichkeitsgruppierung, keine garantierte Emitteridentitaet. Pro Gruppe:
Pulsanzahl, Beginn/Ende (exklusiv), mittlere Pulsdauer, einzelne PRI,
Mittelwert/Median/Min/Max/Populationsstandardabweichung des PRI,
`prfNorm = 1 / meanPriSamples`, Duty Cycle = zeitliche Vereinigung
der Pulse geteilt durch den Zeitraum vom ersten Pulsbeginn bis zum
letzten Pulsende. `priValid` setzt mindestens zwei nicht ueberlappende,
nicht abgeschnittene Pulse voraus. Ein einzelner Puls liefert keinen PRI.
Fehlende Pulse koennen Intervalle vervielfachen; Stagger-Erkennung kann
auf `priSamples` aufbauen, eine automatische Emitter-/Stagger-Entflechtung
ist noch nicht implementiert.
Zeitwerte in Samples; Sekunden = Samples/fs, PRF in Hz = prfNorm*fs.
Die JSON-/CSV-Felder enthalten feine Zeitlage, Sub-Bin-Frequenz [0,1),
Bandbreite, Klassifikation, Score, Korrekturflags und Burst-Indizes.
Nicht-endliche Zahlen werden als JSON null bzw. leeres CSV-Feld abgelegt.

## Kommandozeile, Python und SigMF

Mit `IQCLASSIFY_BUILD_TOOLS=ON` wird `iqclassify_iq` gebaut. Die
Eingabe enthaelt komplexe I/Q-Paare (little endian):

```sh
./build/iqclassify_iq --format cf32_le recording.iq
./build/iqclassify_iq --format ci16_le --csv recording.iq
```

Das robuste Profil ist beim CLI Standard; `--standard` schaltet es
ab. `--window N --overlap N` stellt das Streaming-Fenster ein,
`-` liest stdin. Unterstuetzt sind cf32_le, cf64_le, ci16_le.
Unvollstaendige IQ-Paare, falsche Formate und I/O-Fehler liefern
Exitcode ungleich Null. Der Python-Adapter `python/iqclassify.py`
verwendet ausschliesslich die Standardbibliothek und ruft das CLI auf;
es handelt sich nicht um native In-Process-Bindings.

```python
import sys
sys.path.insert(0, "python")
from iqclassify import classify_sigmf
pulses = classify_sigmf("capture.sigmf-meta",
                        executable="./build/iqclassify_iq")
```

Der Adapter unterstuetzt einfache Single-Capture-SigMF-Datasets mit
Abtastrate und optionaler Mittenfrequenz. Er ergaenzt Sekunden,
Bandbreite und relative Frequenz in Hz, bei bekannter Capture-Frequenz
auch absolute Hz. Frequenzen werden dafuer nach [-0.5, 0.5) umgefaltet.
Mehrere Captures, Offset, Header-/Trailer-Bytes, Mehrkanaldaten und
nicht unterstuetzte Datentypen werden explizit abgewiesen. Das CLI
behaelt den IQ-Speicher begrenzt; der Python-Adapter sammelt die
Ergebnisse, bei `classify_samples` auch die Eingabedaten.
