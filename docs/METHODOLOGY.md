# Methodik

Alle Algorithmen und Schwellwerte wurden in einer ausführbaren
Referenzimplementierung (Python) gegen simulierte Signale kalibriert und
anschließend elementweise nach C++ portiert. Die Testsuite (tests/) deckt
die Kalibrierungskonfigurationen ab.

Verallgemeinerung: alle Frequenzen sind fraktional zur Abtastrate (fs = 1).
Die Pipeline läuft in fünf Phasen, beginnend mit der spektralen
Kanalisierung.

## Kanalisierung (erster Schritt, vor Phase 0)

Das Spektrum des ganzen Puffers wird nicht gleichverteilt, sondern adaptiv
in Kanäle zerlegt: die Banddetektion (Max-Hold-PSD über Hann-Teilfenster)
findet die Energiebereiche, und um jeden Bereich wird ein Kanal gelegt,
zentriert auf dessen leistungsgewichteten Schwerpunkt
(`Channelizer::energyBands`). Jeder Kanal wird anschließend einzeln untersucht:

- Extraktion: FFT des Puffers, Kanalmaske mit Wächtern, IFFT — der Kanal als
  Zeitbereichssignal (`Channelizer::extract`).
- Mischung: zyklische Verschiebung auf die Kanalmitte (Basisband des Kanals).
- Resampling (optional, `channelDecimate`): Anti-Alias-Tiefpass
  (Hann-Sinc, Grenzfrequenz 0.45/D, symmetrisch/zero-delay) + Dezimierung um
  D; D wird pro Kanal auf floor(1/Kanalbreite) begrenzt (Nyquist).
- `classify` arbeitet anschließend pro Kanal: Zeitsegmentierung und
  Banddetektion laufen je Kanal, die Ergebnisse werden in die Koordinaten
  des Originalsignals zurückgerechnet (Zeit ×D, Frequenz = Kanalmitte +
  lokal/D zyklisch). Bei D > 1 werden die sample-basierten Schwellwerte der
  Folgestufen durch D geteilt (`scaleForDecimation`).

Weil die Kanäle sich um die Energiebereiche legen, bleibt ein breitbandiger
Puls (z. B. Chirp mit Hub 0.40) in einem einzigen Kanal und wird nicht in
Kanal-Fragmente zerlegt. Die öffentliche Schnittstelle
(`Channelizer::channelize`) liefert die Kanal-Basisbänder direkt.

## Phase 0: Pulssegmentierung (Energie)

- Blockenergie über 64-Sample-Fenster.
- Rauschboden per Minimum-Statistik: Median je 16-Block-Gruppe, Minimum
  über alle Gruppen. Gruppen mit exakter digitaler Stille
  (Median <= 1e-20) werden übersprungen; sie würden den Boden auf null
  drücken.
- Hysterese 8 dB (Ein) / 5 dB (Aus) über dem Boden, Sicherheitsrand 64
  Samples, Mindestpuls 400 Samples. Direkt anschließende Segmente werden
  verschmolzen (Flickerschutz).

## Phase 1: Banddetektion und Basisbandextraktion

Detektion: gleitende Hann-gefensterte Detektions-FFTs (Fensterlänge bis
4096, 50 % Überlappung), per-Bin-Maximum über alle Teilfenster. So
erscheint jeder Puls mit voller Stärke, unabhängig von seiner Position im
Segment. Bänder sind zusammenhängende Bereiche über dem Rauschboden in
zyklischen Koordinaten ab dem jeweils stillsten Bin.

Bandkriterien: Flanke 12 dB, Peak 16 dB, Mittel 9 dB über Boden;
Mindestbreite max(8, nft/512) Bins; Lücken <= max(4, nft/512) Bins
verschmelzen. Schmale starke Bänder (Peak > Boden + 31 dB) umgehen die
Breiten-Grenzen (CW-Ton).

Satellitenverschmelzung: Phasen-/Frequenz-Keying erzeugt spektrale
Satelliten etwa eine Symbolrate neben dem Hauptzipfel; tiefe Einbrüche
zerlegen sie zu eigenständigen Läufen. Verschmolzen wird bei Lücke <=
5 % der größeren Breite, oder bei kleiner Absolutlücke (max(4, nft/64))
an eine mindestens sechsmal breitere Band. Zwei schmale Nachbarn bleiben
getrennt (eng benachbarte Töne überleben).

Low-SNR-Brücke: Im schwachen SNR-Regime (~2-4 dB) zerbricht das Spektrum
eines Breitbandsignals in getrennte Läufe, weil die Lücken zwischen den
Läufen nur noch wenig über dem Rauschboden liegen. Nach der
MinGap-Verschmelzung werden daher benachbarte Läufe erneut verschmolzen,
wenn das mittlere PSD in der Lücke noch `bandBridgeDb` (6 dB) über dem
Boden liegt — dann ist dort Signal und kein Rauschen. Reines Rauschen
(leere Lücke am Boden) wird dadurch nicht gebrückt.

SNR (Spektraldichte): Verhältnis der mittleren in-band-Leistungsdichte zur
Außen-Leistungsdichte. Säume anderer Bänder werden (mit Breiten-Wächter)
aus der Außen-Referenz ausgeschlossen; im Mehrpuls-Fall bricht die
SNR-Schätzung sonst zusammen. Flachheit:
Standardabweichung der stark geglätteten in-band-dB-Kurve.

Extraktion: ungefensterte FFT des gesamten Segments, Bandmaske mit Wächter
(breite/12, mindestens 3 Bins; eine exakt anliegende Maske würde den
Übergang abschneiden und Ringing-ISI injizieren), zyklische Verschiebung
zur DC, IFFT. Der resultierende Basisband-Slice enthält alle Pulse der
Band in der Zeit.

Zeitliche Crops: Ein-/Aus-Hysterese der Slice-Blockenergie mit relativen
Toren gegen das Slice-Maximum (12/20 dB). Hat der Slice kein eigenes
Schweigen (ein Puls füllt das Segment), wird der gesamte Slice als ein
Puls ausgegeben.

Fade-Merge (Amplitudenschwankung): Ein Puls mit schwankender Amplitude kann
durch die relative Aus-Schwelle (20 dB unter Slice-Maximum) in mehrere Crops
zerlegt werden. Nach der Hysterese werden benachbarte Crops wieder
verschmolzen, wenn die Blockenergie in der Luecke zwischen ihnen (auf die
rohen Hysterese-Grenzen erweitert) nie unter `cropFadeMergeDb` (5 dB) über
dem slice-eigenen Minimum lag — die Luecke ist dann energetisch kein
Schweigen, sondern ein Amplituden-Einbruch desselben Pulses. Fällt der
Einbruch bis auf den Rauschboden, ist er physikalisch nicht von zwei
getrennten Pulsen unterscheidbar (dokumentierte Grenze).

## Lokalisierung (Wiederfinden des Pulses im IQ-Signal)

Jedes `PulseResult` trägt neben dem groben Blockraster-Fenster eine feine
Lage, direkt aus den Zwischengroessen der Pipeline abgeleitet:

- Zeit (samplegenau): Hüllkurve des (bandgefilterten, sanitisierten) Crops;
  erstes und letztes Sample oberhalb 25 % des Crop-Maximums. Die Raender des
  Crops (Sicherheitsrand, Blockraster der Segmentierung) fallen damit weg.
  Umrechnung: `t = startSampleFine / fs`.
- Frequenz (Sub-Bin): leistungsgewichteter Schwerpunkt des In-Band-PSD
  (Max-Hold-Detektionsspektrum, lineare Leistung) über den detektierten
  Baendern, zyklisch ab `band.lo`; bei schmalen Tönen (CW) liegt der
  Schwerpunkt auf der Tonbin, bei breiten Baendern in der Bandmitte.
  Umrechnung: `f = centerFreqRefined * fs` (zyklisch in [0,1)).
- `ModulationClassifier::extractPulse` extrahiert den Puls anschließend
  direkt aus dem Originalpuffer: Zeitfenster `[startSampleFine,
  startSampleFine + numSamplesFine)`, Bandmaske um `centerFreqRefined` mit
  `bandwidthNorm` (über `BandExtractor::extract`, inkl. Wächter), IFFT und
  Rückverschiebung auf die Bandmitte. `slice[k]` entspricht
  `iq[startSampleFine + k] * e^{-j*2pi*f0*k}`.

## Low-SNR-Detektion (bis ~2 dB SNR)

Zwei Anpassungen heben die untere SNR-Grenze von 6 dB auf ~2 dB:

- `minSnrDb`-Default 6 dB → 2 dB (SNR-Gate Stufe 1).
- Low-SNR-Brücke im Banddetektor (`bandBridgeDb`, siehe Phase 1): Lücken
  zwischen Bandläufen, die noch deutlich über dem Rauschboden liegen,
  werden verschmolzen, damit schwache Breitbandsignale nicht in Fragmente
  zerfallen.

Verifizierte untere Grenzen je Typ (Testsuite, Abschnitte 14 und 24): CW
~0-2 dB, Chirp ~0 dB (breiter Hub 0.40 bis -2 dB; die Chirp-Fits laufen auf
der geglaetteten f_inst, siehe unten), BPSK/QPSK mit langen Pulsen ~2-4 dB,
QAM16 ~4 dB; FSK2 und OFDM brauchen weiterhin >= 6-8 dB. Reines Rauschen
erzeugt auch bei niedrigem SNR keine Chirp-Fehlalarme (Abschnitt 24).

## Analyse-API (PSK-Synchronisation, Chirp-Parameter, Symbole)

Alle drei Methoden arbeiten auf dem via `extractPulse` gewonnenen
Basisband-Slice des Pulses (Zeitfenster der feinen Lage):

- `synchronizePsk` (BPSK/QPSK): Symbolratenlinie per Vollsuche im
  zyklischen Leistungsspektrum, Augenschwerpunkt, RRC-Matched-Filter,
  Symbolabtastung, Restträger per z^M-Faltung der Symbolfolge. Alles als
  Batch-Schätzung über den ganzen Puls — der Symboltakt und die
  Trägerphase am Pulsanfang (`carrierPhaseAtStart`, relativ zu
  `startSampleFine`) stehen damit ohne Einschwingvorgang sofort fest
  (kein Clock-Synchronizer, der erst einlaufen müsste). Restambiguität
  der Phase: 2π/M. Die Symbole werden auf das M-PSK-Raster derotiert.
- `analyzeChirp`: hüllkurven²-gewichtete lineare Regression der
  Momentanfrequenz über den Puls; liefert fStart/fEnd (zyklisch),
  Mittenfrequenz, Hub, Steigung (Sample⁻¹, Richtung über Vorzeichen), r²
  und up/down.
- `extractSymbols`: Symbol-Schnittstelle. PSK: identisch zu
  `synchronizePsk` (Symbole direkt verfügbar). FSK2: konstante Hüllkurve,
  daher Symboltakt aus den Umschaltspitzen von |Δf_inst| (Vollsuche der
  Ratenlinie, Gitter so gelegt, dass es die Spitzen trifft); pro Symbol
  die Mittenfrequenz (Median über ±2 Samples um das Symbolzentrum) und die
  Ton-Entscheidung 0/1.

## Modulare Symbol-Synchronisation (SymbolSync)

Die batchweisen Schaetzer, die Klassifikation und Analyse-API gemeinsam
nutzen, liegen in `include/iqclassify/SymbolSync.hpp` /
`src/SymbolSync.cpp` (Namespace `iqclassify::detail`):

| Funktion | Aufgabe |
|---|---|
| `rsFromCyclic` | Symbolratenlinie im zyklischen Spektrum der Huellkurvenleistung, parabolisch + Kohaerenz sub-bin verfeinert |
| `rsLineFull` | Ratenlinie in einem reellen Signal ohne Huellkurvenstruktur (z. B. `|Delta f_inst|` bei FSK) |
| `eyeOffset` | Abtastphase aus der Augenoeffnung (1/8 Sample, parabolisch) |
| `estimateSymbolGrid` | fraktionales Symbolgitter `{sps, off}` inkl. Fallback fuer kurze Pulse |
| `estimateSymbolsRobust` | ganzzahlige Symbolpositionen (Klassifikationspfad) |
| `mfSymbols` | Symbolabtastung mit Empfangs-RRC an gegebenen Positionen |
| `carrierFromSymbols` | Resttraeger aus dem `z^4`-Spektrum |
| `cpAutocorrPeak`, `cpHalfConsistency` | zyklische Praefix-Evidenz (OFDM) |
| `sanitizeSlice` | NaN/Inf-Haertung eines Slices |

Damit gibt es genau eine Implementierung je Schaetzer; der Klassifikator und
die Parameter-/Demodulations-API (`src/Demodulator.cpp`) sehen dieselben
Werte. Die Demodulation nutzt zusaetzlich das **fraktionale** Gitter
(`estimateSymbolGrid` statt der gerundeten Positionen) und eine stetige
RRC-Impulsantwort, weil das Runden auf ganze Samples fuer hohe
QAM-Ordnungen mehrere Prozent EVM kostet. Die vollstaendige Kette, die
Robustheitsaussagen und die Grenzen stehen in
[docs/DEMODULATION.md](DEMODULATION.md).

## Phase 2: Merkmale

Auf jedem (Band, Crop):
- Hüllkurve: CV, PAPR, fenstergemitteltes PAPR (Fenster 16) - sowohl über
  den ganzen Crop als auch (**maßgeblich für die OFDM-Gruppe**) über den
  Puls-Support. Der Crop ist um die Segmentierungspolsterung
  (`segMargin`, Blockraster) breiter als der Puls; diese Polsterung ist
  Stille bzw. Rauschen. Bei kurzen Pulsen ist sie ein großer Anteil des
  Crops, und CV/PAPR wachsen dann mit der relativen Polsterbreite statt mit
  der Modulation (ein 250-Sample-QPSK-Puls erreichte CV 1.19 / PAPR 6.5 dB
  und landete als OFDM). Der Support ist der zusammenhängende Bereich
  oberhalb 25 % des Crop-Maximums - dieselbe Definition, die auch die feine
  Zeitlage (`startSampleFine`/`numSamplesFine`) liefert. Auf dem Support
  gemessen sind die Maße längen- und polsterunabhängig:
  QPSK CV 0.27-0.30 / PAPR 4.1-5.7 dB, BPSK 0.36-0.43 / 4.7-5.2 dB,
  QAM16/64/256 0.38-0.44 / 4.6-7.6 dB, FSK2 0.05-0.08 / 1.1-1.7 dB,
  OFDM 0.50-0.53 / 8.3-10.7 dB (komplexe Gauß-Verteilung: Rayleigh-Betrag,
  CV 0.523).
- Trägerkohärenz carrCoh = |mean(z * e^{-j*2pi*f_res*t})| / mean(|z|):
  Ein reiner Ton hält den Wert nahe 1, jede Modulation mittelt den Zeiger
  weg. Entscheidend ist die vorherige Entfernung des Restträgers
  (Median der Momentanfrequenz): die Bandmitte liegt auf dem quantisierten
  FFT-Raster, ein sub-Bin-Restoffset würde den Zeiger über lange Crop-
  Längen wegmitten (Sinc-Auslöschung) und die CW-Erkennung pulslängen-
  und positionsabhängig machen. Ohne diese Entfernung versagte der
  Ton-Test beispielsweise bei einem 1000-Sample-CW-Puls und bei CW neben
  einem Chirp. Trennt weiterhin BPSK (Phasensprünge mitteln den Zeiger
  weg) vom unmodulierten Träger.
- Momentanfrequenz: kontinuierliche Phase, Median-Restträger-Entfernung.
- Chirp-Fit: lineare Regression auf der geglaetteten f_inst (`finstSm`,
  gleitendes Mittel über ~n/32 Samples, O(n)) — robust gegen Ausreißer/
  Entpackungsfehler bei stark verrauschtem f_inst; hüllkurven²-gewichtet,
  mittlere 80 % des Pulses. Ausgabe: r², Hub/Bandbreite (`chirpSweep`)
  und Hub absolut (`chirpSweepAbs`, greift wenn das Band die ganze
  Segmentbreite umfasst, z. B. Fallback-Band bei niedrigem SNR).
  Gefaltener Chirp (P3): Saegezahn-Erkennung (größter Abfall auf rohem
  f_inst, Auslenkung aus geglaettetem), zwei lineare Haelften auf finstSm.
- f_inst-Moden: Histogramm (24 Bins, nur Hüllkurve > 0.4 * Mittel;
  Randnormalisierung /3 wie Referenz), zusammenhängende Bins über 35 % des
  Maximums bilden eine Mode; Konzentration der Masse um die Top-2-Moden.

## Phase 3: Stufe 1 (grobe Klasse)

Reihenfolge (jede Regel schließt ab):
1. SNR-Gate: SNR < minSnrDb (Default 2 dB) überspringt den Abschnitt.
2. Ton: Anteil der Samples mit |f_inst| < 0.004 über 70 % und
   Trägerkohärenz > 0.85. Der Test ist unabhängig von der detektierten
   Bandbreite; der Splatter benachbarter Pulse darf einen CW-Puls nicht in
   die Phasenanalyse drängen.
3. Schmalband (<= 14 Bins): Frequenz-Pfad.
4. Chirp: r² > 0.65 und (Hub > 0.50 der Bandbreite ODER Hub absolut
   > 0.06 cycles/sample); gefalteter Chirp (Saegezahn) analog mit
   r² > 0.50 je Haelfte: Frequenz-Pfad.
5. FSK: mindestens 2 f_inst-Moden mit Konzentration > 0.55.
6. Flächig: PAPR auf dem Puls-Support > 7 dB und CV auf dem Support
   > 0.47 (OFDM-Gruppe). Beide Bedingungen zusammen trennen die
   Rayleigh-Hüllkurve des OFDM von der engeren Verteilung von QAM mit
   RRC-Formung; die Messung auf dem Support macht das Kriterium
   unabhängig von Pulslänge und Crop-Polsterung. Zusätzlich darf keine
   klare 2-PSK-Faltung vorliegen (BPSK/Barker).
7. sonst: Phasen-Pfad.

## Phase 4: Stufe 2

Ton → Unmodulated (Konfidenz 0.9).

Frequenz-Pfad: Chirp bei r²/Hub-Kriterien, sonst FSK2 bei >= 2 Moden,
Unmodulated bei genau einer Mode, sonst Unknown.

Phasen-Pfad (PSK/QAM/OFDM):
1. OFDM über zyklisches Präfix: normalisierte zirkulare
   Autokorrelation der Leistung, Kandidaten-Nutzteil 16..min(n/4, 1024);
   Spitze > 0.09, Nutzteil >= 48, Kontrast > 3 gegen Nachbarschaft,
   Talreinheit >= 0.80 (Anteil der Lags im +-48-Fenster unterhalb 30 % der
   Spitze; echte CP-Spitzen ragen aus sauberen Tälern, Einzelträger-
   Zufallsspitzen sitzen auf abfallenden Rücken). Bei Reinheit >= 0.95
   akzeptiert, sonst dieselbe Lag +-4 in beiden Puls-Slices bestätigt
   (Halbseiten-Konsistenz).
2. OFDM-Fallback: PAPR auf dem Puls-Support > 7 dB **und** CV auf dem
   Support > 0.47 bei glattem Spektrum (Flachheit < 2.5 + 1.5 dB). Der
   CV-Gate ist auch hier nötig: QAM16/64/256 mit Mehrpegel-Amplitude
   erreichen PAPR bis ~7.5 dB bei ähnlich glattem Spektrum (Flachheit
   0.5-1.5 dB), bleiben aber unter CV 0.44.
3. Symboltiming: Symbolratlinie im zyklischen Leistungsspektrum
   (Kandidatenbereich Bandbreite/1.5 bis /1.05), parabolische Interpolation
   und Sub-Bin-Verfeinerung über die zyklische Kohärenz (biasfrei; ein
   Ratenfehler von 1e-4/Sample verdriftet das Gitter über wenige tausend
   Symbole um ein volles Sample). Augenschwerpunkt aus dem überabgetasteten
   Leistungsprofil (Schritt 0.125 Sample, parabolisch verfeinert).
4. Empfangsfilter: gematchte RRC-Filterung (Rolloff 0.22) vor der
   Symbolabtastung; gewinnt die volle Symbol-SNR zurück (gegenüber direkter
   Augenabtastung bei sps=8 rund 8 dB). Symbole unter 30 % des Median
   (Rampe am Crop-Rand) werden verworfen.
5. Restträger aus der Symbolfolge per z⁴-Spektrum (Pow-2-Puffer), parabolisch
   + Kohärenz-Ternärsuche auf 1e-7/Symbol.
6. Kumulant k42 = -C42/C21² (positiv, SNR-korrigiert), Symbolamplituden-CV,
   Phasenfaltung f2/f4.
   - BPSK: f2 > 0.75 and k42 > 1.5.
   - QPSK: f4 > 0.75 and 0.75 < k42 < 1.35 (sowie CV-/Falt-Fallbacks).
   - CV < 0.18: konstanter Modulus ohne Faltstruktur: Unknown.
   - sonst QAM-Ordnung.
7. QAM-Ordnung: rotationsinvarianter Rasterfit. Die I-Projektion wird
   gegen die analytischen Levelgitter von QAM16/64/256 geprüft
   (Drehung -45 bis +45 Grad, Schrittweite 2); der Quantisierungsfehler
   ist auf die Gitterkonstante normiert, irrelevante Gitter erzielen ~1/3,
   score = 1/3 - Fehler. Akzeptiert nur bei absolutem Score > 0.08 und
   Vorsprung > 0.03 vor dem Zweitplatzierten. Ohne auflösbare
   Levelstruktur greift der Dichte-Fallback: QAM256 ab SNR 20 dB (die
   QAM256-Levelabstände brauchen jedes dB), sonst QAM64.

OFDM-Gruppe (flächiges Signal): OFDM mit konfidenzabhängiger Entscheidung.

## Konfiguration

Jeder genannte Wert steht in `ClassifierConfig` (include/Config.hpp) und
ist dort mit seiner Bedeutung kommentiert. Eine Änderung erfordert eine
 erneute Validierung gegen die Testsuite.

## Validierung II: Qualitaetsmatrix (Stresstestsuite)

Die Hauptsuite prüft kuratierte Einzelfälle; die Qualitaetsmatrix
(`tests/test_quality.cpp`, `iqclassify_quality`) prüft Szenariofamilien über
Raster und Seeds und erzwingt Mindestquoten in der CI. Aktueller Stand:
**20 Familien, 302 Fälle, 280 Treffer**. Die Familien und die Begründung
jeder Mindestquote stehen in
[`TESTSZENARIEN.md`](TESTSZENARIEN.md).

Die Matrix hat drei reale Fehler aufgedeckt und abgesichert:

1. Kurze Pulse (250-600 Samples) wurden als `OFDM` gemeldet, weil CV/PAPR
   auf dem gepolsterten Crop gemessen wurden (siehe Phase 2). Behoben durch
   die Support-basierten Merkmale.
2. `bandwidthNorm > 1` (1.17) bei 2 dB SNR, weil die Low-SNR-Brücke alle
   Bandläufe verschmilzt. Behoben durch Klemmung auf (0, 1].
3. QAM16/64/256 kippten bei langen Pulsen auf `OFDM`, weil der
   OFDM-Fallback keinen CV-Gate hatte. Behoben.

Dokumentierte Grenzen aus der Matrix (eigene Familien mit ehrlicher Quote,
keine "grünen" Erwartungen): Radar-Codes (Frank/P/Barker) sind ab ~15 dB
nicht seed-stabil; QAM-Ordnung ist unter ~50 Symbolen nicht entscheidbar;
Rolloff außerhalb 0.20-0.30 macht den Symboltakt unbrauchbar; bei ≤ 2 dB
SNR stimmt das Label, nicht die Verortung.

## Validierung (Referenzimplementierung, C++ portiert ohne Änderungen)

Die Referenzimplementierung führt die C++-Pipeline elementweise aus
(äquivalente Arithmetik) und wurde gegen eine erweiterte Qualitätsmatrix
aus 168 Szenarien gefahren. Die C++-Testsuite (tests/test_main.cpp,
inzwischen 206 Szenarien) deckt den verifizierten robusten Bereich ab; jedes Szenario
der Suite wurde in der Referenz über mindestens drei Seeds bestätigt.

- Basiskalibrierung, SNR 20 dB, sps 8: 9/9 korrekt (BPSK, QPSK, FSK2,
  Chirp, CW, OFDM, QAM16, QAM64, QAM256).
- SNR-Raster 30/20/15/12/10/8/6/3/0 dB je Typ:
  - 15 dB: alle 9 Typen korrekt.
  - 10 dB: 8/9 (QAM256 fällt auf QAM64, dokumentierte Grenze; FSK2
    erst ab ~12 dB über alle Seeds stabil).
  - 6 dB: BPSK/QPSK/QAM16/QAM64/Chirp/CW/OFDM korrekt; darunter
    zunehmende Fragmentierung des Banddetektors (unterhalb der
    Spezifikation von 6 dB Mindest-SNR).
- Oversampling: BPSK/QPSK/QAM16 bei sps 4/8/16/32 bestanden; FSK2 bei
  sps 4/8 bestanden.
- Frequenzlagen fc 0.00 bis 0.45 und -0.30 (QPSK, FSK2, Chirp, CW):
  bestanden.
- Chirp-Varianten: up/down, Bandbreiten 0.10/0.25/0.40, SNR 20 und
  10 dB: 12/12 bestanden.
- Pulslängen: QPSK 150 bis 1000 Symbole (1200 bis 8000 Samples); CW 500
  bis 8000 Samples: bestanden.
- Mehrpuls: Sequenz QPSK/FSK2/CW; zwei BPSK hintereinander mit
  vertauschten Frequenzen; zeitgleich überlagerte Pulse BPSK+QAM16,
  QPSK+FSK2, CW+QPSK, Chirp+CW, OFDM+QPSK (frequenzgetrennt): bestanden.
- Seed-Streuung: QPSK bei 10 dB und QAM16 bei 20 dB, je 5 Seeds ohne
  Ausreißer (Referenz); OFDM (nfft 256, cp 64, 40 Symbole, Last 0.3)
  bei 10/15/20 dB über 3 Seeds stabil.
- Low-SNR (Abschnitt 14): CW 1-3 dB, Chirp 2-3 dB, BPSK/QPSK mit 1000
  Symbolen 2-4 dB, QAM16 mit 2000 Symbolen 4 dB — je sauber ein Puls mit
  korrekter Klasse und Frequenz; reines Rauschen bei 2 dB liefert keine
  Pulse.
- Analyse-API (Abschnitt 15): PSK-Sync BPSK/QPSK (sps, Trägerfrequenz,
  Phasenfehler am Pulsanfang < 0.35 rad auf dem M-PSK-Raster, Phasenfaltung
  der Symbole > 0.9), Chirp-Parameter up/down (fStart/fEnd auf 0.001,
  Steigung auf 15 %, r² > 0.99), FSK2-Symbole (Bit-Match 1.00),
  definierte invalid-Ergebnisse auf CW.
- Kanalisierung (Abschnitt 16): adaptive Kanäle um die Energiebereiche
  (Mitten nahe den wahren fc), Extract/Mix (Ton liegt im Kanal nahe DC),
  Resample (decimate=4 -> Länge n/4, Puls erhalten), Labels des
  kanalisierten Default-Pfads identisch zum Legacy-Pfad, Resampling in
  classify (channelDecimate=2) ohne Labeländerung, breiter Chirp
  (Hub 0.40) bleibt ein einziger Puls.
- Skalierung (Abschnitt 17): 2 Mio Samples mit 3 Pulsen in einem classify-
  Durchlauf korrekt klassifiziert (~4 MSamples/s, siehe docs/PERFORMANCE.md).
- Härtungsfälle: Nullzeiger, leere und Miniatureingaben, reines Rauschen,
  Null- und DC-Puffer, vollständig NaN-/Inf-beladene Puffer sowie
  NaN-/Inf-/Null-Dropouts mitten in einem Puls: definierte Ergebnisse,
  keine Abstürze, Dropout verhält sich wie Stille (Puls bleibt
  klassifizierbar).

## Härtung

Eingabesicherung (defense in depth, mehrschichtig):
- ModulationClassifier::classify: Nullzeiger und Länge 0 liefern leer.
- Banddetektion/Extraktion: nicht-endliche IQ-Samples werden vor der
  FFT als Ausfall (Null) behandelt; ein einzelnes NaN vergiftet sonst
  über die Butterfly-Operation das gesamte Spektrum des Fensters und
  damit den ganzen Puls. Der Effekt ist identisch zu Null-Dropouts.
- Der Klassifikations-Crop wird zusätzlich sanitisiert (NaN/Inf -> 0).
- Median: nicht-endliche Werte werden gefiltert; std::sort mit NaN
  verletzt die strikte schwache Ordnung und wäre undefiniertes Verhalten
  bis hin zum Absturz.
- f_inst-Histogramm: isfinite-Schutz vor der Indexumrechnung.
- Frühabrutzzweig der Banddetektion (Fenster < 16) füllt die PSD mit
  -300 dB, damit die SNR-Schätzung nie auf ein leeres PSD stößt
  (Modulo-Division durch null).
- estimateSnrFlat: leere PSD oder degenerierte Bandbreite liefern
  SNR -99 dB, Flachheit 0.
- Extremamplituden: PSD-Leistung wird auf 1e300 begrenzt, `db10` auf
  [-300, +300] dB (NaN/0 -> -300 dB); Detektionsfenster und Extraktionspuffer
  werden vor der FFT normalisiert (FFT ist linear, die Extraktion skaliert
  nach der IFFT zurück), Hüllkurve und Crop in den Folgestufen ebenso —
  die Klassifikation ist skaleninvariant. Ein Puls mit Amplitude 1e150 wird
  korrekt klassifiziert (Abschnitt 18), 1e-300 ist im Rauschen unsichtbar.
- Weitere Randfälle (Abschnitt 18): Nyquist-Muster, Puls am Pufferanfang
  (Sample 0) und am Pufferende, 60 dB SNR, Mini-Puffer n = 1..70, Puffer
  vollständig vom Puls ausgefüllt (Segmenter braucht eine stille Referenz —
  dokumentierte Grenze: 0 Pulse).

## Parallelverarbeitung

Ab ~32k Samples Pufferlänge werden Segment-Detektion und die Verarbeitung der
( Segment, Kanalband)-Paare auf `threads` Threads verteilt (Default automatisch
min(hardware_concurrency, 8), `threads=1` seriell); `Channelizer::channelize`
parallelisiert die Kanal-Extraktion. Ergebnisse sind threadzahl-unabhängig
identisch (Abschnitt 19). Messung: docs/PERFORMANCE.md (~2,5-3× bei 2M Samples).

## Performance-Optimierung

- Energie-Gate der Detektion (stille Fenster ohne FFT), schnelle zyklische
  Kohärenz per Drehrekremenz, kein Allokieren pro FFT-Aufruf, SNR ohne
  std::set. Messung und Vorher/Nachher-Vergleich: docs/PERFORMANCE.md
  (~1,3x schneller bei dichten Puffern, ~2x bei spärlichen 2M-Sample-Puffern).

## Grenzen

- Mindestpuls 400 Samples, Mindest-SNR ~2 dB (CW/Chirp; breitbandige
  PSK/QAM ~3-4 dB, QAM16 ~4 dB; FSK2/OFDM >= 6-8 dB; Vollauslastung aller
  Typen ab ~12 dB; QAM256 ab ~15-20 dB; FSK2 ab ~12-15 dB stabil).
- Oversamplingfaktor: sps 4 bis 8 für alle Typen; BPSK/QPSK/QAM bis
  sps 32. sps 2 erzeugt pulsförmige Breitbandsignale und wird nicht
  unterstützt; FSK2 zerfällt ab sps 16 in Tonsatelliten.
- OFDM: zyklisches Präfix muss mindestens 48 Samples lang sein
  (Kandidaten-Nutzteil beginnt dort); cp 16 ist demnach nicht
  erkennbar. Traglast 0.3 benötigt mindestens ~40 Symbole (bei 20
  Symbolen liegt die CP-Autokorrelationsspitze zu nah an der Schwelle);
  Last 1.0 mit nfft >= 512 füllt das gesamte Nyquist-Band und fällt
  aus dem Bandmodell.
- Gleichzeitige Pulse in derselben Frequenzlage sind nicht trennbar;
  frequenzgetrennte Überlagerungen benötigen einen Mittenabstand von
  grob 0.10 oder mehr (halbierende Bandbreiten dürfen sich nicht
  überlappen).
- Die Mindeststatistik der Pulssegmentierung benötigt mindestens eine
  ruhige Teilphase im Puffer: ein durchgehendes Signal ohne jede
  Schweigephase liefert keinen Rauschboden und damit keinen Puls.
- Symbolraten außerhalb 1.6..n/12 Samples/Symbol werden nicht verfolgt.
- Amplitudenschwankungen: langsame Fades (z. B. 6 dB Sinus, gauss'scher
  Mitteneinbruch bis -20 dB bei hohem SNR) und pro-Sample-Zufallsamplitude
  (0.3..1) bleiben ein Puls und werden korrekt klassifiziert. Ein Fade, der
  bis auf den Rauschboden reicht, wird wie zwei Pulse behandelt
  (physikalisch nicht trennbar). Per-Sample-weisse AM auf FSK2 verwischt die
  Tonscheiben zu breitbandigem Splatter (Grenze). Leise Pulsanteile unterhalb
  von ~8 dB ueber dem Rauschboden (z. B. der Anfang einer Rampe bei 20 dB
  SNR) liegen unter der Ein-Schwelle und werden nicht mitdetektiert.
