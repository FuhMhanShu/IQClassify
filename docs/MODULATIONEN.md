# Klassifizierbare Modulationsarten

IQClassify erkennt in einem IQ-Puffer Pulse und klassifiziert jeden Puls in
zwei Stufen (`ModulationType`):

1. **Stufe 1 (grob, `CoarseClass`)**: Ton, Frequenzmodulation,
   Phasenmodulation, flaechiges Signal (OFDM-Verdacht) — nach SNR,
   Bandbreite, Traegerkohaerenz und PAPR/CV der Hoellkurve.
2. **Stufe 2 (fein, `ModulationType`)**: die eigentliche Modulationsart.

Jeder erkannte Puls wird ausserdem **lokalisiert**: samplegenaue Zeitlage
(`startSampleFine`/`numSamplesFine`) und Sub-Bin-Mittenfrequenz
(`centerFreqRefined`), sodass der Puls im Original-IQ zeitlich und
frequenztechnisch wiedergefunden werden kann (`extractPulse`,
`analyzeChirp`, ...).

## Uebersicht

| `ModulationType` | Bedeutung | Wesentliches Merkmal |
|---|---|---|
| `Unmodulated` | unmodulierter Traeger (CW) | konstante Phase, `|f_inst| ~ 0`, hohe Traegerkohaerenz |
| `BPSK` | Binary Phase Shift Keying | 2 Phasenzustaende (Faltung 2), Kumulante k42 ~ 2 |
| `BarkerCode` | BPSK mit Barker-Folge (7/11/13, wiederholt) | BPSK + Chipfolge matched gegen Barker-Sequenz |
| `QPSK` | Quadrature PSK | 4 Phasenzustaende (Faltung 4), k42 ~ 1 |
| `FSK2` | binäre Frequenzumtastung | 2 dominante `f_inst`-Moden |
| `Chirp` | linearer Frequenzsweep (inkl. P3/P4) | `f_inst` linear (R^2), grosser Hub; P3 gefaltet (Saegezahn) |
| `OFDM` | Orthogonal Frequency Division Multiplexing | zyklischer Praefix (Autokorrelation) oder PAPR + flaches Spektrum |
| `QAM16/64/256` | Quadratur-Amplitudenmodulation | Konstellation auf QAM-Gitter, Kumulante k42 ~ 0.68 |
| `FrankCode` | polyphase Frank-Code, Ordnung M | `f_inst`-Treppe mit M Stufen, jede ein langer Run |
| `PCode` | P1/P2-Code (Lewis-Kretschmer), Ordnung M | eigene `f_inst`-Treppe (M x M Chips), Phasen-Gesetz matched |
| `Unknown` | nicht entscheidbar | zu wenig SNR/Struktur |

![Pipeline-Blockschaltbild](images/pipeline.png)

## Bilder

![Detektion und Lokalisierung](images/detection.png)

Zeit-Huellkurve und Detektionsspektrum eines Demo-Puffers: feine Zeitfenster
(gelb), detektierte Kanaele (blau), Sub-Bin-Mittenfrequenzen (farbige Linien).

![Polyphase-Codes und Barker-Code](images/codes.png)

Momentanfrequenz (`f_inst`) je eines Frank-, P1-, P2-, P3-, P4- und
Barker13-Pulses (blau) mit dem echten Label der Pipeline (rot). Man sieht die
Treppenstruktur von Frank/P1/P2 (P1/P2 symmetrisch fallend, Frank steigend
im entfalteten Bild), den Saegezahn des gefalteten P3 und den linearen Sweep
von P4.

![Spektrogramm mit lokalisierten Pulsen](images/spectrogram.png)

## Die einzelnen Modulationsarten erklaert

### Unmodulated (CW)
Ein einzelner unmodulierter Traeger: die Phase ist konstant, die
Momentanfrequenz `f_inst` liegt dauerhaft bei ~0 (nach Resttraeger-Entfernung)
und die Traegerkohaerenz ist hoch. Erkannt in Stufe 1 am Ton-Test.

### BPSK / QPSK
Phasenmodulation mit konstanter Huellkurve. Nach Symbol-Timing und
Traeger-Synchronisation (`synchronizePsk`, phasenrichtiger Pulsanfang ohne
Einschwingen) liegen die Symbole auf 2 (BPSK) bzw. 4 (QPSK) Phasenzustaenden:
starke Phasenfaltung (`foldConc`) plus Kumulanten-Lage (`k42` ~ 2 bzw. ~1).
`extractSymbols` liefert die derotierten Symbole als Symbol-Schnittstelle.

### BarkerCode (Feinklasse von BPSK)
Ein BPSK-Puls, dessen Chipfolge einer **Barker-Folge** (Laenge 7, 11 oder 13,
ggf. wiederholt) entspricht. Barker-Folgen haben ideale Autokorrelation
(Nebenzipfel = 1), deshalb eignen sie sich als Radarsync-Code. Erkannt wird
das Barker-Muster direkt auf dem Slice (`barkerMatchSlice`): Symboltakt fein
um die Schaetzung gesucht, Zeichen an den Chip-Mitten gegen alle Rotationen
und beide Vorzeichen der bekannten Folgen getestet (>= 95 % Uebereinstimmung).
Ein repetitiver Barker-Code hat ein Linienspektrum und dieselbe Periodizitaet
wie ein zyklischer Praefix — deshalb wird vor den OFDM-Tests explizit auf
2-PSK-Faltung geprueft (`fold2Gated`), damit Barker nicht als OFDM fehlgeht.
`analyzeBarker` liefert `length`, `code` (+/-1), `repeats`, `sps`,
Traegerfrequenz und SNR. Zufaelliger BPSK-Puls wird nie als BarkerCode
ausgegeben (Negativtest in Szenario 23).

### FSK2
Zwei Traegerfrequenzen, zwischen denen umgetastet wird: `f_inst` hat zwei
dominante Moden. Symbol-Takt aus den Umschaltspitzen von `|Delta f_inst|`
(zyklisches Spektrum), Symbole als Frequenzfolge in `extractSymbols`
(`symbolFreqs`, `fskTone`).

### Chirp (inkl. P3/P4-Codes)
Linearer Frequenzsweep: `f_inst` steigt (oder faellt) linear ueber den Puls.
Der Fit laeuft auf der **geglaetteten** `f_inst` (`finstSm`, gleitendes Mittel
ueber ~n/32 Samples) und ist **robust** (IRLS mit Tukey-Biweight, Skala aus
dem Median der absoluten Residuen). Dadurch bleibt die Erkennung auch bei
stark verrauschtem `f_inst` (niedrigem SNR) stabil: Chirps werden bis ~0 dB
erkannt (breiter Hub 0.40 bis -2 dB, Testsuite Abschnitt 24). Der Hub wird
zusaetzlich absolut gemessen (`chirpSweepAbs`), damit ein Chirp auch dann
erkannt wird, wenn das detektierte Band bei niedrigem SNR die ganze
Segmentbreite umfasst.

**Gestoerte Momentanfrequenz** (der Praxisfall, Testsuite Abschnitt 25 und
Qualitaetsmatrix-Familien `chirp-stoerung`/`chirp-abgrenzung`): Phasen-
Entpackungsspruenge, Frequenz-Einbrueche, Amplituden-Notches, Aussetzer und
Oszillator-Phasenrauschen sind ausdruecklich abgedeckt:

- Der robuste Fit laesst Ausreisser (Spruenge, Einbrueche, Notches) mit
  Gewicht 0 in die Gerade eingehen; R^2 und Steigung kommen aus den Inliern.
  Zusaetzlich meldet `chirpInliers` die *Stuetzmasse* der Geraden (Anteil der
  Inlier) und die Entscheidung verlangt mindestens 0.70 - die Gerade muss den
  Grossteil des Pulses erklaeren.
- **Aussetzer** (Blanking, Dropout, tiefe Notches) zerlegen den Puls nicht
  mehr in Fragmente: Segmentierung und Crops verschmelzen Luecken bis 256
  Samples (gleiche Definition in beiden Stufen).
- **Breite Sweeps** fallen bei einem Aussetzer im Max-Hold-Spektrum in zwei
  frequenzbenachbarte Baender auseinander (die Luecke ist die Frequenz, die
  der Sweep waehrend des Aussetzers durchlaufen haette). Die Sweep-Bruecke
  erkennt den monotonen Durchstimm-Verlauf der Mittenfrequenz und haelt die
  Baender zusammen.
- **Frequenz-Einbrueche** erzeugen ein kurzes, leises Signal auf einer
  anderen Frequenz. Die Nachbearbeitung der Pulsliste entfernt solche
  transienten Nebenemissionen (leiser, hoechstens ein Viertel so lang, im
  Zeitfenster des starken Pulses) - vorher kam z. B. `Chirp/Unknown` heraus.
- Bei der Stufe 2 hat die *lineare* Chirp-Evidenz Vorrang vor den
  Polyphase-Codes (Frank/P1/P2): eine robuste Gerade ist die staerkere
  Aussage als ein Matched-Filter-Treffer auf einer gestoerten Treppe. Die
  *gefaltete* Chirp-Erkennung (Saegezahn, P3/P4) bleibt bewusst dahinter,
  weil eine Treppe ebenfalls Spruenge hat.
**P3/P4-Codes** (Laenge M, Chip-Phase ~ pi*m^2/M) sind Chirps; P3 erscheint
durch die Faltung am Chip-Rand (Phasensprung > pi pro Chip) als **Saegezahn**
in `f_inst` und wird ueber den gefalteten Chirp-Test erkannt (grosser Abfall
an innerer Stelle, beide Seiten linear mit gleichsinniger Steigung).
`analyzeChirp` liefert Startfrequenz, Rate, Bandbreite, Richtung.

### OFDM
Viele orthogonale Untertraeger: im ZeitbereichAehnlichkeit durch den
zyklischen Praefix (Autokorrelationsspitze bei tau = Nutzdatenlaenge) oder
als Fallback PAPR und CV auf dem Puls-Support + glaettetes In-Band-Spektrum.

### QAM16 / QAM64 / QAM256
Amplituden- UND phasenmoduliert: die Symbole bilden ein quadratisches
QAM-Gitter. Ordnung ueber Drehwinkel-Suche der Level-Abstaende plus Kumulante
`k42` (~0.68, SNR-korrigiert).

### FrankCode (polyphase Radar-Code)
Der Frank-Code der Ordnung M hat N = M^2 Chips; Chip (i,j) traegt die Phase
`2*pi*i*j/M`. Dadurch ist `f_inst` eine **Treppe mit M Stufen**: innerhalb
Zeile i ist die Frequenz konstant (`i/(M*sps)`), jede Stufe dauert M Chips.
Erkannt wird die Treppe im Histogramm der gefilterten `f_inst` (gleichmaessige
Stufen-Abstaende, R^2 der Stufen-Mitten gegen den Index, lange Runs pro
Stufe). Abgrenzung: Chirp (kontinuierlicher Sweep), FSK2 (nur 2 Moden),
PSK (kein Sweep). `analyzeFrank` liefert Ordnung M, N, Chip-Rate, R^2 und die
N Code-Phasen.

### PCode (P1/P2, anknuepfend an Frank)
P1/P2 (Lewis-Kretschmer) haben ebenfalls M x M Chips, aber das Phasen-Gesetz
`-(pi/M)(M-2i)(M-2j)` (P2: `-(pi/M)(M-2i)(M-2j-1)`). Ihre `f_inst`-Treppe
ist symmetrisch und faellt im entfalteten Bild — sie kann durch die
Impulsformung so verschmiert sein, dass das Stufen-Histogramm sie nicht
findet. Deshalb entscheidet ein **Matched Filter der Phasen-Gesetze**
(`polyLawMf`): das Slice wird gleitend mit dem Chip-Template von Frank/P1/P2
korreliert (Chip-Rate fein um `n/M^2` gesucht); P1/P2 gewinnen nur bei
klarem Score-Vorsprung gegen das Frank-Gesetz (Ratio > 1.15, im Fallback ohne
Treppe zusaetzlich absoluter Score > 0.10 und Ratio > 1.8 — so bleibt FSK2
FSK2). `analyzePcode` liefert Subtyp (1 = P1, 2 = P2), Ordnung M, N = M^2,
Chip-Rate, R^2, lawErr und die N Code-Phasen. **P3/P4** sind Chirp-artig und
werden als `Chirp` klassifiziert (siehe oben).

## Grenzen (dokumentiert)

- P3 erscheint durch Chip-Rand-Faltung als Saegezahn in `f_inst` und wird
  ueber den gefalteten Chirp erkannt; bei sehr kleiner Ordnung oder niedrigem
  SNR kann die Zuordnung kippen.
- Die P1/P2-Unterscheidung (Subtyp) ist bei 15 dB SNR nicht zuverlaessig;
  bei 20 dB wird sie in der Testsuite ueberprueft.
- Barker7/11-Pulse kurzer Laenge koennen bei wenigen Wiederholungen durch
  das Linienspektrum in mehrere schmale Kanaele zerfallen; mit genuegend
  Wiederholungen (x5..x8) wird der Puls als ein `BarkerCode` erkannt.
- Frank-Codes hoeherer Ordnung koennen bei niedrigem SNR in Subbaender
  zerfallen (dann mehrere Pulse).
- Chirps mit starken Stoerungen: Aussetzer bis 256 Samples physikalische
  Luecke werden gebrueckt, laengere gelten als Pulsende. Frequenz-Einbrueche
  bis ~0.35 cycles/sample und Phasenrauschen bis ~0.35 rad/Sample (Random
  Walk) sind abgedeckt; bei 0.40 breiten Sweeps mit Aussetzern liegt die
  Grenze bei 10 dB SNR (die PSD je Bin ist dort bei 6 dB Gesamt-SNR rund
  26 dB unter dem Gesamtsignal). Jenseits dieser Grenzen kann die
  Emitter-Band im Max-Hold-Spektrum zerfallen oder das R^2 unter die
  Schwelle rutschen.

## Tests

Die Szenarien 21 (Frank), 22 (P-Codes P1..P4) und 23 (Barker) in
`tests/test_main.cpp` verankern Erkennung, Frequenzlage, Subtyp/Ordnung und
die Analyse-APIs; die Negativtests stellen sicher, dass FSK2/Chirp/BPSK nicht
als PCode/BarkerCode durchgehen. Szenario 24/25 decken den Chirp bei
niedrigem SNR und mit gestoerter Momentanfrequenz ab (Spruenge, Notches,
Aussetzer, Einbrueche, Phasenrauschen, Kombinationen) samt strukturellem
Ergebnisvertrag (genau ein Puls, R^2, Inlieranteil, Zeitlage, Mittenfrequenz)
und einem direkten Test des robusten Geradenfits. Szenario 26 prueft stark
gestoerte Pulse der Standardklassen (Clipping, Kompression, Impulsstoerung,
Nachbarton, IQ-Imbalance, 3-Bit-Quantisierung, Mehrweg, Frequenzdrift) in
drei Stufen: exaktes Label, nur Strukturvertrag (dokumentierte Grenze) und
zwei Emitter. Aktueller Stand: 408/408 Tests der Hauptsuite und 807/858
Faelle der Qualitaetsmatrix bestanden (siehe TESTSZENARIEN.md).

## Grenzen unter starken Stoerungen

Gemessen mit den Generatoren aus `tests/SignalGenerator.hpp` (20 dB SNR,
9 Standardklassen), vollstaendige Tabellen in
[`TESTSZENARIEN.md`](TESTSZENARIEN.md):

| Stoerung | Verhalten |
|---|---|
| Clipping 6 dB Crest | getragen von allen Klassen |
| Clipping 0 dB Crest | QAM64 -> QAM256 (aeussere Ringe gekappt); alle anderen Klassen stabil. Ein Begrenzungsmodell in der Ordnungsbestimmung wurde untersucht und verworfen (`qamClipModel = false`), weil es saubere Konstellationen mitverschob |
| AM/AM-Kompression (drive 2) | QAM64 -> QAM256; alle anderen Klassen stabil |
| Impulse (4 x +10 dB) | ohne Impuls-Begrenzer 1/18 richtig, mit Begrenzer 18/18 |
| Ton 0.15 neben der Mitte | wird als **zweiter Emitter** gemeldet (richtig, kein Fehler) |
| Ton 0.04 neben der Mitte | In-Band-Interferenz: Konstellation zerstoert, PSK/QAM kippen in hoehere Ordnungen |
| IQ-Imbalance 2 dB / 20 Grad | BPSK/QPSK/QAM256/OFDM/CW/Barker stabil, QAM64 kippt |
| 3-Bit-Quantisierung | alle Klassen stabil |
| 2-Bit-Quantisierung | Grenzfall (15/18): die groben Stufen wirken wie Ausreisser |
| Mehrweg (1 Symbol, -6 dB) | Chirp/P1 stabil, PSK/QAM kippen (ISI). **Grenze**: ein Echo von genau einer Symbollaenge ist nicht nachweisbar (es liegt in der Autokorrelations-Hauptkeule, kein lokales Maximum). Die Echo-Entzerrung ist Opt-in (`echoEqualize = false`) und korrigiert nur laengere Echos auf Signalen mit niedriger Selbstaehnlichkeit |
| Frequenzdrift 0.001..0.004 | **mit Traegerdrift-Autofokus**: BPSK/QPSK/QAM16/QAM256/OFDM/FSK2/Chirp stabil (Achse 32 -> 42 bzw. 24 -> 39 Treffer); QAM64 kippt unter Hub 0.004 weiter auf QAM256 (Autofokus wirkt auf amplitudenmodulierte Signale nur teilweise), CW kann nicht profitieren (Ton-Pfad kuerzt vor Stufe 2 ab) |
| Radar-Codes unter Stoerung | Frank8/P1/Barker13 sind splatterempfindlich (Familie 21, Grenzfall) |
