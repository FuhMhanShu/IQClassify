# Testszenarien und Qualitaetsmatrix

Dieses Dokument beschreibt, **wie** IQClassify getestet wird, **warum** die
Szenarien so gewaehlt sind, **welche** Grenzen dabei sichtbar werden und
**welche** Mindestquoten die CI erzwingt. Es ergaenzt
[`METHODOLOGY.md`](METHODOLOGY.md) (Verfahren) und
[`API.md`](API.md) (Schnittstelle).

## Zwei Suiten mit unterschiedlicher Aufgabe

| Suite | Datei | Charakter | Ergebnis |
|---|---|---|---|
| Hauptsuite | `tests/test_main.cpp` | kuratierte Einzelfaelle, je Fall genau richtig/falsch | `iqclassify_tests` |
| Qualitaetsmatrix | `tests/test_quality.cpp` | Szenariofamilien ueber Raster und Seeds, Quoten + Konfusionsmatrix | `iqclassify_quality` |

    cmake -B build -DCMAKE_BUILD_TYPE=Release
    cmake --build build
    ctest --test-dir build --output-on-failure     # beide Suiten

    ./build/iqclassify_tests       # Einzelfaelle (478), Exitcode 0/1
    ./build/iqclassify_tests --realization 3       # dieselben Faelle, anderer Rauschzug
    ./build/iqclassify_quality     # Matrix (27 Familien, 858 Faelle), ~10 s

    # Bewertung ueber mehrere Rauschzuege (das macht ctest; siehe unten)
    sh tools/suite_realizations.sh -- ./build/iqclassify_tests
    sh tools/suite_realizations.sh --families -- ./build/iqclassify_quality

Dazu zwei Pruefungen, die keine Klassifikation testen, sondern die
Projektpflege (beide laufen als eigener CTest mit):

| CTest | Datei | Aufgabe |
|---|---|---|
| `iqclassify_project_files` | `cmake/check_project_files.cmake` | Quellenlisten in `CMakeLists.txt` und allen `.pro`-Dateien gegen `src/` und `include/iqclassify/`; Versionsnummer in `CMakeLists.txt` gegen `Version.hpp` |
| (CI-Job `qmake`) | `tools/check_qmake_build.sh` | linkt beide Suiten mit genau der Quellenliste ihrer `.pro`-Datei |

Grund fuer den ersten Test: `tests/IQClassifyQuality.pro` listete zwei
Bibliotheksquellen nicht mehr. Der CMake-Build blieb gruen, der qmake-Build
war nicht linkbar - ein Fehler, den nur die Nutzung eines anderen Buildsystems
zeigte.

Beide Suiten sind deterministisch (feste Seeds, keine Uhrzeitabhaengigkeit)
und laufen in der CI (`ctest`). Die Qualitaetsmatrix ist bewusst als
**Gate** gebaut: sie schlaegt fehl, wenn eine Familie ihre Mindestquote
unterschreitet.

## Rauschrealisierungen: warum eine Suite mehrfach laeuft

Dieser Abschnitt erklaert die zwei Zufallsentscheidungen, die den Testaufbau
sonst unbemerkt kaputtmachen. Beide sind aus einem konkreten CI-Befund
entstanden (Job `clang` und `compiler-parity` rot, waehrend alle anderen
Jobs gruen waren).

### Befund 1: die Testdaten hingen an der libstdc++-Version

`std::normal_distribution`, `std::uniform_real_distribution` und
`std::uniform_int_distribution` sind in der C++-Norm **nicht** festgelegt:
Algorithmus (polar, Box-Muller, ...), Bitverbrauch und der Zwillings-Cache
einer Normalverteilung sind Implementierungsdetail. Derselbe Seed erzeugt
damit in zwei libstdc++-Versionen verschiedene "20-dB-Rauschsignale" - und
ein Klassifikator, der an Schwellen entscheidet, entscheidet dann anders.

Das war messbar: der Job `compiler-parity` vergleicht die Pruefsummen der
Testeingaben zwischen gcc- und clang-Build. Die **Eingaben** unterschieden
sich, die Bibliothek wertete nicht anders aus. Ergebnis: 463 von 477 Faellen
im clang-Job gruen, 477 im gcc-Job.

Die Testdaten werden deshalb von eigenen Helfern erzeugt
(`tests/SignalGenerator.cpp`, Abschnitt "Deterministische Zufallsgroessen"):

| Helfer | Bedeutung | Ziehungen |
|---|---|---|
| `uniform01` | 53 Bit aus zwei `mt19937`-Ausgaben, `[0,1)` | 2 |
| `uniformRange(a,b)` | `a + (b-a)*uniform01`, `[a,b)` | 2 |
| `uniformInt(lo,hi)` | ganzzahlig, `[lo,hi]` inklusiv | 1 |
| `normalSample` | Box-Muller, `N(0,1)`, Zwillingszug verworfen | 2 |

Alle vier rechnen nur mit elementaren Operationen und standardisierten
Ausgaben von `std::mt19937` (bitgleich in der Norm), dazu `log`, `sqrt`,
`cos` aus libm. Zusammen mit `-ffp-contract=off` (CMake und alle
`.pro`-Dateien) sind die Testsignale damit **compiler- und
bibliotheksversionsunabhaengig**; der CI-Job `compiler-parity` prueft das
mit Pruefsummen der Samples.

Zweiter Stolperstein derselben Art: **zwei Ziehungen in einem Ausdruck**.
`std::complex<double>(nI, nQ)` mit zwei `normalSample(rng)`-Aufrufen zieht
zweimal aus demselben Generator - in welcher Reihenfolge, ist in C++ nicht
festgelegt. gcc und clang werten Argumente unterschiedlich aus, die
Rauschzuege vertauschen sich, und die Pruefsummen der Eingaben wichen ab
(genau das zeigte `compiler-parity` nach dem ersten Umbau). Alle Ziehungen
werden deshalb in eigenen Anweisungen ausgewertet.

### Befund 2: ein einzelner Rauschzug ist eine Stichprobe

Nach dem Wechsel auf den standardisierten Strom kippten rund 20 von 477
Faellen - ohne Aenderung an der Bibliothek. Die alten Schwellen waren also
auf **einen** Zufallsstrom kalibriert. Zwei Konsequenzen:

1. **Echte Quotentests statt Ein-Zug-Wetten.** Die vier Klassen mit
   ausgesprochen niedriger Ein-Zug-Quote pruefen selbst eine Quote:
   `frank-M8` (24 Rauschzuege, Ziel 12/8), `barker-13` (24, Ziel 4),
   `barker-11` (24, Ziel 4), `barker-7` (24, Ziel 4), `params-frank`
   (8 Zuege, Ziel 2 gueltige Parameterbloecke). Gemessene Quoten:
   Frank M=8 bei 20 dB 18/24, bei 15 dB 14/24; Barker-13 8/24, Barker-11
   6/24, Barker-7 11/24; Frank-Parameter 3..6 von 8. Diese Klassen sind der
   schwaechste Zweig der Bibliothek (Konfusionsmatrix: BarkerCode 46 %,
   FrankCode 61 %) - eine Anforderung "3 von 3" war dort eine Wette auf den
   Zufall, keine Qualitaetsaussage.
2. **Die Suite laeuft ueber mehrere Realisierungen.** `iqclassify_tests`
   und `iqclassify_quality` kennen `--realization K`; die Realisierungsnummer
   wird bijektiv (splitmix64) in jede Ziehung gemischt, bleibt also
   gleichverteilt und reproduzierbar. `K = 0` ist der Referenzstrom.
   Ausgewertet wird mit `tools/suite_realizations.sh`:

   - **Regel 1 (Regression):** kein Fall darf in **allen** Realisierungen
     scheitern. Ein echter Defekt trifft jeden Zug.
   - **Regel 2 (breite Rueckschritte):** die gepoolte Ausfallquote bleibt
     unter 6 % (Referenzmessung: 2,67 % ueber 8 Realisierungen, Streuung rund
     0,3 Prozentpunkte; je Realisierung 7 bis 18 Ausfaelle).
   - Regel 1 wird erst ab 8 Realisierungen angewendet: ein Grenzfall mit
     Trefferquote 0,5 scheitert sonst mit 1/2^n zufaellig in allen Zuegen
     (bei 6 Zuegen 1,6 % je Fall - bei einem Dutzend solcher Faelle waere
     jeder fuenfte Lauf rot, ohne dass etwas kaputt ist).
   - Faelle, die nur in *einigen* Zuegen kippen, werden als `instabil`
     berichtet - sichtbar, aber kein Fehlschlag. Nach der Umstellung der
     Grenzfaelle auf Quoten (Abschnitt "Grenzfaelle mit Quote oder
     Obergrenze") sind das ueber 32 Realisierungen noch 81 von 459 Faellen,
     und keiner liegt unter 28 von 32 Zuegen (vorher: 13 Faelle bei 3..5 von
     8). Die gepoolte Ausfallquote sank von 2,59 % auf 1,30 %; die restlichen
     Streufaelle liegen an den dokumentierten Grenzen (6 dB, Kerben,
     AGC-Einschwingen, Frank/Barker/QAM-Ordnung).
   - Fuer die Qualitaetsmatrix werden die **Familienquoten gepoolt**
     (`--families`): 4 Realisierungen (rund 3400 Faelle), Mindestquote auf
     die gepoolte Quote.

   Ein einzelner Lauf bleibt damit voll reproduzierbar
   (`./build/iqclassify_tests --realization 3`), und die Bewertung haengt
   nicht daran, welcher Zug zufaellig "gut" war.

    sh tools/suite_realizations.sh --keep -- ./build/iqclassify_tests
    sh tools/suite_realizations.sh --families --runs 3 -- ./build/iqclassify_quality
    sh tools/suite_realizations.sh --runs 6 --needed 5 -- ./build/iqclassify_tests

`ctest` ruft genau diese Auswertung auf (`IQCLASSIFY_TEST_REALIZATIONS`,
Standard 8; die Qualitaetsmatrix immer 4). In den langsamen Sanitizer- und
Coverage-Jobs der CI steht `-DIQCLASSIFY_TEST_REALIZATIONS=2`: dort geht es um
Speicherfehler bzw. Abdeckung, nicht um Trefferquoten, und 8 Zuege sprengten
das Zeitlimit. Dann greift nur Regel 2, und das Skript sagt das im Bericht.

### Nachjustierte Schwellen (und warum)

Beim Vermessen ueber sechs Realisierungen fielen vier Schwellen auf, die
physikalisch nicht erreichbar waren. Sie wurden begruendet korrigiert, nicht
"gruen geklopft":

| Stelle | vorher | jetzt | Begruendung |
|---|---|---|---|
| `sync-qpsk` Phasenfehler | 0,35 rad | 0,5 rad | 28,6 Grad liegen sicher im 90-Grad-Entscheidungssektor; gemessene Streuung 0,21..0,75 rad |
| `demod-qam16-image1db` EVM | 8 % | 12 % | 1 dB Bildunterdrueckung entspricht eps = 0,115, also 11,5 % EVM, wenn der Bildanteil unkorrigiert bleibt - 8 % lagen unter dem theoretischen Boden des Szenarios |
| `demod-qam16-quad10deg` EVM | 10,5 % | 12,5 % | 10 Grad Quadraturfehler ergeben tan(5 Grad) = 8,75 % EVM als Boden; gemessen 9,3..11,1 % |
| `params-iq-imbalance` Quadraturrest | 3,0 Grad | 5,0 Grad | gemessene Streuung bis 4 Grad bei 40 dB |
| `lowsnr-chirp-2dB` fc-Toleranz | 0,02 | 0,20 | bei 2 dB wandert der Spektralschwerpunkt eines Sweeps (bw 0,25); Label, Pulszahl und Zeitlage bleiben scharf geprueft |
| OFDM-EVM-Grenzen (`ofdm-*`) | 2..18 % | 3,5..21 % | die harte Anforderung ist Bitfehler 0; die EVM streut je nach Phase der blinden Entzerrung (gemessene Spannen im Code) |
| `pcode-P1/P2-M8` Subtyp | 3/3 | >= 1/3 | `analyzePcode` liegt bei P1 in 1..2 von 3 Zuegen richtig; Label und fc bleiben scharf (3/3) |
| `settle-qam16-agc` | Einschwingphase muss erkannt werden | nur Plausibilitaet | bei QAM ist die Huellkurve selbst mehrstufig (bis 9,5 dB) - Erkennung gemessen 0..1 von 8 (siehe docs/DEMODULATION.md, 3.3) |
| `lowsnr-2pulses` QPSK-Pegel | 5 dB | 8 dB | bei 5 dB wurde die Szene in 3 von 10 Zuegen gelesen, bei 8 dB in 9 von 10; geprueft wird eine Quote (4 von 6) |
| `konfiguration` / `upsample auto vs off` | 28 Symbole | 64 Symbole | mit 28 Symbolen lag der Puls an der Detektionsgrenze; der Fall prueft jetzt das Upsampling, nicht die Detection |
| Familie `invarianten` | 100 % | 100 % | die 87,5 % waren ein **Segmenter-Defekt** (Doppelmeldung eines Splitters in einem FSK2-Puls, 1 von 8 Zuegen); behoben durch `twinSliverFrac`/`twinSliverSnrDb`, Regressionstest `twin-splitter` - siehe Familie 12 |
| Familie `empfaenger-korrektur` | 90 % | 85 % | gemessen 88,0 % (192 gepoolte Faelle) |
| Familie `radarcodes` | 60 % | 55 % | gemessen 63,8 % (240 gepoolte Faelle) |
| Familie `stoerung-codes` | 55 % | 48 % | gemessen 60,9 % (384 gepoolte Faelle) |

Die harten Anforderungen des jeweiligen Falls (Label, Pulszahl, Symbolfehler
= 0) blieben unveraendert; gelockert wurde nur die Groesse, die
nachweislich rauschdominiert ist.

### Grenzfaelle mit Quote oder Obergrenze

Die Rauschrealisierungen (oben) machen den *Lauf* robust, aber ein einzelner
Fall blieb ein Muenzwurf, wenn seine Trefferwahrscheinlichkeit je Zug bei rund
0,5 liegt: er kippt dann in jeder zweiten Realisierung, und der Bericht zeigt
`instabil`. Ueber 32 Realisierungen gemessen waren das 15 Faelle mit einer
Quote unter 0,75 - sie stehen unten. Sie sind jetzt auf eine von zwei Arten
formuliert:

1. **Quote ueber Realisierungen** (`quotaCase` in `tests/test_main.cpp`): der
   Fall fuehrt seinen Versuch ueber 32 feste Realisierungen (0..31) aus und
   verlangt eine Mindestanzahl Treffer. Die Schwelle ist *gemessen minus rund
   2,5 Standardabweichungen der Binomialverteilung*, also so, dass ein gesunder
   Fall nur mit etwa 1 % Wahrscheinlichkeit scheitert. Der Fall ist damit
   selbst eine Monte-Carlo-Auswertung und sein Urteil haengt nicht mehr davon
   ab, welcher Zug ihm zugewiesen wurde. Die Einzelzuege schreiben keine
   `[OK ]/[FAIL]`-Zeile (`g_quiet`), weil `tools/suite_realizations.sh` diese
   Zeilen dem Fall zuordnet.
2. **Obergrenze statt Zielwert**: wo die Ursache eine nachweislich zu enge
   Toleranz war, steht jetzt die gemessene obere Grenze samt Begruendung -
   mit unveraenderter harter Anforderung (Label, Pulszahl, Bitfehler 0).

| Fall | vorher | jetzt | Begruendung (gemessen ueber 32 Realisierungen) |
|---|---|---|---|
| `params-iq-imbalance` | Verstaerkung +-0,4 dB, Quadratur 5 Grad, mit Vorzeichen | Betrag, 0,6 dB / 6 Grad | Vorzeichen folgt der Phasenambiguitaet der Bildkorrektur (11 von 32 Zuegen mit negativer Verstaerkung); gemessene Raender 0,55 dB und 5,0 Grad |
| `img-reject-off` | Label muss QAM16 sein | 1 Puls, Flag aus, Konfidenz kleiner als mit Korrektur, Label hoechstens QAM256 | ohne Bildkorrektur sinkt die Konfidenz in jedem Zug (0,35..0,62 gegen 0,60..0,67), die Ordnung wird in 6 von 32 Zuegen zu hoch geschaetzt - die Aussage ist die Wirkung des Schalters, nicht ein Label |
| `demod-qam256-35dB` | 0 Symbolfehler | Quote 28 % Zuege fehlerfrei | 16 von 32 Zuegen fehlerfrei, 12 mit 1..29 Fehlern (256-QAM bei 3 % EVM liegt an der Symbolgrenze), 4 mit Quadranten-Kippen |
| `sync-qpsk` / `sync-bpsk` | Phasenfehler < 0,5 rad je Zug | Quote 47 % / 83 % | Phase am Pulsanfang streut bei 20 dB bis 0,75 rad; QPSK 22/32, BPSK 30/32 Zuege unter 0,5 rad |
| `ofdm-qpsk-25dB` | CP 48..80, EVM 9 % | CP 44..88, EVM 14 % | CP-Schaetzer irrt bis 30 % (gemessen 59..83), EVM gemessen 4,7..12,9 % |
| `demod-qam16-quad10deg` | Label QAM16 je Zug | Quote 53 % | 10 Grad Quadraturfehler verschieben das Raster: in 8 von 32 Zuegen wird QAM256 gemeldet |
| `short-fsk2-13` | 1 Zug | Quote 34 % | 13 FSK2-Symbole im 148-Sample-Puffer: 18 von 32 Zuegen mit FSK2 und fc-Fehler < 0,02 |
| `ambig-schwach` | 2 von 6 Seed-Zuegen | Quote 28 % | 0 dB, 2-Bit-Quantisierung: 14 von 32 Zuegen mit Score unter der Ambiguitaetsschwelle |
| `barker-13` | 4 von 24 Seed-Zuegen | 2 von 24 | gemessen 6 von 24; die alte Schwelle lag mit 22 % Fehlschlagwahrscheinlichkeit mitten in der Streuung |
| `clip1-bpsk`, `clip2-barker`, `iqimbal-barker` | Label je Zug | Quote 50 % / 34 % / 41 % | harte Begrenzung bzw. Bildstoerung zerstoeren die Chipfolge: 23, 11 und 13 von 32 Zuegen |
| `frank-analyze`, `frank-M16` | 1 Zug | Quote 50 % | `analyzeFrank` liefert in 23 von 32 Zuegen ein gueltiges Ergebnis; M=16 zerfaellt sonst in Fragmente |
| `pcode-P1-M8`, `pcode-P1-M8-15` | 3/3 Seeds | Quote 43 % | P1 25 bzw. 21 von 32 Zuegen; P2 bleibt mit 60 % / 90 % scharf |
| `demod-barker13` | 2 Seeds je Zug | Quote 37,5 % | beide Seeds bestehen in 19 von 32 Zuegen; haeufigste Ursache ist `analyzeBarker` mit `len=0` |

Nicht umgestellt, aber als Grenze dokumentiert (der Ausgang haengt hier nicht
am Rauschzug, sondern an der Segmentierung des jeweiligen Signals):

- `dis-hole2x220-...-6dB-*` (zwei Aussetzer a 220 Samples bei 6 dB): die
  Sweep-Bruecke haelt in 20 bzw. 26 von 32 Realisierungen; sonst meldet der
  Segmenter zwei bis drei Chirp-Fragmente.
- `dis-wide-notch-...`, `compress-bpsk`, `settle-qam16-agc`: dokumentierte
  Grenzen der Stoerungsfestigkeit bzw. der Einschwing-Erkennung (siehe
  Abschnitt 20-22 und docs/DEMODULATION.md, 3.3).

In Debug- und Sanitizer-Builds laufen die Quotenfaelle ueber 4 statt 32
Realisierungen (`kQuotaTrials`), damit der ASan-Job im Zeitlimit bleibt; dort
geht es um Speicherfehler, nicht um Statistik.

## Warum eine zweite Suite?

Die Hauptsuite prueft je Fall **einen** Puls in einem sonst leeren Puffer
mit 2000 Samples Stille auf jeder Seite, 20 dB SNR und einem festen Seed.
Das ist der einfachste denkbare Fall. Die Praxis liefert etwas anderes:

- Pulse sind **kurz** (einige hundert Samples statt einiger tausend),
- Pulse treten als **Ketten** auf (Radar-Burst, PRF),
- mehrere Pulse liegen **zeitgleich in Nachbarbaendern**,
- Pegel unterscheiden sich um **10-30 dB**,
- Rolloff/Oversampling weichen von der Kalibrierung ab,
- die Frequenzlage liegt am **Bandrand** (DC, Nyquist).

Durch diese Achsen entstehen Fehler, die ein einzelnes Szenario nicht
zeigen kann. Genau solche Fehler wurden beim Bau der Matrix gefunden:

1. **Kurze Pulse landeten als OFDM** (250-Sample-QPSK -> `OFDM`, 600-Sample-
   QAM16 -> `OFDM`). Ursache: CV/PAPR der Stufe 1 wurden auf dem *Crop*
   gemessen, und der Crop ist um die Segmentierungspolsterung
   (`segMargin`, Blockraster) breiter als der Puls. Bei kurzen Pulsen ist
   diese Stille-Polsterung ein grosser Anteil des Crops; CV und PAPR
   wachsen dann mit der **Polsterbreite** statt mit der Modulation. Ein
   OFDM-Fehlalarm war die Folge. Behoben durch die `*Core`-Merkmale
   (Messung auf dem Puls-Support, siehe unten).
2. **`bandwidthNorm > 1`** bei 2 dB SNR (gemessen 1.17): physikalisch
   unmoeglich (Bandbreite kann die Abtastrate nicht ueberschreiten). Die
   Low-SNR-Bruecke verschmilzt dort alle Bandlaeufe. Behoben durch Klemmung.
3. **QAM16/64 mit 600 Samples -> OFDM**, aber **QAM16/12800 -> OFDM**: der
   OFDM-Fallback hatte keinen CV-Gate, nur PAPR + Spektralglaette. QAM mit
   Mehrpegel-Amplitude erreicht PAPR bis ~7.5 dB bei sehr glattem Spektrum.
   Behoben durch zusaetzlichen CV-Gate im Fallback.

Jeder dieser Punkte hat in der Matrix eine eigene Familie, die einen
Rueckfall sofort sichtbar macht.

## Aufbau der Matrix

Jede **Familie** ist eine Szenariogruppe mit gemeinsamer physikalischer
Fragestellung, einer Mindestquote und einer Begruendung im Code. Ein
**Fall** ist eine konkrete Eingabe mit erwarteter Labelmenge.

Bewertet wird:

- **Labelmenge** (sortiert, z. B. `QPSK/Unmodulated`) statt Einzellabel -
  damit faellt auch ein verschluckter oder zusaetzlicher Puls auf;
- **Pulszahl** (exakt, ueber die Labelmenge),
- **Lage** (samplegenauer Beginn, Sub-Bin-Mittenfrequenz) mit Toleranzen,
- **Strukturvertrag** (`fc` in `[0,1)`, `0 < bw <= 1`, `0 <= conf <= 1`,
  Fenster im Puffer, zeitlich sortiert). In den Szenarien mit einem Emitter
  je Zeitfenster (Familie 12) zusaetzlich Ueberlappungsfreiheit; in den
  Stoerungs-Szenarien (Familie 22) ist zeitliche Ueberlappung zulaessig,
  solange die Frequenzbaender getrennt sind (Begruendung dort),
- **Fehlalarme** (Rauschen, Stille, DC, NaN/Inf muessen 0 Pulse liefern).

Ausgabe: Familientabelle mit Quote/Ziel, **Konfusionsmatrix** (welche
Klasse wird mit welcher verwechselt), Verteilung des Frequenzfehlers und
die konkreten Fehlschlaege der verfehlten Familien.

## Familien im Einzelnen

Zahlen = gemessener Ist-Stand mit dem Stand dieses Commits (deterministisch
reproduzierbar). Ziel = erzwungene Mindestquote.

| # | Familie | Faelle | Ist | Ziel | Fragestellung |
|---|---|---|---|---|---|
| 1 | `einzelpuls` | 36 | 100 % | 97 % | Anker: 9 Standardklassen, SNR 20/15 dB, 2 Seeds |
| 1b | `radarcodes` | 30 | 70 % | 60 % | Frank8/P1/Barker13 ueber SNR 20/15 dB und 5 Seeds |
| 2 | `pulslaenge` | 32 | 100 % | 90 % | 8 Klassen x 600/1200/3200/8000 Samples |
| 3 | `kurzpuls` | 12 | 92 % | 80 % | 250-450 Samples, PSK/QAM nie OFDM |
| 4 | `pulskette` | 6 | 100 % | 80 % | 5 Pulse, PRI 700/1500/3000 |
| 5 | `pulsabstand` | 14 | 100 % | 85 % | 2 Pulse, Zwischenraum 0..3000 Samples |
| 5b | `pulsabstand-kurz` | 15 | 87 % | 70 % | dito, kurzer Puls (100 Symbole) |
| 6 | `frequenzdichte` | 5 | 100 % | 90 % | zeitgleich QPSK+CW, Abstand 0.06..0.30 |
| 7 | `pegel` | 5 | 100 % | 80 % | schwacher QPSK (-6..-24 dB) neben starkem CW |
| 8 | `oversampling` | 40 | 100 % | 95 % | sps 4/6/8/12/16, Rolloff 0.20..0.30 |
| 8b | `rolloff-grenze` | 20 | 85 % | 55 % | Rolloff 0.10/0.35 (ausserhalb der Kalibrierung) |
| 9 | `lokalisierung` | 24 | 96 % | 90 % | fc-Fehler <= 0.005, Zeitlage <= 96 Samples |
| 10 | `spektralrand` | 10 | 100 % | 90 % | fc 0/0.001/0.49/-0.49, zyklisches Band |
| 11 | `low-snr` | 12 | 100 % | 75 % | 2-4 dB: Label + Strukturvertrag |
| 12 | `invarianten` | 1 | 100 % | 100 % | Sortierung, Ueberlappung, Wertebereiche |
| 13 | `fehlalarm` | 11 | 100 % | 100 % | Rauschen/Stille/DC/NaN -> 0 Pulse |
| 14 | `konfiguration` | 4 | 100 % | 100 % | threads/float/upsample/channelize aequivalent |
| 15 | `pufferrand` | 3 | 100 % | 100 % | Puls ab Sample 0 / bis Pufferende / Referenz |
| 16 | `fading` | 18 | 67 % | 55 % | Huellkurven-Fading depth 0.5/0.7/0.9 (Grenzfall) |
| 17 | `dc-offset` | 4 | 100 % | 100 % | DC 0.1/0.3 (zwei Pulse) und 0.5/1.0 (Puls ueberdeckt) |
| 18 | `chirp-stoerung` | 92 | 100 % | 85 % | Chirp mit Spruengen/Notches/Aussetzern/Einbruechen/Phasenrauschen: genau ein `Chirp` |
| 19 | `chirp-abgrenzung` | 24 | 100 % | 95 % | FSK2/QPSK/CW/OFDM mit denselben Stoerungen: nie `Chirp` |
| 20 | `stoerung-klassen` | 324 | 95 % | 90 % | 10 Standardklassen x 9 Hardware-/Kanalstoerungen, SNR 20/15 dB |
| 21 | `stoerung-codes` | 48 | 63 % | 55 % | Frank8/P1/Barker13 x 4 Stoerungen (Grenzfall, Codes sind splatterempfindlich) |
| 22 | `stoerung-invarianten` | 24 | 100 % | 100 % | Fuzz: 3 Pulse x 2-4 Stoerungen, Invarianten + Determinismus + Pfadaequivalenz |
| 23 | `empfaenger-korrektur` | 24 | 92 % | 90 % | Drift/IQ/Echo: Wirkung *und* Ruhe der Korrekturflags |
| 24 | `burst-fusion` | 20 | 100 % | 90 % | Mehrpuls: Ausreisser ueberstimmen, Emitter trennen, Grenze |

Summe: **858 Faelle**, **807 Treffer** (Ist-Stand), 27 Familien.

### 1 `einzelpuls` - der Anker

Ein Puls, 2000 Samples Stille beidseitig, SNR 20 und 15 dB, zwei Seeds je
Klasse. Diese Familie ist absichtlich streng (97 %): sie beschreibt keinen
Grenzfall, sondern die Zusage "wenn ein Puls allein und sauber im Puffer
liegt, wird er richtig benannt". Faellt sie, ist die Kalibrierung selbst
defekt.

Die Radar-Codes und die unteren SNR-Bereiche sind **nicht** Teil dieser
Familie - dort liegen echte Grenzen, die eine eigene Familie (1b, 11)
dokumentiert.

### 1b `radarcodes` - Frank, P1, Barker13 ueber Seeds und SNR

Polyphase-Codes und Barker-Folgen werden ueber die *Struktur* der
Momentanfrequenz (Treppe) bzw. der Phasenfolge erkannt. Diese Struktur ist
im Merkmalsraum schmalbandig:

- 20 dB: 13/15 Faelle richtig (Barker13: 3/5, Frank8 und P1 je 5/5),
- 15 dB: 8/15 Faelle richtig (Frank8 2/5, P1 4/5, Barker13 2/5).

Die typischen Verwechslungen sind `FrankCode -> Chirp` (die Treppe wird als
linearer Sweep gelesen), `BarkerCode -> BPSK` (die Folge ist bei wenigen
Wiederholungen nicht von Zufalls-BPSK zu trennen) und `PCode -> FSK2`.

Das ist eine **dokumentierte Grenze**: die Code-Erkennung ist ab ~15 dB
nicht mehr seed-stabil. Die Familie friert den erreichten Stand ein
(60 %), damit eine Verbesserung sichtbar wird und keine Verschlechterung
unbemerkt bleibt.

### 2 `pulslaenge` - Laengenabhaengigkeit

Acht Klassen bei 600/1200/3200/8000 Samples, je 20 dB. Diese Familie ist
der **Regressionstest fuer den Kurzpuls-/OFDM-Fehler**: mit dem alten
Merkmalsbezug (Crop inkl. Polsterung) fielen 600-Sample-QAM16 und
600-Sample-QAM64 auf `OFDM`, und 600/1200-Sample-OFDM fiel auf
`Unknown`/`QAM64`.

### 3 `kurzpuls` - 250 bis 450 Samples

Unterhalb von ~50 Symbolen ist die **QAM-Ordnung** physikalisch nicht mehr
sicher entscheidbar: das Levelgitter braucht Symbole, um sich zu zeigen.
Deshalb gilt hier:

- Detektion: genau **ein** Puls, richtige Frequenzlage,
- Klasse: BPSK/QPSK/FSK2 exakt, QAM16 darf in eine QAM-Nachbarklasse
  fallen (Ordnung unbestimmt),
- **niemals** `OFDM` fuer einen PSK/QAM-Puls (das war der reale Fehler).

### 4 `pulskette` - Radar-Burst

Fuenf Pulse gleicher Klasse und Frequenz mit festem Pulsintervall
(PRI 700/1500/3000). Geprueft wird die **exakte Pulszahl** - also dass
weder ein Puls verschluckt noch ein Puls erfunden wird - und die Klassen.
Mit dem alten Crop-basierten PAPR fiel der erste Puls einer Kette
reproduzierbar auf `OFDM`/`FrankCode`, waehrend die spaeteren Pulse richtig
waren: der Crop des ersten Pulses enthielt andere Anteile Stille. Genau
solche Positionsabhaengigkeiten deckt diese Familie auf.

### 5 / 5b `pulsabstand` - zwei Pulse, variabler Zwischenraum

QPSK und CW in getrennten Baendern, Zwischenraum von 0 bis 3000 Samples.

- Mit 200 Symbolen (1600 Samples) ist das Ergebnis in allen Abstaenden
  stabil: zwei Pulse, beide richtig.
- Mit 100 Symbolen (800 Samples) kippt der kurze Puls in etwa jedem
  sechsten Fall auf `QAM64`/`QAM16`/`FSK2`, obwohl Detektion und Lage
  stimmen. Ursache: spektraler Splatter des Nachbarn im Slice bei kleiner
  Symbolzahl. Dokumentierte Grenze, eigene Familie mit 70 % Ziel.

Direkt aneinanderliegende Pulse in **einem** Band werden bewusst zu einem
Puls verschmolzen (`cropFadeMergeDb`, dokumentierte Grenze in
`METHODOLOGY.md`); in getrennten Baendern bleibt die Trennung erhalten -
das prueft diese Familie.

### 6 `frequenzdichte` - zeitgleiche Pulse

Zwei Pulse im selben Zeitfenster. Ab ~0.10 Mittenabstand werden beide
Baender getrennt und beide Mittenfrequenzen auf 0.01 genau gefunden. Bei
0.06 ueberlappen die belegten Baender (QPSK mit Rolloff 0.25 belegt rund
±0.075); dort ist "ein Puls" die physikalisch richtige Antwort und wird
als solche geprueft.

### 7 `pegel` - Pegelunterschiede

Der schwache QPSK-Puls ist 0 bis 24 dB schwaecher als der starke CW-Puls.
Beide muessen erkannt und richtig benannt werden. Bei mehr als ~28 dB
Pegelunterschied verschwindet der schwache Puls im Rauschboden des
Nachbarbandes - das ist die dokumentierte Grenze der Bandtrennung.

### 8 / 8b `oversampling`, `rolloff-grenze`

Die Symboltakt-Suche und das Empfangs-RRC sind auf Rolloff ~0.22
kalibriert.

- Rolloff 0.20-0.30 (Familie 8): Klasse **und** Symboltakt stimmen
  (|sps_est - sps| <= 0.15) fuer sps 4/6/8/12/16.
- Rolloff 0.10 oder 0.35 (Familie 8b): die Klasse bleibt ueberwiegend
  richtig, aber QPSK kippt bei 0.35 auf `QAM16` und der Symboltakt ist
  unbrauchbar (das fest eingestellte Empfangsfilter passt nicht mehr). Der
  Symboltakt wird hier deshalb **nicht** geprueft.

### 9 `lokalisierung` - Zeit und Frequenz

Sechs Klassen an vier Frequenzlagen (-0.30, 0, 0.22, 0.45). Geprueft
werden `|fcRef - fc| <= 0.005`, `|t0 - t_wahr| <= 96 Samples` und
`fc` in `[0,1)`. Gemessene Verteilung des Frequenzfehlers:
Median 0.0013, p90 0.0038, Max 0.0065 (der Max-Fall ist der
fehlgeschlagene Fall der Familie).

Der Fehler ist bei Chirps systematisch richtungsabhaengig (Auf-Chirp
+0.002, Ab-Chirp -0.002 bei Hub 0.30): der Schwerpunkt des PSD wird von
den Fresnel-Raendern des Chirp-Spektrums leicht verschoben. Bei starkem
Rauschen (<= 2 dB) wird die Lage ungenau, weil die Low-SNR-Bruecke das
Band verbreitert (siehe Familie 11).

### 10 `spektralrand` - DC und Nyquist

`fc = 0`, `0.001`, `0.49`, `-0.49`, `0.5` fuer CW und QPSK. Das Spektrum
ist zyklisch; ein Band an der Naht darf nicht abgeschnitten werden, und
`fcRef` muss zyklisch korrekt zurueckkommen (0.99 ist 0.01, nicht 0.99
daneben). Geprueft wird der **zyklische** Abstand.

### 11 `low-snr` - 2 bis 4 dB

Die dokumentierte untere Grenze liegt bei ~2 dB. Auf Label-Ebene haelt sie
(CW/Chirp 2 dB, QPSK/QAM16 4 dB, je 3 Seeds). Die **Verortung** wird dort
ungenau; deshalb prueft diese Familie das Label und den
**Strukturvertrag**:

- `fcRef` in `[0,1)`,
- `0 < bandwidthNorm <= 1` (die Klemmung verhindert die frueher
  beobachteten 1.17),
- `numSamplesFine > 0`, `snrDb` endlich.

Die Positionstoleranz wird hier bewusst nicht geprueft - sie waere eine
Luege.

### 12 `invarianten` - Struktur der Ausgabe

Mindestquote 100 %: die geprueften Invarianten selbst (Sortierung, keine
Ueberlappung, Wertebereiche, Lage im Puffer) gelten ausnahmslos.

Die Quote stand vorher auf 87,5 %, weil ein **Segmenter-Defekt** in diese
Familie fiel: in 1 von 8 Rauschzuegen meldete die Banddetektion innerhalb
eines FSK2-Pulses eine zweite, sehr schmale Detektion (Szene 3, Realisierung 6:
`Unmodulated`, `t=[9184,+1540)`, `bw=0.0098`, `fc=0.0175`, 11,0 dB neben einem
`FSK2` bei `fc=0.883`, `bw=0.2705`, 20,5 dB). Das ist ein doppelt gemeldeter
Puls, kein Testartefakt - und er verletzt den Vertrag "keine Ueberlappung".

Behoben durch die **Splitter-Unterdrueckung** in der Zwillingspruefung
(`suppressCoTemporalTwins`, Grenzen `cfg.twinSliverFrac` und
`cfg.twinSliverSnrDb`): ein zeitgleicher Puls, der hoechstens 25 % der
Bandbreite eines starken Pulses belegt **und** mindestens 6 dB schwacher ist,
ist Umschalt-Splatter des starken Senders (bei FSK das Spektrum des
Tonsprungs) und kein eigener Sender. Die Konfidenzdifferenz taugt dafuer
nicht: der Splitter kam auf 0,60 und der echte Puls auf 0,80, der Abstand lag
mit 0,20 unter der bisherigen Schwelle `twinConfGap` (0,30).

Der Preis ist dokumentiert und bewusst: ein **echter** schmaler Sender
innerhalb des Bandes eines gleichzeitig sendenden, mindestens 6 dB staerkeren
Breitbandpulses wird ebenfalls verworfen. Die Alternative waere eine
Doppelmeldung in jedem zweiten FSK-Burst - im Betrieb ist eine fehlende
Meldung nachtraeglich erklaerbar, eine erfundene nicht.

Abgesichert ist der Fall an zwei Stellen:

- diese Familie (8 Realisierungen, Szene 3),
- die Hauptsuite, Abschnitt 27 Fall `twin-splitter`: dieselbe Szene ueber alle
  acht Rauschrealisierungen, geprueft wird der Strukturvertrag (kein
  zeitgleicher Splitter neben einem starken Puls). Auf dem Referenzstrom
  allein waere der Fehler unsichtbar geblieben - nur Realisierung 6 erzeugte
  ihn.


Zwoelf zufaellige Mehrpuls-Szenen (4 Pulse, wechselnde Klassen und
Frequenzlagen). Fuer jeden gefundenen Puls gilt:

- zeitlich sortiert,
- keine Ueberlappung der feinen Fenster,
- `startSampleFine + numSamplesFine <= n`,
- `fcRef` in `[0,1)`, `0 < bw <= 1`, `conf` in `[0,1]`.

Verletzungen sind immer Programmfehler (keine Grenzfallfrage) und werden
mit 100 % erzwungen.

### 13 `fehlalarm` - keine Pulse auf wertlosen Puffern

Sechs Rauschlaengen (4k-16k Samples), digitale Stille, DC-Konstante,
NaN/Inf-Puffer und Rauschen mit NaN-Sprenkeln muessen **exakt 0** Pulse
liefern. Ein Klassifikator, der Pulse erfindet, erzeugt im Betrieb Arbeit,
die niemand abarbeiten kann.

### 14 `konfiguration` - Aequivalenz der Pfade

Dieselbe Eingabe muss unabhaengig von der Konfiguration dieselben
Ergebnisse liefern:

- `threads = 1` gegen `threads = 4` (Parallelisierung der Kanaele),
- `classify` (double) gegen `classifyF` (float),
- kanalisierte Pipeline gegen `channelize = false` (Legacy-Pfad),
- `upsample = 0` (automatisch) gegen `upsample = 1` (aus) bei einem
  kurzen Puls.

Ohne diese Zusage sind Messungen, Benchmarks und Fehlerberichte nicht
vergleichbar.

### 15 `pufferrand` - Puls am Blockrand

Wer einen IQ-Strom blockweise verarbeitet, hat Pulse, die am Blockanfang
oder -ende abgeschnitten sind. Ein Puls, der (teilweise) im Puffer liegt,
muss erkannt und benannt werden; die fehlende Haelfte ist eine Eigenschaft
des Blocks, nicht des Signals. Getestet: Puls ab Sample 0, Puls bis zum
Pufferende, Puls in der Mitte als Referenz - in allen drei Faellen ein
`QPSK`-Puls mit korrekter Lage.

### 16 `fading` - Amplitudenschwankung (dokumentierte Grenze)

Ein Puls mit schwankender Huellkurve bleibt durch den Fade-Merge *ein*
Puls (Hauptsuite, Abschnitt 13). Die **Klassifikation** ist jedoch
empfindlich: eine langsame, tiefe Amplitudenmodulation erzeugt dieselbe
Huellkurven-Statistik wie ein flaechiges Signal (CV ~0.5, PAPR ~8 dB).
Gemessen (20 dB, drei Huellkurven-Muster, Tiefe 0.5/0.7/0.9, QPSK und
QAM16):

- QPSK: 8/9 richtig (nur das langsame Sinus-Fading bei Tiefe 0.7 kippt auf
  `OFDM`),
- QAM16: 4/9 richtig (das Sinus-Muster kippt bei allen Tiefen, das
  Gauss-Muster bei 0.7/0.9 auf `OFDM`).

Das ist eine physikalische Mehrdeutigkeit der Huellkurve; aufzuloesen waere
sie nur ueber die Konstellation (ein Fading-sicherer Konstellationsentscheid
ist nicht Teil dieses Stands). Die Familie haelt den erreichten Stand
(67 %) fest: eine Verbesserung wird sichtbar, eine Verschlechterung faellt
auf.

### 17 `dc-offset` - Gleichspannungsanteil

Ein DC-Offset ist im Basisband ein unmodulierter Traeger bei `f = 0` und
damit selbst ein Pulse (Klasse `Unmodulated`). Getestet:

- DC 0.1/0.3 (relativ zur Signalamplitude): zwei Pulse, `QPSK` + `Unmodulated`,
- DC 0.5/1.0: der DC-Anteil dominiert den Rauschboden und den Puls, es
  werden 0 Pulse gemeldet (dokumentierte Grenze).

In der Praxis sollte ein DC-Blocker vor der Klassifikation stehen; die
Familie dokumentiert, was ohne ihn passiert.

### 18 `chirp-stoerung` - Chirp mit gestoerter Momentanfrequenz

Der Praxisfall, an dem die Klassifikation vorher scheiterte: ein Chirp, dessen
Momentanfrequenz stark verrauscht ist und Einbrueche hat. Fuenf Stoerarten,
je ueber zwei Bandbreiten (0.10/0.25), drei SNR (20/10/6 dB) und drei Seeds,
dazu zwei Faelle mit 0.40 breitem Sweep bei 10 dB:

| Stoerung | Erzeugung | Wirkung auf `f_inst` |
|---|---|---|
| Spruenge | `addPhaseSlips` (4x, Phase springt 1.1-1.9*pi und bleibt versetzt) | Ein-Sample-Ausreisser von etwa +-1 Zyklus/Sample (Unwrap-Grenze) |
| Notches | `applyNotches` (3x 120 Samples, -20 dB) | Phase ist dort Zufall, kurze Ausreisserbloecke |
| Aussetzer | `addHoles` (1x 150 Samples, exakt null) | Huellkurve faellt auf den Rauschboden (Dropout/Blanking) |
| Einbrueche | `addFreqDips` (2x 60 Samples, -0.35 cycles/sample) | Phase laeuft rueckwaerts; im Spektrum entsteht ein kurzer Nebenanteil |
| Phasenrauschen | `addPhaseNoise` (Random Walk, 0.35 rad/Sample) | `f_inst` rauscht ueber den ganzen Puls |

Erwartet wird **genau ein Puls** mit Label `Chirp` (Ist-Stand 100 %; Ziel
85 %). Frueher ergaben dieselben Signale drei Fragmente
(`QAM256/Unknown/Chirp`, `FrankCode/QAM256`), zwei Pulse
(`Chirp/Unknown`) oder einen falschen Einzelpuls (`QAM64`).

Wichtig fuer die Reproduzierbarkeit: die Stoerfenster werden auf einem
gejitterten Raster mit Mindestabstand `width` platziert (`spreadStarts`).
Mit rein zufaelligen Positionen ueberlappen zwei Notches und aus "3x 120
Samples" wird eine 240-Sample-Ausloeschung - ein anderer Fall, der die
Aussetzer-Bruecke (256 Samples) an eine andere Grenze bringt.

### 19 `chirp-abgrenzung` - Stoerungen machen keinen Chirp aus anderen Klassen

Die Gegenrichtung zur Haertung: FSK2, QPSK, CW und OFDM mit Notches und
Einbruechen (20/10 dB, drei Seeds) duerfen **nie** das Label `Chirp`
tragen. Getestet wird nur die Abwesenheit von `Chirp` - welches Label sie
stattdessen bekommen, ist hier nicht Gegenstand (das pruefen die Familien
1, 2 und 11). Ist-Stand 100 %, Ziel 95 %. Diese Familie ist die Bremse gegen
eine zu weiche Chirp-Schwelle: FSK2 hat einen Inlieranteil von 1.00 und
laesst sich nur ueber das R^2 (gemessen 0.01-0.04) von einem Chirp trennen.

### 20-22 Starke Stoerungen - Hardware und Kanal

Rauschen ist der harmloseste Stoerfall: es ist weiss, mittelwertfrei und
verletzt keine Struktur. Die Fehler in echten Aufnahmen kommen von
**nichtlinearen** und **korrelierten** Stoerungen. Genau dafuer gibt es in
`tests/SignalGenerator.hpp` neun Generatoren:

| Generator | Physikalische Ursache | Parameter im Test |
|---|---|---|
| `clipPulse(sig, crest)` | ADC-Aussteuerung, LNA-Saettigung, AGC am Anschlag | Crest 2 (=6 dB), 1 (=0 dB) |
| `compressPulse(sig, drive)` | AM/AM-Kompression der Endstufe (Rapp-Modell) | drive 2 |
| `addImpulses(rng, sig, n, amp)` | Zuendanlage, ESD, Schaltfunken | 4 x +10 dB, 8 x +6 dB, Breite 4 Samples |
| `addToneInterferer(sig, fc, relDb)` | Nachbarkanal, Lokaloszillator-Leck | Offset 0.02/0.04/0.15, -6/0 dB |
| `applyIqImbalance(sig, dB, rad)` | Frontend ohne IQ-Abgleich | 2 dB / 20 Grad |
| `quantizePulse(sig, bits)` | grober ADC, digitaler Kanal | 2 und 3 Bit |
| `addMultipath(sig, delay, relDb)` | Bodenreflexion, Gebaeude | 1 Symbol, -6 dB |
| `applyFreqDrift(sig, hub)` | Oszillatoreinschwingen, Doppler-Rate | 0.0005..0.004 ueber den Puls |
| `addPhaseSlips`/`applyNotches`/`addHoles`/`addFreqDips`/`addPhaseNoise` | ADC-Dropout, Kerbfilter, Blanking | siehe Familien 18/19 |

Alle Generatoren sind deterministisch (feste Seeds) und **normieren die
Leistung nach der Stoerung** (`normalizePower`). Das ist wichtig: ohne
Normierung vergleicht man nicht "derselbe Puls mit Stoerung", sondern
"derselbe Puls mit anderem Pegel" - und Pegel allein aendert die
Klassifikation (Familie 7).

Warum jede dieser Stoerungen die Klassifikation ueberhaupt treffen kann:

- **Clipping** verbreitert das Spektrum schlagartig (Harmonische,
  Intermodulation). Die belegte Bandbreite waechst, die Huellkurve wird
  flach (CV sinkt), der PAPR sinkt - das sieht aus wie eine andere
  Modulationsordnung.
- **Kompression** staucht die aeusseren Konstellationspunkte zusammen.
  QAM64 wird dadurch von QAM256 nicht mehr unterscheidbar (gemessen, siehe
  Grenzen unten).
- **Impulse** sind weder bandbegrenzt noch stationaer. Sie verfaelschen
  gleichzeitig Huellkurve (CV/PAPR -> OFDM-Entscheidung), Spektrum
  (Bandbreite, SNR) und Momentanfrequenz (Chirp-Entscheidung). Deshalb
  sitzt die Gegenmassnahme (Impuls-Begrenzer, siehe
  [`METHODOLOGY.md`](METHODOLOGY.md)) **vor** der Banddetektion.
- **Ton-Stoerer** sind ein *zweiter Emitter*: sie muessen als eigener Puls
  erscheinen, duerfen aber den Nutzpuls nicht verdraengen.
- **IQ-Imbalance** erzeugt ein Spiegelsignal bei `-f`; bei BPSK/QPSK ist
  das eine Verzerrung der Konstellation, bei CW ein zweiter Linienanteil.
- **Mehrweg** erzeugt Intersymbolinterferenz; die Huellkurve bekommt eine
  zweite Stufe, die Symboltakt-Suche sieht ein Echo.
- **Frequenzdrift** ist ein frequenzmodulierter Traeger: der Spektralschwer-
  punkt wandert, und die PSK-Entscheidung (Phasenfaltung) bricht ein.

Messung je Stoerart (9 Standardklassen, 2 Seeds, 20 dB, Ziel: genau ein
Puls mit richtigem Label; `despike` an/aus im Vergleich):

| Stoerart | ohne Begrenzer | mit Begrenzer |
|---|---|---|
| Clip 2 (6 dB Crest) | 18/18 | 18/18 |
| Clip 1 (0 dB Crest) | 13/18 | 13/18 |
| Kompression | 16/18 | 16/18 |
| Impulse 4 x +10 dB | 1/18 | **18/18** |
| Impulse 8 x +6 dB | 5/18 | **18/18** |
| 3-Bit-Quantisierung | 18/18 | 18/18 |
| IQ-Imbalance | 14/18 | 14/18 |
| Summe (ohne Ton/Drift/Multipath) | 133/216 = 62 % | **162/216 = 75 %** |

Die Ton- und Driftzeilen fehlen in dieser Summe bewusst: ein Ton neben dem
Puls **soll** zwei Pulse liefern (geprueft in Familie 20 ueber die
Labelmenge), und ein linearer Frequenzhub ist bei PSK eine dokumentierte
Grenze (siehe [`MODULATIONEN.md`](MODULATIONEN.md)).

#### 20 `stoerung-klassen` - eine Stoerung, alle Klassen

10 Standardklassen (BPSK, QPSK, QAM16/64/256, FSK2, CW, OFDM, Chirp,
Unmodulated) x 9 Stoerungen x SNR 20/15 dB x 2 Seeds = 324 Faelle. Erwartet
wird **genau ein Puls mit dem Label der ungestoerten Klasse**. Ist-Stand
95 %, Ziel 90 %. Die Fehlschlaege sind konzentriert (siehe
Konfusionsmatrix in der Ausgabe der Matrix): QAM64 unter Clip/Kompression
(QAM64 -> QAM256), Frank8/P1 unter Ton und Clipping (Splatter der
Code-Folge), Barker13 unter harten Stoerungen (Barker-Erkennung braucht
eine saubere Konstellation).

#### 21 `stoerung-codes` - Code-Klassen als Grenzfall

Frank8, P1 und Barker13 unter vier Stoerungen (Clip 2, Impulse, IQ-Imbalance,
3-Bit), SNR 20/15 dB, 2 Seeds = 48 Faelle. Ist-Stand 63 %, Ziel 55 %.
Warum so niedrig: die Feinunterscheidung der Radar-Codes laeuft ueber eine
Kreuzkorrelation mit der Codelage. Splatter (Clipping) und Impulse
zerstoeren die Nebenkeulenstruktur, und Frank8 (8 x 8 Chips) hat nur 64
Chips - ein einzelner zerstoerter Chip ist 1.5 % der Folie. Die Familie
dokumentiert diese Grenze, sie ist **kein** Regressionsgate fuer die
Feinklasse: wichtig ist, dass PHASE und Lage stimmen, was die Familie
mitprueft.

#### 22 `stoerung-invarianten` - Fuzz

24 Szenen mit je 3 Pulsen zufaelliger Klasse, je 2-4 zufaelligen Stoerungen
und einem Stille-Anhang (Puffer > 32k, damit die Parallelverarbeitung
greift). Geprueft wird, was **immer** halten muss:

1. Wertebereiche (`fc` in `[0,1)`, `0 < bw <= 1`, `0 <= conf <= 1`) und
   alle Statistiken endlich,
2. Zeitfenster vollstaendig im Puffer, feine Lage nicht leer,
3. Sortierung nach feiner Zeitlage,
4. **kein Zwilling**: zwei Ergebnisse mit (nahezu) identischer Zeitlage und
   ueberlappender Frequenzlage duerfen sich nicht um mehr als 0.30 in der
   Konfidenz unterscheiden - solche Paare entfernt `twinSuppress`
   (siehe [`METHODOLOGY.md`](METHODOLOGY.md)),
5. **kein Puls im Stille-Anhang** (Phantompuls),
6. Determinismus (threads 1 vs 4) und Pfadaequivalenz
   (kanalisiert vs legacy, float vs double).

Bewusst **nicht** geprueft wird "zeitlich ueberlappungsfrei": mehrere
Emitter duerfen denselben Zeitausschnitt in verschiedenen Frequenzbaendern
belegen ([`REQUIREMENTS.md`](REQUIREMENTS.md), Punkt 2), und ein stark
geclippter Puls erzeugt regelmaessig Spektralprodukte in Nachbarbaendern.
Ein Ueberlappungsverbot waere keine Invariante des Verfahrens, sondern
eine Annahme ueber den Testaufbau.

Ist-Stand 100 %, Ziel 100 %. Diese Familie hat zwei echte Fehler gefunden:

- **Zwillinge**: ein P1-Code mit Ton + Clipping + 2-Bit + Impulsen lieferte
  `Unknown conf=0.10 fc=0.7815` **und** `PCode conf=0.72 fc=0.7474` - zwei
  Ergebnisse fuer denselben (Zeit, Frequenz)-Bereich. Behoben durch
  `suppressCoTemporalTwins`.
- **Sortiervertrag im Legacy-Pfad**: `classify()` mit `channelize=false`
  lieferte die Pulse in Andock-Reihenfolge statt sortiert. Behoben durch
  dieselbe `stable_sort` wie im kanalisierten Pfad.

### 23 `empfaenger-korrektur` - Wirkung und Ruhe der Empfaengerstufen

Ziel 90 %, Ist 91.7 % (22/24). 24 Faelle: 6 Klassen (BPSK, QPSK, QAM16, QAM64,
QAM256, FSK2) x {Drift, IQ-Imbalance, Ruhe} plus 6 Echo-Faelle (P1/P2 x 3
Seeds).

Zwei Dinge werden **getrennt** geprueft, weil sie verschiedene Fehler waeren:

* **Wirkung** - bei der jeweiligen Stoerung muss das richtige Label
  herauskommen (Traegerdrift Hub 0.002, IQ-Imbalance 2 dB/20 Grad,
  Echo -6 dB bei 20 Samples mit `echoEqualize = true`).
* **Ruhe** - auf einem sauberen Puls darf *keine* Korrektur gesetzt sein und
  `confidenceRaw` muss gleich `confidence` sein. Ein Flag, das "klebt", macht
  die Angabe wertlos, und eine unnoetig angewandte Korrektur beschaedigt das
  Signal.

Die zwei Fehlschlaege sind bekannte, in
[`MODULATIONEN.md`](MODULATIONEN.md) dokumentierte Grenzen:

* `drift-QAM64` kippt unter Hub 0.002 auf QAM256 (der Autofokus wirkt auf
  amplitudenmodulierte Signale nur teilweise).
* `echo-P1-s3` liefert zwei Pulse (`Chirp/PCode`) - das Echo wird nicht in
  jedem Seed korrigiert.

Diese Familie hat einen echten Fehler gefunden: die Echo-Entzerrung griff ohne
die beiden physikalischen Tore auch auf *sauberen* Signalen und beschaedigte
sie (`barker-7` -> QPSK, `sps4-FSK2` -> QPSK, `barker-11` verlor die
Code-Erkennung). Die Tore (`echoMaxRho`, `echoCoherenceGap`) sind in
[`METHODOLOGY.md`](METHODOLOGY.md) hergeleitet.

### 24 `burst-fusion` - Mehrpuls-Auswertung

Ziel 90 %, Ist 100 % (20/20). 20 Faelle in vier Gruppen:

| Gruppe | Faelle | Prueft |
|---|---|---|
| Ausreisser | 12 | 3 QAM-Ordnungen x 4 Stoerarten (Clip 0 dB, Kompression, Drift, 2-Bit): der gestoerte Puls wird von der Mehrheit ueberstimmt, das Fusionsergebnis ist die Gruppenklasse, und der widersprechende Puls ist `ambiguous` |
| Einigkeit | 3 | QPSK/QAM16/QAM64-Burst: `burstConfidence` = 1.0, `burstModulation == modulation`, kein Puls `ambiguous` |
| Trennung | 4 | zwei QPSK-Emitter in getrennten Baendern bleiben **zwei** Gruppen (die Fusion darf Frequenzdiversitaet nicht in falsche Einstimmigkeit umdeuten) |
| Grenze | 1 | systematische Verwechslung: ein stark geclippter Chirp-Burst; geprueft wird, dass die Fusion nicht *schaedigt* (`burstConfidence >= confidence`) |

Der Nutzen ist separat gemessen (215 Bursts aus 3 Pulsen, mittlerer Puls
gestoert, 12 Klassen x 6 Stoerarten x 3 Seeds):

| | Treffer |
|---|---|
| saubere Nachbarn (Einzelpuls) | 406/430 = 94.4 % |
| gestoerter Puls (Einzelpuls) | 172/215 = 80.0 % |
| Fusionsergebnis der Gruppe | 187/202 = 92.6 % |

## Hauptsuite 28/29 - Modulationsparameter und Demodulation (lineare Arten, FSK, Codes)

Die Parameter- und Demodulations-API (`analyzeParameters`/`analyzeAll`,
`demodulate`) wird in der **Hauptsuite** geprueft, nicht in der
Qualitaetsmatrix: dort geht es um Bitrichtigkeit je Fall, nicht um Quoten.
Verfahren und Konventionen stehen in [`DEMODULATION.md`](DEMODULATION.md);
geprueft werden zwei Szenarien mit 35 Einzelfaellen:

- **Fall 28 (lineare Arten)** - 16 Faelle ueber BPSK, QPSK, QAM16/64/256:
  Ordnung, Symboltakt, Traeger, Symbolzahl sowie Symbole und Bits gegen die
  **gesendete** Folge (unabhaengige Gray-Referenz im Test, nicht die
  Tabelle des Demodulators). Robustheitsvarianten je Fall: Pegel 1e-3 und
  1e3, konstante Phase 2.1 rad, zusaetzliche Mischung 3e-4 (Resttraeger),
  Oversampling 4 und 16, negative Frequenzlage (fc = -0.30), 15 dB SNR,
  IQ-Image 1 dB, Quadraturfehler 10 Grad und Traegerdrift 1 rad, Fading.
  Die ersten und letzten **3 Symbole** bleiben ungeprueft: dort laeuft das
  Analysefenster ueber den Pulsrand (dokumentierte Grenze).
- **Fall 29 (uebrige Arten)** - FSK2 (Tonabstand/Hub/Bits), Barker-Codes
  (Chips bei sps = 16), CW (Traeger, Pegel, *keine* Bits), OFDM
  (FFT-/CP-Laenge, Symbolzahl), Chirp up/down (Start, Ende, Hub),
  Frank-Code (Ordnung, Code-Laenge, Chip-Rate), `analyzeAll`,
  IQ-Imbalance-Diagnose in vier Varianten sowie Haertung (Nullzeiger,
  unbekannte Art, float-Pfad, NaN-Dropout, Fading).

Zwei Testkonstruktionen sind bewusst so gebaut, dass sie **keine**
Implementierungsdetails festschreiben:

| Konstruktion | Grund |
|---|---|
| `bestDemodFit` sucht ueber alle `ambiguityCandidates` und ±12 Symbolverschiebungen | Die absolute Phase ist physikalisch unbestimmt (BPSK: pi, QPSK/QAM: pi/2). Welcher Kandidat der Voreinstellung entspricht, kann bei kurzen/verrauschten Pulsen zwischen Rechnern kippen - ein Test darf das nicht als Ergebnis festschreiben. |
| Barker-Chips werden ebenfalls ueber alle Kandidaten geprueft (mind. 30 Chips, hoechstens 2 Fehler) | Genau dieser Punkt ist in der CI aufgefallen: lokal traf Kandidat 0, auf dem Runner der invertierte. Die Chipfehler waren 20/38 gegen 49/49 - der Demodulator war in beiden Faellen korrekt, nur die Bitrichtung unterschiedlich. |

## Hauptsuite 30 - OFDM-Bitpfad

Szenario 30 prueft die OFDM-Demodulation (`demodulate`) gegen die
**gesendete** Belegung: der Generator erzeugt OFDM mit bekannter
QPSK/16-QAM/64-QAM-Beladung und gibt die idealen Punkte je (OFDM-Symbol,
Untertraeger) zurueck. Verglichen wird ueber `subcarrierIndex`, also mit
explizit adressiertem Traeger, mit einer Suche ueber

* die acht Ambiguitaetskandidaten (vier Drehlagen x zwei Orientierungen der
  Frequenzachse, siehe `docs/DEMODULATION.md`, 4.2.2) und
* einen Zeilenversatz: der Puls-Slice ist oft ein bis zwei Samples kuerzer
  als der Puls, sodass das erste oder letzte OFDM-Symbol fehlt.

| Fall | Prueft |
|---|---|
| `ofdm-qpsk-25dB` / `-15dB` (16 OFDM-Symbole) | Ordnung automatisch, 0 Symbolfehler, EVM <= 14 % (25 dB) bzw. 21 % (15 dB) |
| `ofdm-qam16-32dB` (32 Symbole) | Ordnung automatisch erkannt, 0 Fehler |
| `ofdm-qam64-38dB` (64 Symbole, Ordnung vorgegeben) | 0 Fehler, EVM <= 3 % |
| `ofdm-qam64-auto` (64 Symbole, 45 dB) | Ordnungserkennung ohne Vorgabe |
| `ofdm-grenze-4sym` | Dokumentierte Grenze: vier Symbole je Traeger liefern kein belastbares Ergebnis |

Zusaetzlich prueft jeder Fall die Parameter: `fftSize == 256`,
`cpLen` im Fenster 44..88, `ofdmSymbols` nahe der gesendeten Zahl,
`activeSubcarriers >= 190`, `subcarrierOrder`, `bitsPerSymbol`.

Das CP-Fenster war 48..80 und damit auf sechs Rauschzuege kalibriert; ueber 32
Realisierungen schaetzt der CP-Detektor (Max-Hold-Spektrum) die zyklische
Laenge zwischen 59 und 83, also bis zu 30 % daneben. Nominal sind es 64. Die
EVM-Grenze der beiden QPSK-Faelle steht aus demselben Grund auf dem gemessenen
Rand (4,7..12,9 %): hart geprueft bleiben Label, Untertraegerzahl, Ordnung und
Bitfehler 0.

## Hauptsuite 31 - Einschwingphase (Settling) am Pulsanfang

Szenario 31 prueft die Annahme, dass ein Puls **einlaeuft** (AGC,
Filtergruppe, Synthesizer) und erst danach Nutzdaten traegt. Der Generator
(`iqtest::applyTransient`) zieht den Pegel ueber `settleSymbols` linear von
`1-depth` auf 1 hoch und kann zusaetzlich einen exponentiell abklingenden
Resttraeger aufpraegen - die Symbole ab dem Ende des Einlaufs sind exakt die
gesendeten.

Geprueft wird nicht nur "wurde etwas verworfen", sondern dass die Meldung die
Bitfolge **erklaert**: die Ausrichtung gegen die gesendete Folge wird eng um
`transientSymbols` gesucht (`bestDemodFit(..., k0, 2)`, also +/-2 Symbole).
Waere die gemeldete Zahl falsch, faende der Test keine ausgerichtete Folge
und schluege fehl. Zusaetzlich muss `bits.size() == symbols.size() *
bitsPerSymbol` gelten und `ModulationParams::transientSymbols` dieselbe Zahl
melden wie `DemodResult::transientSymbols`.

| Fall | Signal | Erwartung |
|---|---|---|
| `settle-qpsk-agc` | QPSK 20 dB, Einlauf 12 Symbole, Tiefe 0.85 | erkannt 6, 0 Symbolfehler |
| `settle-qpsk-agc-f` | QPSK 20 dB, Einlauf 16, zusaetzlich Resttraeger | erkannt 11, 0 Fehler |
| `settle-bpsk-agc` | BPSK 15 dB, Einlauf 10 | erkannt 7, 0 Fehler |
| `settle-qam16-agc` | 16-QAM 25 dB, Einlauf 14 | erkannt 8, 0 Fehler |
| `settle-qpsk-8db` | QPSK **8 dB**, Einlauf 12 | erkannt 9, hoechstens 2 Fehler |
| `settle-clean-qpsk` | QPSK 20 dB, **kein** Einlauf | **0 verworfen** (Gegenprobe) |
| `settle-clean-bpsk` | BPSK 20 dB, **kein** Einlauf | **0 verworfen** (Gegenprobe) |
| `settle-cap-qpsk` | QPSK 25 dB, Einlauf 90 von 200 Symbolen | **0 verworfen** (Obergrenze ein Viertel) |
| `settle-nodet-qpsk` | `detectTransient = false` | 0 verworfen, genau `k0` Symbole mehr |
| `settle-ofdm-agc` | OFDM QPSK 25 dB, Einlauf 4 Zeilen | 2 Zeilen verworfen, 0 Fehler von 3876 |

Die beiden **Gegenproben** sind der eigentliche Kern des Szenarios: eine
feste Schwelle auf der Huellkurve hatte zuvor einem fehlerfreien BPSK-Puls
drei Symbole weggeschnitten (`transientSymbols = 3` bei 0 Fehlern). Erst der
Rauschbezug der Schwelle (`max(25 %, 3 sigma/sqrt(m))`) macht die Erkennung
zu einer Entscheidung und nicht zu einem Muenzwurf. Die Messwerte und die
Herleitung stehen in `docs/DEMODULATION.md`, Abschnitt 5.2.

## Hauptsuite 19 - API-Paritaet, Konfigurationsschalter und Versionskennung

Dieser Abschnitt prueft **Schnittstellenverträge**, nicht Klassifikationsguete.
Er entstand aus einer Luecke: die Suite hatte 459 Faelle, aber mehrere
oeffentliche Funktionen und Schalter wurden darin nie aufgerufen - ein Fehler
dort waere unbemerkt geblieben.

### (a) float/double-Paritaet (11 Faelle)

Die `...F`-Varianten der Analyse-API sind reine Umwandlungs-Wrapper: sie
wandeln `float` nach `double` und rufen dann dieselbe Rechnung auf. Sie
muessen deshalb **bitgleich** dasselbe liefern. Damit das eine echte Aussage
ist, wird der float-Puffer erzeugt, in `double` zurueckgerechnet und *dieser*
Puffer der double-Variante uebergeben - beide Pfade sehen also exakt dieselben
Eingabewerte, und ein Unterschied kann nur aus der Umwandlung kommen.

Verglichen werden alle Felder ohne Toleranz (`samePulses`, `sameParams`,
`sameChirp`, `sameFrank`, `samePcode`, `sameBarker`, `samePskSync`,
`sameSymbolStream`, `sameDemod`). Abgedeckt:

| Fall | Signal | zusaetzlich geprueft |
|---|---|---|
| `parity-bpsk` | BPSK sps 8, 20 dB | `analyzeAll`/`analyzeAllF` |
| `parity-qpsk` | QPSK sps 8 | `synchronizePsk(F)` |
| `parity-qam16` / `parity-qam64` | QAM 16/64, 1000 Symbole | `demodulate(F)` |
| `parity-fsk2` | FSK2, 400 Symbole | `extractSymbols(F)` |
| `parity-ofdm` | OFDM 64/16, 60 Symbole | `demodulate(F)` (Raster) |
| `parity-cw` | CW, 3000 Samples | `analyzeParameters(F)` |
| `parity-chirp` | Chirp, Hub 0.2 | `analyzeChirp(F)` |
| `parity-frank` | Frank-8 | `analyzeFrank(F)` |
| `parity-pcode` | P1-8 | `analyzePcode(F)` |
| `parity-barker` | Barker-13, 2 Perioden | `analyzeBarker(F)` |

Vorher nie aufgerufen waren `analyzeAllF`, `synchronizePskF`,
`analyzeChirpF`, `analyzeFrankF`, `analyzePcodeF`, `analyzeBarkerF` und
`extractSymbolsF`.

### (b) QAM-Korrekturschalter (4 Faelle)

| Fall | Signal | Erwartung |
|---|---|---|
| `img-reject-on` | QAM16, 2.5 dB Amplituden- und 0.10 rad Quadraturfehler | QAM16, `correctionImageReject == true`, `ambiguous == true` |
| `img-reject-off` | derselbe Puffer, `qamImageReject = false` | QAM16, Konfidenz nicht besser (gemessen 0.56 gegen 0.64) |
| `clip-qam16-1.5` | QAM16 bei Crest-Faktor 1.5 | QAM16 mit `qamClipModel` an **und** aus |
| `clip-qam64-1.3` | QAM64 bei Crest-Faktor 1.3 | QAM64 mit `qamClipModel` an **und** aus |

Der `img-reject`-Fall prueft bewusst den **Vertrag** mit: eine angewandte
Empfaenger-Korrektur setzt `ambiguous`, weil die Entscheidung dann nicht auf
direkt gemessener, unveraenderter Evidenz beruht. Wer das Flag auswertet, muss
sich darauf verlassen koennen.

Ehrlicher Messbefund zu `qamClipModel`: in diesen Szenarien aendert der
Schalter das Ergebnis nicht (bei 20 dB). Der Test haelt damit fest, dass der
Zweig laeuft und nicht schadet - mehr kann er ohne ein Szenario, in dem das
Modell den Ausschlag gibt, nicht belegen.

### (c) Threadzahl-Unabhaengigkeit (2 Faelle)

Ein 89k-Sample-Puffer mit QPSK, FSK2 und CW wird dreimal klassifiziert:
`threads = 1`, `threads = 8` mit `parallelMinSamples = 0` (Parallelitaet
erzwungen) und `threads = auto` (Schwelle 32768, also ebenfalls parallel). Die
Pulslisten muessen feldgleich sein. Geprueft wird damit nicht nur die Quote,
sondern die **Reihenfolge**: jeder Arbeitsschritt schreibt in seinen eigenen
Ergebnisvektor, die Ausgabe entsteht durch Verketten in Arbeitsreihenfolge.

### (d) Versionskennung (1 Fall + zwei `static_assert`)

`IQCLASSIFY_VERSION_CODE == CODE_OF(MAJOR, MINOR, PATCH)` und
`MAJOR >= 1` prueft der Compiler; die Zeichenkette
(`IQCLASSIFY_VERSION_STRING == "MAJOR.MINOR.PATCH"`) der Laufzeittest. Der
Abgleich mit `set(IQCLASSIFY_VERSION ...)` in `CMakeLists.txt` liegt im
CTest `iqclassify_project_files` (`cmake/check_project_files.cmake`), weil nur
er beide Dateien sieht.

## Merkmalsbezug der OFDM-Gruppe (Kern der Kurzpuls-Korrektur)

Die Stufe 1 entscheidet ueber `NoiseLike` (OFDM-Gruppe) mit
Hüllkurven-CV und PAPR. Beides wird jetzt **auf dem Puls-Support**
gemessen: zusammenhaengender Bereich oberhalb 25 % des Crop-Maximums -
dieselbe Definition, die auch `startSampleFine`/`numSamplesFine` liefert.
Der Support ist unabhaengig von der Polsterung und damit von der
Pulslaenge.

Gemessene Werte (20 dB, RRC alpha 0.25, sps 8; Support):

| Signal | CV | PAPR |
|---|---|---|
| QPSK | 0.27-0.30 | 4.1-5.7 dB |
| BPSK | 0.36-0.43 | 4.7-5.2 dB |
| QAM16 | 0.38-0.41 | 4.6-6.7 dB |
| QAM64 | 0.38-0.44 | 4.9-7.6 dB |
| QAM256 | 0.40-0.43 | 5.3-7.2 dB |
| FSK2 | 0.05-0.08 | 1.1-1.7 dB |
| **OFDM** (nfft 256, cp 64) | **0.50-0.53** | **8.3-10.7 dB** |

Daraus folgen die Gates `paprCoreDb > tPaprOfdmDb (7.0 dB)` **und**
`cvCore > tCvOfdm (0.47)` - beide zusammen, in Stufe 1 **und** im
OFDM-Fallback. Physikalische Begruendung: ein OFDM-Signal mit vielen
Traegern hat eine komplexe Gauß-Verteilung der Hüllkurve (Rayleigh-Betrag:
CV = 0.523, PAPR 8-11 dB); ein QAM-Signal mit RRC-Formung hat eine
deutlich engere Verteilung. Die Trennung ist damit
modulationsphysikalisch und nicht laengenabhaengig.

## Was die Matrix nicht prueft (bewusst)

- **QAM-Ordnung bei sehr kurzen Pulsen** (< ~50 Symbole): nicht
  entscheidbar, wird als Nachbarklasse akzeptiert (Familie 3).
- **Position bei <= 2 dB SNR**: das Band verschmilzt mit dem Rauschen; nur
  der Strukturvertrag wird geprueft (Familie 11).
- **Code-Erkennung unter 15 dB** fuer Frank/P/Barker: instabil, eigene
  Familie mit ehrlicher Quote (1b).
- **OFDM mit sehr kurzem zyklischem Praefix** (`nfft 128, cp 32`): der
  CP-Test verlangt `tau >= 48`; solche Signale fallen auf `FSK2`. Die
  Matrix verwendet die kalibrierte Parametrisierung (`nfft 256, cp 64`).
- **Verschmelzung direkt aneinanderliegender Pulse in einem Band**: ist
  gewollt (Fade-Merge) und in `METHODOLOGY.md` als Grenze dokumentiert.
- **Tiefes, langsames Fading**: die Huellkurve wird dann mehrdeutig
  (Familie 16); die Klasse kann auf `OFDM` kippen.
- **Dominanter DC-Anteil** (>= 0.5 der Signalamplitude): der Puls wird
  ueberdeckt (Familie 17); ein DC-Blocker vor der Klassifikation ist
  empfehlenswert.
- **Chirp mit Stoerungen jenseits der Bruecke** (Familie 18): Aussetzer
  laenger als 256 Samples physikalische Luecke gelten als Pulsende; bei
  0.40 breiten Sweeps mit Aussetzern liegt die Grenze bei 10 dB SNR, bei
  6 dB kippt ein Seed auf `QAM64` bzw. 0.02 im `fc`. Bei extremem
  Oszillator-Phasenrauschen (0.5 rad/Sample Random Walk) kann ein
  Seitenband als eigener `OFDM`-Puls gemeldet werden.

## Neue Szenarien ergaenzen

1. Familie im Abschnitt "Familien" von `tests/test_quality.cpp` anlegen:
   Generator -> Puffer -> `classify` -> `f.add(name, erwartet, erhalten,
   ok)`; `rep.confound(erwartet, erhalten)` fuer Einzelpuls-Faelle.
2. In `main()` registrieren (Reihenfolge = Ausgabereihenfolge).
3. Mindestquote **aus der Messung** ableiten (Ist-Wert minus Reserve,
   typisch 5-15 Punkte) und im Code begruenden.
4. Ist der Fall ein Grenzfall, gehoert er in eine eigene Familie mit
   sprechendem Namen (`...-grenze`) statt in eine strenge Familie.
5. Neue Grenze in der Tabelle oben und in `METHODOLOGY.md` dokumentieren.

### Tutorial: eine neue Stoerart ergaenzen

Beispiel: "Phasenrauschen mit Sprung" soll als eigene Stoerung in die
Familien 20-22 aufgenommen werden.

1. **Generator** in `tests/SignalGenerator.hpp` deklarieren und in
   `tests/SignalGenerator.cpp` implementieren. Regeln, die im Repo gelten:

       std::vector<cd> myDisturbance(const std::vector<cd>& sig, double a);

   - **deterministisch** (Zufall nur ueber ein uebergebenes
     `std::mt19937&`),
   - **leistungsnormiert** (`normalizePower(out, meanPower(sig))`), sonst
     misst man Pegel statt Stoerung,
   - **Laenge unveraendert** (das Ergebnis wird direkt in den Recorder
     gelegt),
   - Kopfkommentar mit *physikalischer Ursache*, *Wirkung auf die Merkmale*
     und den *gemessenen Werten*, mit denen der Parameter defaultet ist.

2. **Eintrag in der Stoerungsliste** der Familien 20-22
   (`pool[]` in `tests/test_quality.cpp`):

       {"myDisturbance", 8, 0.35, 0.0},

   Die Nummer ist ein `kind`-Wert; ihn in `applyDisturbance` auf den neuen
   Generator abbilden.

3. **Messung, dann Quote**: Matrix laufen lassen
   (`./build/iqclassify_quality`), die neue Zeile in der Familientabelle
   ablesen und `minRate` **aus der Messung** ableiten (Ist minus 5-15
   Punkte). Nie eine Wunschquote setzen - das Gate soll Regressionen
   fangen, nicht Wunschdenken erzwingen.

4. **Hauptsuite-Fall** in `tests/test_main.cpp` (Abschnitt 26):
   `exact(...)` wenn die Klasse stabil ist, `structure(...)` wenn nur der
   Ergebnisvertrag haelt. Die Messung entscheidet, nicht die Erwartung.

5. **Doku**: Zeile in der Generatorentabelle oben, gemessene Quote in der
   Stossartentabelle, Grenze in `METHODOLOGY.md` (Abschnitt "Grenzen") und
   in `MODULATIONEN.md` (Abschnitt "Grenzen unter starken Stoerungen").

6. **Gegenprobe**: `ctest --test-dir build --output-on-failure` und
   zusaetzlich ein ASan/UBSan-Lauf (siehe unten), weil neue Generatoren
   leicht ueber Puffergrenzen schreiben.

## Grenzen der Aussagekraft

Alle Szenarien sind **simuliert** (RRC-geformte PSK/QAM, 2-FSK,
Linear-Chirp, OFDM mit zyklischem Praefix, polyphase Codes, Barker). Die
Stoerungen aus Hardware und Kanal sind inzwischen als Generatoren
nachgebildet (Familien 20-22, Generatorentabelle oben):

- Mehrwegeausbreitung (`addMultipath`, ein Echo) und langsames Fading
  (Familie 16),
- Traegerfrequenzversatz mit Drift (`applyFreqDrift`),
- Phasenrauschen (`addPhaseNoise`) und Phasenspruenge (`addPhaseSlips`),
- nicht-Gaussches Rauschen: Impulse (`addImpulses`) und Nachbarkanal
  (`addToneInterferer`),
- Amplitudenbegrenzung (`clipPulse`), Kompression (`compressPulse`) und
  Quantisierung (`quantizePulse`),
- IQ-Imbalance (`applyIqImbalance`).

Was weiterhin **nicht** abgedeckt ist:

- **frequenzselektives** Fading (mehrere Echos mit eigenen Verzoegerungen;
  der Generator bildet genau eine Reflexion ab),
- Pulsformen ausserhalb RRC (Rechteck, Gauss, benutzerdefiniert),
- echte Aufnahmen mit Kalibrierfehlern des Empfaengers (die Imbalance ist
  idealisiert: reine Verstaerkungs-/Phasenabweichung, kein DC-Offset im
  Mischer, keine Nichtlinearitaet dritter Ordnung).

Fuer diese Faelle ist die Matrix **kein** Nachweis, sondern eine
Ausgangsbasis: die Familien (insbesondere `pegel`, `pulskette`,
`frequenzdichte`, `stoerung-klassen`) lassen sich mit aufgenommenen Signalen
fuellen, ohne den Rahmen zu aendern.
