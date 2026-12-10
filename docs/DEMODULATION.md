# Modulationsparameter und Demodulation

Dieses Dokument beschreibt die Analyse-API fuer **erkannte Pulse**:

| Frage | API | Ergebnis |
|---|---|---|
| Welche Modulationsparameter hat der Puls? | `ModulationClassifier::analyzeParameters` | `ModulationParams` |
| Parameter aller Pulse aus `classify` | `ModulationClassifier::analyzeAll` | `std::vector<ModulationParams>` |
| Welche Symbole und Bits stecken im Puls? | `ModulationClassifier::demodulate` | `DemodResult` |

Beide Funktionen arbeiten auf einem `PulseResult` der Stufe 2 und sind
`const`, thread-sicher (je Thread eine Instanz) und batchweise: es gibt
**keine Regelschleife mit eigenem Einschwingvorgang**. Die Schaetzung selbst
ist ab dem ersten Symbol gueltig - wichtig fuer kurze Pulse (Radar, Burst,
Bake). Die Einschwingphase des **Signals** (AGC, Filtergruppe, Synthesizer)
wird dagegen erwartet, erkannt und am Pulsanfang verworfen
(`transientSymbols`, Abschnitt 3.3 und 5.2).

Die Header:

    #include "iqclassify/iqclassify.hpp"
    // enthaelt ModulationParams.hpp (ModulationParams, DemodOptions,
    // DemodResult, FskParams, OfdmParams) und Classifier.hpp

---

## 1. Schnellstart

```cpp
#include <cstdio>
#include <vector>
#include "iqclassify/iqclassify.hpp"

std::vector<std::complex<float>> iq = /* Abtaststrom, fs = 1 */;

iqclassify::ClassifierConfig cfg;                    // Defaults = Kalibrierung
iqclassify::ModulationClassifier clf(cfg);

const auto pulses = clf.classifyF(iq.data(), iq.size());

for (const auto& p : pulses) {
    // (a) alle Modulationsparameter des Pulses
    const iqclassify::ModulationParams pm =
        clf.analyzeParametersF(iq.data(), iq.size(), p);

    std::printf("%s: Rs=%.6f fs, sps=%.3f, fc=%.6f fs, M=%d, "
                "SNR=%.1f dB, EVM=%.1f %%, MER=%.1f dB\n",
                iqclassify::toString(pm.type), pm.symbolRateNorm, pm.sps,
                pm.carrierFreqNorm, pm.order, pm.snrDb, pm.evmRmsPercent,
                pm.merDb);

    // (b) Symbole und Bits
    const iqclassify::DemodResult dm = clf.demodulateF(iq.data(), iq.size(), p);
    if (!dm.valid) continue;                    // keine bitweise Modulation

    for (std::size_t k = 0; k < dm.symbolIndex.size(); ++k) {
        // Konstellationsindex k (Gray-Reihenfolge) und idealer Punkt
        // dm.symbols[k]  = empfangenes, entzerrtes Symbol (Leistung 1)
        // dm.decisions[k]= naechster idealer Punkt
        // Symbolzeit: startSample + transientSamples + timingOffset
        //             + k * sps   (Einschwingphase, Abschnitt 3.3)
    }
    for (std::uint8_t bit : dm.bits) std::printf("%d", int(bit));
}
```

Beispielausgabe (QPSK, 400 Symbole, sps = 8, SNR 20 dB, fc = 0.05 fs):

    QPSK valid=1 t=[2028,+3173) fc=0.050038 ph0=-0.001 dF=+7.29e-05
    sps=8.000 Rs=0.125004 tau=4.31 M=4 bits/sym=2 sym=397 settle=0
    amp=1.008 (0.1 dB) bw=0.1790 alpha=0.43 snr=26.5 dB evm=7.5 % mer=22.5 dB
    dc=0.015 iq=-0.75 dB/-0.33 deg
    QPSK valid=1 sps=8.000 Rs=0.125004 tau=4.31 M=4 symsettle=0 bits=794
    bits/sym=2 amb=0/4 (1.571 rad) fc=0.050038 ph0=-0.001 evm=7.5 % mer=22.5 dB
    conf=0.92

`sym=397 settle=0` steht fuer "397 Symbole, davon 0 als Einschwingphase
verworfen"; bei einem Puls mit Einlauf waere es z. B. `settle=6`.

(`toString()` ist eine stabile Textform fuer Logging und Diagnose.)

---

## 2. ModulationParams - welche Parameter gibt es?

### 2.1 Gemeinsame Felder (alle Modulationsarten)

| Feld | Bedeutung |
|---|---|
| `valid` | Parameter vollstaendig geschaetzt |
| `type` | Modulationsart (aus `PulseResult::modulation`) |
| `startSample`/`numSamples` | samplegenaue Lage im Puffer (`*Fine` des Pulses) |
| `carrierFreqNorm` | Traegerfrequenz, fraktional, zyklisch in [0,1) |
| `carrierPhaseAtStart` | Traegerphase am Slice-Anfang (`startSample`) in rad |
| `freqOffsetNorm` | Lage relativ zur Bandmitte (`carrierFreqNorm - centerFreqRefined`) |
| `sps` / `symbolRateNorm` | Samples je Symbol / Symbolrate (1/sps) |
| `timingOffset` | Zeitpunkt des ersten Symbols in [0, sps) |
| `transientSymbols` / `transientSamples` | Einschwingphase am Pulsanfang: Anzahl verworfener Symbole / Samples (Abschnitt 3.3) |
| `numSymbols` | Anzahl ausgewerteter Symbole (bzw. Chips, M^2 bei Codes) |
| `order` / `bitsPerSymbol` | Konstellationsordnung M / log2(M) |
| `amplitudeRms` / `powerDb` | RMS-Pegel des Pulsfensters (Eingangsskala) |
| `bandwidthNorm` / `excessBandwidth` | belegte Bandbreite / Rolloff-Obergrenze |
| `snrDb` | SNR aus der Detektion (`PulseResult::snrDb`) |
| `evmRmsPercent` / `merDb` | EVM (RMS, %) und Modulationsfehlerverhaeltnis |
| `snrSymbolDb` | SNR-Schaetzung aus den Symbolen (= MER; FSK: Ton-Trennschaerfe) |
| `dcOffsetNorm` | Gleichanteil des **rohen** Pulsfensters / RMS |
| `iqImbalanceValid` | IQ-Diagnose bestimmbar (nur QPSK/QAM, N >= 64) |
| `iqGainImbalanceDb`, `iqQuadratureErrorDeg` | I/Q-Verstaerkungs- und Quadraturfehler |

Zeitbezug: Symbol k liegt bei
`startSample + transientSamples + timingOffset + k * sps` (ohne erkannte
Einschwingphase ist `transientSamples == 0`).
Frequenzbezug: `f_phys = carrierFreqNorm * fs`.

### 2.2 Typabhaengige Bloecke

| Block | Gueltig fuer | Inhalt |
|---|---|---|
| `fsk` (`FskParams`) | FSK2 | `toneLowNorm`, `toneHighNorm`, `deviationNorm` (Hub = halber Tonabstand), `toneSpacingNorm`, `separationDb` (Ton-Trennschaerfe) |
| `ofdm` (`OfdmParams`) | OFDM | `fftSize` (N), `cpLen` (G), `symbolPeriod` (N+G), `subcarrierSpacingNorm` (1/N), `cpRatio`, `numSymbols`, `cpPeak` |
| `chirp` (`ChirpParams`) | Chirp | `fStartNorm`, `fEndNorm`, `bandwidthNorm`, `slopeNorm`, `up`, `r2` |
| `frank` (`FrankParams`) | FrankCode | `order` (M), `codeLength` (M^2), `chipRateNorm`, `codePhases`, `r2` |
| `pcode` (`PcodeParams`) | PCode | `subtype` (P1/P2), `order`, `codeLength`, `chipRateNorm`, `lawErr`, `codePhases` |
| `barker` (`BarkerParams`) | BarkerCode | `length` (7/11/13), `code` (+/-1), `repeats`, `sps` |

Die Bloecke delegieren an die bestehenden Einzelanalysen
(`analyzeChirp`, `analyzeFrank`, `analyzePcode`, `analyzeBarker`), d. h.
die Werte sind mit der bisherigen API identisch.

### 2.3 Was bedeuten die Qualitaetsmasse?

* **EVM (RMS)** = `sqrt( sum |s_k/a - d_k|^2 / sum |d_k|^2 )` mit der
  komplexen Least-Squares-Verstaerkung `a`. Bezug ist die mittlere
  Symbolleistung (1 nach der Normierung).
* **MER** = `-20 log10(EVM)`; identisch zum SNR-Schaetzwert
  `snrSymbolDb` fuer PSK/QAM (der SNR *auf den entschiedenen Symbolen*,
  nicht der Detektions-SNR des Bandes - beide unterscheiden sich, weil die
  Bandmaske Rauschen entfernt).
* Fuer FSK2 ist EVM nicht definiert; `merDb`/`separationDb` ist
  `20 log10(Hub / Streuung der Symbolfrequenzen)` (wie gut die beiden Toene
  getrennt sind).
* Fuer CW, OFDM, Chirp und die Radar-Codes bleiben `evmRmsPercent = 0` und
  `merDb = 0` (keine Konstellationsentscheidung); `snrSymbolDb` faellt auf
  den Detektions-SNR zurueck.

---

## 3. DemodResult - Symbole und Bits

| Feld | Bedeutung |
|---|---|
| `valid` | Demodulation erfolgreich (nur BPSK, QPSK, QAM16/64/256, FSK2, BarkerCode) |
| `sps`, `symbolRateNorm`, `timingOffset` | Symboltakt (fraktional, untersample-genau) |
| `carrierFreqNorm`, `carrierPhaseAtStart` | Traeger (siehe Ambiguitaet, Abschnitt 6) |
| `order`, `bitsPerSymbol` | Konstellationsordnung |
| `ambiguityCandidates`, `ambiguityStepRad`, `ambiguityIndex` | Phasenambiguitaet (Abschnitt 6) |
| `transientSymbols`, `transientSamples` | Einschwingphase am Pulsanfang: Anzahl verworfener Symbole/Samples (Abschnitt 3.3) |
| `symbols` | entzerrte Empfangssymbole (Leistung 1, Resttraeger entfernt); sie beginnen **nach** der Einschwingphase |
| `decisions` | naechste ideale Konstellationspunkte |
| `symbolIndex` | Konstellationsindex je Symbol (0 .. M-1, Gray-Reihenfolge) |
| `bits` | Bits, MSB zuerst, `bitsPerSymbol` Bits je Symbol |
| `symbolFreqs`, `fskTone` | FSK2: Frequenz je Symbol und Tonentscheidung (0/1) |
| `evmRmsPercent`, `merDb`, `snrEstDb` | Qualitaet |
| `confidence` | Heuristik `1 - EVM` auf [0,1] (kein kalibrierter Zuverlaessigkeitswert) |

### 3.1 Bit- und Gray-Konventionen

Die Zuordnung ist so gewaehlt, dass **benachbarte Konstellationspunkte sich
in genau einem Bit unterscheiden** (Gray), und ist fuer alle Ausgaben
verbindlich:

| Modulation | Konstellationsindex | Bits |
|---|---|---|
| BPSK | 0 = `+1` (Phase 0), 1 = `-1` (Phase pi) | 1 Bit = Index |
| QPSK | `2*bI + bQ`, `bI = (Re < 0)`, `bQ = (Im < 0)`; Punkte `+1, +j, -1, -j` | `gray(Index)` als 2 Bit, MSB = I-Zweig |
| QAM16/64/256 | `iI*side + iQ`, `side = sqrt(M)`, Levelindex 0 = kleinster Pegel | `gray(iI)` mit log2(side) Bit, dann `gray(iQ)`; MSB zuerst |
| FSK2 | Ton 0 = unterer Ton, 1 = oberer Ton | 1 Bit = Ton |
| BarkerCode | wie BPSK (Chip `+1` = 0, `-1` = 1) | 1 Bit je Chip |

`gray(i) = i ^ (i >> 1)` (binomialreflektierter Gray-Code). Beispiel 16-QAM:
Levelindex 0..3 -> Gray 00, 01, 11, 10, also Pegel -3 -> `00`, -1 -> `01`,
+1 -> `11`, +3 -> `10`.

### 3.2 Bitanzahl und Rand-Symbole

`bits.size() == symbolIndex.size() * bitsPerSymbol`. Die Symbole decken das
gesamte Pulsfenster ab (auch die Flanken). Die **ersten und letzten Symbole
eines Pulses sind durch die Fensterung gestoert** (Abschnitt 8); fuer
Bitfehlerraten empfehlen wir, je 2-3 Symbole am Rand zu verwerfen - so
rechnen auch die Tests der Suite (dort `kGuardSym = 3`).

### 3.3 Einschwingphase (Settling) - was vor dem ersten Nutz-Symbol liegt

Ein realer Puls beginnt **nicht** mit Nutzdaten: AGC, Filtergruppe und
Synthesizer/PLL schwingen ein. Der Demodulator geht deshalb grundsaetzlich
davon aus, dass am Pulsanfang eine Einschwingphase liegt und erst danach
Symbole uebertragen werden. Die davon betroffenen Symbole werden nicht
geliefert, sondern gezaehlt:

| Feld | Bedeutung |
|---|---|
| `transientSymbols` | Anzahl der Symbole, die am Pulsanfang verworfen wurden (OFDM: ganze OFDM-Symbole/Zeilen) |
| `transientSamples` | dieselbe Strecke in Samples (`transientSymbols * sps`) |

Damit gilt fuer die gelieferten Daten:

    Symbol k (und seine Bits) liegt bei
        startSample + transientSamples + timingOffset + k * sps
    Nutzdaten beginnen bei
        startSample + transientSamples

`timingOffset` bleibt dabei auf den Slice-Anfang bezogen (`[0, sps)`) - es
aendert sich durch das Verwerfen nicht, weil immer ganze Symbole
abgeschnitten werden. `ModulationParams::transientSymbols`/`transientSamples`
melden dieselbe Zahl, damit Parameter und Demodulation nie widersprechen.
`DemodResult::evmRmsPercent`/`merDb` werden auf den **Nutz**daten neu
gerechnet; die Einschwingphase verfaelscht die Qualitaetsmasse also nicht.

Wer die Einschwingphase selbst sehen will (Laborvergleich, synthetische
Signale ohne Einlauf):

    iqclassify::DemodOptions opt;
    opt.detectTransient = false;   // Voreinstellung: true
    const auto dm = clf.demodulate(iq.data(), iq.size(), pulse, opt);

Nicht erkannt wird die Einschwingphase bei **FSK2**: das Signal hat eine
konstante Huellkurve, ein Pegelleinlauf ist dort physikalisch nicht messbar
(die Information steckt in der Frequenz). `transientSymbols` bleibt dort 0.

**Mehrstufige Konstellationen (QAM): keine Zusicherung.** Die Erkennung
vergleicht die geglaettete Huellkurve mit ihrem eigenen Median. Bei 16-QAM
schwankt die Symbolleistung selbst um bis zu 9.5 dB (innen 0.2, aussen 1.8),
also deutlich mehr als ein AGC-Einlauf von -2 dB. Gemessen wurde die
Einschwingphase eines 16-QAM-Pulses (14 Symbole, Tiefe 0.8, 25 dB) in 0 bis 1
von 8 Rauschzuegen gefunden - auch mit tieferer Rampe (-7 dB) nicht
zuverlaessig. Die Zusicherung fuer QAM ist deshalb **nicht** "wird
verworfen", sondern "die Bitfolge bleibt fehlerfrei": im Test
(`settle-qam16-agc`) wird die Meldung nur auf Plausibilitaet geprueft. Wer den
Einlauf bei QAM sicher entfernen muss, schneidet ihn anhand der
Sende-/Empfaengerkonfiguration ab (Samples am Pulsanfang) statt ihn suchen zu
lassen.

---

## 4. Verarbeitungskette (wie die Parameter entstehen)

Alle Schaetzer sind **batchweise** (ueber den ganzen Puls), nicht
regelnd. Fuer jede Stufe ist angegeben, wogegen sie robust ist.

1. **Slice extrahieren** (`extractPulse`): Bandmaske um
   `centerFreqRefined`, Zeitfenster `[startSampleFine, +numSamplesFine)`,
   Mischung auf 0 Hz. NaN/Inf-Samples werden als 0 behandelt (Haertung).
2. **Merkmale** (`extractFeatures`): Huellkurve, entfaltete Phase,
   Momentanfrequenz und deren Median als Resttraeger (`residF`).
3. **Symboltakt** (`detail::estimateSymbolGrid`): Linie im zyklischen
   Spektrum der Huellkurvenleistung `|y|^2` (Suchbereich aus der
   Pulsbandbreite), parabolische Peakinterpolation und anschliessende
   **Sub-Bin-Verfeinerung** ueber die Kohaerenz `|sum |y|^2 e^{-j2pi f i}|`
   auf ~1e-6 genau. Ergebnis ist die *fraktionale* Symbolrate - das Runden
   auf ganze Samples wuerde ueber hunderte Symbole eine Phasendrift
   erzeugen. Die Abtastphase liefert die **Augenoeffnung** (Maximum der
   mittleren Symbolenergie, parabolisch verfeinert).
   *Robust gegen*: Amplitudenskalierung (alle Groessen sind Verhaeltnisse).
4. **Matched-Filter-Abtastung** mit fraktionaler Root-Raised-Cosine
   (gleiche analytische Form wie `detail::rrcTaps`, aber stetig
   ausgewertet): damit ist eine Abtastphase *zwischen* zwei Samples
   darstellbar. Aeussere Samples werden mit Nullen fortgesetzt (der Puls
   ist dort physikalisch nicht vorhanden).
5. **Feinsuche der Abtastphase**: 32 Kandidaten ueber +/-0.5 Sample,
   Bewertung mit dem Gitterscore (mittlerer quadratischer Abstand zur
   naechsten Konstellation, nach Entfernen der Grobphase),
   parabolische Interpolation des Maximums. Ein halbes Sample
   Timingfehler kostet sonst mehrere Prozent EVM.
6. **Resttraeger grob**: Linie im `z^4`-Spektrum (`detail::carrierFromSymbols`,
   parabolisch + Kohaerenz-Verfeinerung) - unabhaengig von der
   Konstellation, weil `E[z^4]` einer konstanten Phase entspricht.
7. **Kohaerente Grobphase** (Potenzgesetz): BPSK `arg(sum z^2)/2`,
   QPSK/QAM `arg(sum z^4)/4`. Fuer quadratische QAM ab 16 Stufen ist
   `E[z^4] = 2E[a^4] - 6E[a^2]^2 < 0` (16-QAM: -68), der Zeiger zeigt also
   45 Grad neben der Gitterausrichtung - dieser Bias wird korrigiert.
   Ohne diesen Schritt waere keine QAM-Entscheidung moeglich.
8. **Ambiguitaet der Konstellation**: die Symmetriegruppe
   (BPSK 2, QPSK/QAM 4 Kandidaten) wird durchprobiert; der Kandidat mit dem
   kleinsten mittleren Fehlerquadrat gewinnt (Abschnitt 6).
9. **Robuste entscheidungsrueckgekoppelte Nachregelung** (bis zu
   `DemodOptions::maxIterations` Durchlaeufe):
   1. Entscheidungen (Maximum-Likelihood je Zweig),
   2. komplexe Verstaerkung `a = sum(s*conj(d)) / sum|d|^2` (Least Squares),
   3. Phasenfehler `e_k = arg(s_k/a * conj(d_k))`,
   4. **robuster linearer Fit** `e_k ~ phi0 + 2pi*delta f*k`: gewichtet mit
      `|d_k|^2`, Ausreisser (Dropouts, Fading-Einbrueche, Fehlentscheidungen)
      werden ueber die Median-Absolutabweichung entfernt (Schwelle
      `max(4*1.4826*MAD, 0.25)`),
   5. Korrektur `s_k *= exp(-j(phi0 + 2pi*delta f*k))`, Wiederholung bis
      zur Konvergenz (`|phi0| < 1e-6`, `|delta f| < 1e-9`).
   Damit werden Resttraeger, konstante Phase und (langsame) Amplituden-
   bzw. Phasendrift nachgezogen - **ohne** Einschwingzeit.
10. **Bits** ueber die Gray-Zuordnung, **EVM/MER** aus den entschiedenen
    Symbolen, **IQ-Imbalance** aus dem Zirkularitaetskoeffizienten
    (Abschnitt 7).

### 4.1 FSK2 (nichtlineare Abtastung)

1. Symboltakt aus dem zyklischen Spektrum von `|Delta f_inst|`
   (Sprungstellen der Momentanfrequenz, Vollsuche ueber die Ratenlinie).
2. Abtastphase: Maximum der mittleren `|f_inst|` an den Symbolmitten (die
   Uebergaenge ziehen `|f_inst|` nach unten).
3. Tonfrequenzen: **robustes 2-Means** auf den Symbolfrequenzen (Start bei
   `+-Median(|f|)`, Zentren neu bilden, 8 Iterationen). Entscheidung ueber
   die Naehe zum Ton, nicht ueber das Vorzeichen - dadurch ist ein
   Resttraeger oder ein unsymmetrischer Tonabstand unschaedlich.
4. `deviationNorm` = halber Tonabstand, `separationDb` =
   `20 log10(Hub / Streuung innerhalb der Toene)`.

### 4.2 OFDM

Die zyklische Praefix-Korrelation hat bei Lag `N` (Nutzteillaenge) einen
**scharfen** Peak (nur die Praefixkopie traegt bei; die Daten sind
unkorreliert). Sein normierter Wert ist

    rho ~ G / (N + G)        =>  G = N * rho / (1 - rho)

Damit sind FFT-Laenge und CP-Laenge direkt messbar (Messfehler wenige
Samples, Beispiel N = 256, G = 63..68 bei wahrem G = 64). Die **Beladung**
(belegte Traeger, Ordnung, Orientierung) ist dagegen nicht ohne weiteres
ablesbar - sie wird deshalb geschaetzt, und zwar mit einer eigenen Kette.

#### 4.2.1 Kette der OFDM-Demodulation

0. **Einschwingzeilen zuerst verwerfen** (Abschnitt 5.2). Bei OFDM schalten
   alle Untertraeger gemeinsam, die Einschwingphase ist deshalb eine ganze
   Zahl von OFDM-Symbolen; sie wird **vor** allen blinden Schaetzungen
   entfernt. Das ist keine Kosmetik: eine mitverrechnete Rampe ueber vier
   Zeilen hebt die EVM so weit an, dass die Ordnungssuche QPSK als 16-QAM
   "erklaert" (gemessen: Ordnung 16 statt 4 bei 25 dB, danach 0 Fehler).
1. **Ungefilterter Slice.** OFDM wird **ohne** die Bandmaske von
   `extractPulse` ausgeschnitten. Die Maske ist eine Fensterung im
   Frequenzbereich, also eine Faltung im Zeitbereich; sie verletzt die
   Orthogonalitaet der Traeger an den Bandraendern und verschmiert die
   CP-Selbstaehnlichkeit. Gemessen an einem QPSK-OFDM-Puls: **EVM 15.8 %
   mit Maske gegen 0.86 % ohne**. Alle anderen Modulationsarten behalten
   die Maske (Rauschunterdrueckung).
2. **Symboldauer suchen, nicht ableiten.** `N` ist exakt (Lag der
   Autokorrelation), `G` nur auf wenige Samples. Ein Raster
   `P = N + G` driftet deshalb um ~1 Sample je Symbol; im Frequenzbereich
   ist das eine Phasenrampe von bis zu `pi` an den oberen Traegern
   (gemessen: **EVM 31 %**). Deshalb wird `P` ueber die Periodizitaet der
   CP-Aktivitaet gesucht: Bewertungsmass ist der **Median** der normierten
   CP-Korrelation ueber alle Symbole - ein falsches Raster trifft die
   ersten Symbole noch und verliert dann mit jedem Symbol, der Median
   bricht ein. Das Raster ist ganzzahlig und exakt aequidistant; Symbole
   ohne Leistung (Stille am Slice-Rand) fallen weg.
3. **Belegung** ueber eine **Otsu-Schwelle** auf den Logarithmen der
   Bin-Leistungen. Ein fester Faktor auf den Median scheitert bei hoher
   Belegung, weil der Median dann selbst Signalpegel hat und die Schwelle
   ueber dem Maximum liegt.
4. **Phasenbezug je Traeger** aus dem Potenzgesetz (`E[Y^4]` traegt die
   vierfache Phase, bei quadratischen Gittern mit `-pi/4`-Bias), Entfaltung
   modulo `pi/2` und ein **robuster Geradenfit** ueber die Frequenz. Die
   Stuetzstellen sind die **vorzeichenbehafteten** Traegernummern, nicht
   die laufende Positionsnummer: die belegten Traeger bilden zwei
   getrennte Bloecke (z. B. -102..-1 und 1..102), und eine Phasenrampe ist
   nur in der Frequenz linear. Genau dieser Punkt kostete vorher 20-40
   Grad auf den oberen Traegern (EVM 31 %).
5. **Amplitude je Traeger** aus der mittleren Leistung; die **erste**
   Entscheidung benutzt zusaetzlich den globalen (Median-)Massstab, weil
   der traegerweise RMS-Wert bei wenigen Symbolen um Prozent schwankt und
   ein QAM-Gitter nicht skalierungsinvariant ist (sonst 68 %
   Fehlentscheidungen bei 64-QAM trotz 12 % EVM).
6. **Entscheidungsrueckgekoppelte Entzerrung:** komplexe Verstaerkung je
   Traeger (flacher Kanal je Bin), **Verstaerkung je OFDM-Symbol** (AGC,
   Pegeljitter) und eine **Phasenrampe je OFDM-Symbol** (Restphase +
   Restzeitfehler von Bruchteilen eines Samples).
7. **Ordnung**: kleinste erklaerende Ordnung (4 -> 16 -> 64) mit einer
   Toleranz aus dem gemessenen Rauschabstand
   (`max(13 %, 2.5 x Rausch-EVM)`), weil die Gitter quadratischer QAM
   ineinander verschachtelt sind. 256 wird nie automatisch gewaehlt.
   Wer die Ordnung kennt, setzt `DemodOptions::ofdmSubcarrierOrder`.

#### 4.2.2 Zwei Ambiguitaeten - beide werden berichtet

Bei OFDM kommen zur Phasenambiguitaet (`pi/2`, Abschnitt 6) zwei weitere
Freiheitsgrade hinzu, die ein blinder Empfaenger **nicht** aufloesen kann:

| Freiheitsgrad | Warum unaufloesbar | Aufloesung |
|---|---|---|
| Drehlage `k*pi/2` | Gittersymmetrie | Kandidat 0..3 |
| **Orientierung der Frequenzachse** (konjugiert komplex = gespiegeltes Spektrum) | Signal und gespiegeltes Signal haben dieselbe Statistik (Gitter und CP-Korrelation sind konjugationssymmetrisch) | Kandidaten 4..7 (mit Konjugation) |

`ambiguityCandidates` ist deshalb **8** (bei BPSK 4), `ambiguityIndex`
waehlt. Ein Sender loest beides mit Piloten/Praeambel; ohne sie ist die
Bitrichtung nicht bestimmt - das ist dieselbe Aussage wie bei den linearen
Arten, nur einen Freiheitsgrad groesser.

#### 4.2.3 Messwerte (Test-Suite, Szenario 30)

N = 256, G = 64, 204 belegte Traeger (Last 0.8), QPSK/16-QAM/64-QAM
Beladung, Rolloff-freies OFDM (Rechteck-Spektrum):

| Fall | OFDM-Symbole | Ergebnis |
|---|---|---|
| QPSK, 25 dB | 16 | **0 Symbolfehler** von 2856, EVM 4.8 %, MER 26.3 dB |
| QPSK, 15 dB | 16 | **0 Fehler** von 3264, EVM 15.3 % |
| 16-QAM, 32 dB | 32 | **0 Fehler** von 6120, EVM 2.9 % |
| 64-QAM, 38 dB | 64 | **0 Fehler** von 12852, EVM 2.1 % |
| 64-QAM, 45 dB, Ordnung automatisch | 64 | **0 Fehler**, EVM 0.5 %, Ordnung korrekt erkannt |
| 4 OFDM-Symbole | 4 | kein belastbares Ergebnis (Grenze, siehe 8.) |

### 4.3 CW, Chirp, Radar-Codes

* **CW**: Frequenz = `centerFreqRefined + residF` (Median der
  Momentanfrequenz), Phase = Winkel des kohaerenten Mittelwerts nach
  Entfernen dieses Resttraegers, `order = 1`, keine Symbolrate.
* **Chirp**: vollstaendige Parameter aus `analyzeChirp` (gewichtete
  Regression der Momentanfrequenz ueber die mittleren 80 % des Pulses).
* **FrankCode/PCode**: Ordnung, Code-Laenge, Chip-Rate und Code-Phasen aus
  `analyzeFrank`/`analyzePcode`; die Chip-Rate wird zusaetzlich als
  `symbolRateNorm`/`sps` gemeldet.

---

## 5. Robustheit - was die Kette leistet (mit Messwerten)

Alle Zahlen aus der Testsuite (`iqclassify_tests`, Szenarien 28/29),
sps = 8, 400 Symbole, RRC-Rolloff 0.25, Rauschbandbreite = Signalbandbreite.

| Bedingung | Ergebnis |
|---|---|
| BPSK/QPSK/QAM16/64 bei 20-30 dB SNR | **0 Symbolfehler** (Symbole exakt, Bits Gray-korrekt) |
| QAM256 bei 35 dB, 1200 Symbole | 0 Symbolfehler (ohne die 3 Rand-Symbole) |
| Eingangsverstaerkung 1e-3 und 1e3 | identische Symbole/Bits (Normierung auf mittlere Leistung, Verstaerkung je Puls neu geschaetzt) |
| konstante Phase 2.1 rad | identische Symbole (Ambiguitaet wird berichtet, nicht "versteckt") |
| Resttraeger +3e-4 fs | identische Symbole (z^4-Grobphase + DD-Nachregelung), EVM +5 Prozentpunkte |
| Oversampling sps 4 und 16 | 0 Symbolfehler |
| negative Frequenzlage (fc = -0.30 fs) | 0 Symbolfehler (zyklische Frequenzachse) |
| QAM16 bei 15 dB | 0 Symbolfehler, EVM 8.1 %, MER 21.9 dB |
| langsames Fading (Tiefe 40 %, 25 dB) | 0 Symbolfehler (EVM 18 % - der Fading-Einbruch ist sichtbar, die Entscheidungen bleiben richtig) |
| 8 NaN-Samples mitten im Puls | definiertes Ergebnis (Puls erkannt, EVM 10.8 %, Bits vollstaendig) |
| FSK2 bei 20 dB | alle 399/400 Bits richtig, Tonabstand 0.129 statt 0.125 (3 %) |
| IQ-Image 1 dB (eps = 0.115) | 0 Symbolfehler, EVM 6.8 %, MER 23.4 dB |
| Quadraturfehler 10 Grad | 0 Symbolfehler, EVM 9.3 %, MER 20.6 dB |
| Traegerdrift 1 rad ueber den Puls | 0 Symbolfehler, EVM 8.2 %, MER 21.7 dB |
| Traegerdrift 3 rad ueber den Puls | 35 von 390 Symbolen falsch (Grenze, EVM 18.7 %) |

Weitere Eigenschaften:

* **Kein Einschwingvorgang der Schaetzung** - auch das erste Symbol eines
  Bursts ist richtig (batchweise Schaetzung, kein PLL/Clock-Sync).
* **Einschwingphase des Signals wird verworfen** - ein AGC-/Filter-/
  Synthesizer-Einlauf am Pulsanfang wird erkannt und nicht als Nutzdaten
  ausgegeben (Abschnitt 5.2).
* **Schaetzung je Puls** - mehrere Pulse im Puffer beeinflussen sich nicht.
* **Ausreisserfest** - die Phasen-/Frequenzschaetzung nutzt eine robuste
  Regression mit Median-Absolutabweichung; einzelne Fehlentscheidungen oder
  Dropouts ziehen weder Phase noch Frequenz weg.
* **Deterministisch** - gleiche Eingabe, gleiches Ergebnis (keine
  Zufallszahlen, keine Thread-Abhaengigkeit).

### 5.1 Zusammenspiel mit den Empfaenger-Korrekturstufen

`classify` kann melden, dass eine Korrekturstufe das Signal fuer die
*Klassifikation* ersetzt hat (`correctionDrift`, `correctionEcho`,
`correctionImageReject`). Die Parameter- und Demodulations-API arbeitet
bewusst **nicht** auf diesen Kopien, sondern schneidet den Puls wie jede
andere Auswertung neu aus dem Originalpuffer:

* die Ergebnisse bleiben reproduzierbar und unabhaengig davon, welche
  Korrekturheuristik gerade angesprungen ist (keine doppelte Korrektur),
* der Demodulator schaetzt Verstaerkung und Phase je Puls ohnehin neu,
  die Stoerungen sind also Teil des Modells und nicht des Vorfilters,
* die Flags sind damit ein **Qualitaetssignal** fuer den Anwender: sie
  sagen, dass der Puls gestoert war - nicht, dass die Symbole unbrauchbar
  sind (Messwerte oben: 1 dB IQ-Image und 10 Grad Quadraturfehler kosten
  keine Symbole).

Die Grenze liegt dort, wo die Stoerung selbst entscheidungsrelevant wird:
bei 3 rad Traegerdrift ueber den Puls kippen 9 % der Symbole, weil die
Nachregelung eine konstante Restphase annimmt und keine Chirp-artige
Drift. Wer solche Pulse erwartet, nimmt `decisionDirected = true`
(Voreinstellung), prueft `evmRmsPercent`/`merDb` und nutzt
`correctionDrift` als Hinweis, die Aufnahme zu wiederholen.

---

### 5.2 Einschwingphase erkennen und verwerfen (Messwerte)

**Messgroesse.** Gemessen wird die mittlere Leistung je Symbolintervall des
Slices, also die Huellkurve - nicht die entschiedenen Symbole. Eine
Entscheidung setzt einen korrekten Pegel schon voraus, und bei QAM haengt die
Symbolleistung vom gesendeten Punkt ab (16-QAM: innen 0.2, aussen 1.8). Beides
macht den Symbolbereich als Pegelmass unbrauchbar. Nachgemessen: die
Verstaerkung gegen die eigene Entscheidung lieferte bei 16-QAM mit einer Rampe
ueber 14 Symbole am Anfang Werte von 0.6 bis 1.8 (ein zu klein empfangenes
Symbol wird auf einen **inneren** Punkt entschieden) - daraus laesst sich kein
Einlauf ablesen.

**Glaettung.** Die Huellkurve einer einzelnen linear geformten Konstellation
schwankt je Symbol um bis zu 50 % (die RRC-Form hat innerhalb eines Symbols
Nulldurchgaenge, und die Symbolgrenzen fallen nicht mit ihren Extrema
zusammen). Ohne Glaettung waere die Schwellenentscheidung Rauschen: ein
fehlerfreier BPSK-Puls verlor mit einer festen Schwelle (80 %, ohne
Rauschbezug) drei Symbole. Deshalb wird ueber **drei Symbole** gemittelt.

**Entscheidung** (`settleSymbolCount`), drei Bedingungen zusammen:

1. Das Mittel der ersten `m` Symbole (`m = Puls/20`, 2..8) liegt um mehr als
   `max(25 % der Referenz, 3 sigma/sqrt(m))` unter der Referenz. `sigma` ist
   die Streuung des eingeschwungenen Teils (1.4826 x MAD der mittleren
   Haelfte). Der Rauschbezug ist der eigentliche Trick: bei hohem SNR ist die
   Schwelle 25 %, bei niedrigem waechst sie mit dem Rauschen - ein sauberer
   Puls wird dadurch **nie** beschnitten.
2. Referenz ist der Median der mittleren Haelfte (robust gegen Rand und gegen
   die Einschwingphase selbst).
3. Eingeschwungen ist der Puls ab dem ersten **Symbolpaar** mit mindestens
   90 % der Referenzleistung (-0.5 dB). Bewusst deutlich ueber "gerade eben
   entscheidbar" (das waeren ~50 %): bei hohen QAM-Ordnungen ruecken die
   Entscheidergrenzen sichtbar naeher.
4. Verworfen wird hoechstens **ein Viertel** des Pulses; sonst lieber gar
   nichts (ein zu grosser Schnitt waere schlimmer als ein unsauberes erstes
   Symbol).

**Messwerte** (Test-Suite, Szenario 31; Pegel linear von `1-depth` auf 1
hochgezogen, zusaetzlich teils ein abklingender Resttraeger):

| Fall | Modulation | Einlauf (Symbole) | erkannt | Symbolfehler | EVM |
|---|---|---|---|---|---|
| `settle-qpsk-agc` | QPSK 20 dB | 12 | 6 | 0 | 10.2 % |
| `settle-qpsk-agc-f` | QPSK 20 dB, Resttraeger | 16 | 11 | 0 | 6.5 % |
| `settle-bpsk-agc` | BPSK 15 dB | 10 | 7 | 0 | 7.8 % |
| `settle-qam16-agc` | 16-QAM 25 dB | 14 | 8 | 0 | 6.7 % |
| `settle-qpsk-8db` | QPSK **8 dB** | 12 | 9 | 0 | 17.2 % |
| `settle-clean-qpsk` | QPSK, sauber | 0 | **0** | 0 | 11.0 % |
| `settle-clean-bpsk` | BPSK, sauber | 0 | **0** | 0 | 5.3 % |
| `settle-cap-qpsk` | QPSK, Einlauf 90 von 200 | 90 | **0** (Grenze) | - | 19.8 % |
| `settle-ofdm-agc` | OFDM QPSK 25 dB | 4 Zeilen | 2 Zeilen | 0 von 3876 | 6.3 % |

Die erkannte Zahl liegt systematisch **etwas unter** dem wahren Einlauf: der
Matched Filter (RRC, `mfSpan = 8`) mittelt ueber die Nachbarsymbole und zieht
die ersten Symbole mit dem hoeheren Pegel der spaeteren an. Fuer die Bitfolge
ist das unkritisch (die verbleibenden Einlaufsymbole sind bereits entscheidbar
- gemessen 0 Symbolfehler in allen Faellen), es ist aber der Grund, warum
`transientSymbols` als "verworfen" und nicht als "Laenge des Einlaufs" zu lesen
ist.

Der Grenzfall `settle-cap-qpsk` zeigt die Obergrenze: bei einem Einlauf ueber
45 % des Pulses wird nichts verworfen (die Sicherung aus Bedingung 4 greift).
Ein solcher Puls ist als Nutzsignal ohnehin unbrauchbar.

## 6. Phasenambiguitaet (wichtig fuer die Bitrichtung)

Alle unterstuetzten Konstellationen sind **rotationssymmetrisch**:

* BPSK: invariant gegen Drehung um pi (2 Kandidaten),
* QPSK und quadratische QAM: invariant gegen pi/2 (4 Kandidaten).

Der Demodulator entfernt die *absolute* Phase (Potenzgesetz), kann aber
nicht entscheiden, welches Element der Symmetriegruppe der Sender verwendet
hat - das ist ohne Piloten, Praeambel oder differentielle Codierung
informationstheoretisch nicht moeglich. Er meldet deshalb:

    ambiguityCandidates = 2 (BPSK) bzw. 4 (QPSK/QAM)
    ambiguityStepRad    = pi bzw. pi/2
    ambiguityIndex      = verwendeter Kandidat (aus DemodOptions)

`DemodOptions::ambiguityIndex = k` dreht das Ergebnis um `k * step`. Die
Richtung ist deterministisch; wenn Sie die Bitrichtung kennen (Praeambel,
bekannter Testvektor, differentielle Codierung), waehlen Sie `k` einmal aus
und behalten es bei:

```cpp
iqclassify::DemodOptions opt;
opt.ambiguityIndex = 2;                  // z. B. per Praeambel bestimmt
const auto dm = clf.demodulateF(iq.data(), iq.size(), p, opt);
```

`carrierPhaseAtStart` bezieht sich auf die gewaehlte Ausrichtung, d. h.
`bits`/`symbolIndex` und `carrierPhaseAtStart` sind konsistent.

Die Grobphase ist eine *statistische* Schaetzung. Bei kurzen Pulsen, hohem
Rauschen oder Grenzfaellen der Symbolrate liegen die Fit-Scores zweier
Kandidaten dicht beieinander, und die Auswahl des Voreinstellungs-Kandidaten
(`ambiguityIndex = 0`) kann dann zwischen Rechnern/Libm-Versionen kippen. Das
ist kein Fehler, sondern die physikalische Ambiguitaet selbst: der Empfaenger
soll **alle** `ambiguityCandidates` durchprobieren und den plausibelsten
behalten (Praeambel, CRC, Codekorrelation). Genau so arbeitet der Testtreiber
(`bestDemodFit` fuer die linearen Faelle, Kandidatenschleife fuer die
Barker-Chips) - ein Test darf nie unterstellen, dass Kandidat 0 der richtige
ist.

Weitere Optionen:

| Option | Default | Wirkung |
|---|---|---|
| `ambiguityIndex` | 0 | Rotation um `k * ambiguityStepRad` |
| `decisionDirected` | `true` | entscheidungsrueckgekoppelte Nachregelung aus/an |
| `maxIterations` | 5 | maximale Iterationen der Nachregelung |
| `outlierRad` | 0.45 | Mindest-Schwelle (rad) fuer den Ausreisserausschluss |

`decisionDirected = false` liefert die reine Grobschaetzung (schneller,
aber mit Resttraeger/Restphase). Fuer Diagnose und zum Vergleich der
Verfahren nuetzlich.

---

## 7. IQ-Imbalance und DC-Offset (Diagnose)

Modell `y = alpha*x + beta*conj(x)`. Fuer ein "proper" Signal
(QPSK/QAM16/64/256) gilt `E[y^2] = 2*alpha*beta*E|x|^2` und
`E[|y|^2] = (|alpha|^2+|beta|^2)*E|x|^2`, also mit `alpha = 1`:

    rho = sum(s^2)/sum(|s|^2) = 2*beta/(1+|beta|^2)
    |beta| = (1 - sqrt(1-|rho|^2)) / |rho|,   arg(beta) = arg(rho)

Daraus:

* `iqGainImbalanceDb = 20 log10((1+|beta|)/(1-|beta|))`
* `iqQuadratureErrorDeg = 2 * arg(beta) * 180/pi`

Messwerte (Testsuite, QAM16 bei 40 dB, 1200 Symbole, injizierte Fehler):

| injiziert | geschaetzt |
|---|---|
| kein Fehler | -0.13 dB / -0.2 Grad |
| 1 dB Verstaerkungsfehler | 0.87 dB / -0.1 Grad |
| 10 Grad Quadraturfehler | 0.10 dB / +9.7 Grad |
| 1 dB und 10 Grad | 1.02 dB / +9.1 Grad |

Die Genauigkeit liegt also bei ~0.2 dB und ~1 Grad. Das **Vorzeichen** des
Quadraturfehlers haengt an der Phasenambiguitaet (Abschnitt 6) und kann
kippen; die Betraege sind zuverlaessig.

**Grenzen:** das Verfahren braucht ein proper Signal (bei BPSK nicht
bestimmbar - `iqImbalanceValid = false`), mindestens 64 Symbole und gutes
SNR; die Genauigkeit skaliert mit `1/sqrt(N)`. Das Vorzeichen von
`iqQuadratureErrorDeg` folgt der verwendeten Phasenausrichtung
(Ambiguitaet, Abschnitt 6). Die Werte werden **nicht kompensiert** - die
Entscheidungen sind gegen kleine Fehler unempfindlich.

`dcOffsetNorm` misst den Gleichanteil des **rohen** Pulsfensters (nicht des
bandgefilterten Slices): ein Geraete-Offset erscheint dort als
Gleichanteil, waehrend der Puls selbst im Slice auf 0 Hz liegt.

---

## 8. Grenzen (bewusst, dokumentiert)

1. **Rand-Symbole.** Das Analysefenster endet am Puls-Support (25 % der
   Huellkurve). Am Anfang und Ende fehlen die Flanken der
   RRC-Impulsantwort des jeweiligen Nachbarsymbols; diese
   Intersymbolinterferenz ist aus dem Slice nicht rekonstruierbar. Bei
   QAM256 sind deshalb typischerweise das erste und die letzten beiden
   Symbole fehlerhaft, bei QPSK/QAM16 selten. Loesung: die ersten und
   letzten 2-3 Symbole verwerfen (wie in der Testsuite, `kGuardSym = 3`).
   Ein weiteres Pulsfenster hilft nicht (nachgemessen: +0.2 dB EVM, aber
   mehr Rauschen).
2. **QAM256 braucht SNR.** Der Abstand benachbarter Punkte ist
   `2*sqrt(3/(2*(M-1)))` = 0.153 fuer M = 256; bei 30 dB MER (3.2 % EVM)
   plus der systematischen EVM-Untergrenze von ~3 % bleibt wenig Marge.
   Empfehlung: QAM256 erst ab ~30 dB SNR demodulieren (die Klassifikation
   selbst ist ab ~20 dB stabil).
3. **Sehr kurze Pulse.** Symbolrate aus der zyklischen Linie braucht
   Symbole: ab ~30 Symbolen ist sie besser als 1 %, bei ~120 Samples
   (wenige Symbole) koennen es mehrere Prozent sein - die
   Symbolpositionen driften dann ueber den Puls. Fuer solche Bursts
   `ClassifierConfig::shortPulseProfile()` verwenden und die
   Pulslaenge im Auge behalten (Test 20).
4. **OFDM braucht Symbole je Traeger.** Die blinde Phasen- und
   Pegelschaetzung je Traeger lebt von der Statistik ueber die
   OFDM-Symbole: ab ~8 Symbolen ist QPSK sicher, 16-QAM braucht ~16,
   64-QAM ~32-64 (gemessen). Bei 4 Symbolen ist das Ergebnis nicht
   belastbar. Ausserdem: 64- und 256-QAM sind ohne Piloten nicht
   unterscheidbar (256 nur ueber die Option), und einzelne Traeger unter
   dem Rauschboden gelten als nicht belegt und fehlen in der Bitfolge
   (`subcarrierIndex` nennt den Traeger je Symbol).
5. **CW/Chirp/Radar-Codes ohne Bits.** Diese Arten haben keine
   bitdefinierte Modulation; `demodulate` liefert `valid == false`.
   Parameter (Frequenz, Phase, Hub, Code-Phasen) gibt es vollstaendig.
6. **Einschwingphase nur im Pulsfenster.** Erkannt und verworfen wird, was
   im analysierten Pulsfenster liegt; den tiefsten Teil des Einlaufs
   schneidet die Pulsdetektion (25 %-Huellkurvenschwelle) ohnehin ab. Bei
   einem Einlauf ueber mehr als ein Viertel des Pulses wird nichts verworfen
   (Sicherung gegen zu grossen Schnitt), und bei FSK2 ist eine
   Amplituden-Einschwingphase physikalisch nicht messbar (konstante
   Huellkurve). Was verworfen wurde, steht in `transientSymbols`; die
   Feinstruktur (z. B. ein Einlauf von weniger als einem Symbol) ist nicht
   aufloesbar.
7. **Kein Entzerrer.** Es gibt keinen Kanalentzerrer (nur die
   matched-filter-basierte Skalierung). Frequenzselektiver Schwund
   innerhalb des Pulses verzerrt die Konstellation; die robuste
   Nachregelung faengt langsame Amplituden-/Phasendrift ab, keine
   Mehrwegeausbreitung.
7. **Rolloff nur als Schranke.** `excessBandwidth = bw/Rs - 1` ist eine
   obere Schranke (die detektierte Bandbreite enthaelt Masken-Waechter);
   der tatsaechliche RRC-Rolloff wird nicht geschaetzt. Die
   matched-Filter-Formung nutzt `ClassifierConfig::mfAlpha`.
9. **`snrDb` ist der Detektions-SNR.** Er stammt aus dem Band-/Rauschboden-
   Verhaeltnis und kann (z. B. bei OFDM mit vollem Band) sehr gross werden.
   Der belastbare Qualitaetswert fuer PSK/QAM ist `merDb`/`snrSymbolDb`.

---

## 9. Typische Fehlerbilder und Abhilfe

| Symptom | Ursache | Abhilfe |
|---|---|---|
| `pm.valid == false` bei PSK/QAM | Puls zu kurz (`n < minAnalyzeLen`), keine Ratenlinie, zu wenig Symbole | `shortPulseProfile()`, laengeren Puls analysieren |
| `dm.symbolIndex` konstant/duenn | falsche Symbolrate (sehr kurzer Puls) oder Puls falsch klassifiziert | `PulseResult` pruefen, laengeren Puls verwenden |
| EVM ~30-50 % bei QAM | Grossphase nicht gefunden (z. B. Puls zu kurz fuer das Potenzgesetz) | laengere Pulse, `maxIterations` erhoehen |
| Bits systematisch invertiert/permutiert | Phasenambiguitaet | `DemodOptions::ambiguityIndex` (Abschnitt 6) |
| `barker.valid == false` | Barker-Matched-Filter (eigene API) grenzwertig | Parameter/Demodulation nutzen - sie haengen nicht davon ab |
| EVM 100 %+ | Demodulation auf falscher Modulationsart (Stufe 2 falsch) | Klassifikation pruefen (`confidence`, `MODULATIONEN.md`) |

---

## 10. Tests

Die Szenarien 28, 29, 30 und 31 in `tests/test_main.cpp` pruefen:

* Parameter (Ordnung, Symboltakt, Traeger, Symbolzahl) und Symbole/Bits
  gegen die **gesendete** Folge - mit einer vom Test unabhaengig
  implementierten Gray-Referenz, d. h. auch die Bit-Zuordnung selbst wird
  geprueft.
* Robustheit: Pegel 1e-3/1e3, konstante Phase, Resttraeger, Oversampling
  4/16, negative Frequenzlage, 15 dB, Fading, NaN-Dropout.
* FSK2-Bits, Barker-Chips, CW-, OFDM-, Chirp- und Frank-Parameter,
  `analyzeAll`, Nullzeiger/`Unknown`/float-Pfad.
* OFDM-Bitpfad (Szenario 30): Untertraeger-Entzerrung, Ordnungserkennung und
  Bits gegen die **gesendeten** Punkte.
* Einschwingphase (Szenario 31): Erkennung und Verwerfen mit AGC-Einlauf
  (auch bei 8 dB), Gegenprobe mit sauberen Pulsen (duerfen nicht beschnitten
  werden), `detectTransient = false`, OFDM-Zeilen und die Obergrenze
  "hoechstens ein Viertel". Die Ausrichtung wird dabei eng um die gemeldete
  Symbolzahl gesucht (+/-2) - die Meldung muss die Bitfolge selbst erklaeren.

Ausfuehren:

    cmake -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build
    ./build/iqclassify_tests

Die Ausgabe enthaelt je Fall die gemessenen Werte (sps, Traeger, Traeger-
fehler, Symbolzahl, Fehler, EVM, MER), so dass Abweichungen sofort
erkennbar sind.
