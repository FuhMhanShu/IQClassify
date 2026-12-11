# Methodik

Alle Algorithmen und Schwellwerte wurden in einer ausführbaren
Referenzimplementierung (Python) gegen simulierte Signale kalibriert und
anschließend elementweise nach C++ portiert. Die Testsuite (tests/) deckt
die Kalibrierungskonfigurationen ab.

Verallgemeinerung: alle Frequenzen sind fraktional zur Abtastrate (fs = 1).
Die Pipeline läuft in fünf Phasen, beginnend mit der spektralen
Kanalisierung.

Ueberblick ueber die Reihenfolge, einschliesslich der Empfaengerstufen, die
das Signal *vor* der Merkmalsberechnung veraendern koennen (jede gesetzte
Korrektur wird im Ergebnis protokolliert, siehe `PulseResult`):

```
Puffer
  -> Kanalisierung                       (adaptiv um die Energiebereiche)
  -> Impuls-Begrenzer (despike)          je Segment
  -> Phase 0  Pulssegmentierung          Energie, Bruecken fuer Aussetzer
  -> Phase 1  Banddetektion + Extraktion Sweep-Bruecke, Basisband-Slice
  -> Phase 2  Merkmale
  -> Phase 3  Stufe 1 (grobe Klasse)
  -> Phase 4  Stufe 2 (Modulationsart)   inkl. zyklischer Evidenz (Q_2/Q_4,
                                         bedarfsgesteuert) und IQ-Bildkorrektur
     |- Rueckfall Traegerdrift-Autofokus (nur wenn unbefriedigend)
     |- Rueckfall Mehrweg-Entzerrung     (Opt-in, Default aus)
  -> Lokalisierung (Zeit, Frequenz)
  -> Nachbearbeitung: Nebenemissionen, Zwillinge
  -> Sortierung (dokumentierter Vertrag)
  -> Burst-Fusion                        (Zusatzinformation, aendert die
                                         Einzelentscheidung nicht)
```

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
- `classify` segmentiert zunächst den gesamten Puffer zeitlich und führt
  die Banddetektion je Segment durch. Jedes (Segment, Band)-Paar wird auf
  das Basisband gemischt und optional dezimiert. Lokalzeit wird als
  absoluter Segmentanfang + lokale Zeit ×D zurückgerechnet; der
  Segmentanfang wird nicht auf ein globales D-Raster gerundet.
  Frequenz = Kanalmitte + lokal/D zyklisch. Bei D > 1 werden die
  sample-basierten Schwellwerte der Folgestufen durch D geteilt
  (`scaleForDecimation`).

Weil die Kanäle sich um die Energiebereiche legen, bleibt ein breitbandiger
Puls (z. B. Chirp mit Hub 0.40) in einem einzigen Kanal und wird nicht in
Kanal-Fragmente zerlegt. Die öffentliche Schnittstelle
(`Channelizer::channelize`) liefert die Kanal-Basisbänder direkt.

## Empfaengerfunktion: Impuls-Begrenzer (vor Phase 0)

Ein Zuend-, ESD- oder Schaltimpuls ist ein bis wenige Samples langer
Ausreisser und **nicht bandbegrenzt**. Er verfaelscht gleichzeitig drei
Dinge: die Huellkurvenstatistik (CV/PAPR, also die OFDM-Entscheidung), das
Spektrum (Bandbreite, Bandaufteilung, SNR) und die Momentanfrequenz
(Chirp-Entscheidung). Gemessen ohne Gegenmassnahme (9 Standardklassen,
4 Impulse der Breite 4 mit dreifachem Effektivwert, 20 dB SNR): **1 von 18
Faellen** wurde richtig klassifiziert (QPSK -> QAM256, Frank8 -> Chirp,
FSK2 -> zwei Pulse).

`detail::despike` laeuft deshalb **je Segment vor der Banddetektion** (also
vor allem, was analytisch aus dem Zeitsignal folgt) und interpoliert I und Q
linear zwischen den Nachbarn eines kurzen Laufs. Das ist die physikalisch
richtige Rekonstruktion: das Nutzsignal ist bei sps >= 4 ueberabgetastet,
ein Stoerimpuls von wenigen Samples liegt also innerhalb seiner Bandbreite,
und ein Empfaenger-Blanker macht genau diese Interpolation. Sie erhaelt
Betrag **und** Phase - ein blosses Herunterziehen des Betrags laesst die
(vom Impuls bestimmte) Phase stehen und zerstoert bei PSK/QAM genau die
Information (gemessen: Barker13 und Frank8 brachen damit zusammen).

Ein Lauf wird nur korrigiert, wenn **alle** Bedingungen halten:

| Bedingung | Zweck | Wert |
|---|---|---|
| `env[i] > despikeRatio * median(env)` | Ausreisser gegen den lokalen Median | 3.0 |
| Lauf <= `despikeMaxRun` | breite Ausreisser sind ein *anderes Signal*, kein Impuls | 8 Samples |
| `runMax > despikeRatio * nbMax` | Plateau-Abgrenzung: ein geclippter Verlauf hat **ausserhalb** des Laufs dieselbe Amplitude | - |
| Schulter-Symmetrie | der Lauf steht *mitten* im Signal, nicht an einer Pulsflanke | 0.25 (-12 dB) |
| Umgebung ueber dem Rauschboden | reine Rauschspitzen sind keine Impulse | +6 dB |

Die **Schulter-Symmetrie** ist die nichttiviale Bedingung. Eine Pulsflanke
sieht fuer das Median-Kriterium genauso aus wie ein Ausreisser (die
Fensterhaelfte ausserhalb des Pulses zieht den Median nach unten), hat aber
zwei voellig ungleiche Schultern: Signal davor, Rauschen danach. Ohne diese
Bedingung wurde bei einem 280-Sample-Barker-7 die fallende Flanke als Impuls
"repariert" (Interpolation vom letzten Puls- auf das erste Rauschsample) und
der Code zerstoert: `BarkerCode` -> `BPSK`.

Gemessen wird die Schulter als **Maximum ueber je `despikeWin` Samples** vor
und hinter dem Lauf, nicht als einzelner Nachbarwert - ein einzelner
Nachbar kann selbst Teil des Impulses oder ein Fading-Einbruch sein. Mit
Einzelwert-Schultern und -6 dB brachen die Impulsstoerungen von 36/36 auf
18/36 ein; mit Fenstermaximum und -12 dB bleiben sie vollstaendig erhalten,
waehrend eine Pulsflanke (Schultern ~30 dB auseinander) unangetastet bleibt.

Die **Rauschboden-Bedingung** verhindert, dass der Begrenzer Rauschen
"repariert". In Rauschen ueberschreiten rund 0.2 % der Samples das Dreifache
des lokalen Medians (Rayleigh: `P(|n| > 3*med) = exp(-9 ln2) = 0.002`). Das
ist statistisch normal und darf nicht angetastet werden: gemessen kippte
genau daran ein Barker-7-Puls (Konfidenz 0.79 -> 0.90, aber falsche Klasse),
nachdem zwei *Rausch*spitzen im Segmentvorlauf interpoliert worden waren.
Nur wenn die Umgebung des Laufs mindestens `despikeFloorDb` (6 dB) ueber dem
Amplituden-Rauschboden des Puffers (`sqrt(noiseFloor)`) liegt, ist der Lauf
ein Stoerimpuls **auf** einem Puls.

Wirkung (9 Standardklassen, 2 Seeds, 20 dB, Ziel: genau ein Puls mit
richtigem Label): 133/216 (62 %) ohne Begrenzer, **162/216 (75 %)** mit
Begrenzer; die beiden Impulsarten gehen von 1/18 bzw. 5/18 auf **18/18**.
Kosten: +6.6 % Laufzeit (gemessen, 522k Samples, 62 Pulse, threads=1:
229.8 ms -> 244.9 ms), weil pro Segment ein gleitender Median ueber die
Huellkurve laeuft.

**Dokumentierte Grenzen**:
- besteht der Puffer ausschliesslich aus Signal (kein Stilleanteil),
  schaetzt `noiseFloor` den Boden aus dem Signal selbst; dann unterbleibt
  die Impulsreparatur (kein Schaden, aber auch kein Nutzen),
- ein Impuls direkt an der Pulsflanke (innerhalb `despikeWin` Samples) wird
  bewusst nicht repariert, weil er von der Flanke nicht unterscheidbar ist,
- ein *breiter* Stoerimpuls (> `despikeMaxRun`) bleibt stehen: er ist von
  einem zweiten Emitter im selben Band nicht zu unterscheiden.

## Empfaengerfunktion: Traegerdrift-Autofokus (nach Phase 4, als Rueckfall)

Ein Oszillator, der waehrend des Pulses einschwingt, ein Sprung der
Frequenzsynthese oder die Doppler-Rate eines bewegten Ziels erzeugen eine
*lineare Frequenzrampe* ueber den Puls. Fuer die Klassifikation ist sie
verheerend, obwohl ihr Hub winzig ist: bei BPSK/QPSK ist der Empfaenger auf
einen **konstanten** Traeger kalibriert, die Phasenfaltung `f2`/`f4` bricht
ein, und der Puls faellt auf "konstanter Modulus ohne Faltstruktur"
(`Unknown`). Gemessen (9 Standardklassen, 20 dB, 4 Seeds): mit Hub 0.001 sinkt
die Trefferquote von 96 % auf 67 %, mit Hub 0.004 auf 50 % — BPSK/QPSK/QAM64/CW
gehen dabei vollstaendig verloren (0/4).

Warum man die Rampe nicht einfach per Regressionsgerade schaetzt: die
Steigung der Momentanfrequenz ist *strukturell* zu ungenau. Der Rauschboden
der Kleinste-Quadrate-Steigung liegt bei etwa 5e-7 Zyklen/Sample²; ueber 3700
Samples ergibt das eine akkumulierte Phase von

```
pi * 5e-7 * 3700^2  ~ 21 rad
```

also viele volle Umdrehungen. Eine Korrektur auf dieser Basis wuerde das
Signal **zerstoeren**. Der Empfaenger braucht die Rate auf etwa 5e-10 genau.

`detail::autofocusChirpRate` findet sie kohaerent, ohne die Phase zu
entpacken:

1. **Dezimieren** auf hoechstens 256 Punkte (erlaubt, weil das Guetemass ein
   *Verhaeltnis* von Summen ist; die Skalierung der Rate muss dabei mit
   `stride²` korrigiert werden, sonst sucht der Autofokus an der falschen
   Stelle).
2. **Guetemass** `focusMetric` = Maximum der zyklischen Momente 2. und 4.
   Ordnung (siehe naechster Abschnitt). Es ist genau dann maximal, wenn
   Resttraeger *und* Chirprate entfernt sind: BPSK wird ueber Q_2 scharf,
   QPSK/QAM ueber Q_4.
3. **Grobraster** in der Rate, Schrittweite feiner als `1/n²` (die Hauptkeule
   des Guetemasses ist nur etwa `1/n²` breit; mit Schrittweite `1/n²` blieb
   die Haelfte der gedaempften BPSK-Pulse unentzerrt, Kohaerenz 0.35..0.64
   statt 0.99). Das Raster wird um **0** zentriert, *nicht* um die
   LS-Schaetzung — die streute gemessen bis 4.6e-6 und lag damit daneben.
4. **Bisektion** (12 Schritte) auf der Hauptkeule.

Eingriff (in `processSlice`): der Rueckfall laeuft nur, wenn das Ergebnis
unbefriedigend ist (`Unknown` oder Score < `autofocusMinConf`) und nur fuer
Pulse ab 64 Samples. Er entfernt zuerst denselben Resttraeger, den die
Merkmalsextraktion bestimmt (die zyklische Kohaerenz ist gegen eine
*konstante* Phasendrehung invariant, nicht gegen einen Resttraeger: bei m = 4
loescht ein Resttraeger von 1e-4 ueber 3700 Samples bereits 1.5 Umlaeufe des
Terms y^4 aus). Danach wird die gefundene Rate auf das **unveraenderte**
Signal angewandt, die Merkmale werden neu berechnet, und das Ergebnis wird nur
ersetzt, wenn es besser ist (Score, und nicht `Unknown`).

Gemessen ueber die Stoerachsen (12 Klassen, 4 Seeds): Hub 0.001 von 32 auf 42
Treffer, Hub 0.004 von 24 auf 39; BPSK und QPSK sind danach jeweils 4/4.

**Dokumentierte Grenze**: der Autofokus wirkt auf *konstantmodulierte*
Signale voll und auf amplitudenmodulierte (QAM) nur teilweise — QAM64 unter
Hub 0.004 bleibt bei 2/4 (Verwechslung mit QAM256). Unmodulated (CW) kann
nicht profitieren, weil der Ton-Pfad vor Stufe 2 abkuerzt.

## Zyklostationaere Evidenz (Q_2/Q_4)

Das zyklische Moment m-ter Ordnung

```
Q_m = max_f | sum_n s[n]^m * exp(-j*2*pi*f*n) | / sum_n |s[n]|^m
```

misst direkt die **Konstellationssymmetrie**: es ist 1 fuer ein Signal, dessen
m-te Potenz eine Spektrallinie hat (BPSK: s² ist reell, CW: s selbst),
und ~0 fuer amplituden- und phasenverteilte Konstellationen. Das Maximum ueber
`f` macht das Mass invariant gegen Resttraeger, Phasendrehung,
Amplitudenskalierung und Taktfehler. Gemessen bei 20 dB:

| Klasse | Q_2 | Q_4 |
|---|---|---|
| BPSK | 0.95 | 0.97 |
| QPSK | 0.12 | 0.63 |
| QAM16 | 0.15 | — |
| QAM64 | 0.16 | 0.29 |
| CW | 0.99 | — |

Die Trennung ist gross, deshalb wirkt Q_2/Q_4 als **zusaetzliche** Evidenz
neben der Phasenfaltung (die auf den entpackten Phasen arbeitet und einen
sauber entfernten Resttraeger sowie intakte Symbolgrenzen braucht):

* BPSK-Evidenz: `Q_2 > tCyc2` (0.55), zusaetzlich `k42 > tCycK42Min` (1.2) —
  ohne das Kumulanten-Gate wuerde CW (k42 ~ 1) als BPSK gelten.
* QPSK-Evidenz: `Q_2 < tCyc2Low` (0.35) **und** `Q_4 > tCyc4` (0.50) **und**
  konstante Huellkurve. Ohne das Huellkurven-Gate wurde geclipptes QAM256
  (Q_2 = 0.16, Q_4 = 0.29, k42 ~ 1.4) als QPSK gemeldet (gemessen: 4/4 -> 0/4
  unter Clip 0 dB und Kompression).

**Aufwand (wichtig)**: jedes Moment kostet ein FFT ueber die ganze Pulslaenge.
Unbedingt berechnet kostete das gemessen **80 % der Gesamtlaufzeit** des
2-Mio-Sample-Benchmarks (12 ms -> 21.7 ms). Die Auswertung ist deshalb
**bedarfsgesteuert**: sie laeuft nur, wenn das Moment die Entscheidung
ueberhaupt aendern kann — d. h. wenn der Zweig nicht schon durch die
Phasenfaltung entschieden ist und `k42` im PSK-Bereich liegt. Die Bedingungen
sind exakt die der Entscheidungszweige; es aendert sich kein Ergebnis, nur der
Aufwand (gemessen: kein Laufzeitunterschied mehr zum Stand vor der Stufe).

## Empfaengerfunktion: IQ-Bildkorrektur (in der QAM-Ordnungsbestimmung)

Eine Verstaerkungs-/Phasenabweichung zwischen I- und Q-Zweig ist eine
*widely-lineare* Verzerrung `y = x + alpha*conj(x)`: das Spiegelbild des
negativen Frequenzanteils liegt dann im Band. Fuer die
ordnungsbestimmende Konstellation (QAM >= 16, rotationssymmetrisch) ist
`alpha` direkt messbar und exakt herausrechenbar:

```
alpha = E[y^2] / (2 * E[|y|^2]),     y' = (y - alpha*conj(y)) / (1 - |alpha|^2)
```

Der Faktor 2 ist wesentlich: fuer eine zirkulaere Konstellation
(`E[x^2] = 0`) gilt `E[y^2] = 2*alpha*E[|x|^2]`. Der naheliegende Schaetzer
`E[y^2]/E[|y|^2]` liefert also den **doppelten** Koeffizienten, und die
Korrektur fuegt ein Bild ein statt es zu entfernen (gemessen: QAM16 unter
IQ-Imbalance fiel dadurch von 4/4 auf 1/4).

Der *Stichproben*-Wert von `E[y^2]` ist selbst bei ideal zirkulaerem Signal
nicht null, sondern streut mit ~1/sqrt(N) (rund 0.05 bei 400 Symbolen).
Deshalb wird erst ab `qamImageMinAlpha` (0.12) korrigiert — ohne diese
Schwelle verschiebt die Korrektur auch saubere Signale und die
Ordnungsentscheidung kippt (gemessen: QAM16 unter IQ-Imbalance 4/4 -> 0/4,
sauberes QAM64 4/4 -> 1/4). Gemessener Nutzen: IQ-Achse 39 -> 43 Treffer.

## Empfaengerfunktion: Mehrweg-Entzerrung (Opt-in, standardmaessig AUS)

Ein Echo ist ein zweiter Pfad mit Verzoegerung `d` und komplexem Pegel `c`:
`h(z) = 1 + c*z^-d`. Im Empfaenger ist das eine Intersymbolinterferenz und
zerstoert die Konstellation.

**Schaetzung.** Die normierte Autokorrelation

```
r[k] = |sum_n y[n]*conj(y[n-k])| / sum_n |y[n]|^2
```

hat fuer ein bandbegrenztes moduliertes Signal nur innerhalb etwa einer
Signalkohaerenzlaenge Energie; ein Echo erzeugt darueber hinaus einen Peak bei
`k = d`. **Entzerrung**: die exakte Inverse des Zwei-Pfad-Kanals ist die
geometrische Reihe `1/(1 + c*z^-d) = sum_m (-c)^m z^(-m*d)`, die fuer
`|c| < 1` konvergiert (bei `|c| = 0.5` ist nach 6 Gliedern der Rest unter
2 %). Das ist eine *nicht iterative*, deterministische FIR-Entzerrung (kein
LMS/CMA) und damit reproduzierbar.

**Zwei Tore, ohne die die Stufe schaedigt.** Der naheliegende Ansatz "nimm den
groessten Peak" ist bei modulierten Signalen strukturell falsch, weil die
Modulation *selbst* autokorreliert ist. Gemessen auf sauberen Signalen:

| Signal | Peak | \|rho\| | Ursache |
|---|---|---|---|
| sps4-FSK2 | k = 3 | 0.526 | Pulsform-Hauptkeule |
| barker-11 | k = 3 | 0.765 | Pulsform-Hauptkeule |
| barker-7 (5 Perioden) | k = 56 | 0.766 | Code-Periode (7 Chips x 8) |

Die Entzerrung beschaedigte diese Pulse (barker-7 -> QPSK, sps4-FSK2 -> QPSK,
barker-11 verlor die Code-Erkennung). Zwei physikalisch hergeleitete Tore
trennen Echo und Selbstaehnlichkeit:

1. **Obere Schranke `echoMaxRho` (0.52)** aus der Zwei-Pfad-Algebra. Fuer
   `y[n] = x[n] + c*x[n-d]` mit mittlerer Leistung `s²` und unkorreliertem `x`
   gilt `r_y(d) = c*s²` und `E|y|² = s²*(1+|c|²)`, also

   ```
   |rho| = |c| / (1 + |c|^2)  <=  0.5        (Maximum bei |c| = 1)
   ```

   Ein Peak **oberhalb** von 0.5 kann daher kein Echo mit `|c| <= 1` sein — er
   stammt zwangslaeufig aus der Selbstaehnlichkeit (wiederholter Code,
   periodische Huellkurve).
2. **Untere Schranke `echoCoherenceGap` (1.0)** aus der Fourier-Dualitaet.
   Belegt ein Signal die Bandbreite `B`, so hat seine Autokorrelation ihr
   erstes Minimum bei `k = 1/B` (Rechteck-PSD: `sin(pi*B*k)/(pi*B*k)`). Fuer
   `k < 1/B` ist der Verlauf allein durch die Pulsform bestimmt und traegt
   keine Kanalinformation. Bei den RRC-Pulsen der Suite (sps 8, alpha 0.25 ->
   `B = 0.156`) ist das `d >= 7` Samples.

**Modellwahl statt Einzelmaximum.** Der Pulsform-Peak ist typisch *groesser*
als der Echo-Peak (rho(3) = 0.53 gegen rho(8) = 0.40), ein
Einzelmaximum-Verfahren waehlt also immer die Pulsform. `estimateEchoCandidates`
liefert deshalb alle plausiblen Kandidaten (lokale Maxima ausserhalb der
Kohaerenzlaenge mit rho im Fenster, nach rho sortiert, deterministisch), und
`processSlice` probiert bis zu `echoCandidates` (3) der Reihe nach durch; der
erste, dessen Entzerrung das Ergebnis verbessert, wird genommen. Fuer den
Lag, der das Maximum im Pulsform-Bereich hat, wird bewusst **nicht** auf den
naechstbesten ausgewichen: bei einem P1-Code (M=8) wurde dadurch eine Korrektur
auf einen zufaelligen Nebenpeak angewandt und die Subtyp-Erkennung fiel von
3/3 auf 2/3.

**Messung und Default.** Die Stufe *funktioniert* (der Test `corr-echo` und die
Familie `empfaenger-korrektur` belegen, dass sie z. B. einen P1-Code unter
Echo bei 20 Samples korrigiert), aber ihr Nutzen auf der Breite ist null:
ueber 476 Pulse aller Stoerachsen feuerte sie dreimal (jeweils OFDM), und in
allen drei Faellen war das Ergebnis ohne sie dasselbe. Zugleich kostet sie
gemessen **27 % Laufzeit** (410 ms -> 300 ms auf dem 2-Mio-Benchmark). Sie ist
deshalb **standardmaessig aus** (`echoEqualize = false`) und als Opt-in
dokumentiert. Das ist dieselbe Vorgehensweise wie beim Begrenzungsmodell der
QAM-Ordnung (siehe `qamClipModel`): die Mathematik steht, der gemessene
Nutzen traegt den Default nicht.

**Dokumentierte Grenze**: ein Echo von genau einer Symbollaenge ist
grundsaetzlich nicht nachweisbar — es liegt innerhalb der
Autokorrelations-Hauptkeule des Nutzsignals (rho = 0.974/0.938/0.880 bei Lag
1/2/3, monoton fallend, kein lokales Maximum). Nur laengere Echos sind
korrigierbar.

## Phase 0: Pulssegmentierung (Energie)

- Blockenergie über 64-Sample-Fenster (Default), mit einem ggf. kürzeren
  letzten Block. Die mittlere Leistung wird durch die tatsächliche
  Blocklänge geteilt. Nicht-endliche I/Q-Samples werden vollständig als
  Null gewertet, bleiben aber Teil der Blockdauer. Beide Segmenterstufen
  verwenden dieselbe Energieroutine.
- Rauschboden per Minimum-Statistik: Median je 16-Block-Gruppe, Minimum
  über alle Gruppen. Gruppen mit exakter digitaler Stille
  (Median <= 1e-20) werden übersprungen; sie würden den Boden auf null
  drücken.
- Hysterese 8 dB (Ein) / 5 dB (Aus) über dem Boden, Sicherheitsrand 64
  Samples, Mindestpuls 400 Samples.
- Die Detektion läuft intern auf dem **Blockraster** (`[startBlock,
  endBlock)`) und wird erst nach dem Verschmelzen in Samples umgerechnet.
  Nur so ist die Lücke zwischen zwei Segmenten exakt bekannt: auf dem
  Raster ist sie `(startBlock - endBlock) * segWin`, unabhängig davon, ob
  ein Sicherheitsrand am Pufferanfang abgeschnitten wurde.
- **Aussetzer-Brücke**: Segmente mit einer physikalischen Lücke bis
  `segBridgeSamples` (Default 256 Samples) werden verschmolzen. Ein kurzer
  Einbruch bis auf den Rauschboden — ein Interferenz-Blanking, ein
  Fading-Notch, ein ADC-Dropout — ist **kein Pulsende**; ungebrückt
  entstehen aus einem Puls
  mehrere Fragmente, die einzeln und dann falsch klassifiziert werden
  (gemessen: ein 150-Sample-Loch in einem 4000-Sample-Chirp ergab
  QAM256/Unknown/Chirp statt eines Chirps).
- Die Mindestlänge (`minPulseLen`) wird **nach** dem Verschmelzen geprüft:
  zwei 250-Sample-Fragmente eines gebrückten Pulses sind zusammen ein
  gültiger Puls.
- Die Brücke ist eine feste Länge, **keine Quote der Pulslänge**: eine
  Quote würde bei langen Pulsen echte Pulsfolgen (PRI rund 1000 Samples)
  verschmelzen.

## Phase 1: Banddetektion und Basisbandextraktion

Die FFT-Bandmaske verwendet ganzzahlige Bin-Grenzen. Bei der öffentlichen
`extractPulse`-Schnittstelle wird eine eventuelle Differenz zwischen der
Bandmitte der Maske und der Sub-Bin-Mittenfrequenz des Pulses durch eine
komplexe Restrotation korrigiert. Dadurch verwenden die nachgelagerten
Analysefunktionen exakt dieselbe Frequenzreferenz wie `centerFreqRefined`;
ein bin-genauer CW mit absichtlich nicht-bin-genauer Referenz wird bis
auf numerische Rundung korrekt rückgemischt.


Detektion: gleitende Hann-gefensterte Detektions-FFTs (Fensterlänge bis
4096, 50 % Überlappung), per-Bin-Maximum über alle Teilfenster. So
erscheint jeder Puls mit voller Stärke, unabhängig von seiner Position im
Segment. Bänder sind zusammenhängende Bereiche über dem Rauschboden in
zyklischen Koordinaten ab dem jeweils stillsten Bin.

Bandkriterien: Flanke 12 dB, Peak 16 dB, Mittel 9 dB über Boden;
Mindestbreite max(8, nft/512) Bins; Lücken <= max(4, nft/512) Bins
verschmelzen. Schmale starke Bänder (Peak > Boden + 31 dB) umgehen die
Breiten-Grenzen (CW-Ton). Eine Low-SNR-Brücke verschmilzt zwei Läufe,
wenn das mittlere PSD in der Lücke noch mindestens 6 dB über dem Boden
liegt (dort ist Signal, kein Rauschen).

**Sweep-Brücke** (`chirpBandBridge`): Ein breiter Chirp durchläuft
während des Pulses einen ganzen Frequenzbereich. Fällt er zwischendurch
aus, fehlt im Max-Hold-Spektrum genau der Bereich, den der Sweep während
des Aussetzers durchlaufen hätte. Die Lücke ist echtes Rauschen, die
Low-SNR-Brücke greift also nicht, und der eine Emitter zerfällt in zwei
frequenzbenachbarte Bänder (gemessen: 4000-Sample-Chirp, bw 0.40, ein
150-Sample-Loch bei 10 dB SNR ergab drei Chirp-Pulse mit 0.21/0.05/0.13
Bandbreite). Ein Sweep ist aber **zeitlich geordnet**: seine Mittenfrequenz
wandert monoton. Eine kurze Zeit-Frequenz-Trajektorie (16 Hann-Block-FFTs,
zirkulärer Leistungsschwerpunkt je Block, über den Rauschboden-
Überschuss) misst genau das. Verschmolzen wird nur, wenn **alle** Kriterien
zutreffen: genügend gültige Blöcke und gleichsinnige Schritte (ein
einzelner Sprung zwischen zwei Emitterlagen zählt nicht), hoher Anteil
gleichsinniger Schritte (0.70), Mindestdrift (2 % von `nft`) und kein
Einzelschritt größer als die Hälfte der Drift. Zwei zeitgleiche Emitter
in getrennten Bändern und eine Pulsfolge im selben Segment haben eine
konstante Mittenfrequenz bzw. einen einzigen Sprung und bleiben getrennt.
Die Trajektorie wird nur gerechnet, wenn ein Segment mehr als ein Band hat;
die Kosten (16 kurze FFTs) sind gegenüber der Detektions-FFT
vernachlässigbar.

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
- Chirp-Fit: **robuste Geradenanpassung** (`robustLineFit`, IRLS mit
  Tukey-Biweight, c = 4.685, Skala = 1.4826 * MAD der Residuen) auf der
  geglaetteten f_inst (`finstSm`, gleitendes **Mittel** über ~n/32
  Samples, O(n)), hüllkurven²-gewichtet, mittlere 80 % des Pulses.
  Phasen-Entpackungssprünge, kurze Frequenz-Einbrüche und
  Amplituden-Notches (dort ist die Phase Zufall) bekommen Gewicht 0, statt
  die Gerade zu verbiegen. Ausgabe: r² (nur auf den Inliern, |Residuum| <=
  3 sigma), Hub/Bandbreite (`chirpSweep`), Hub absolut (`chirpSweepAbs`,
  greift wenn das Band die ganze Segmentbreite umfasst, z. B. Fallback-Band
  bei niedrigem SNR) und die **Stützmasse** `chirpInliers` (Anteil der
  Inlier an der gewichteten Gesamtmasse).
  - Warum ein gleitendes Mittel und kein Medianfilter: bei niedrigem SNR
    liegt die Momentanfrequenz oft nahe der Faltgrenze (Phaseninkremente
    dicht bei +-pi), die Werte häufen sich also an den Rändern. Ein
    Median bildet dann nicht den Erwartungswert, sondern verschiebt das
    ganze Kurvenprofil; gemessen brach das r² eines 0.40-Chirps bei 2 dB
    dadurch von 0.86 auf 0.58 ein. Der Mittelwert ist erwartungstreu,
    einzelne Ausreißer fängt der robuste Fit ab.
  - Was `chirpInliers` **nicht** leistet (Messung): FSK2, Frequenz-Treppen
    (Frank/P1/P2) und OFDM haben trotzdem ~1.00, weil die MAD-Skala des
    robusten Fits eine Zwei-Lagen-Streuung als „normal“ ansieht. Diese
    Signale trennt das r² (bei 20 dB gemessen: Frank8 0.24–0.26, FSK2
    0.01–0.04, CW 0.00–0.05, OFDM ~0.00, QPSK 0.05–0.07), unterstützt
    vom Hub. Der Inlieranteil verlangt, dass die Gerade den **Großteil des
    Pulses** erklärt (bei gestörten Chirps gemessen 0.76–0.99; sechs
    Notches à 160 Samples in 4000 Samples sind 24 % zerstörte Masse).
  Gefaltener Chirp (P3): Sägezahn-Erkennung über die größte positive
  Auslenkung der geglaetteten f_inst gegen den globalen robusten
  Geradenfit (eine Gerade hat dort nur Rauschen, eine Faltung die halbe
  Sprunghöhe); beide Hälften werden ebenfalls robust gefittet, und ihre
  Inlieranteile gehen mit ein.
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
4. Chirp: r² > 0.55 **und** Stützmasse >= 0.70 und (Hub > 0.50 der
   Bandbreite ODER Hub absolut > 0.06 cycles/sample); gefalteter Chirp
   (Sägezahn) analog mit r² > 0.50 je Hälfte: Frequenz-Pfad. Das
   zusätzliche R²-Kriterium ist die Stützmasse: ein robust gefitteter
   Zwei-Ton-Puls darf nicht als Gerade durchgehen. Das R² wurde von 0.65
   auf 0.55 gesenkt, weil ein Chirp mit mehreren Einbrüchen durch die
   Glättung Bestimmtheitsmaß verliert, obwohl die Steigung (und damit
   der Hub) robust stimmt (gemessen 0.53–0.63 bei bw 0.40, 6 dB SNR und
   vier Einbrüchen à 0.25).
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

## Nachbearbeitung der Pulsliste (transiente Nebenemissionen)

Ein Frequenz-Einbruch im Puls (Phasenrücklauf, Kerbfilter-Einschwingen,
Interferenz-Auslöschung) erzeugt für wenige Samples ein Signal auf einer
ganz anderen Frequenz. Die Banddetektion arbeitet mit Max-Hold und sieht es
mit vollem Pegel, also entsteht ein eigenes Band, ein eigener Slice und ein
zweiter „Puls“ — gemessen z. B. `Chirp/Unknown` bei einem Chirp mit
zwei Einbrüchen.

`suppressNestedTransients` (nach der Pulsliste, in beiden Pfaden) entfernt
einen Puls, wenn er **gleichzeitig**

1. mindestens `nestedSuppressDb` (2 dB) leiser ist als ein anderer Puls,
2. höchstens `nestedMaxLenFrac` (25 %) von dessen Länge hat und
3. zu mindestens `nestedOverlapFrac` (80 %) in dessen **grober**
   (Segment-/Crop-)Zeitlage liegt.

Alle drei Bedingungen sind nötig, weil jede für sich eine echte Szene
zerstört: nur Pegel würde den schwachen Puls der Pegel-Familie
verschlucken, nur Länge den Kurzpuls neben einem langen Puls, nur
Überdeckung die zeitgleichen Emitter in getrennten Bändern. Die
Längenbedingung ist die tragende (skalenfrei, gilt in beide Richtungen);
der Pegelabstand ist nur eine Eindeutigkeitsbedingung, weil die
SNR-Schätzung je Band selbst auf 1–2 dB genau ist. Die grobe Zeitlage
statt der feinen ist Absicht: die feine Lage ist eine Hüllkurven-Schwelle
und liegt bei Einbrüchen bis zu mehrere hundert Samples neben der groben.

**Dokumentierte Grenze**: ein echter zweiter Sender, der nur während eines
Viertels eines anderen Pulses, zu mindestens 80 % in dessen Zeitfenster und
nicht stärker als dieser sendet, wird als Nebenemission verworfen.

### Zeitgleiche Doppeldetektionen (Zwillinge)

Die Banddetektion ist ein Spektrum-Verfahren: sie kennt keine Zeit. Ein
stark gestoerter Puls (Clipping, 2-Bit-Quantisierung, sehr kurze
Impulsstoerungen, Intermodulation mit einem starken Nachbarton) hat im
Max-Hold-Spektrum mehrere Beulen mit tiefen Einbruechen. Der
Satelliten-Merge fasst sie nur zusammen, wenn die Luecke relativ zur
Bandbreite klein ist; zwei schmale, weiter auseinanderliegende Beulen
bleiben bewusst getrennt, damit zwei dicht benachbarte CW-Toene trennbar
bleiben. Dann entstehen aus **einem** Puls mehrere Ergebnisse mit
identischer Zeitlage und ueberlappender Frequenzlage.

Zwei getrennte Emitter koennen denselben (Zeit, Frequenz)-Bereich nicht
belegen - sie waeren im Spektrum nie als zwei getrennte Laeufe erschienen.
Ein solches Paar beschreibt also denselben Emitter.
`suppressCoTemporalTwins` entfernt den schwaecheren Partner, wenn

1. sich die groben Zeitlagen zu mindestens `twinOverlapFrac` (80 %) der
   kuerzeren Laenge ueberdecken,
2. die gemeldeten Frequenzbaender (inkl. Masken-Waechter) sich zu mindestens
   `twinBandOverlapFrac` (25 %) der schmaleren Bandbreite ueberdecken und
3. der schwaechere Partner entweder mindestens `twinConfGap` (0.30) weniger
   Konfidenz hat **oder** ein *Splitter* ist: seine Bandbreite betraegt
   hoechstens `twinSliverFrac` (25 %) der Bandbreite des starken Partners
   und er liegt mindestens `twinSliverSnrDb` (6 dB) unter ihm.

Die **Konfidenzbedingung** ist die tragende: echte zeitgleiche Emitter in
getrennten Baendern (QPSK neben CW, Chirp neben CW, QAM16 neben BPSK) haben
beide hohe Konfidenz und bleiben erhalten, ebenso ein stark geclippter
Traeger mit mehreren gleich starken Spektralprodukten. Nur der eindeutig
schwaechere Zwilling faellt weg - gemessen z. B. `Unknown conf=0.10`
neben `PCode conf=0.72` aus demselben P1-Puls (Fuzz-Szene der
Qualitaetsmatrix, Familie 22).

Die **Splitter-Bedingung** (Punkt 3, zweite Haelfte) deckt den Fall ab, in
dem die Konfidenz nicht trennt: das Umschalt-Splatter einer FSK erzeugt im
Max-Hold-Spektrum ein schmales Nebenprodukt am Bandrand, das mit 0.60 zu
0.80 nur 0.20 unter dem echten Puls liegt. Weil die Bandbreite hier
skalenfrei und eindeutig ist (ein Signal kann nicht 25 % seiner eigenen
Bandbreite belegen und trotzdem ein zweiter Sender sein) und der Pegel um
9.5 dB abfaellt, wird asymmetrisch entschieden: nur der schmale, schwache
Partner faellt weg - der breite, starke bleibt in jedem Fall stehen
(Regressionstest `twin-splitter`, Reproduktion in
`docs/TESTSZENARIEN.md`, Familie 12).

**Dokumentierte Grenze** (Konfidenz): zwei echte, zeitgleiche und
frequenzgleiche Emitter mit einem Konfidenzunterschied von mehr als 0.30
werden zu einem Puls zusammengefasst.

**Dokumentierte Grenze** (Splitter): ein echter schmaler Sender innerhalb des
Bandes eines zeitgleich sendenden, mindestens 6 dB staerkeren Breitbandpulses
wird als Splatter verworfen. Ein solcher Sender ist ohne weitere Information
nicht von Splatter zu unterscheiden: beide belegen denselben (Zeit,
Frequenz)-Bereich, und der schwache Pegel spricht in beiden Faellen fuer ein
Nebenprodukt.

## Entscheidungsscore, Ambiguitaet und Burst-Fusion

### Was `confidence` ist — und was nicht

`PulseResult::confidence` ist **keine** kalibrierte Wahrscheinlichkeit. Der
Wert entsteht in den Zweigen von Stufe 2 als von Hand gebauter, monotoner
Score aus Evidenzgroessen (Phasenfaltung, Kumulantenabstand, QAM-Levelabstand,
Chirp-R²) und ist nur *ordinal* zu lesen: "0.90 ist besser belegt als 0.60".

Messung auf 380 Faellen (12 Klassen x 8 Stoerachsen x 4 Seeds, 20 dB) gegen
die Wahrheit:

| Score-Band | Faelle | Treffer | Quote |
|---|---|---|---|
| < 0.40 | 48 | 27 | 56 % |
| 0.40 - 0.55 | 37 | 37 | 100 % |
| 0.55 - 0.60 | 27 | 24 | 89 % |
| 0.60 - 0.70 | 24 | 24 | 100 % |
| 0.70 - 0.85 | 33 | 32 | 97 % |
| >= 0.85 | 211 | 182 | 86 % |

Das Ergebnis ist **nicht monoton**: das Band >= 0.85 ist *schlechter* als die
Baender darunter. Der Grund ist eine wichtige Eigenschaft des Verfahrens: der
Score misst die Evidenz **fuer die gewaehlte Hypothese**, nicht die
Wahrscheinlichkeit, dass sie die richtige ist. Die Fehler im oberen Band sind
* systematische Familienverwechslungen*, bei denen das Signal tatsaechlich wie
die andere Klasse aussieht:

| Klasse | erkannt als | Score | Ursache |
|---|---|---|---|
| Frank8 | Chirp | 0.90 | Vorrang der linearen Chirp-Evidenz |
| Barker13 | BPSK | 0.89 | Code-Schwelle knapp verfehlt |
| P1 | FrankCode | 0.95 | benachbartes Phasengesetz |
| QAM64 | QAM256 | 0.35 | Dichte-Fallback (niedriger Score) |

Konsequenz fuer den Entwurf: ein Score allein kann keine Verlaesslichkeit
liefern. Deshalb gibt es drei getrennte Angaben:

* `confidence` — ordinaler Score der gewaehlten Hypothese,
* `confidenceRaw` — derselbe Score **vor** den Empfaenger-Korrekturen (weicht
  nur ab, wenn eine Korrektur die Entscheidung getragen hat),
* `ambiguous` — die Marke "schwach belegt": Score < `ambiguousMinConf` (0.40)
  **oder** eine Korrektur wurde angewandt. Mit dieser Marke trennen sich die
  Baender sauber: `ambiguous = true` -> 74 % Treffer (81 Faelle),
  `ambiguous = false` -> 89 % (299 Faelle).

Zusaetzlich protokollieren `correctionDrift`, `correctionEcho` und
`correctionImageReject`, welche Empfaengerstufe das Signal veraendert hat —
fuer eine nachgelagerte Auswertung ist der Unterschied wesentlich, weil die
Korrekturen selbst Fehler einbringen koennen.

### Burst-Fusion (Mehrpuls-Auswertung)

Ein Radar- oder Burst-Sender strahlt Pulse *derselben* Modulationsart ab,
getrennt durch Sendepausen; der Empfaenger detektiert sie als einzelne Pulse.
Jeder Puls ist eine eigene, verrauschte Beobachtung derselben Groesse. Mehrere
unabhaengige Beobachtungen score-gewichtet zu mitteln ist der klassische
Diversitaetsgewinn.

Gruppierung: zwei Pulse gehoeren zur selben Gruppe, wenn sich ihre
Mittenfrequenz um hoechstens `burstFreqTol` (0.01, zyklischer Abstand
`min(|f1-f2|, 1-|f1-f2|)`) und ihre Bandbreite relativ
um hoechstens `burstBwTol` (25 %) unterscheiden. Beides ist die physikalische
Identitaet eines Senders (Oszillatorlage und belegtes Band). Die
**Modulationsart darf nicht** Kriterium sein — sonst koennte die Fusion genau
die Faelle nicht korrigieren, fuer die sie gedacht ist.

Auswertung: je Gruppe werden die Scores pro Klasse summiert, das Maximum
gewinnt (Gleichstand: mehr Einzelstimmen, dann die groessere Klasse —
deterministisch). `burstConfidence` ist der Anteil der Gewinner-Evidenz an der
Gesamtsevidenz der Gruppe (1.0 = einstimmig).

**Die Fusion ersetzt die Einzelentscheidung nicht.** `modulation` und
`confidence` bleiben die Messung des einzelnen Pulses; das Fusionsergebnis
steht daneben (`burstIndex`, `burstCount`, `burstModulation`,
`burstConfidence`). Ein Puls, der der Mehrheit widerspricht, wird als
`ambiguous` markiert — die unabhaengigen Beobachtungen der Gruppe stuetzen
seine Entscheidung nicht.

Gemessener Nutzen (215 Bursts aus 3 Pulsen, der mittlere gestoert, 12 Klassen x
6 Stoerarten x 3 Seeds):

| | Treffer |
|---|---|
| saubere Nachbarn (Einzelpuls) | 406/430 = 94.4 % |
| gestoerter Puls (Einzelpuls) | 172/215 = 80.0 % |
| **Fusionsergebnis der Gruppe** | **187/202 = 92.6 %** |

Die Fusion holt den gestoerten Puls also fast auf das Niveau der sauberen
Nachbarn (+12.6 Prozentpunkte).

**Dokumentierte Grenze**: gegen *systematische* Verwechslungen hilft sie nicht.
Sieht ein verzerrter Frank-Code aus wie ein Chirp, dann sieht ihn der
Klassifikator bei jedem Puls der Gruppe so — die Mehrheit bestaetigt den
falschen Befund, und die Fusionskonfidenz steigt sogar. Genau deshalb steht
das Fusionsergebnis neben der Einzelentscheidung statt an ihrer Stelle.

## Konfiguration

Jeder genannte Wert steht in `ClassifierConfig` (include/Config.hpp) und
ist dort mit seiner Bedeutung kommentiert. Eine Änderung erfordert eine
 erneute Validierung gegen die Testsuite.

## Validierung II: Qualitaetsmatrix (Stresstestsuite)

Die Hauptsuite prüft kuratierte Einzelfälle; die Qualitaetsmatrix
(`tests/test_quality.cpp`, `iqclassify_quality`) prüft Szenariofamilien über
Raster und Seeds und erzwingt Mindestquoten in der CI. Aktueller Stand:
**27 Familien, 858 Faelle, 807 Treffer**. Die Familien und die Begründung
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
- Segmentierung: ein NaN/Inf-Dropout verfälscht weder die Blocksumme noch
  die Rauschbodenstatistik; gegenüber denselben Null-Samples bleiben
  Segmentgrenzen und Detektion gleich. Ein Regressionstest legt dazu
  jeweils einen Dropout pro Energieblock an (8192 Samples, ein CW-Puls
  mit Störimpuls). Vor dem Impuls-Begrenzer werden die Segmentkopien
  sanitisiert, damit Inf-Dropouts die Reparatur nicht deaktivieren.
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

Ab `parallelMinSamples` Pufferlänge (Default 32768 Samples, konfigurierbar)
werden Segment-Detektion und die Verarbeitung der (Segment, Band)-Paare auf
`threads` Threads verteilt (Default automatisch min(hardware_concurrency, 8),
`threads=1` seriell); `Channelizer::channelize` parallelisiert die
Kanal-Extraktion. Die Schwelle ist konfigurierbar, weil die Thread-Startkosten
maschinenabhängig sind.

Ergebnisse sind threadzahl-unabhängig identisch, und zwar nicht nur nach der
Sortierung: jeder Arbeitsschritt schreibt in seinen eigenen Ergebnisvektor, die
Ausgabe entsteht durch Verketten in Arbeitsreihenfolge. Die frühere Lösung mit
Ergebnis-Buckets je Thread machte die Reihenfolge gleichwertiger Pulse (gleiche
Zeitlage, Frequenz und Länge) vom Zeitverhalten der Threads abhängig — die
Hauptsuite prüft den Vertrag jetzt explizit (Abschnitt 19, „parallel-forced“
und „parallel-default“). Messung: docs/PERFORMANCE.md.

## Numerische Reproduzierbarkeit

Die Entscheidungen fallen an Schwellen, die gegen simulierte Pulse kalibriert
sind. Damit dieselbe Eingabe bei jedem Compiler dasselbe Ergebnis liefert, wird
streng nach IEEE-754 ausgewertet und **ohne Floating-Point-Kontraktion**
(`-ffp-contract=off`, gesetzt in `CMakeLists.txt` und den `.pro`-Dateien):
GCC schaltet die Kontraktion in `-std=c++17` von sich aus ab, Clang nicht.
Kontrahiert (`a*b+c` als FMA) verschieben sich genau die knappen
Entscheidungen — bei Modulationsarten mit kleinen Abständen (Radar-Codes,
Empfänger-Korrekturen, Clipping) sichtbar.

Daraus folgt für die Aussagekraft: die Mindestquoten der Qualitätsmatrix sind
für diese Auswertung gemessen. Andere Numerik (Fast-Math, Kontraktion,
unterschiedliche libm) ist nicht validiert; wer sie einschaltet, muss die
Matrix neu messen. Der CI-Job `clang` prüft genau diesen Punkt.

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
- Chirp mit gestoerter Momentanfrequenz: Phasen-Entpackungsspruenge,
  Frequenz-Einbrueche, Amplituden-Notches, Aussetzer und Oszillator-
  Phasenrauschen sind bis zu den in docs/TESTSZENARIEN.md dokumentierten
  Grenzen abgedeckt (Aussetzer bis 256 Samples physikalische Luecke,
  Einbrueche bis 0.35 cycles/sample, Phasenrauschen bis 0.35 rad/Sample
  Random Walk, bw 0.40 mit Aussetzern ab 10 dB SNR). Darueber hinaus
  zerfaellt die Emitter-Band im Max-Hold-Spektrum oder die
  PSD-je-Bin reicht nicht mehr fuer eine stabile Bandkante (bei bw 0.40
  liegt die PSD je Bin bei 6 dB Gesamt-SNR rund 26 dB unter dem
  Gesamtsignal).
- Traegerdrift: der Autofokus korrigiert lineare Frequenzrampen bis
  `driftMaxSweep` (0.008 ueber den Puls) und nur, wenn der Hub mindestens
  `driftMinSweep` (0.0002) betraegt und die Kohaerenz messbar steigt. Bei
  amplitudenmodulierten Signalen (QAM64/256) wirkt er nur teilweise: QAM64
  unter Hub 0.004 bleibt bei 2/4 (Verwechslung mit QAM256). Unmodulated kann
  nicht profitieren (der Ton-Pfad kuerzt vor Stufe 2 ab).
- Mehrweg: ein Echo von genau einer Symbollaenge ist nicht nachweisbar (es
  liegt in der Autokorrelations-Hauptkeule des Nutzsignals). Die
  Echo-Entzerrung ist standardmaessig aus; als Opt-in korrigiert sie Echos
  ab etwa 1.5 Kohaerenzlaengen (bei sps 8 rund 10 Samples) auf Signalen mit
  niedriger Selbstaehnlichkeit (Frank-/P-Codes) - nicht auf QPSK/QAM mit
  zufaelligen Symbolen bei `d` = eine Symbollaenge.
- QAM64 unter starker Begrenzung (Clip 0 dB) oder Kompression bleibt eine
  dokumentierte Grenze (0/4): die 8x8-Levelstruktur ist dann nicht mehr
  aufloesbar, das Ergebnis kippt auf QAM256. Ein Begrenzungsmodell in der
  Ordnungsbestimmung wurde untersucht und **verworfen** (`qamClipModel =
  false`): der aus einem Perzentil geschaetzte Begrenzungsradius lag bei
  unbegrenzten Signalen unter dem idealen Spitzenwert, das Modell verschob
  damit auch saubere Konstellationen (gemessen: QAM64 sauber 4/4 -> 1/4).
- Chirp gegen Frank-/P-Code: die Trennung stuetzt sich auf den Vorrang der
  linearen Chirp-Evidenz (R²/Inlieranteil) vor dem Matched-Filter der
  Phasengesetze. Eine Unterscheidung ueber die Bimodalitaet der
  Momentanfrequenz (`dwellFraction`, Modenanzahl) wurde gemessen und
  **verworfen**: die Merkmale trennen nicht (Frank8 0.615 gegen Chirp 0.558).
  Unter starkem Mehrweg sieht ein Frank-Code wie ein Chirp aus (6/26 in der
  Konfusionsmatrix).
- Amplitudenschwankungen: langsame Fades (z. B. 6 dB Sinus, gauss'scher
  Mitteneinbruch bis -20 dB bei hohem SNR) und pro-Sample-Zufallsamplitude
  (0.3..1) bleiben ein Puls und werden korrekt klassifiziert. Ein Fade, der
  bis auf den Rauschboden reicht, wird wie zwei Pulse behandelt
  (physikalisch nicht trennbar). Per-Sample-weisse AM auf FSK2 verwischt die
  Tonscheiben zu breitbandigem Splatter (Grenze). Leise Pulsanteile unterhalb
  von ~8 dB ueber dem Rauschboden (z. B. der Anfang einer Rampe bei 20 dB
  SNR) liegen unter der Ein-Schwelle und werden nicht mitdetektiert.
- Nichtlineare Stoerungen (Clipping, Kompression, grobe Quantisierung):
  ein 6-dB-Crest-Clipping und 3-Bit-Quantisierung werden fuer alle Klassen
  getragen. Harte Begrenzung (0 dB Crest) und AM/AM-Kompression stauchen die
  aeusseren Konstellationspunkte zusammen - QAM64 ist dann von QAM256 nicht
  mehr unterscheidbar (gemessen: QAM64 -> QAM256 bei Clip 0 dB und
  Kompression drive 2). 2-Bit-Quantisierung liegt an der Grenze: die
  Amplitudenstufen sind grob genug, dass einzelne Symbole wie Ausreisser
  wirken; gemessen 15/18 statt 18/18.
- Frequenzdrift (linearer Hub ueber den Puls): amplitudenbasierte Klassen
  (QAM16, QAM256, OFDM, FSK2, CW) tragen einen Hub bis 0.004 (0.4 % der
  Abtastrate, das sind bei einem 400-Symbol-Puls 12.8 Frequenzbins). Bei
  BPSK/QPSK bricht die Phasenfaltung ein, weil ein linearer Frequenzhub ein
  Phasen-Sweep ueber den Puls ist und die Stufe 2 keinen Traegerregler hat
  (gemessen: `Unknown` schon bei Hub 0.0005). Der Puls bleibt dabei korrekt
  lokalisiert und in der Bandbreite richtig; nur die Feinklasse faellt auf
  "konstanter Modulus ohne Faltstruktur". Wer mit relevanter Doppler-Rate
  arbeitet, muss die Drift vor der Klassifikation entzerren.
- Ein stark gestoerter Puls kann im Max-Hold-Spektrum mehrere Beulen haben
  (Intermodulation, Splatter). Solche Beulen werden zu einem Band
  verschmolzen, wenn die Luecke relativ zur Bandbreite klein ist; bleiben
  zwei Beulen mit **gleicher Zeitlage** uebrig, entfernt
  `suppressCoTemporalTwins` die konfidenzschwaechere (Grenze dort).
- Ein unmodulierter Ton innerhalb von ~0.05 der Pulsmitte ist kein
  Nachbarkanal mehr, sondern In-Band-Interferenz; er zerstoert die
  Konstellation und wird als eigener Emitter gemeldet (gemessen: QPSK wird
  bei einem -6-dB-Ton 0.04 neben der Mitte zu QAM16/QAM256). Das ist
  physikalisch richtig - ein Empfaenger kann zwei Signale im selben Band
  nicht trennen.

## Robuste spektrale Nachsuche bei negativer Gesamtband-SNR

Die bisherige Zeitsegmentierung prueft die Gesamtenergie vor der
Banddetektion. Bei einem schmalen Puls im stationaeren Rauschen kann
das zeitliche Gate selbst bei deutlicher spektraler Ueberhoehung nicht
ansprechen. Die optionale Nachsuche verwendet vier nicht ueberlappende
256-Punkt-Hann-FFTs pro 1024-Sample-Kachel. Acht benachbarte Bins
werden integriert (Schrittweite vier Bins, zyklisch); vier
Rauschrealisierungen glatten die Leistungsschaetzung.
Der Median der Welch-Binleistung geteilt durch 0.918 schaetzt die
mittlere Gamma(4)-Rauschleistung bei AWGN. Schwellfaktor 2.8 auf
die integrierte Leistung; zwei benachbarte Kacheln mit sich
ueberlappendem Band werden verlangt. Als lokale Hintergrundreferenz
dient bei mindestens vier Kacheln das 20%-Quantil der Bandmittel
geteilt durch 0.8, falls es um Faktor 1.5 ueber dem globalen
Rauschboden liegt. Stationaere spektrale Ueberhoehungen sind so
keine Pulsdetektionen. Die Faktoren sind konservative empirische
Suchparameter, kein analytisch garantierter CFAR-Wert.

Im rauscharmen Kanal hilft bei CW eine kohaerente Linie mit
mindestens 80 % des um den Rauschboden bereinigten Bandinhalts
und Peak > 50-facher Rausch-Binleistung. Ein quadratischer
Sub-Bin-Fit auf der logarithmischen PSD schaetzt die Frequenz.
BPSK-/Barker-Evidenz: zirkulaere Kohaerenz zweiter Ordnung
>= tCyc2=0.55 ueber den langen Slice und >=0.45 in beiden
Haelften; derselbe Nachweis unterscheidet BPSK von QPSK in
den neuen Testfaellen. Fuer wiederholte Barker-Codes folgt eine
Periodensuche (Autokorrelationsspitze >=0.5), der Resttraeger aus
der zweiten Ordnung und eine kohärente Korrelation gegen zyklisch
rotierte Chipmuster (>=0.85, mindestens drei Wiederholungen).
Die kleinste durch die Korrelation gestuetzte Chipdauer wird
gegen harmonische Mehrdeutigkeiten bevorzugt.

Messung mit durchgehendem komplexem AWGN (Leistung 1), Pulsleistung
entsprechend negativer Gesamtband-SNR; anders als der Recorder,
der den Rauschpegel am Pulsanfang aendert:
- CW, 8192 Samples, -9 dB, f=0.003/0.12/0.49/0.72/0.997, acht
  feste Seeds: 40/40 Detektionen und korrekte Labels mit Nachsuche,
  0/40 im Standard; Frequenzfehler jeweils <0.0001, grobe
  Zeitlokalisierung auf Kacheln (ein Puls um zwei Kacheln verkuerzt).
- BPSK sps=16, 512 Symbole, -6/-3/0/+3 dB, drei Frequenzen
  nahe DC/Nyquist: 12/12 korrekt im festen Rauschzug; QPSK in
  denselben 12 Szenen nicht als BPSK ausgegeben.
- Barker-13, sps=16, 32 Wiederholungen, -6/-3/0/+3 dB, f=0.49:
  4/4 korrekt mit kohärenter Auswertung (vorher nur BPSK).
- Eine Million reine AWGN-Samples, Seed 341: 0 Fehlalarme;
  65536 stationaere AR(1)-Rauschsamples, Pol 0.94 und f=0.73:
  0 Fehlalarme mit lokaler Referenz.
- Zeitgleiche CW-Pulse bei f=0.997 (-9 dB) und f=0.25
  (Amplitude 5): beide wiedergefunden, Standard findet nur den starken.
- Grenzen: bei -12 dB wurden CW-Pulse fragmentiert oder verkuerzt;
  QPSK, Frank, FSK, breitbandige Modulationen bei negativer
  Gesamtband-SNR sind noch nicht zuverlaessig klassifizierbar.
  Detektion und Klassifizierung sind getrennte Aussagen.

### Adaptive Fading-Korrektur

Optionaler langsamer AGC-Rueckfall auf bisher unklaren, QAM- oder
OFDM-Entscheidungen. Lokale Leistung ueber max(65, n/24) Samples
mitteln und die Verstaerkung durch 20 % der mittleren Leistung
begrenzen. CP-Halbseiten-Konsistenz schuetzt OFDM. Aus dem
normalisierten Signal muss eine PSK-Klasse mit sowohl zuvor als
auch danach vorhandener zyklischer Evidenz und >=0.1 kleinerer
Huellkurven-CV hervorgehen. Die Zeitlokalisierung bleibt auf dem
Originalslice. Messung: 54 feste Kombinationen aus BPSK/QPSK/QAM16,
3 Fading-Profilen, 3 Tiefen, 10/20 dB; 6 vorher als OFDM
fehlklassifizierte BPSK-/QPSK-Szenen korrigiert, keine anderen
Labels geaendert. Keine generelle Loesung fuer Mehrwegeausbreitung
oder QAM-Entzerrung, keine Aenderung bestehender Standardschwellen.

Bei stationaerem DC wird der spektrale Schwerpunkt nach Abzug der
lokalen Bin-Hintergrundleistung (20%-Quantil / 0.58) berechnet;
bei FSK im schwachen Suchpfad wird zusaetzlich eine Tontrennung
von mindestens 6 dB verlangt (falscher FSK-Kandidat: 2.43 dB).
Die vier DC-Testrealisierungen mit DC 0.5 und 1.0 liefern so
8/8 Detektionen des verdeckten Pulses nahe f=0.9, bewusst Unknown.
