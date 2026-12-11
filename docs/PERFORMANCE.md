# Performance

Messung mit dem Benchmark-Tool des Repos (deterministische IQ-Puffer, 20 dB
SNR, Pulse vom Typ QPSK/CW/FSK2/Chirp/QAM16; bis 2 Mio Samples):

    cmake -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build
    ./build/iqclassify_benchmark

## Gemessene Laufzeiten (Release, Linux x86-64, Median)

Absolute Zahlen sind maschinenabhaengig (Kernzahl, Cache, Compiler). Belastbar
ist der *Vergleich auf derselben Maschine*; die Spalte `Speedup` bezieht sich
deshalb jeweils auf eine Messung im selben Container.

Puffer mit `max(3, n/8000)` sequenziellen Pulsen; Vergleich gegen den Stand vor
der Optimierung (Commit 6d56fea):

| Samples | Pulse | classify vorher | classify nachher | legacy nachher | Speedup | MS/s nachher |
|--------:|------:|----------------:|-----------------:|---------------:|--------:|------------:|
|     10 000 |     3 |    7,7 ms |    5,7 ms |    5,1 ms |  1,35× |   1,7 |
|     50 000 |     3 |    6,0 ms |    5,2 ms |    3,7 ms |  1,15× |   9,6 |
|    100 000 |    12 |   23,7 ms |   19,5 ms |   16,2 ms |  1,22× |   5,1 |
|    250 000 |    31 |   66,2 ms |   49,5 ms |   41,7 ms |  1,34× |   5,1 |
|    500 000 |    62 |  121,9 ms |   97,2 ms |   81,5 ms |  1,25× |   5,1 |
|  1 000 000 |   125 |  256,8 ms |  200,0 ms |  162,2 ms |  1,28× |   5,0 |
|  2 000 000 |   250 |  496,7 ms |  389,0 ms |  328,1 ms |  1,28× |   5,1 |

Alle Pulse werden gefunden (250/250 bei 2M). Peak-RSS ~195 MiB (O(n)).

Spärliche Puffer profitieren stärker vom Energie-Gate der Detektion:
2 Mio Samples mit nur 3 Pulsen: **~20 ms (~100 MSamples/s**, vorher ~39 ms).

## Was optimiert wurde

- **Energie-Gate in der Banddetektion** (`BandExtractor::bands`): Fenster, deren
  Energie unter `1.5 × Rauschboden × Fensterlänge` liegt, werden nicht per FFT
  gerechnet (tragen zum Max-Hold nichts bei). Referenz ist der globale
  Puffer-Rauschboden (`PulseSegmenter::noiseFloor`). Spart bei spärlichen
  Puffern ~99 % der Detektionsfenster.
- **Schnelle zyklische Kohärenz** in der Sub-Bin-Symbolratensuche
  (`rsFromCyclic`/`rsLineFull`): inkrementelle Drehung (4 Mults/Sample statt
  sin/cos) — das war der dominierende Kostenblock der Stufe 2.
- **Kein Allokieren pro FFT-Aufruf** (`detail::fftInPlace`): shape/stride/axes
  thread-lokal gecacht; Detektionspuffer wird wiederverwendet.
- **SNR-Schätzung ohne `std::set`** (`estimateSnrFlat`): Byte-Markierung O(nft)
  statt O(Bänder × Breite × log) pro Aufruf.

## Stand nach dem Aufraeumen (v1.1.0): toten Detektionsdurchlauf entfernt

Die kanalweise Verarbeitung rechnete zusaetzlich eine Banddetektion ueber den
*ganzen* Puffer und eine Zuordnung Segment-Band -> Kanal. Seit der
Parallelisierung der Kanalverarbeitung (Commit 63221fe) wurde diese Zuordnung
nicht mehr gelesen - die Detektion lief aber weiter: ein kompletter
FFT-Durchlauf ueber den Puffer, dessen Ergebnis niemand benutzte. Sie ist
entfernt (die Banddetektion laeuft je Segment, wo der Rauschboden des
Ausschnitts die richtige Bezugsgroesse ist).

Vorher/Nachher auf derselben Maschine (Container, x86-64, Median,
`./build/iqclassify_benchmark`, Spalte "auto"):

| Samples | Pulse | vorher | nachher | Zeitgewinn |
|--------:|------:|-------:|--------:|-----------:|
|  10 000 |     3 | 12,15 ms | 11,23 ms | -8 % |
|  50 000 |     3 |  7,83 ms |  5,60 ms | -28 % |
| 100 000 |    12 | 14,24 ms | 11,90 ms | -16 % |
| 250 000 |    31 | 35,38 ms | 32,03 ms | -9 % |
| 500 000 |    62 | 75,94 ms | 56,85 ms | -25 % |
| 1 000 000 | 125 | 159,87 ms | 112,79 ms | -29 % |
| 2 000 000 | 250 | 383,73 ms | 318,90 ms | -17 % |

Durchsatz bei 2 Mio Samples: 5,2 -> 6,3 MSamples/s. Die Klassifikationsergebnisse
sind unveraendert (459/459 Faelle vorher, 477/477 nachher inklusive der neuen
Faelle; Qualitaetsmatrix 807/858 in beiden Staenden) - es wurde nichts
weggelassen, was zum Ergebnis beigetragen haette.

## Korrekte Energie- und Frequenzreferenz

`PulseSegmenter::detect` verwendet dieselben einmal berechneten
Blockenergien für Rauschboden und Hysterese; der zuvor doppelte Durchlauf
innerhalb von `detect` entfällt. Ein Restblock sowie NaN/Inf-Prüfungen ändern
die asymptotische Laufzeit O(n) nicht. Die Segmentkopien werden vor
dem optionalen Impuls-Begrenzer in einem linearen Durchlauf sanitisiert.
Die öffentliche `extractPulse`-API korrigiert eine nicht-bin-genaue Mittenfrequenz mit einer zusätzlichen
linearen komplexen Rotation, nur wenn eine Frequenzdifferenz vorliegt.
Die FFT-Komplexität bleibt unverändert. Es werden hier keine neuen
maschinenabhängigen Laufzeitmesswerte behauptet.

## Kosten des Impuls-Begrenzers

Der Impuls-Begrenzer (`despike`, siehe
[`METHODOLOGY.md`](METHODOLOGY.md)) laeuft je Segment und braucht einen
gleitenden Median ueber die Huellkurve (`despikeWin` = 4, also 9 Samples
Fenster, `O(n * w log w)` pro Segment).

Messung (522 400 Samples, 62 Pulse, `threads=1`, Median aus 3 Laeufen):

| Modus | Zeit | Durchsatz |
|---|---:|---:|
| `despike = false` | 229,8 ms | 2,27 MS/s |
| `despike = true` (Default) | 244,9 ms | 2,13 MS/s |

→ **+6,6 %** Laufzeit. Die Kosten sind pro Segment, nicht pro Puffer: bei
duennen Puffern (wenige, lange Pulse) faellt der Anteil hoeher aus, bei
vielen kurzen Pulsen niedriger. Wer die Laufzeit gegen die Stoerfestigkeit
abwaegen will, kann den Begrenzer abschalten; die Testsuite deckt beide
Zustaende ab (Abschnitt 26 vergleicht sie bitgenau).

## Kosten der Empfaengerstufen (Drift, zyklische Evidenz, Echo)

Die Empfaengerstufen aus [`METHODOLOGY.md`](METHODOLOGY.md) sind teils
erheblich und waren der Grund fuer zwei Entwurfsentscheidungen. Messung auf
dem 2-Mio-Sample-Benchmark (`./build/iqclassify_benchmark`, Zeile
`2000000 250`, Median aus mehreren Laeufen):

| Stufe | Kosten | Konsequenz |
|---|---:|---|
| Zyklische Evidenz (Q_2/Q_4), **unbedingt** | **+80 %** (12 ms -> 21.7 ms) | bedarfsgesteuert ausgewertet: laeuft nur, wenn sie die Entscheidung aendern kann -> **keine** messbaren Kosten mehr |
| Mehrweg-Entzerrung | **+27 %** (300 ms -> 410 ms) | **standardmaessig aus** (`echoEqualize = false`): kein messbarer Gewinn |
| Traegerdrift-Autofokus | +2-3 % | bleibt an (nur bei unbefriedigendem Ergebnis, Hub begrenzt) |
| Burst-Fusion | < 1 % | bleibt an (Gruppierung und Summen, keine FFT) |
| Impuls-Begrenzer | +6.6 % | siehe oben |

Der Vergleich mit dem Stand vor den Empfaengerstufen ergibt damit **keinen**
Laufzeitverlust: die Einsparung durch die bedarfsgesteuerte zyklische Evidenz
(und die abgeschaltete Echo-Stufe) kompensiert Autofokus, Fusion und
Begrenzer.

**Lehre fuer den Entwurf**: eine Stufe, die "immer" laeuft, muss ihren Preis
wert sein. Bei beiden teuren Stufen war das nicht der Fall - die zyklische
Evidenz ist ihren Preis wert, aber nur in den Faellen, in denen sie
entscheidet; die Echo-Entzerrung ist ihren Preis nicht wert. Beides ist
gemessen, nicht geschaetzt.

## Einordnung

- **Skalierung ~linear (O(n))**: ab ~100k Samples konstant ~5 MSamples/s.
  Detektion arbeitet mit gleitenden Fenstern fester Länge (≤ 4096), Extraktion
  und Merkmale laufen pro Puls-Segment, nicht über den ganzen Puffer.
- **Kanalweise Verarbeitung**: der serielle Referenzpfad (`channelize = false`)
  und der Standardpfad unterscheiden sich nur in Parallelitaet und
  Dezimierung; die Banddetektion laeuft in beiden je Segment. Einen Aufpreis
  fuer eine Detektion auf dem Gesamtpuffer gibt es seit v1.1.0 nicht mehr
  (siehe oben).
- **Speicher**: O(n), Eingabepuffer wird nicht kopiert.
- Die Analyse-API arbeitet nur auf dem extrahierten Puls-Slice (O(Pulslänge)).
- Resampling (`channelDecimate > 1`) reduziert die Rate pro Kanal und damit
  die Kosten der Folgestufen entsprechend.

## Parallelverarbeitung der Kanäle (threads)

Die Kanalverarbeitung ist parallelisiert (`ClassifierConfig::threads`,
Default 0 = automatisch min(hardware_concurrency, 8), 1 = seriell) und greift
ab `ClassifierConfig::parallelMinSamples` Pufferlänge (Default 32768 Samples).
Segment-Detektion und Extraktion/Klassifikation laufen pro (Segment, Band) auf
eigenen Threads, `Channelizer::channelize` pro Kanal. pocketfft-Plancache und
`fftInPlace` sind thread-sicher.

Die Ergebnisse sind **identisch unabhängig von der Threadanzahl**, und zwar in
der dokumentierten Reihenfolge: jeder Arbeitsschritt schreibt in seinen eigenen
Ergebnisvektor, die Ausgabe entsteht durch Verketten in Arbeitsreihenfolge
(früher: Buckets je Thread, wodurch die Reihenfolge gleichwertiger Pulse vom
Zeitverhalten der Threads abhing). `detail::parallelFor` ist ausnahmesicher -
eine Ausnahme in einem Arbeiter beendet die Schleife, alle Threads werden
gejoined und die Ausnahme wird im Aufrufer erneut geworfen (statt
`std::terminate`). Geprüft in der Hauptsuite, Abschnitt 19
(`parallel-forced`, `parallel-default`).

Messung (5 Kerne, Median, 2M Samples / 250 Pulse):

| Modus | 100k | 500k | 1M | 2M (250 Pulse) | MS/s bei 2M |
|-------|-----:|-----:|---:|---------------:|------------:|
| threads=1 (seriell) | 19,3 ms | 101 ms | 199 ms | **393 ms** | 5,1 |
| threads=auto (5) | 8,7 ms | 39 ms | 76 ms | **~150 ms** | ~13 |

→ **~2,5-3× Speedup** durch die Parallelverarbeitung bei 2M Samples.

## Skalierungs-Test

Die Testsuite enthält Abschnitt 17 (`scale-2M`): 2 000 000 Samples mit 3
Pulsen werden in einem `classify`-Durchlauf korrekt klassifiziert.

## Robustes Profil und Streaming

```sh
./build/iqclassify_benchmark --robust
```

Der neue Benchmark misst 1 Mio Samples mit 20 CW-Pulsen bei -9 dB
Gesamtband-SNR in stationaerem AWGN, Batch und Streaming (4096er
Eingabebloecke, Fenster 65536/Ueberlapp 32768), Median aus drei
Wiederholungen, erkannte Pulse, MS/s und Peak RSS. Die spektrale
Nachsuche speichert 256 Doubles pro 1024 Eingangssamples als
zeitliche Rauschreferenz, ihre FFTs sind 256-Punkt-FFTs.
Der gespiegelte Ringpuffer braucht 2*windowSamples komplexe
Doubles (2 MiB bei Defaultfenster), kein Verschieben der
Ueberlappdaten. Die Analyse selbst benoetigt zusaetzlichen
fensterbezogenen Arbeitsspeicher. Lokale Burst-Mitgliedslisten
vermeiden zwei vollstaendige Pulssuchen pro Gruppe; der
Gruppenvergleich selbst bleibt quadratisch im unguenstigsten Fall.
Die vorhandene FFT nutzt PocketFFT; neue manuelle SIMD-Kernel
werden erst nach plattformbezogenen Messungen eingefuehrt.

Lokaler GCC-Release-Direktbuild, Messung vor der letzten
Schwerpunktkorrektur: Batch 39.44 ms (25.36 MS/s), Streaming
79.94 ms (12.51 MS/s), jeweils 20/20 Pulse, 21.8 MiB Peak RSS.
Dies ist ein Szenario, keine Echtzeitgarantie fuer alle Signalarten.
