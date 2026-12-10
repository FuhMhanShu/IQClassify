# AGENTS.md - Hinweise fuer automatisierte Beitraege

Diese Datei richtet sich an AI-Agenten (und an Menschen, die schnell
verstehen wollen, wie hier gearbeitet wird). Sie ergaenzt
[`CONTRIBUTING.md`](CONTRIBUTING.md) um die Punkte, an denen ein Agent
typischerweise daneben liegt.

## Projekt in einem Satz

C++17-Bibliothek, die Pulse in einem komplexen IQ-Abtaststrom findet und ihre
Modulationsart klassifiziert (Radar/Kommunikation); alle Frequenzen sind auf
die Abtastrate normiert (`fs = 1`).

## Verbindliche Pruefungen vor jedem Commit

```sh
cmake -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build --parallel
ctest --test-dir build --output-on-failure
cmake -B build-s -DCMAKE_BUILD_TYPE=Release -DIQCLASSIFY_WARNINGS_AS_ERRORS=ON
cmake --build build-s --parallel
cmake -DROOT=$PWD -P cmake/check_project_files.cmake
```

Alle vier muessen gruen sein. Der dritte faengt Warnungen, der vierte
Quellenlisten-Drift und Versionsinkonsistenz.

## Regeln, die hier anders sind als in einem ueblichen C++-Projekt

1. **Quellenlisten sind handgepflegt.** Eine neue Datei in `src/` muss in
   `CMakeLists.txt`, `IQClassify.pro` und beiden `tests/*.pro` stehen. Kein
   `file(GLOB)` einfuehren - der CTest meldet Drift zuverlaessiger.
2. **Schwellen sind Messwerte, nicht Geschmack.** Aenderungen an
   `include/iqclassify/Config.hpp` verlangen einen belegten Messwert im
   Feldkommentar und einen Eintrag in `docs/METHODOLOGY.md`. Ohne Messung
   nicht aendern.
3. **Determinismus ist ein Vertrag.** Ergebnisse duerfen nicht von der
   Threadzahl, der Ausgabereihenfolge der Threads oder der Zeit abhaengen.
   Zufall nur mit festem Seed (Tests).
4. **`confidence` ist ordinal, keine Wahrscheinlichkeit.** Nicht als
   Wahrscheinlichkeit dokumentieren, nicht kalibrieren ohne Messreihe.
5. **`ambiguous` markiert Evidenzschwaeche** - auch jede angewandte
   Empfaenger-Korrektur setzt es. Diesen Vertrag nicht aufweichen.
6. **Doku gehoert zum Commit.** Verhalten -> `docs/API.md`; Verfahren und
   Messwerte -> `docs/METHODOLOGY.md`; Tests -> `docs/TESTSZENARIEN.md`;
   Laufzeit -> `docs/PERFORMANCE.md`; Nutzer-Aenderung -> `CHANGELOG.md`.
7. **Keine externen Abhaengigkeiten.** PocketFFT (`third_party/pocketfft`) ist
   die einzige und ist vendored.
8. **Doppelpraezision intern.** `float` nur an der API-Grenze; die
   `...F`-Varianten sind Umwandlungs-Wrapper und muessen bitgleich dasselbe
   liefern wie ihre `double`-Gegenstuecke (Testabschnitt 19 prueft das).

## Landkarte

| Pfad | Inhalt |
|---|---|
| `include/iqclassify/` | oeffentliche Header; `Config.hpp` haelt alle Schwellen mit Begruendung |
| `src/Classifier.cpp` | Stufe 1/2, Pipeline, Nachbearbeitung, Analyse-API |
| `src/Demodulator.cpp` | Demodulation (Symbole, Bits, OFDM-Raster) |
| `src/SymbolSync.cpp` | Symboltakt, Traeger, zyklische Evidenz |
| `src/FeatureExtractor.cpp`, `src/BandExtractor.cpp`, `src/PulseSegmenter.cpp`, `src/Channelizer.cpp`, `src/Dsp.cpp` | Merkmale, Banddetektion, Segmentierung, Kanalisierung, DSP-Basis |
| `tests/test_main.cpp` | kuratierte Einzelfaelle (477) |
| `tests/test_quality.cpp` | Szenariomatrix mit Mindestquoten (27 Familien, 858 Faelle) |
| `tests/SignalGenerator.*` | deterministische Signal-/Stoergeneratoren |
| `docs/` | API, Methodik, Modulationsarten, Szenarien, Performance, Einbau |
| `cmake/`, `tools/*.sh` | Projektpflege (Listen, Version, Coverage, qmake-Link) |

## Typische Fehler eines Agenten hier

- Eine neue Quelle nur in `CMakeLists.txt` eintragen (bricht qmake).
- Einen Test mit Toleranz schreiben, wo Bitgleichheit erwartet ist
  (`...F`-Varianten), oder umgekehrt mit `==`, wo Rauschen im Spiel ist.
- Eine Schwelle "aufraeumen" (z.B. `threads`-Literal) ohne Messung.
- Doku behaupten lassen, was der Code nicht tut (genau das war der
  `demodulate`/OFDM-Fehler).
- Kommentare schreiben, die den Code nacherzaehlen, statt das Warum.
