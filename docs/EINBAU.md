# IQClassify einbinden - Tutorial

Dieses Dokument zeigt Schritt fuer Schritt, wie IQClassify in ein eigenes
Projekt kommt: als installiertes Paket (`find_package`), als Unterprojekt
(`add_subdirectory`), ueber qmake und ohne Buildsystem. Dazu die
Versionspruefung, die Compileranforderungen und die Stolpersteine, die in der
Praxis auftreten.

Inhalt

1. [Was die Bibliothek mitbringt](#1-was-die-bibliothek-mitbringt)
2. [Variante A: installieren und `find_package`](#2-variante-a-installieren-und-find_package)
3. [Variante B: als Unterprojekt (`add_subdirectory`)](#3-variante-b-als-unterprojekt-add_subdirectory)
4. [Variante C: qmake (`.pro`/`.pri`)](#4-variante-c-qmake-propri)
5. [Variante D: ohne Buildsystem](#5-variante-d-ohne-buildsystem)
6. [Version pruefen (Compile- und Laufzeit)](#6-version-pruefen-compile--und-laufzeit)
7. [Erstes Programm: Pulse finden und klassifizieren](#7-erstes-programm-pulse-finden-und-klassifizieren)
8. [Stolpersteine](#8-stolpersteine)
9. [Was die Bibliothek *nicht* ist](#9-was-die-bibliothek-nicht-ist)

---

## 1. Was die Bibliothek mitbringt

| Eigenschaft | Wert |
|---|---|
| Sprache | C++17 (`std::complex`, `thread`, keine Erweiterungen) |
| Abhaengigkeiten | **keine** externen; PocketFFT ist vendored (`third_party/pocketfft`, header-only) |
| Bibliothekstyp | statisch (`libIQClassify.a`); CMake-Ziel `IQClassify::IQClassify` |
| Header | `include/iqclassify/*.hpp`, ein Schirmheader `iqclassify/iqclassify.hpp` |
| Frequenznormierung | alle Frequenzen fraktional, Abtastrate `fs = 1` |
| Threads | intern (`ClassifierConfig::threads`), keine Vorgabe an den Aufrufer |
| Version | siehe `include/iqclassify/Version.hpp` (`IQCLASSIFY_VERSION_STRING`) |

Der Schirmheader zieht alles nach:

```cpp
#include "iqclassify/iqclassify.hpp"
```

## 2. Variante A: installieren und `find_package`

Bauen und installieren (der Zielpfad ist frei waehlbar):

```sh
cmake -B build -DCMAKE_BUILD_TYPE=Release \
      -DCMAKE_INSTALL_PREFIX=/opt/iqclassify \
      -DIQCLASSIFY_BUILD_TESTS=OFF -DIQCLASSIFY_BUILD_TOOLS=OFF
cmake --build build --parallel
cmake --install build
```

Installiert werden `lib/libIQClassify.a`, die Header und die
CMake-Paketdateien unter `lib/cmake/IQClassify/`.

Im eigenen Projekt:

```cmake
cmake_minimum_required(VERSION 3.10)
project(empfaenger CXX)

find_package(IQClassify 1.1 REQUIRED)

add_executable(empfaenger main.cpp)
target_link_libraries(empfaenger PRIVATE IQClassify::IQClassify)
```

```sh
cmake -B build -DCMAKE_PREFIX_PATH=/opt/iqclassify
cmake --build build
```

Was das Ziel mitbringt und was Sie deshalb **nicht** schreiben muessen:

- Include-Verzeichnis (`target_include_directories`),
- die C++17-Anforderung (`target_compile_features`: `cxx_std_17` wird
  vererbt, auch wenn Ihr Ziel in einem anderen Verzeichnis steht),
- die Bibliothek selbst.

Versionsanforderung: `find_package(IQClassify 1.1 REQUIRED)` akzeptiert jede
`1.x`-Version (Kompatibilitaetsregel `SameMajorVersion`, siehe
`Version.hpp` fuer das SemVer-Schema). `find_package(IQClassify 2.0)` schlaegt
mit einer klaren Meldung fehl statt zur Uebersetzungszeit zu brechen.

## 3. Variante B: als Unterprojekt (`add_subdirectory`)

Wenn Sie die Bibliothek mit Ihrem Projekt zusammen versionieren wollen:

```cmake
add_subdirectory(extern/IQClassify)

add_executable(empfaenger main.cpp)
target_link_libraries(empfaenger PRIVATE IQClassify::IQClassify)
```

Der Zielname ist in beiden Varianten derselbe (`IQClassify::IQClassify`) -
ein spaeterer Wechsel von Unterprojekt auf `find_package` aendert nur eine
Zeile. Tests und Werkzeuge der Bibliothek abschalten, wenn Sie sie nicht
brauchen:

```cmake
set(IQCLASSIFY_BUILD_TESTS OFF CACHE BOOL "" FORCE)
set(IQCLASSIFY_BUILD_TOOLS OFF CACHE BOOL "" FORCE)
```

## 4. Variante C: qmake (`.pro`/`.pri`)

```sh
qmake IQClassify.pro && make      # erzeugt libIQClassify.a neben der .pro
```

Einbindung in ein qmake-Projekt (die `.pri` erwartet `libIQClassify.a` im
selben Verzeichnis):

```qmake
include(/pfad/zu/IQClassify/IQClassify.pri)
```

Oder von Hand, wenn Sie die Bibliothek anderswo ablegen:

```qmake
CONFIG += c++17
INCLUDEPATH += /pfad/zu/IQClassify/include
LIBS += -L/pfad/zu/lib -lIQClassify
```

**Wichtig**: Die qmake-Dateien der Testsuiten kompilieren die
Bibliotheksquellen direkt (kein Link gegen `libIQClassify.a`). Deshalb muessen
sie *alle* Quellen listen - auch die, die eine Suite nicht direkt aufruft
(`Classifier.cpp` braucht Symbole aus `SymbolSync.cpp`). Genau dort ist einmal
eine Quelle vergessen worden, was nur den qmake-Build brach. Zwei Pruefungen
halten das jetzt:

```sh
cmake -DROOT=$PWD -P cmake/check_project_files.cmake   # Listen gegen src/
sh tools/check_qmake_build.sh tests/IQClassifyQuality.pro
```

Der erste vergleicht die Listen in `CMakeLists.txt` und allen `.pro`-Dateien
mit dem tatsaechlichen Inhalt von `src/` und `include/iqclassify/` (in beide
Richtungen: fehlend und veraltet) sowie die Versionsnummer in
`CMakeLists.txt` mit `Version.hpp`. Der zweite linkt eine Suite mit genau der
Quellenliste ihrer `.pro`-Datei. Beide laufen in der CI.

## 5. Variante D: ohne Buildsystem

```sh
g++ -std=c++17 -O2 -Iinclude -Ithird_party/pocketfft \
    mein_programm.cpp src/*.cpp -o mein_programm -pthread
```

`-pthread` ist noetig, weil die Bibliothek intern `std::thread` verwendet
(Parallelverarbeitung abschaltbar mit `cfg.threads = 1`, aber die
Uebersetzungseinheiten brauchen die Thread-Bibliothek trotzdem).

## 6. Version pruefen (Compile- und Laufzeit)

```cpp
#include "iqclassify/Version.hpp"

// Zur Uebersetzungszeit:
static_assert(IQCLASSIFY_VERSION_MAJOR >= 1, "IQClassify zu alt");
static_assert(IQCLASSIFY_VERSION_CODE >= IQCLASSIFY_VERSION_CODE_OF(1, 1, 0),
              "mindestens 1.1.0 erwartet");

// Zur Laufzeit (Logging, Diagnose):
std::printf("IQClassify %s (%d)\n", IQCLASSIFY_VERSION_STRING,
            IQCLASSIFY_VERSION_CODE);
```

`IQCLASSIFY_VERSION_CODE` ist `MAJOR*10000 + MINOR*100 + PATCH`, also
vergleichbar. Die makroseitige Konsistenz pruefen Compiler
(`static_assert` in der Testsuite) und CTest `iqclassify_project_files`
(Abgleich mit `CMakeLists.txt`).

## 7. Erstes Programm: Pulse finden und klassifizieren

```cpp
#include <cstdio>
#include <vector>
#include <complex>
#include "iqclassify/iqclassify.hpp"

int main() {
    // iq: ein komplexer Abtaststrom, fs = 1 (normiert)
    std::vector<std::complex<float>> iq = lies_samples();

    iqclassify::ClassifierConfig cfg;          // Default = validierte Kalibrierung
    iqclassify::ModulationClassifier clf(cfg);

    for (const auto& pulse : clf.classifyF(iq.data(), iq.size())) {
        std::printf("%s  t=%zu  n=%zu  fc=%.5f  bw=%.5f  snr=%.1f dB"
                    "  score=%.2f%s\n",
                    iqclassify::toString(pulse.modulation),
                    pulse.startSampleFine, pulse.numSamplesFine,
                    pulse.centerFreqRefined, pulse.bandwidthNorm, pulse.snrDb,
                    pulse.confidence, pulse.ambiguous ? "  (unsicher)" : "");

        // Symbole/Bits des Pulses:
        auto demod = clf.demodulateF(iq.data(), iq.size(), pulse);
        if (demod.valid)
            std::printf("  %zu Symbole, %zu Bits, Ordnung %d\n",
                        demod.symbols.size(), demod.bits.size(), demod.order);
    }
}
```

Lesehilfe zu den Ergebnisfeldern:

- `startSampleFine` / `numSamplesFine`: samplegenaue Lage im Puffer,
- `centerFreqRefined`: Sub-Bin-Mittenfrequenz, zyklisch in `[0,1)`,
- `confidence`: **ordinaler** Score, keine Wahrscheinlichkeit
  (`docs/METHODOLOGY.md`), `ambiguous`: schwach belegte oder durch eine
  Empfaenger-Korrektur getragene Entscheidung,
- `burstIndex`/`burstModulation`: Ergebnis der Mehrpuls-Fusion.

## 8. Stolpersteine

| Symptom | Ursache / Loesung |
|---|---|
| `error: 'optional' is not a member of 'std'` o.ae. | C++17 nicht aktiv. Bei `find_package`/`add_subdirectory` wird es vererbt; bei manueller Einbindung `-std=c++17` setzen. |
| `undefined reference to ... iqclassify::detail::...` | Es fehlt eine Quelldatei in einer handgepflegten Liste. `cmake/check_project_files.cmake` bzw. `tools/check_qmake_build.sh` nennen die fehlende Datei. |
| `undefined reference to 'pthread_create'` | `-pthread` fehlt (Variante D) bzw. `Threads::Threads` im CMake-Projekt. |
| `find_package(IQClassify)` findet nichts | `CMAKE_PREFIX_PATH` auf das Installationspraefix setzen (nicht auf `lib/cmake/IQClassify`, sondern auf das Praefix). |
| Klassifikation liefert 0 Pulse | Default ist auf Pulse ab 400 Samples kalibriert. Fuer sehr kurze Pulse `ClassifierConfig::shortPulseProfile()` verwenden (siehe README). |
| Ergebnisse bei jedem Lauf anders | Sollte nicht passieren: die Pipeline ist deterministisch und threadzahl-unabhaengig. Bitte mit dem Reproduktionsfall melden (siehe `CONTRIBUTING.md`). |
| Laufzeit bricht in einem Container ein | `threads`/`parallelMinSamples` pruefen: auf einem Kern oder mit CPU-Quota ist seriell schneller (`cfg.threads = 1`). |

## 9. Was die Bibliothek *nicht* ist

- **Kein Empfaenger-Frontend**: IQClassify bekommt Basisband-IQ (fs
  normiert). Mischer, Abtastratenwandlung und Filterdesign davor sind Ihre
  Aufgabe.
- **Keine Bitfehlerkorrektur und kein Framer**: `demodulate` liefert Bits und
  Symbole, nicht Frames; Praeambel-/Header-Erkennung und Decodierung fehlen
  bewusst.
- **Kein Streaming**: `classify` erwartet den vollstaendigen Puffer. Fuer
  kontinuierliche Erfassung muessen Sie Chunks mit Ueberlappung schneiden und
  die Pulsliste selbst zusammenfuehren (Grenzfall: ein Puls ueber die
  Chunk-Grenze).
- **Keine kalibrierten Wahrscheinlichkeiten**: `confidence` ist ordinal. Wer
  Entscheidungen automatisiert, sollte `ambiguous` auswerten statt einer
  selbst gewaehlten Score-Schwelle zu vertrauen.
