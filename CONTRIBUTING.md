# Mitarbeit an IQClassify

Danke fuer das Interesse. Dieses Dokument beschreibt, wie das Projekt gebaut,
getestet und erweitert wird - und welche Regeln sich aus der DSP-Domaene
ergeben (die sind strenger als in einem gewoehnlichen C++-Projekt).

## Schnellstart

```sh
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build --output-on-failure
```

Drei Tests laufen mit:

| Test | Was er prueft | Dauer |
|---|---|---|
| `iqclassify_tests` | 477 kuratierte Einzelfaelle | ~10 s |
| `iqclassify_quality` | 27 Szenariofamilien, 858 Faelle, Mindestquoten | ~11 s |
| `iqclassify_project_files` | Quellenlisten (CMake + `.pro`) gegen `src/`, Version gegen `Version.hpp` | < 1 s |

Werkzeuge (optional, `-DIQCLASSIFY_BUILD_TOOLS=OFF` schaltet sie ab):

```sh
./build/iqclassify_benchmark        # Laufzeit, siehe docs/PERFORMANCE.md
./build/iqclassify_readme_images    # erzeugt docs/images/*.png neu
```

## Was vor einem Commit laufen muss

```sh
# 1. Strenge Warnliste der Bibliothek (in der CI mit -Werror)
cmake -B build-strict -DCMAKE_BUILD_TYPE=Release \
      -DIQCLASSIFY_WARNINGS_AS_ERRORS=ON
cmake --build build-strict --parallel

# 2. Beide Suiten (ctest wertet sie ueber mehrere Rauschrealisierungen aus)
ctest --test-dir build-strict --output-on-failure

#    ... oder direkt, um das Kippen einzelner Faelle zu sehen:
#    sh tools/suite_realizations.sh --keep -- ./build-strict/iqclassify_tests

# 3. Quellenlisten und Version
cmake -DROOT=$PWD -P cmake/check_project_files.cmake

# 4. qmake-Listen linken wirklich (nutzt den vorhandenen Compiler, kein qmake)
sh tools/check_qmake_build.sh tests/IQClassifyTests.pro
sh tools/check_qmake_build.sh tests/IQClassifyQuality.pro
```

Punkt 3 ist nicht optional: eine neue Quelldatei muss in `CMakeLists.txt`
**und** in `IQClassify.pro` **und** in beiden `tests/*.pro` stehen. Fehlt sie
in einer `.pro`, faellt das sonst nur qmake-Nutzern auf.

## Wenn Sie eine Quelldatei hinzufuegen

1. Datei unter `src/` anlegen, Header unter `include/iqclassify/`.
2. In `CMakeLists.txt` (`add_library`), in `IQClassify.pro` (`SOURCES`,
   und den Header in `HEADERS`) sowie in `tests/IQClassifyTests.pro` und
   `tests/IQClassifyQuality.pro` eintragen.
3. `cmake -DROOT=$PWD -P cmake/check_project_files.cmake` meldet, was fehlt.

Die Listen werden bewusst von Hand gepflegt (kein `file(GLOB)`): ein glob
macht aus einer versehentlich geloeschten Datei eine stille Aenderung, und
qmake kennt kein glob. Der Preis ist, dass die Listen synchron gehalten werden
muessen - dafuer gibt es Punkt 3.

## Wenn Sie einen Schwellwert aendern

Die Standardwerte in `include/iqclassify/Config.hpp` sind gegen simulierte
Pulse (SNR 5..20 dB, Oversampling 4/8/16) kalibriert. Eine Aenderung ist erst
fertig, wenn:

1. die betroffene Begruendung im Feldkommentar steht (Messwert, nicht
   Absichtserklaerung),
2. `docs/METHODOLOGY.md` den neuen Messwert nennt,
3. beide Suiten gruen sind - und die Qualitaetsmatrix **nicht** nur die
   Mindestquote haelt, sondern die Konfusionsmatrix sich nicht verschlechtert,
4. `docs/TESTSZENARIEN.md` die betroffene Familie beschreibt, falls das
   Verhalten dort sichtbar wird,
5. der Messwert nicht aus **einer** Rauschrealisierung stammt: eine Schwelle
   auf einen einzelnen Zug zu setzen, ist eine Kalibrierung auf Zufall
   (`sh tools/suite_realizations.sh --keep -- ./build/iqclassify_tests`).

Reine Zahlenverschiebungen ohne Messung werden nicht angenommen: die
Schwellen sind der Kern der Klassifikationsqualitaet.

## Wenn Sie einen Test hinzufuegen

- **Einzelfall** (genau richtig/falsch): `tests/test_main.cpp`, neuer
  nummerierter Abschnitt mit Kommentar, warum der Fall existiert und was er
  beweist. `++g_total` zaehlen, `++g_ok` bei Erfolg, `[OK ]`/`[FAIL]` im
  gleichen Format wie die Nachbarn.
- **Familie** (Raster ueber Seeds/Parameter, Mindestquote):
  `tests/test_quality.cpp`, `familyXxx(Report&)`, mit begruendeter Quote.
- **Schnittstellenvertrag** (z. B. float/double-Paritaet): den bitgleichen
  Vergleichshelfern aus `test_main.cpp` benutzen, nicht mit Toleranz messen -
  Wrapper duerfen keine Abweichung erzeugen.
- Neue Faelle immer **deterministisch** (feste Seeds, keine Uhrzeit).
- Rauschen **nicht** mit `std::normal_distribution`,
  `std::uniform_real_distribution` oder `std::uniform_int_distribution`
  ziehen: deren Verhalten ist nicht genormt, die Testdaten haengen dann an
  der libstdc++-Version (genau das liess den clang-Job mit 14 Faellen
  scheitern, siehe `docs/TESTSZENARIEN.md`). Stattdessen
  `iqtest::uniform01`/`uniformRange`/`uniformInt`/`normalSample` benutzen.
- Wenn ein Fall an einer Entscheidungsschwelle liegt, ist **eine** Ziehung
  keine Aussage: entweder eine Quote ueber mehrere Rauschzuege pruefen
  (`Recorder::setSeedBase` + `rateOverTrials` in `test_main.cpp`) oder den
  Fall in `test_quality.cpp` als Familie mit Mindestquote fuehren.
- Erwartungswerte empirisch belegen und im Kommentar nennen ("gemessen:
  0.64 statt 0.56"), damit der naechste Leser nicht raten muss.

## Dokumentation

Jede Aenderung am Verhalten braucht:

- einen Feld-/Funktionskommentar im Header, der das *Warum* nennt (Physik und
  Messung, nicht die Mechanik),
- bei neuen Schnittstellen einen Abschnitt in `docs/API.md`,
- bei neuen Verfahren/Messwerten `docs/METHODOLOGY.md`,
- bei neuen Tests `docs/TESTSZENARIEN.md`,
- bei Laufzeitaussagen `docs/PERFORMANCE.md` mit Messaufbau,
- einen Eintrag in `CHANGELOG.md`.

Die Doku ist hier kein Zusatz: die Schwellen sind ohne die dokumentierten
Messungen nicht pruefbar, und die Messungen sind ohne den Code nicht
nachvollziehbar.

## Stil

- C++17, keine externen Abhaengigkeiten (PocketFFT ist vendored).
- Doppelpraezision intern; `float` nur an der Schnittstelle.
- Keine Kommentare, die den Code nacherzaehlen - Begruendungen, Messwerte,
  Grenzen.
- `-Wall -Wextra` ohne Warnungen; die Bibliothek zusaetzlich mit der strengen
  Liste aus `CMakeLists.txt` (und in der CI mit `-Werror`).
- Keine Floating-Point-Kontraktion und kein Fast-Math: die Builddateien setzen
  `-ffp-contract=off`. Wer das aendert, muss die Qualitaetsmatrix neu
  kalibrieren (siehe docs/METHODOLOGY.md, "Numerische Reproduzierbarkeit").
- Keine `using namespace` in Headern, kein `std::endl` in heissen Schleifen,
  keine nackten `new`/`delete`.
- Zahlen, die eine Entscheidung tragen, gehoeren in `ClassifierConfig` und
  nicht als Literal in den Code (Ausnahmen: mathematische Konstanten).

## Pull Requests

- Ein PR = ein Thema. Verhalten + Test + Doku gehoeren zusammen.
- Die PR-Vorlage fuellen (`.github/PULL_REQUEST_TEMPLATE.md`); die Felder
  "Was habe ich gemessen" und "Was habe ich *nicht* geprueft" sind Pflicht,
  weil sie die Grenzen der Aussage sichtbar machen.
- Die CI muss gruen sein (Build, Warnungen, Sanitizer, Clang, Coverage-Gate,
  qmake-Listen, Installation/find_package).

## Fehler melden

Hilfreich sind: die Modulationsart und die Parameter des erzeugten Signals
(Generator, SNR, Oversampling, Pulslaenge), die Ausgabe von `classify`, was
erwartet wurde, und ob `threads = 1` das Verhalten aendert (Determinismus ist
ein Vertrag - eine Abweichung waere ein eigener Fehler).
