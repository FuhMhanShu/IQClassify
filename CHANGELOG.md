# Changelog

Alle nennenswerten Aenderungen an IQClassify. Format angelehnt an
[Keep a Changelog](https://keepachangelog.com/de/1.1.0/), Versionierung nach
[Semantic Versioning](https://semver.org/lang/de/) bezogen auf die
oeffentliche API (Details: `include/iqclassify/Version.hpp`).

## [Unreleased]

### Erweitert

- Optionales robustes Empfangsprofil fuer negative Gesamtband-SNR:
  zyklische spektrale Nachsuche mit lokaler Rauschreferenz,
  kohärente CW/BPSK/Barker-Evidenz und adaptive Fading-Korrektur.
- `StreamingClassifier` mit begrenztem gespiegeltem Ringpuffer,
  absoluten Sampleindizes, Float/Double, Deduplikation und Flush/Reset.
- `analyzeBursts` fuer PRI, PRF, Jitter, Pulsdauer und Duty Cycle,
  JSON/CSV-Export, separates CLI und Python-SigMF-Adapter.
- Deterministische Regressionen, optionaler Robustheitsbenchmark
  sowie erweiterte Qualitätsmatrix.
- Quell-API kompatibel; wegen neuer Felder in den Ergebnis- und
  Konfigurationsstrukturen Bibliothek und Konsumenten gemeinsam neu bauen.

### Behoben

- Vorzeichen der Chirp-Trajektorie: Schritte abwaerts werden korrekt
  gezaehlt. Empfaenger-Korrekturen aktualisieren auch die Grobklasse.
- FSK-Symbolschnittstelle, Demodulation und Parameteranalyse benutzen
  dieselbe Synchronisation; Symbolmitte statt Uebergang als Offset,
  Tonfrequenzen relativ zur tatsaechlichen Pulsmitte.

- Pulssegmentierung behandelt NaN/Inf wie Null-Samples und berücksichtigt
  den letzten unvollständigen Block mit korrekter Energienormierung.
- `extractPulse` mischt exakt auf die Sub-Bin-Mittenfrequenz; absolute
  Trägerfrequenzen der Analyse-API haben keinen FFT-Rundungsversatz mehr.
- Dezimierte Kanäle behalten den absoluten Segmentanfang; Burst-Fusion
  verwendet den zyklischen Abstand auch am Frequenznullpunkt.
- `extractSymbols` liefert Barker-Chips als BPSK-Symbole mit Barker-Typ;
  invalide Ergebnisse von Float-/Double-Analyse und Demodulation stimmen
  einschließlich der Puls-Metadaten überein.
- Der Test-Runner weist abgebrochene bzw. unvollständige Testläufe,
  inkonsistente Zähler und wechselnde Testinventare zurück. Deterministische
  Regressionen sind harte Fehler, auch bei wenigen Rauschrealisierungen.
  Ein fehlerhafter Zeilenumbruch der bisherigen Testausgabe wurde behoben.

### Hinzugefuegt

- Sieben deterministische C++-Regressionstests (isoliert mit
  `--regressions-only`) und ein CTest für den Test-Runner.

## [1.1.0]

### Hinzugefuegt

- **Reproduzierbare Testdaten**: die Signalgeneratoren ziehen Rauschen und
  Zufallssymbole ueber eigene Helfer (`iqtest::uniform01`, `uniformRange`,
  `uniformInt`, `normalSample` in `tests/SignalGenerator.*`) statt ueber die
  nicht genormten `std::*_distribution`. Dieselben Seeds liefern damit in
  jeder libstdc++-Version und mit jedem Compiler dieselben Samples; der
  CI-Job `compiler-parity` belegt das mit Pruefsummen.
- **Rauschrealisierungen und Quotenbewertung**: `iqclassify_tests` und
  `iqclassify_quality` kennen `--realization K`, `tools/suite_realizations.sh`
  wertet sechs Zuege aus (kein Fall darf systematisch scheitern; gepoolte
  Ausfallquote unter 6 %). `ctest` nutzt diese Auswertung; Aufwand ueber
  `-DIQCLASSIFY_TEST_REALIZATIONS` einstellbar. Begruendung, Messwerte und
  Grenzen: `docs/TESTSZENARIEN.md`, Abschnitt "Rauschrealisierungen".

- **Versionskennung** `include/iqclassify/Version.hpp`
  (`IQCLASSIFY_VERSION_MAJOR/MINOR/PATCH`, `_STRING`, vergleichbarer
  `_CODE`, `_CODE_OF`). Eine statisch gelinkte Bibliothek trug bisher keine
  Version, die ein Anwender auslesen konnte.
- **`find_package`-Support**: `IQClassifyTargets.cmake`,
  `IQClassifyConfig.cmake`, Versionsdatei (`SameMajorVersion`) unter
  `${libdir}/cmake/IQClassify`; CMake-Alias `IQClassify::IQClassify`.
- **`ClassifierConfig::parallelMinSamples`** (Default 32768): Mindest-
  Pufferlaenge, ab der `threads` greift. Die Schwelle war zuvor als Literal im
  Code und damit auf schwacher Hardware/Containern nicht anpassbar.
- **CTest `iqclassify_project_files`**: prueft die Quellenlisten in
  `CMakeLists.txt` und allen `.pro`-Dateien gegen `src/` und
  `include/iqclassify/` (fehlende und veraltete Eintraege) sowie die
  Versionsnummer in `CMakeLists.txt` gegen `Version.hpp`.
- **CI-Pruefmatrix**: Warnungen als Fehler, ASan+UBSan, Clang, Coverage-Gate
  (Zeilen-Coverage von `src/`), qmake-Listenlink, Installation und
  `find_package` aus einem fremden Projekt.
- **Werkzeuge** `tools/coverage_check.sh` (Coverage-Gate) und
  `tools/check_qmake_build.sh` (linkt eine Suite mit genau der Quellenliste
  ihrer `.pro`-Datei).
- **`docs/EINBAU.md`** (Einbau-Tutorial), **`CONTRIBUTING.md`**,
  **`AGENTS.md`**, PR-Vorlage.
- Tests: float/double-Paritaet der Analyse-API (11 Faelle ueber elf
  Modulationsarten), `qamImageReject`/`qamClipModel` (4), Threadzahl-
  Unabhaengigkeit (2), Versionskennung (1). Suite: 459 -> 478 Faelle.

### Behoben

- **Testsuite war auf einen Zufallsstrom kalibriert**: nach dem Wechsel auf
  standardisierte Rauschzuege kippten rund 20 Faelle, ohne Aenderung an der
  Bibliothek. Neun Grenzfaelle pruefen jetzt eine Quote ueber mehrere
  Rauschzuege (`frank-M8`, `frank-multi-cw`, `barker-13`, `barker-11`,
  `barker-7`, `params-frank`, `pcode-P1/P2-M8` Subtyp, `lowsnr-2pulses`,
  `ambig-schwach`); elf Schwellen lagen nachweislich unter dem physikalischen
  Boden des Szenarios, auf dem Mittelwert eines einzelnen Zugs oder forderten
  Detection an der Nachweisgrenze und wurden begruendet korrigiert (Tabelle in
  `docs/TESTSZENARIEN.md`, Abschnitt "Rauschrealisierungen").
- **`-ffp-contract=off` erreichte die Bibliothek nicht**: der Aufruf stand in
  `CMakeLists.txt` hinter `add_library`, und `add_compile_options` gilt nur fuer
  Ziele, die danach angelegt werden. Bibliothek und Tests wurden damit
  unterschiedlich ausgewertet, und zwischen gcc 15 und clang 21 wichen vier von
  33 RRC-Koeffizienten im letzten Bit ab (vom CI-Job `compiler-parity`
  gefunden). Die Regel steht jetzt vor allen Zielen.
- **Zwei Ziehungen in einem Ausdruck**: `std::complex(nI, nQ)` mit zwei
  Aufrufen des Zufallsgenerators haengt von der (nicht festgelegten)
  Auswertungsreihenfolge der Argumente ab - gcc und clang vertauschten damit
  die Rauschzuege, was der CI-Job `compiler-parity` an den Pruefsummen der
  Eingaben zeigte. Alle Ziehungen werden jetzt in eigenen Anweisungen
  ausgewertet.
- **Doppelmeldung durch FSK-Splatter (behoben)**: in rund 1 von 8
  Rauschzuegen meldete die Banddetektion innerhalb eines FSK2-Pulses
  zusaetzlich einen sehr schmalen Puls mit gleichem Zeitfenster
  (`Unmodulated`, `bw=0.0098`, `fc=0.0175`, 11 dB neben `FSK2`, `bw=0.2705`,
  20,5 dB). Das ist das Umschalt-Splatter des FSK-Tons, kein zweiter Sender -
  die Meldung verletzt den Vertrag, dass sich gemeldete Pulse zeitlich nicht
  ueberlappen. Die Zwillingspruefung trennte bisher nur ueber den
  Konfidenzabstand (`twinConfGap`, 0.30); hier lagen 0.60 und 0.80 nur 0.20
  auseinander. Neu: `ClassifierConfig::twinSliverFrac` (0.25) und
  `twinSliverSnrDb` (6.0) - ein zeitgleicher Puls, der hoechstens ein Viertel
  der Bandbreite des starken Partners belegt und mindestens 6 dB unter ihm
  liegt, ist Splatter. Die Regel ist asymmetrisch: der breite, starke Puls
  bleibt immer stehen. Die Familie `invarianten` fordert wieder 100 %
  (vorher 87,5 %, um den Befund sichtbar zu halten); abgesichert durch den
  neuen Haupttest `twin-splitter`, der die ausloesende Szene ueber alle acht
  Rauschrealisierungen prueft (`docs/TESTSZENARIEN.md` Familie 12,
  `docs/METHODOLOGY.md` Abschnitt "Zeitgleiche Doppeldetektionen"). Grenze:
  ein echter schmaler Sender innerhalb des Bandes eines gleichzeitig
  sendenden, mindestens 6 dB staerkeren Breitbandpulses wird ebenfalls
  verworfen.
- **Einschwingphase bei QAM**: `settle-qam16-agc` fordert nicht mehr das
  Erkennen der Einschwingphase (bei 16-QAM ist die Huellkurve selbst bis
  9,5 dB mehrstufig; gemessen 0..1 von 8 Rauschzuegen), sondern fehlerfreie
  Bits und eine plausible Meldung. Grenze dokumentiert in
  `docs/DEMODULATION.md`, Abschnitt 3.3.
- **Testgenerator brach in Debug-/Sanitizer-Builds ab**: `noised()` leitete
  `sigma` aus der Signalleistung ab; beim Härtungstest mit Amplitude 1e-300
  unterschreitet `(1e-300)^2` den `double`-Bereich, `sigma` wurde 0 und
  `std::normal_distribution(0, 0)` verletzt die libstdc++-Vorbedingung
  (Assertion, Prozessabbruch). Jetzt liefern `noised`, `addPhaseNoise` und
  `Recorder::silence` bei `sigma <= 0` das Signal unverändert bzw. echte Nullen.
- **`tests/IQClassifyQuality.pro` war nicht linkbar**: `SymbolSync.cpp` und
  `Demodulator.cpp` fehlten in der Quellenliste, obwohl `Classifier.cpp`
  Symbole daraus referenziert. Der CMake-Build blieb gruen; nur der
  qmake-Build der Qualitaetsmatrix brach ab.
- **Falsche Doku zu `demodulate`**: der oeffentliche Header behauptete,
  OFDM werde nicht demoduliert (`valid == false`), waehrend der Demodulator
  OFDM vollstaendig demoduliert (CP-Synchronisation, blinde Untertraeger-
  Entzerrung, Bitfolge ueber das Zeit-Frequenz-Raster).
- **`channelize`/`classifyChannelized`-Doku** beschrieb eine Kanalisierung,
  die es nach der Parallelisierung nicht mehr gab.
- **Toter, teurer Pfad entfernt**: die Banddetektion ueber den ganzen Puffer
  und die Tabelle Segment-Band -> Kanal wurden seit Commit 63221fe berechnet,
  aber nicht mehr gelesen (ein kompletter FFT-Durchlauf pro Aufruf).
  Gemessen: 2 Mio Samples 384 -> 319 ms (-17 %), 1 Mio 160 -> 113 ms (-29 %),
  Durchsatz 5,2 -> 6,3 MSamples/s bei unveraenderten Ergebnissen.
- **Ausgabereihenfolge** hing bei gleichwertigen Pulsen (gleiche Zeitlage,
  Frequenz, Laenge) am Zeitverhalten der Threads: die Ergebnisse lagen in
  Buckets je Thread. Jetzt ein Ergebnisvektor je Arbeitsschritt; der Vertrag
  "Reihenfolge unabhaengig von der Threadanzahl" ist damit wirklich erfuellt
  und wird getestet.
- **`detail::parallelFor` war nicht ausnahmesicher**: eine Ausnahme in einem
  Arbeiter beendete den Prozess (`std::terminate`). Jetzt werden alle Threads
  gejoined und die erste Ausnahme wird im Aufrufer erneut geworfen; auch ein
  fehlgeschlagenes Thread-Erzeugen wird aufgeraeumt.
- **Rauschboden doppelt berechnet** im kanalisierten Pfad (zwei volle
  Minimum-Statistiken ueber denselben Puffer) - jetzt einmal.
- **Duplikate zusammengefuehrt**: Nachbearbeitung und Sortierkomparator
  standen zweimal (kanalisierter und Legacy-Pfad), der Parallelblock war eine
  handgeschriebene Kopie von `detail::parallelFor`.
- **Warnungen** (20 Stellen) beseitigt: identische Bedingungszweige,
  ungenutzte Variable, Shadowing in verschachtelten Fits, nutzlose Casts
  (`reinterpret_cast` auf denselben Typ, `static_cast<long>` um `lround`),
  `float`-Promotion.
- **`CMAKE_CXX_STANDARD` wurde nicht vererbt**: Konsumenten, die ihr Ziel in
  einem anderen Verzeichnis definieren, uebersetzten die Header mit dem
  Compiler-Default. Jetzt `target_compile_features(IQClassify PUBLIC
  cxx_std_17)`.

### Geaendert

- **Numerik explizit festgelegt**: `-ffp-contract=off` in `CMakeLists.txt` und
  den `.pro`-Dateien (GCC schaltet die Kontraktion in `-std=c++17` selbst ab,
  Clang nicht). Kontrahierte Auswertung verschiebt knappe
  Schwellenentscheidungen und machte Ergebnisse compilerabhängig.
- `channelize = false` (Legacy-Pfad) ist jetzt ausdruecklich der serielle
  Referenzpfad ohne Dezimierung; die Banddetektion laeuft in beiden Pfaden je
  Segment (vorher: im Standardpfad zusaetzlich ueber den ganzen Puffer, ohne
  Wirkung auf das Ergebnis).
- `-Wall -Wextra` fuer die Bibliothek erweitert (strenge Liste in
  `CMakeLists.txt`); neue Option `IQCLASSIFY_WARNINGS_AS_ERRORS` (Default aus,
  in der CI an). `third_party/pocketfft` ist SYSTEM-Include.
- Benchmark- und Coverage-Aussagen in `docs/PERFORMANCE.md` mit
  Messmaschine, Messaufbau und Vorher/Nachher-Zahlen.

## [1.0.0]

Erster Stand der Bibliothek: Pulssegmentierung, Banddetektion und
-kanalisierung, Stufe 1/2 der Modulationsklassifikation (CW, BPSK, QPSK,
FSK2, Chirp, OFDM, QAM16/64/256, Frank-, P-/Barker-Code),
Modulationsparameter, robuste Demodulation (inkl. OFDM-Raster), Empfaenger-
Korrekturen, Burst-Fusion, Qualitaetsmatrix.
