# IQClassify

Modulationsklassifikation von Pulsen in IQ-Signalen (C++17, statische
Bibliothek).

IQClassify durchsucht einen komplexen Abtaststrom (I/Q, Basisband) nach
Pulsen, trennt gleichzeitig auftretende Pulse in Frequenz und Zeit und
klassifiziert die Modulationsart jedes Pulses in zwei Stufen:

- Stufe 1 (grob): Ton, Frequenzmodulation, Phasenmodulation, flaechiges
  Signal.
- Stufe 2 (fein): Unmodulated (CW), BPSK, QPSK, FSK2, Chirp, OFDM,
  QAM16, QAM64, QAM256, FrankCode (polyphase Frank-Code, Radar: Treppe der
  Momentanfrequenz mit M Stufen; Analyse via `analyzeFrank`: Ordnung M,
  Code-Laenge M^2, Chip-Rate, Code-Phasen), PCode (P1/P2, polyphase
  Radar-Codes mit eigener Frequenz-Treppe; P3/P4 erscheinen als Chirp;
  Analyse via `analyzePcode`: Subtyp, Ordnung M, Code-Phasen) und
  BarkerCode (BPSK-Puls mit Barker-Folge 7/11/13; Analyse via
  `analyzeBarker`: Code, Wiederholungen, Chip-Rate).
  Uebersicht aller klassifizierbaren Modulationsarten mit Bildern:
  [docs/MODULATIONEN.md](docs/MODULATIONEN.md).

## Merkmale

- Kanalweise Bandverarbeitung: `classify` segmentiert zeitlich, detektiert je
  Segment die belegten Baender und behandelt jedes (Segment, Band) als eigenen
  Kanal - Bandpass per FFT-Maske, Mischen auf die Bandmitte, optional
  Dezimierung auf die Nyquistrate des Bandes (`channelDecimate`) und parallele
  Verarbeitung (`threads` ab `parallelMinSamples` Puffern, siehe
  [docs/PERFORMANCE.md](docs/PERFORMANCE.md)). Der `Channelizer`
  (`channelize`/`extract`/`resample`) stellt dieselbe Operation oeffentlich
  bereit, wenn ein Anwender die Kanaele selbst sehen will.
  `classify(...)` mit `channelize = false` ist der serielle Referenzpfad ohne
  Dezimierung; beide Pfade liefern dieselben Ergebnisse (Qualitaetsmatrix).
- Keine Abhaengigkeiten ausser PocketFFT (header-only, vendored unter
  `third_party/pocketfft/`).
- Interne Rechnung in Doppelpraezision; Eingabe als `float` oder `double`.
- Mehrere Pulse pro Puffer: zeitlich getrennt und gleichzeitig in
  verschiedenen Frequenzbaendern.
- Lokalisierung: jeder detektierte Puls wird mit samplegenauer Zeitlage
  (`startSampleFine`/`numSamplesFine`) und Sub-Bin-Mittenfrequenz
  (`centerFreqRefined`) ausgegeben; `extractPulse` liefert den Puls als
  Basisband-Slice direkt aus dem IQ-Puffer (Wiederfinden im Signal).
- Low-SNR: Detektion bis herunter zu ~2 dB SNR (Default `minSnrDb` = 2 dB;
  Band-Bruecke `bandBridgeDb` verschmilzt Rauschluecken in schwachen
  Breitbandsignalen). Reine Rauschpuffer liefern weiterhin keine Pulse.
- Gestörte Pulse (Praxis): Chirps mit stark verrauschter Momentanfrequenz
  und Einbrüchen bleiben ein Puls und werden als `Chirp` erkannt. Der
  Chirp-Fit ist robust (IRLS/Tukey, Ausgabe von r² auf den Inliern und
  der Stützmasse `chirpInliers`), Aussetzer bis 256 Samples werden in
  Segmentierung und Crops gebrückt, ein breiter Sweep bleibt auch bei
  Frequenzlücken ein Band (Sweep-Brücke über die
  Zeit-Frequenz-Trajektorie) und transiente Nebenemissionen eines
  Frequenz-Einbruchs werden aus der Pulsliste entfernt. Grenzen:
  [docs/MODULATIONEN.md](docs/MODULATIONEN.md),
  [docs/TESTSZENARIEN.md](docs/TESTSZENARIEN.md).
- **Modulationsparameter je Puls**: `analyzeParameters` (bzw. `analyzeAll`
  fuer alle Pulse) liefert Traegerfrequenz/-phase, Symboltakt (fraktional,
  untersample-genau), Konstellationsordnung, Pegel, SNR/MER/EVM, IQ-Imbalance
  und DC-Anteil sowie die typabhaengigen Bloecke: FSK-Toene und -Hub,
  OFDM-FFT-/CP-Laenge, Chirp-, Frank-, P-Code- und Barker-Parameter.
- **Robuste Demodulatoren**: `demodulate` liefert fuer BPSK, QPSK,
  QAM16/64/256, FSK2, OFDM-Untertraeger und Barker-Codes entzerrte Symbole,
  Konstellationsindizes und die Bits (Gray-codiert). Batchweise ohne eigenen
  Einschwingvorgang, robust gegen Amplitudenskalierung, Resttraeger,
  konstante Phase, Timingfehler und Ausreisser (Dropouts/Fading); die
  Phasenambiguitaet wird berichtet und ueber `DemodOptions::ambiguityIndex`
  aufgeloest; bei OFDM zusaetzlich die Orientierung der Frequenzachse
  (8 Kandidaten) und die Traegerordnung (`ofdmSubcarrierOrder`). Tutorial, Konventionen und Grenzen:
  [docs/DEMODULATION.md](docs/DEMODULATION.md).
- **Einschwingphase wird erwartet und verworfen**: ein Puls laeuft am Anfang
  ein (AGC, Filtergruppe, Synthesizer) und traegt erst danach Nutzdaten. Die
  betroffenen Symbole werden nicht ausgegeben, sondern in
  `transientSymbols`/`transientSamples` gemeldet (`ModulationParams` und
  `DemodResult`), die Bits beginnen am ersten eingeschwungenen Symbol. Die
  Erkennung ist am Rauschen des eingeschwungenen Teils geeicht - ein sauberer
  Puls wird nie beschnitten (Messwerte: `docs/DEMODULATION.md`, Abschnitt
  5.2; abschaltbar mit `DemodOptions::detectTransient`).
- Analyse-API je Puls: `synchronizePsk` synchronisiert einen PSK-Puls
  phasenrichtig auf den Pulsanfang (Traegerfrequenz/-phase, Symboltakt,
  derotierte Symbole — Batch-Schaetzung, kein Einschwingvorgang),
  `analyzeChirp` liefert alle Parameter eines Chirp-Pulses (Start-/End-
  frequenz, Hub, Steigung, Richtung, r²), `extractSymbols` stellt die
  Symbol-Schnittstelle fuer PSK und FSK2 bereit.
- Klassenkapselung: eine Fassade (`ModulationClassifier`), alle
  Schwellwerte konfigurierbar (`ClassifierConfig`).
- Deterministische Testsuite ohne externes Testframework: 478 Szenarien
  (SNR-Raster, Oversampling, Frequenzlagen, Chirp-Varianten, Pulslaengen,
  Mehrpuls, Seed-Streuung, Radar-Codes, gestoerte Momentanfrequenz, stark
  gestoerte Pulse, float/double-Paritaet der Analyse-API, QAM-Korrekturschalter,
  Threadzahl-Unabhaengigkeit) plus Haertungsfaelle (Nullzeiger, leere und
  NaN-beladene Eingaben, Dropouts im Puls).
- Zusaetzlich eine **Qualitaetsmatrix** (`iqclassify_quality`) als
  Stresstestsuite: 27 Szenariofamilien mit 858 Faellen ueber Raster und
  Seeds, je Familie eine erzwungene Mindestquote, Konfusionsmatrix und
  Fehlerverteilung im Report (Pulsketten, kurze Pulse, Frequenzdichte,
  Pegelunterschiede, Oversampling/Rolloff, Lokalisierung, Spektralraender,
  Low-SNR, Invarianten, Fehlalarme, Pfadaequivalenz, Pufferrand, Fading,
  DC-Offset, starke Stoerungen, Empfaenger-Korrekturen, Burst-Fusion).
  Details und die dokumentierten Grenzen:
  [docs/TESTSZENARIEN.md](docs/TESTSZENARIEN.md).
- Envelope-Merkmale der OFDM-Gruppe werden auf dem **Puls-Support**
  gemessen (ohne die Crop-Polsterung). Damit sind CV/PAPR unabhaengig von
  Pulslaenge und Polsterung; kurze PSK/QAM-Pulse landen nicht mehr
  faelschlich in der OFDM-Gruppe.
- Robust gegen Amplitudenschwankungen (Fading): Ein Puls mit schwankender
  Amplitude bleibt durch Fade-Merge ein Puls (solange der Einbruch nicht
  bis auf den Rauschboden faellt) und wird korrekt lokalisiert. Die
  *Klassifikation* ist bei tiefem, langsamem Fading eingeschraenkt (die
  Huellkurve wird mehrdeutig, die Klasse kann auf OFDM kippen) - siehe
  docs/TESTSZENARIEN.md, Familie 16.
- Haertung der Eingabepfade: NaN/Inf-Samples verhalten sich wie
  Schweigephasen und vergiften weder FFT-Fenster noch Statistiken
  (siehe docs/METHODOLOGY.md).
- Impuls-Begrenzer (`despike`): kurze, nicht bandbegrenzte Ausreisser
  (Zuendanlage, ESD, Schaltfunken) werden vor der Banddetektion durch
  lineare I/Q-Interpolation zwischen den Nachbarn ersetzt. Gemessen
  verbessert das die Trefferquote unter Impulsstoerung von 1/18 auf 18/18;
  Pulsflanken, Clipping-Plateaus und reines Rauschen bleiben unangetastet.
- Zeitgleiche Doppeldetektionen desselben Emitters (gleiche Zeit- und
  Frequenzlage, deutlich verschiedene Konfidenz) werden entfernt, echte
  zeitgleiche Emitter in getrennten Baendern bleiben erhalten.
- **Empfaenger-Korrekturen** als Rueckfall, wenn die direkte Entscheidung
  unbefriedigend ist. Jede Stufe protokolliert im Ergebnis, ob sie
  eingegriffen hat (`correctionDrift`, `correctionEcho`,
  `correctionImageReject`), und der Score vor der Korrektur bleibt als
  `confidenceRaw` erhalten:
  - *Traegerdrift-Autofokus*: findet eine lineare Frequenzrampe
    (Oszillator-Einschwingen, Doppler-Rate) kohaerent ueber die zyklische
    Kohaerenz und entfernt sie. Eine Regressionsgerade waere dafuer
    strukturell zu ungenau (Rauschboden 5e-7 -> 21 rad ueber 3700 Samples).
    Gemessen: Drift-Achse 32 -> 42 bzw. 24 -> 39 Treffer.
  - *IQ-Bildkorrektur*: widely-lineare Dekorrelation der I/Q-Imbalance in
    der QAM-Ordnungsbestimmung. Gemessen: IQ-Achse 39 -> 43.
  - *Mehrweg-Entzerrung* ist **Opt-in** (`echoEqualize`, Default false): die
    Mathematik steht (geometrische Reihe, zwei physikalisch hergeleitete
    Tore gegen Selbstaehnlichkeit), aber sie kostet gemessen 27 % Laufzeit
    ohne messbaren Gewinn - siehe docs/PERFORMANCE.md.
- **Entscheidungsscore mit Unsicherheitsmarke**: `confidence` ist bewusst als
  *ordinaler* Score dokumentiert, nicht als Wahrscheinlichkeit (gemessene
  Zuordnung Score -> Trefferquote in docs/METHODOLOGY.md). `ambiguous`
  markiert schwach belegte Entscheidungen und jede, die eine Korrektur
  getragen hat.
- **Burst-Fusion**: Pulse desselben Senders (gleiche Mittenfrequenz,
  gleiche Bandbreite) werden gruppiert und score-gewichtet fusioniert
  (`burstCount`, `burstModulation`, `burstConfidence`); ein Puls, der der
  Mehrheit widerspricht, wird als `ambiguous` markiert. Gemessen holt das
  einen gestoerten Puls von 80.0 % auf 92.6 % (saubere Nachbarn: 94.4 %).

## Bauen mit CMake

    cmake -B build -DCMAKE_BUILD_TYPE=Release
    cmake --build build
    ctest --test-dir build        # beide Suiten (Option IQCLASSIFY_BUILD_TESTS)

Einzeln:

    ./build/iqclassify_tests      # Einzelfaelle (478 Szenarien)
    ./build/iqclassify_quality    # Szenarienmatrix (27 Familien, ~20 s)

Installieren und in einem eigenen Projekt verwenden:

    cmake --install build --prefix /opt/iqclassify
    #   find_package(IQClassify 1.1 REQUIRED)
    #   target_link_libraries(app PRIVATE IQClassify::IQClassify)

Das exportierte Ziel bringt Include-Pfad und die C++17-Anforderung mit.
Ausfuehrlich (auch Unterprojekt, qmake, ohne Buildsystem, Versionspruefung):
[docs/EINBAU.md](docs/EINBAU.md).

## Bauen mit qmake

    qmake IQClassify.pro
    make                          # erzeugt libIQClassify.a

Testsuite:

    cd tests
    qmake IQClassifyTests.pro && make && ./iqclassify_tests
    qmake IQClassifyQuality.pro && make && ./iqclassify_quality

Einbindung in ein qmake-Konsumentenprojekt:

    include(IQClassify.pri)

## Verwendung

    #include "iqclassify/iqclassify.hpp"

    iqclassify::ClassifierConfig cfg;              // Optionen/Schwellwerte
    iqclassify::ModulationClassifier clf(cfg);
    std::vector<std::complex<float>> iq = /* ... */;
    for (const auto& pulse : clf.classifyF(iq.data(), iq.size())) {
        // pulse.modulation, pulse.confidence, pulse.centerFreqNorm, ...
        // Puls zeitlich/frequenztechnisch wiederfinden (fs = 1 normiert):
        //   t0 = pulse.startSampleFine, len = pulse.numSamplesFine,
        //   f0 = pulse.centerFreqRefined
        auto slice = clf.extractPulseF(iq.data(), iq.size(), pulse);
        // slice[k] == iq[pulse.startSampleFine + k], auf f0 verschoben

        // Modulationsparameter des Pulses:
        auto pm = clf.analyzeParametersF(iq.data(), iq.size(), pulse);
        //   pm.sps, pm.symbolRateNorm, pm.carrierFreqNorm, pm.order,
        //   pm.merDb, pm.evmRmsPercent, pm.fsk/ofdm/chirp/frank/...
        // Symbole und Bits (BPSK/QPSK/QAM/FSK2/Barker):
        auto dm = clf.demodulateF(iq.data(), iq.size(), pulse);
        //   dm.symbolIndex[k], dm.symbols[k], dm.decisions[k], dm.bits
        //   Symbol k liegt bei startSample + timingOffset + k * sps
    }

    // Spektrale Kanalisierung: Kanaele um die Energiebereiche des Spektrums,
    // je Kanal extrahieren (Bandpass), auf die Kanalmitte mischen, resamplen:
    iqclassify::Channelizer chz(cfg);
    for (const auto& ch : chz.channelize(iq.data(), iq.size(), /*decimate=*/4)) {
        // ch.centerNorm: Kanalmitte (zyklisch, fs normiert), ch.y: Basisband
        // (Laenge n/4 bei decimate=4); ch.y[m] == iq[m*4], auf ch.centerNorm
        // verschoben und tiefpassgefiltert (Anti-Alias vor der Dezimierung)
    }

Alle Frequenzen sind auf die Abtastrate normiert (fs = 1). Alle Ergebnisse
(`PulseResult`, `PskSync`, `ChirpParams`, `SymbolStream`, `ModulationParams`,
`DemodResult`) beziehen sich auf
das Originalsignal — Zeit in Samples des Originalpuffers, Frequenzen zyklisch
in [0,1) der Originalabtastrate.

### Sehr kurze Pulse (~180 Samples, z. B. 13 BPSK-Bit bei sps=8)

Kurze Puffer werden automatisch erkannt: Ist der extrahierte Basisband-Slice
kuerzer als 1024 Samples, wird er vor der Analyse per Anti-Image-Tiefpass
interpolierend hochgesamplelt (`ClassifierConfig::upsample`, 0 = automatisch
`U = clamp(ceil(1024/len), 1, 8)`, 1 = aus, >1 = fester Faktor). Das
Upsampling sitzt bewusst auf dem Slice und nicht am Puffer-Eingang: Dort
ist der Anti-Image-Filter unkritisch (der Slice ist schmalbandig) und die
Banddetektion bleibt in der Originalrate. Zeiten der Ergebnisse werden auf
das Original zurueckgerechnet, Frequenzen bleiben in der Originalrate.
Zusaetzlich stellt `ClassifierConfig::shortPulseProfile()` feinere
Segmentierung, kleinere Mindestpulslaenge (`minPulseLen=96`) und eine
niedrigere Symbolschwelle (`timingMinSyms=8`) bereit. Der Rauschboden bei
wenigen Bloecken wird per 10%-Perzentil geschaetzt.

    iqclassify::ClassifierConfig cfg =
        iqclassify::ClassifierConfig::shortPulseProfile();
    iqclassify::ModulationClassifier clf(cfg);
    auto pulses = clf.classify(iq.data(), iq.size());
    // 180-Sample-Puffer mit BPSK 13 Bit @ fc=0.13, 20 dB SNR:
    // 1 Puls, centerFreqRefined = 0.130 (10/10 Seeds, siehe Test 20)

Das Default-Profil bleibt auf laengere Pulse kalibriert (`minPulseLen=400`
— ein 180-Sample-Puffer liefert dort definiert 0 Pulse). Bei nur ~13
Symbolen ist die Feinklassifikation (BPSK/QPSK/QAM-Nachbarn) grenzwertig;
Detektion, Zeitlage und Frequenz sind jedoch zuverlaessig.

## Performance

Benchmark-Tool (Puffer von 10k bis 2M Samples):

    cmake -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build
    ./build/iqclassify_benchmark

Ergebnis: ~linear skalierend (2M Samples mit 250 Pulsen in ~0.32 s mit
automatischer Parallelverarbeitung, ~6,3 MSamples/s; seriell ~1,1 s).
Spaerliche 2M-Sample-Puffer mit wenigen Pulsen liegen im Bereich
~100 MSamples/s, weil das Energie-Gate die meiste Arbeit ueberspringt.
Zahlen, Messaufbau und Vorher/Nachher-Vergleich:
[docs/PERFORMANCE.md](docs/PERFORMANCE.md).

## Bilder

![Pipeline-Blockschaltbild](docs/images/pipeline.png)

![Detektion und Lokalisierung](docs/images/detection.png)

Zeit-Huellkurve und Detektionsspektrum eines Demo-Puffers (QPSK + CW + FSK2
bei 20 dB SNR) mit den lokalisierten Pulsen: feine Zeitfenster (gelb),
detektierte Baender (blau) und Sub-Bin-Mittenfrequenzen (farbige Linien).

![Spektrogramm mit lokalisierten Pulsen](docs/images/spectrogram.png)

Spektrogramm desselben Puffers mit den Puls-Rechtecken (Zeit x Frequenz) aus
den Klassifikationsergebnissen.

![Polyphase-Codes und Barker-Code](docs/images/codes.png)

Momentanfrequenz (f_inst) je eines Frank-, P1-, P2-, P3-, P4- und
Barker13-Pulses mit dem echten Label der Pipeline (rot) inkl. Analyse-Infos
(Subtyp/Ordnung bzw. Code-Laenge/Wiederholungen).

Die Bilder werden deterministisch aus einem Demo-Puffer und den echten
Klassifikationsergebnissen erzeugt (aus dem Repo-Root):

    cmake --build build --target iqclassify_readme_images
    ./build/iqclassify_readme_images docs/images

## Dokumentation

- `docs/EINBAU.md` Einbau-Tutorial (CMake `find_package`, Unterprojekt, qmake,
  ohne Buildsystem, Versionspruefung, Stolpersteine)
- `docs/API.md` Programmierschnittstelle
- `docs/REQUIREMENTS.md` Anforderungen und Leistungsumfang
- `docs/METHODOLOGY.md` Methodik, Schwellwerte, Validierung, Grenzen
- `docs/TESTSZENARIEN.md` Testszenarien, Qualitaetsmatrix, Grenzen
- `docs/MODULATIONEN.md` klassifizierbare Modulationsarten mit Bildern
- `docs/PERFORMANCE.md` Laufzeiten, Messaufbau, Optimierungen
- `CHANGELOG.md` Aenderungen je Version, `CONTRIBUTING.md` Mitarbeit,
  `AGENTS.md` Hinweise fuer automatisierte Beitraege

## Verzeichnisstruktur

    include/iqclassify/   oeffentliche Header (Schirmheader: iqclassify.hpp)
    src/                  Implementierung
    tests/                 Testsuiten (Signalgeneratoren, Einzelfaelle,
                           Qualitaetsmatrix)
    tools/                 Bildgenerator fuer die README-Bilder (docs/images/)
    third_party/pocketfft/ vendorte FFT (BSD-3-Klausel, Max-Planck-Gesellschaft)
    cmake/                 Projektpflege (Quellenlisten, Versionsabgleich,
                           find_package-Vorlage)
    docs/                  Doku (Einbau, API, Methodik, Szenarien, Performance)

## Lizenz

MIT, siehe `LICENSE`. PocketFFT unterliegt seiner eigenen Lizenz, siehe
`third_party/pocketfft/LICENSE.md`.

### Schwache Signale und kontinuierliche Aufnahmen

Fuer schwache Pulse in beliebiger Frequenzlage steht ein optionales
robustes Empfangsprofil zur Verfuegung (siehe [API](docs/API.md#robuster-empfaengerpfad-optional)):

```cpp
auto cfg = iqclassify::ClassifierConfig::robustReceiverProfile();
iqclassify::StreamingClassifier stream(cfg);
auto found = stream.push(iq.data(), iq.size());
auto end = stream.flush();
found.insert(found.end(), end.begin(), end.end());
```

Ergebnisse enthalten absolute Sampleindizes; `weakSignalDetection`,
`correctionFading`, `truncated` und `ambiguous` machen unsichere
Beobachtungen sichtbar. Der bisherige Default bleibt unveraendert.
Messgrenzen, Tests und die CLI-/Python-/SigMF-Schnittstelle sind in
[API](docs/API.md), [Methodik](docs/METHODOLOGY.md) und
[Performance](docs/PERFORMANCE.md) dokumentiert.
