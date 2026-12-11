// IQClassify - Konfiguration aller Schwellwerte und Parameter.
//
// Jede Groesse entspricht einem validierten Parameter des
// Referenzprototyps; die Standardwerte sind gegen simulierte Pulsen
// (BPSK, QPSK, FSK2, Chirp, CW, OFDM, QAM16/64/256) bei 5..20 dB SNR
// und Oversamplingfaktoren 4/8/16 kalibriert. Aenderungen erfordern eine
// erneute Validierung gegen die Testsuite (tests/).

#pragma once

#include <cstddef>

namespace iqclassify {

struct ClassifierConfig {
    // ---- Kanalisierte Verarbeitung (Standardpfad)
    //
    // Was hier geschaltet wird, ist die *Form* der Bandverarbeitung, nicht ob
    // Baender detektiert werden (das tut immer der BandExtractor):
    //   true  = jedes (Zeitsegment, Band) wird als eigener Kanal extrahiert
    //           (Bandpass per FFT-Maske, Mischung auf die Bandmitte),
    //           optional auf die Nyquistrate seines Bandes dezimiert
    //           (channelDecimate, Schwellwerte werden mitskaliert) und ueber
    //           threads/parallelMinSamples parallel verarbeitet.
    //   false = Legacy-Pfad: dieselbe Extraktion, aber seriell und ohne
    //           Dezimierung (Vergleichs- und Referenzpfad; beide Pfade sind
    //           laut Qualitaetsmatrix ergebnisaequivalent).
    bool channelize = true;
    int upsample = 0;         // Upsampling des extrahierten Basisband-Slices fuer
                              // sehr kurze Pulse (z. B. 180-Sample-Puffer mit 13
                              // BPSK-Bit bei sps=8): 0 = automatisch (Slice < 1024
                              // Samples -> U = clamp(ceil(1024/len),1,8)), 1 = aus,
                              // >1 = fester Faktor U. Sample-basierte Schwellwerte
                              // werden mit U skaliert, Bandbreite/Bins der Merkmale
                              // umgerechnet, Ergebniszeiten auf das Original
                              // zurueckgerechnet (/U); Frequenzen bleiben in der
                              // Originalrate (Kanalisierung laeuft unveraendert)
    int threads = 0;          // Parallelverarbeitung der Kanaele/Segmente:
                              // 0 = automatisch (min(hardware_concurrency, 8)),
                              // 1 = seriell. Wirkt ab parallelMinSamples
                              // Pufferlaenge; Ergebnisse sind
                              // threadzahl-unabhaengig identisch (jeder
                              // Arbeitsschritt hat seinen eigenen
                              // Ergebnisplatz, die Ausgabe wird danach in die
                              // dokumentierte Reihenfolge sortiert).
    std::size_t parallelMinSamples = 32768;
                              // Mindest-Pufferlaenge, ab der `threads`
                              // ueberhaupt greift. Darunter dominieren die
                              // Thread-Startkosten den Nutzen, deshalb der
                              // Default. Konfigurierbar, weil die Schwelle
                              // maschinenabhaengig ist: auf einem einzelnen
                              // Kern, in einem Container mit CPU-Quota oder
                              // auf einer Zielplattform mit teuren
                              // Thread-Starts bremst Parallelitaet mehr, als
                              // sie einbringt - dort auf einen sehr grossen
                              // Wert setzen (oder `threads = 1`).
    int channelDecimate = 1;  // Resample-Faktor je Kanal (1 = volle Abtastrate);
                              // wird pro Kanal auf <= floor(1/Kanalbreite)
                              // begrenzt; sample-basierte Schwellwerte der
                              // Folgestufen werden entsprechend skaliert und die
                              // Ergebnisse zurueckgerechnet

    // ---- Pulssegmentierung (Energie im Block)
    std::size_t segWin = 64;        // Blocklaenge / Energie-Fenster
    std::size_t segFloorGroup = 16; // Bloecke pro Rauschboden-Gruppe
    double segOnDb = 8.0;           // Hysterese: Ein-Schwelle ueber Boden
    double segOffDb = 5.0;          // Hysterese: Aus-Schwelle ueber Boden
    std::size_t segMargin = 64;      // beidseitig angelagerte Samples
    std::size_t segBridgeSamples = 256;  // Aussetzer-Bruecke der Segmentierung:
                                     // Zwei Segmente werden verschmolzen, wenn
                                     // der *physikalische* Abstand (Luecke
                                     // ohne die beidseitigen Sicherheits-
                                     // raender) bis hierher reicht. Ein
                                     // kurzer Einbruch bis auf den Rauschboden
                                     // (Interferenz-Blanking, Fading-Notch,
                                     // Dropout) ist derselbe Puls und darf
                                     // nicht in Fragmente zerfallen, die dann
                                     // einzeln - und falsch - klassifiziert
                                     // werden. Bei 2 dB SNR getestet: ein
                                     // 150-Sample-Loch in einem 4000-Sample-
                                     // Chirp ergab vorher drei "Pulse"
                                     // (QAM256/Unknown/Chirp), jetzt einen.
                                     // 0 = nur direkt aneinanderstossende
                                     // Segmente verschmelzen (altes Verhalten).
                                     // Bewusste Grenze: die Bruecke ist eine
                                     // feste Laenge, keine Quote der Puls-
                                     // laenge. Eine Quote wuerde bei langen
                                     // Pulsen echte Pulsfolgen (PRI rund
                                     // 1000 Samples) verschmelzen.
    std::size_t minPulseLen = 400;   // minimale akzeptierte Pulslaenge
    std::size_t minAnalyzeLen = 256; // Mindestlaenge eines Crops fuer Symbolanalyse
                                     // und CP-Autokorrelation (Stufe 2)
    double cropOnRelDb = 12.0;       // Crop-Ein: innerhalb dieses Bereichs des Slice-Maximums
    double cropOffRelDb = 20.0;      // Crop-Aus: unterhalb dieses Bereichs des Slice-Maximums
    std::size_t cropBridgeSamples = 256;  // Aussetzer-Bruecke der Crops: Crops,
                                     // deren *physikalischer* Abstand (Luecke
                                     // ohne die beidseitigen Sicherheits-
                                     // raender) bis hierher reicht, werden
                                     // verschmolzen, auch wenn die Luecke bis
                                     // auf den Rauschboden faellt (Blanking/
                                     // Notch/Dropout innerhalb eines Pulses).
                                     // Ohne Bruecke zerfiel ein 4000-Sample-
                                     // Chirp mit zwei 150-Sample-Loechern in
                                     // drei Fragmente (QAM256/Unknown/QAM256);
                                     // mit Bruecke bleibt er ein Chirp.
                                     // Gleiche Laenge und gleiche Definition
                                     // wie segBridgeSamples: ein Aussetzer muss
                                     // in beiden Stufen derselbe sein, sonst
                                     // zerfaellt der Puls in der Stufe, die
                                     // die kuerzere Bruecke hat. Messung: mit
                                     // scheinbar gleichen 256 Samples (aber
                                     // einmal mit, einmal ohne Sicherheitsrand
                                     // gemessen) brach ein 4000-Sample-Chirp
                                     // mit sechs 160-Sample-Notches trotzdem
                                     // in zwei Pulse (FrankCode/QAM256).
                                     // 0 = aus (nur Fade-Merge).
    double cropFadeMergeDb = 5.0;    // Fade-Merge: zwei Crops verschmelzen, wenn die
                                     // Luecke nie unter (cropFadeMergeDb ueber dem
                                     // slice-eigenen Minimum) fiel, also kein
                                     // Schweigen, sondern ein Amplituden-Einbruch ist

    // ---- Impuls-Begrenzer (Despiker, Empfaengerfunktion vor der Analyse)
    // Ein Zuend-/ESD-/Schaltimpuls ist ein bis wenige Samples langer
    // Ausreisser und *nicht* bandbegrenzt. Er verfaelscht drei Dinge
    // gleichzeitig: die Huellkurvenstatistik (CV/PAPR, also die
    // OFDM-Entscheidung), das Spektrum (Bandbreite, Bandaufteilung, SNR) und
    // die Momentanfrequenz. Gemessen (20 dB, 4 Impulse der Laenge 4 mit
    // dreifachem Effektivwert): QPSK wurde als QAM256, Frank8 als Chirp und
    // FSK2 als zwei Pulse gemeldet; mit Begrenzer bleiben alle drei richtig.
    //
    // Der Begrenzer laeuft je Segment vor Banddetektion und Extraktion (also
    // vor allem, was analytisch aus dem Zeitsignal folgt). Er interpoliert
    // I und Q *linear zwischen den Nachbarn* eines kurzen Laufs. Das ist die
    // physikalisch richtige Rekonstruktion: das Nutzsignal ist bei sps >= 4
    // ueberabgetastet, ein Stoerimpuls von wenigen Samples liegt also
    // innerhalb seiner Bandbreite, und ein Empfaenger-Blanker macht genau
    // diese Interpolation. Sie erhaelt Betrag *und* Phase; ein blosses
    // Herunterziehen des Betrags laesst die (vom Impuls bestimmte) Phase
    // stehen und zerstoert bei PSK/QAM genau die Information (gemessen:
    // Barker/Frank brachen damit zusammen).
    //
    // Kein Eingriff bei:
    //   - breiten Ausreissern (Lauf > despikeMaxRun: das ist ein anderes
    //     Signal, kein Impuls),
    //   - Plateaus (ein geclippter Verlauf hat *ausserhalb* des Laufs
    //     dieselbe Amplitude; nur echte Spitzen ueber ihren Nachbarn werden
    //     korrigiert),
    //   - digitaler Stille (Median ~ 0),
    //   - Signalen ohne Ausreisser (QAM256 hat Spitze/Median ~2.15, OFDM
    //     3.33; QAM256 bleibt bei 3.0 unberuehrt),
    //   - Spitzen, deren Umgebung auf dem Rauschboden liegt (Rausch-
    //     ausreisser, siehe despikeFloorDb).
    bool despike = true;             // Impuls-Begrenzer aktiv
    std::size_t despikeWin = 4;      // halbe Fensterbreite des lokalen Medians
    double despikeRatio = 3.0;       // Ausreisser-Schwelle gegen den Median
    std::size_t despikeMaxRun = 8;   // max. Laenge eines Impulses in Samples
    double despikeFloorDb = 6.0;     // Mindestabstand der Impulsumgebung ueber
                                     // dem Rauschboden, damit ueberhaupt
                                     // repariert wird (0 = Bedingung aus).
                                     // Ohne diese Bedingung interpoliert der
                                     // Begrenzer auch reine Rauschspitzen
                                     // (0.2 % der Samples liegen ueber dem
                                     // Dreifachen des lokalen Medians); das
                                     // veraenderte die Statistik eines
                                     // unberuehrten Ausschnitts und kippte
                                     // gemessen einen Barker-7-Puls von
                                     // BarkerCode auf BPSK.

    // ---- Zyklostationaere Evidenz (BPSK/QPSK)
    // Q_2 = |sum s^2| / sum |s|^2 auf den traegerbefreiten Symbolen, maximiert
    // ueber den Traeger (detail::cyclicCoherence). Physikalisch die
    // Konstellationssymmetrie: 1 fuer BPSK/CW, ~0 fuer QPSK und QAM >= 16.
    // Gemessen bei 20 dB: BPSK 0.95, QPSK 0.12, QAM16 0.15, QAM64 0.16,
    // CW 0.99. Wirkt als *zusaetzliche* Evidenz neben der Phasenfaltung.
    double tCyc2 = 0.55;      // ab hier BPSK-Evidenz
    double tCyc2Low = 0.35;   // darunter QPSK-Evidenz (bei passendem k42)
    double tCyc4 = 0.50;      // ab hier 4-Phasen-Evidenz (QPSK 0.63,
                              // QAM64 0.29, BPSK 0.97)
    double tCycK42Min = 1.2;  // BPSK-Gate: konstante Huellkurve genuegt;
                              // schliesst CW (k42 ~ 1) aus

    // ---- Mehrweg (Echo): Erkennung und Entzerrung
    // Ausfuehrliche Begruendung an estimateEcho/equalizeEcho in
    // src/Classifier.cpp. Kurz: ein zweiter Pfad (Bodenreflexion, Gebaeude)
    // erzeugt y = x + c*x(t-d). Die Autokorrelation des komplexen Signals
    // zeigt den Peak bei d; die Entzerrung ist die geometrische Reihe
    // 1/(1+c*z^-d) als nicht iterative FIR (deterministisch, testbar).
    bool echoEqualize = false;       // Echo-Entzerrung als Rueckfall (Opt-in)
    long echoMaxDelay = 64;          // max. gesuchte Verzoegerung (Samples)
    long echoMinDelay = 3;           // absolute Untergrenze (Samples)
    double echoMinRho = 0.30;        // Mindest-Autokorrelation fuer "Echo"
    int echoTaps = 6;                // Glieder der Inversen (|c|=0.5: Rest < 2 %)

    // Zwei *physikalisch hergeleitete* Tore, die verhindern, dass die
    // Selbstaehnlichkeit der Modulation fuer ein Echo gehalten wird. Ohne
    // sie erkannte der Schaetzer auf sauberen Signalen ein "Echo" und die
    // Entzerrung beschaedigte sie (gemessen: barker-7 -> QPSK, sps4-FSK2 ->
    // QPSK, barker-11 -> Barker-Code-Suche scheitert).
    //
    // (a) echoMaxRho - obere Schranke aus der Zwei-Pfad-Algebra.
    //     Fuer y[n] = x[n] + c*x[n-d] mit mittlerer Leistung s^2 und
    //     unkorreliertem x gilt
    //         r_y(d) = c*s^2        und      E|y|^2 = s^2*(1+|c|^2),
    //     also normiert
    //         |rho| = |c| / (1+|c|^2) <= 0.5      (Maximum bei |c| = 1).
    //     Ein Peak *oberhalb* von 0.5 kann daher kein Echo mit |c| <= 1
    //     sein - er stammt zwangslaeufig aus der Selbstaehnlichkeit des
    //     Signals (wiederholter Code, periodische Modulation). Genau das war
    //     der Fall barker-7: 5 Perioden eines 7-Chip-Codes bei 8 Samples/Chip
    //     ergeben einen Peak bei k = 56 mit |rho| = 0.766 - ein Wert, den ein
    //     Zwei-Pfad-Kanal physikalisch nicht erzeugen kann.
    //     Der Zuschlag auf 0.52 ist die Stichprobenstreuung des Schaetzers.
    double echoMaxRho = 0.52;
    //
    // (b) echoCoherenceGap - untere Schranke aus der Fourier-Dualitaet.
    //     Belegt ein Signal die Bandbreite B (fraktional), so hat seine
    //     Autokorrelation ihr erstes Minimum bei k = 1/B (Rechteck-PSD:
    //     sin(pi*B*k)/(pi*B*k)). Fuer k < 1/B ist der Verlauf allein durch
    //     die Pulsform bestimmt und traegt keine Kanalinformation. Der
    //     Schaetzer sucht deshalb erst ab d >= echoCoherenceGap / B. Bei den
    //     RRC-Pulsen der Suite (sps 8, alpha 0.25 -> B = 1.25/8 = 0.156) ist
    //     das d >= 7 Samples; ein 3-Sample-Peak (barker-11, sps4-FSK2) wird
    //     damit korrekt als Pulsform verworfen, ein echtes Echo bei d = 8
    //     (eine Symbollaenge) bleibt im Suchbereich.
    double echoCoherenceGap = 1.0;
    // Anzahl der Kandidaten-Verzoegerungen, die die Modellwahl durchprobiert.
    // Mehr Kandidaten kosten je eine Merkmalsextraktion plus Stufe 2; drei
    // decken die Faelle ab, in denen zwei Nebenpeaks (Code-Periode und
    // Nachbarpeak) den echten Echo-Peak in der Rangfolge ueberholen.
    int echoCandidates = 3;

    // ---- Burst-Fusion (Mehrpuls-Auswertung, siehe PulseResult::burstIndex)
    //
    // Pulse desselben Senders werden gruppiert (gleiche Mittenfrequenz,
    // gleiche Bandbreite) und ihre Einzelentscheidungen score-gewichtet
    // fusioniert. Nutzen gemessen: bei *rauschgetriebenen* Fehlern steigt die
    // Trefferquote eines Bursts mit der Pulszahl; gegen *systematische*
    // Verwechslungen (Chirp/Frank, BPSK/Barker) hilft sie nicht - dort irren
    // alle Pulse gleich. Die Fusion ist deshalb eine Zusatzinformation, kein
    // Ersatz fuer die Einzelentscheidung.
    bool burstFuse = true;        // Fusion berechnen
    double burstFreqTol = 0.01;   // max. Abstand der Mittenfrequenzen
                                  // (fraktional). Messwert der Lokalisierung:
                                  // Median 0.0013, p90 0.0038 - 0.01 ist gut
                                  // das 2.5-fache des p90
    double burstBwTol = 0.25;     // max. relative Bandbreitenabweichung

    // ---- Entscheidungsscore: Unsicherheitsmarke
    //
    // Der Score der Stufe 2 ist ordinal (siehe PulseResult::confidence) und
    // je Klasse unterschiedlich steil. Diese Schwelle setzt die Marke
    // PulseResult::ambiguous fuer "die Entscheidung ist schwach belegt".
    // Die Zuordnung Score -> Trefferquote wird in docs/METHODOLOGY.md
    // (Abschnitt "Entscheidungsscore") gemessen dokumentiert; die Marke ist
    // bewusst konservativ gesetzt (lieber ein Fall zu viel markiert als eine
    // falsche Entscheidung unmarkiert). Zusaetzlich wird `ambiguous` bei
    // jeder angewandten Empfaenger-Korrektur gesetzt (Drift/Echo/
    // Bildkorrektur), weil dort die Evidenz nicht direkt gemessen wurde.
    double ambiguousMinConf = 0.40;

    // ---- QAM-Ordnungsbestimmung: Bildkorrektur und Begrenzungsmodell
    // (ausfuehrliche Begruendung an qamOrder in src/Classifier.cpp)
    bool qamImageReject = true;      // IQ-Spiegelbild vor der Ordnungsschaetzung
                                     // entfernen (widely-lineare Dekorrelation)
    double qamImageMinAlpha = 0.12;  // Mindest-Bildkoeffizient fuer die
                                     // Korrektur (bei 400 Symbolen streut der
                                     // Stichprobenwert um ~0.05)
    bool qamClipModel = false;       // ideale Konstellation auf den
                                     // gemessenen Begrenzungsradius kappen
    double qamClipPercentileScale = 1.15;  // Zuschlag auf das 95-%-Perzentil:
                                     // so liegt der Radius bei unbegrenzten
                                     // Signalen ueber dem idealen Spitzenwert
                                     // und das Modell ist wirkungslos

    // ---- Empfaengerfunktion: Traegerdrift-Entzerrung
    //
    // Ein Oszillator, der waehrend des Pulses einschwingt, ein
    // Frequenzsynthese-Sprung oder die Doppler-Rate eines bewegten Ziels
    // erzeugen eine *lineare Frequenzrampe* ueber den Puls. Fuer die
    // Klassifikation ist sie verheerend, obwohl ihr Hub winzig ist: bei
    // BPSK/QPSK ist der Empfaenger auf einen konstanten Traeger kalibriert,
    // die Phasenfaltung (f2/f4) bricht ein, und der Puls faellt auf
    // "konstanter Modulus ohne Faltstruktur" (Unknown). Gemessen (9
    // Standardklassen, 20 dB, 4 Seeds): mit Hub 0.001 sinkt die Trefferquote
    // von 96 % auf 67 %, mit Hub 0.004 auf 50 % - BPSK/QPSK/QAM64/CW gehen
    // dabei vollstaendig verloren (0/4).
    //
    // == Physikalische Abgrenzung zum Chirp ==
    // Die Rampe wird nur entfernt, wenn ihr Hub klein gegen die *belegte
    // Bandbreite* ist (`driftMaxBwFrac`): was weniger als die Haelfte der
    // Bandbreite durchlaeuft, ist eine driftende Traegerfrequenz, kein
    // Sweep-Signal. Ein echter Chirp (Hub ~ Bandbreite) und ein
    // Frank-/P-Code (Treppe, Hub ~ Bandbreite) bleiben unangetastet - sonst
    // wuerde die Entzerrung genau die Information loeschen, die die
    // Chirp- und Code-Erkennung braucht.
    //
    // Dokumentierte Grenze: ein *schmalbandiger* Traeger (CW, bw ~ 0.003)
    // mit Drift hat einen Hub in der Groessenordnung seiner eigenen
    // Bandbreite; er wird deshalb nicht entzerrt und als Chirp (kleiner Hub)
    // gemeldet. Das ist physikalisch vertretbar - ein frequenzmodulierter
    // Traeger ist ein Chirp mit kleinem Hub.
    // Der Suchlauf (detail::autofocusChirpRate) maximiert die zyklische
    // Kohaerenz |sum y^m|/sum|y|^m ueber die Chirprate. Das ist ein
    // kohaerentes Verfahren ueber den ganzen Puls und deshalb rund 100-mal
    // genauer als ein Kleinste-Quadrate-Fit an die Momentanfrequenz
    // (dessen Rauschgrenze bei 3700 Samples und 20 dB bei etwa 5e-7
    // cycles/sample^2 liegt - ein Fehler dieser Groesse erzeugt bereits
    // pi*df*n^2 = 21 rad Restphase und zerstoert einen sauberen Puls).
    //
    // Gemessen (12 Klassen, 4 Seeds, 20 dB): mit Hub 0.001 steigt die
    // Trefferquote durch den Autofokus von 31/48 auf 46/48, mit Hub 0.004
    // von 26/48 auf 46/48 (sauber: 45/48).
    //
    // == Laufzeit ==
    // Der Suchlauf laeuft nur als *Rueckfall*: wenn das Ergebnis Unknown ist
    // oder die Konfidenz unter autofocusMinConf liegt. Im Normalfall kostet
    // er nichts; ein beduerftiger Puls zahlt ~40 Auswertungen auf einem auf
    // 512 Punkte dezimierten Signal (keine Transzendenten im inneren Kreis).
    bool driftEqualize = true;        // Traegerdrift entfernen
    double driftMinSweep = 0.0002;    // kleinster entzerrter Hub (cycles/sample)
    double driftMaxBwFrac = 0.5;      // max. Hub als Anteil der Bandbreite
    double driftMaxSweep = 0.008;     // max. Suchhub (cycles/sample); groesser
                                      // ist kein Traegerdrift mehr, sondern
                                      // ein Sweep-Signal
    double autofocusMinConf = 0.45;   // Rueckfall unterhalb dieser Konfidenz
    double autofocusGain = 0.02;      // Mindestzuwachs der Kohaerenz, damit
                                      // entzerrt wird (verhindert Eingriffe
                                      // auf einem Plateau)

    // ---- Nachbearbeitung der Pulsliste
    // Transiente Nebenemissionen: ein Frequenz-Einbruch (Phasen-
    // ruecklauf), eine Interferenz-Ausloeschung oder ein Kerbfilter
    // erzeugt im Spektrum ein kurzes Signal auf einer *anderen* Frequenz.
    // Die Banddetektion findet es als eigenes Band und die Pipeline meldet
    // es als zweiten Puls - obwohl es nur waehrend eines Bruchteils des
    // echten Pulses existiert und deutlich schwaecher ist. Ergebnis war
    // z. B. "Chirp/Unknown": ein Chirp, der einen Einbruch hat, wurde von
    // einem Phantompuls begleitet.
    //
    // Ein Puls gilt als transiente Nebenemission eines anderen, wenn er
    //   - mindestens nestedSuppressDb leiser ist,
    //   - hoechstens nestedMaxLenFrac von dessen Laenge hat und
    //   - zeitlich zu mindestens nestedOverlapFrac in dessen (grober)
    //     Puls-Support liegt (verschachtelt, nicht daneben).
    // Genau diese drei Bedingungen trennen "Splatter eines langen Pulses"
    // von einem echten zweiten Sender (eigene Burstlaenge, eigener Pegel)
    // und von zeitgleichen Emittern in getrennten Baendern (gleicher Pegel,
    // aehnliche Laenge, z. B. QPSK neben CW).
    //
    // Die Laengenbedingung ist die tragende: sie ist skalenfrei und gilt in
    // beiden Richtungen (ein 4000-Sample-Chirp kann nicht die Nebenemission
    // eines 200-Sample-Pulses sein). Der Pegelabstand ist nur eine
    // Eindeutigkeitsbedingung: der verschachtelte Puls darf nicht *staerker*
    // sein als der Wirt (ein staerkerer kurzer Burst im Puls ist ein echter
    // Stoerer und bleibt erhalten). 2 dB sind der kleinste sinnvolle Wert,
    // weil die SNR-Schaetzung je Band (unterschiedliche Bandbreiten, also
    // unterschiedliche Rauschleistung) selbst auf 1..2 dB genau ist -
    // gemessen lagen die Nebenemissionen von Chirps mit 0.25-Einbruechen
    // 2.8 bis 6.5 dB unter dem Hauptpuls.
    // Dokumentierte Grenze: ein echter zweiter Sender, der nur waehrend eines
    // Viertels eines anderen Pulses, zu mindestens 80 % in dessen Zeitfenster
    // und nicht staerker als dieser sendet, wird als Nebenemission verworfen.
    bool nestedSuppress = true;      // Nachbearbeitung aktiv
    double nestedSuppressDb = 2.0;   // Mindest-Pegelabstand zum starken Puls
    double nestedMaxLenFrac = 0.25;  // max. Laengenverhaeltnis schwach/stark
    double nestedOverlapFrac = 0.80; // min. Ueberdeckung des schwachen Pulses

    // ---- Nachbearbeitung: zeitgleiche Doppeldetektionen (Zwillinge)
    //
    // Die Banddetektion ist ein Spektrum-Verfahren: sie kennt keine Zeit.
    // Ein stark gestoerter Puls (Clipping, 2-Bit-Quantisierung, sehr kurze
    // Impulsstoerungen, Intermodulation mit einem starken Nachbarton)
    // erzeugt im Max-Hold-Spektrum mehrere Beulen mit tiefen Einbruechen
    // dazwischen. Der Satelliten-Merge fasst sie nur zusammen, wenn die
    // Luecke relativ zur Bandbreite klein ist; bei zwei schmalen, weit
    // auseinanderliegenden Beulen bleibt die Trennung absichtlich erhalten
    // (sonst waeren zwei dicht benachbarte CW-Toene nicht mehr trennbar).
    // Ergebnis sind mehrere Pulse mit **identischer Zeitlage** und
    // **ueberlappender Frequenzlage** - also zwei Ergebnisse fuer denselben
    // (Zeit, Frequenz)-Bereich. Das ist physikalisch unmoeglich: zwei
    // getrennte Emitter koennen denselben Zeit- und Frequenzbereich nicht
    // belegen, sonst waeren sie im Spektrum nie als zwei Laeufe erschienen.
    //
    // Gemessen (Fuzz-Szenen stark gestoerter Pulse, 18 dB SNR): ein P1-Code
    // mit Ton + Clipping + 2-Bit-Quantisierung + Impulsstoerern lieferte
    // "Unknown conf=0.10 fc=0.7815" und "PCode conf=0.72 fc=0.7474" - der
    // Klassifikator meldete also neben dem richtigen Puls noch ein
    // Phantom mit einem Zehntel Konfidenz.
    //
    // Ein Puls gilt als Zwilling eines anderen, wenn
    //   - seine Zeitlage zu mindestens twinOverlapFrac der kuerzeren Laenge
    //     uebereinstimmt (beide beschreiben denselben Zeitausschnitt),
    //   - seine Frequenzlage ihn zu mindestens twinBandOverlapFrac der
    //     schmaleren Bandbreite ueberlappt (gemeinsamer Spektralbereich) und
    //   - der Konfidenzabstand mindestens twinConfGap betraegt.
    // Der Konfidenzabstand ist die tragende Bedingung: sie haelt echte
    // zeitgleiche Emitter in getrennten Baendern (QPSK neben CW, Chirp neben
    // CW) unangetastet, weil dort beide Ergebnisse hohe Konfidenz haben, und
    // sie entfernt nur den eindeutig schwaecheren Zwilling (Splatter).
    // Dokumentierte Grenze: zwei echte, zeitgleiche und frequenzgleiche
    // Emitter mit sehr unterschiedlicher Konfidenz werden zu einem Puls
    // zusammengefasst.
    //
    // Zweite, gemessene Signatur derselben Sache (Szenario 12 `invarianten`,
    // Rauschrealisierung 6): innerhalb eines FSK2-Pulses (snr 20,5 dB,
    // bw 0,2705) meldete die Banddetektion zusaetzlich einen 14-Bin-Splitter
    // (fc 0,0175, bw 0,0098, snr 11,0 dB, conf 0,60). Der Konfidenzabstand war
    // mit 0,20 kleiner als twinConfGap, obwohl der Pegelabstand 9,5 dB
    // betraegt: ein Splitter am Bandrand eines starken Pulses erreicht
    // durchaus mittlere Konfidenz. Deshalb gibt es eine zweite, ebenso
    // physikalische Bedingung - der schwaechere Puls ist ein **Splitter**:
    //   - seine Bandbreite ist hoechstens twinSliverFrac der Bandbreite des
    //     starken Pulses und
    //   - er liegt mindestens twinSliverSnrDb unter dessen Pegel.
    // Beides zusammen heisst: ein schmaler Rest am Rand eines breiten,
    // deutlich staerkeren Pulses derselben Zeitlage - das ist Splatter und
    // kein eigener Sender. Ein echter schwacher Emitter in einem *breiteren*
    // Band bleibt erhalten (Pegel-Familie: schwacher QPSK neben starkem CW -
    // dort ist der schwache Puls der breitere), ebenso ein schmaler Traeger
    // ausserhalb des starken Bandes (DC-Offset-Familie: QPSK bei -0.10,
    // DC-Linie bei 0).
    bool twinSuppress = true;        // Zwillinge entfernen
    double twinOverlapFrac = 0.80;   // min. zeitliche Ueberdeckung
    double twinBandOverlapFrac = 0.25;  // min. spektrale Ueberdeckung
    double twinConfGap = 0.30;       // min. Konfidenzabstand zum besseren Puls
    double twinSliverFrac = 0.25;    // Splitter: bw <= 25 % des starken Pulses
    double twinSliverSnrDb = 6.0;    // ... und mind. 6 dB schwaecher als er

    // ---- Banddetektion
    std::size_t detectWin = 4096;   // Teilfensterlaenge der Detektions-FFTs
    double bandGuardDb = 12.0;   // Schwelle ueber Boden fuer Bandstart
    double bandPeakDb = 16.0;    // erforderlicher Bandpeak ueber Boden
    double bandMeanDb = 9.0;     // erforderliches Bandmittel ueber Boden
    double bandBridgeDb = 6.0;   // Low-SNR-Bruecke: Luecke zwischen zwei Laeufen
                                 // verschmelzen, wenn ihr mittleres PSD noch
                                 // bandBridgeDb ueber dem Boden liegt (Signal
                                 // in der Luecke, kein Rauschen)
    double bandStrongDb = 31.0;  // schmale starke Toene umgehen die Breitengrenzen
    double bandMergeFrac = 0.05; // Satellitenmerge: Luecke <= Anteil * Breite
    double satMergeWidthRatio = 6.0;  // relatives Breitenverhaeltnis fuer Absolut-Merge
    long satMergeMin = 4;               // Mindestluecke fuer Satelliten-Anhaengung
    long satMergeDenom = 64;            // Absolutluecke = max(4, nft/64) Bins

    // ---- Sweep-Bruecke der Banddetektion (Chirp mit Aussetzer)
    // Ein breiter Chirp durchlaeuft waehrend des Pulses einen ganzen
    // Frequenzbereich. Faellt er zwischendurch aus (Blanking, Notch,
    // Dropout), fehlt im Max-Hold-Spektrum genau der Frequenzbereich, den
    // der Sweep waehrend des Aussetzers durchlaufen haette: die eine
    // Emitter-Band zerfaellt in zwei frequenzbenachbarte Baender, und die
    // Pipeline meldet zwei (bzw. drei) Chirp-Pulse mit halber Bandbreite.
    // Die ueblichen Merges greifen dort nicht, weil die Luecke echtes
    // Rauschen ist (kein Signal) - sie ist eine Folge der Zeitlücke, nicht
    // eine Frequenzlücke des Emitters.
    //
    // Unterscheidung zum echten zweiten Emitter: ein Sweep ist *zeitlich
    // geordnet* - die Mittenfrequenz wandert monoton mit der Zeit. Genau
    // das wird aus einer groben Zeit-Frequenz-Trajektorie (mehrere kurze
    // Block-FFTs) gemessen. Zwei gleichzeitige Emitter in getrennten
    // Baendern haben dagegen eine (nahezu) konstante Mittenfrequenz bzw.
    // einen einzigen Sprung zwischen den beiden Lagen; eine Pulsfolge im
    // selben Segment ebenso (zwei Lagen, ein Sprung).
    bool chirpBandBridge = true;    // Sweep-Bruecke aktiv
    int chirpBridgeBlocks = 16;     // Bloecke der Trajektorie (>= 5 sinnvoll)
    double chirpBridgeMono = 0.70;  // Anteil gleichsinniger Schritte
    double chirpBridgeSpanFrac = 0.02;  // Mindest-Drift als Anteil von nft
    double chirpBridgeStepFrac = 0.50;  // max. Einzelschritt als Anteil der Drift
    double chirpBridgeTolFrac = 0.02;   // Toleranz um die Trajektorie (Anteil nft)

    // ---- SNR / Filterung
    double minSnrDb = 2.0;       // SNR-Gate Stufe 1; Default erlaubt Detektion
                                 // bis herunter zu ~2 dB SNR (CW/Chirp), breit-
                                 // bandige Typen brauchen ~3-4 dB fuer korrekte
                                 // Klassifikation (siehe docs/METHODOLOGY.md)
    double tFlatDb = 2.5;        // in-band Spektralglaette (Std, dB)

    // ---- Stufe 1
    std::size_t tBwCwBins = 14;  // Bin-Anzahl fuer den Schmalband-Pfad
    double tCwFthr = 0.004;      // |f_inst|-Toleranz der Tonentscheidung
    double tCwFrac = 0.70;       // Anteil der Samples innerhalb der Toleranz
    double tCwCoh = 0.85;        // Notwendige Traegerkohaerenz fuer einen Ton
    double tChirpR2 = 0.55;      // Chirp-Fitqualitaet (auf geglaetteter f_inst,
                                 // robust gefittet). Herabgesetzt von 0.65:
                                 // ein Chirp mit mehreren Frequenz-Einbruechen
                                 // verliert durch die Glaettung der f_inst
                                 // Bestimmtheitsmass, obwohl die Steigung
                                 // (und damit der Hub) robust stimmt -
                                 // gemessen 0.53..0.63 bei bw 0.40, 6 dB SNR
                                 // und vier Einbruechen à 0.25. Die Trennung
                                 // gegen FSK2/Treppen/OFDM leisten das R^2
                                 // und der Hub (tChirpSweep/tChirpSweepAbs)
                                 // gemeinsam: gemessen bei 20 dB erreichen
                                 // Frank8 R^2 0.24..0.26, FSK2 0.01..0.04,
                                 // CW 0.00..0.05, OFDM ~0.00 und QPSK
                                 // 0.05..0.07 - alle deutlich unter 0.55,
                                 // waehrend ein gestoerter Chirp 0.83..1.00
                                 // liefert. Qualitaetsmatrix und Einzeltests
                                 // sind mit 0.55 unveraendert.
    double tChirpSweep = 0.50;   // Chirp-Hubanteil der Bandbreite
    double tChirpFoldR2 = 0.50;  // R^2-Schwelle fuer die beiden Saegezahn-
                                 // Haelften (etwas lockerer als tChirpR2)
    double tChirpSweepAbs = 0.06;  // Chirp-Hub absolut (cycles/sample); greift
                                   // wenn das Band die ganze Segmentbreite
                                   // umfasst (Fallback-Band bei niedrigem SNR)
    double tChirpInliers = 0.70;   // Mindestanteil der Inlier am robusten
                                   // Chirp-Fit = Stuetzmasse der Geraden. Der
                                   // Fit laeuft mit IRLS/Tukey, damit
                                   // Phasensprünge, Frequenz-Einbrüche
                                   // und Notches die Gerade nicht verbiegen;
                                   // der Inlieranteil verlangt zusaetzlich,
                                   // dass die Gerade den Grossteil des Pulses
                                   // erklaert (gemessen 0.82..0.99 bei
                                   // gestoerten Chirps).
                                   // Wichtig (Messung): FSK2, Treppen und
                                   // OFDM trennt NICHT der Inlieranteil -
                                   // dort ist er 1.00, weil die MAD-Skala des
                                   // robusten Fits eine Zwei-Lagen-Streuung
                                   // als normal ansieht. Diese Signale trennt
                                   // das R^2 (tChirpR2, gemessen 0.00..0.26),
                                   // unterstuetzt vom Hub.
    double tModeConc = 0.55;     // f_inst-Modenkonzentration (FSK)
    // ---- Frank-Code (polyphase Radar-Code): Treppe der Momentanfrequenz
    int tFrankMinModes = 3;      // Mindestanzahl Stufen (Ordnung M >= 3)
    int tFrankMaxModes = 24;     // maximale Stufenzahl (<= histBins)
    double tFrankR2 = 0.95;      // R^2 der Stufen-Mitten gegen Stufen-Index
    double tFrankMassEq = 6.0;   // erlaubtes max/min der Stufen-Massen
    double tFrankCover = 0.40;   // Anteil der gated Samples in Stufen
    double tFrankMono = 0.80;    // Anteil der monotonen (zyklischen) Stufenfolge
    int tBarkerMinLen = 7;       // kleinste Barker-Laenge, die als BarkerCode
                                 // gelabelt wird (kuerzere Folgen sind von
                                 // Zufalls-BPSK nicht unterscheidbar)
    double tPaprOfdmDb = 7.0;    // PAPR der OFDM-Gruppe, gemessen auf dem
                                 // Puls-Support (ohne die Polsterung des
                                 // Crops, ungefenstert): OFDM hat eine
                                 // komplexe Gauss-Verteilung der Huellkurve
                                 // (PAPR ~8-11 dB, CV ~0.5), PSK/QAM mit
                                 // RRC-Formung bleibt unter ~6.6 dB. Die
                                 // Polsterung des Crops ist bei kurzen
                                 // Pulsen ein grosser Anteil und wuerde das
                                 // PAPR laengenabhaengig aufblaehen.
    double tCvOfdm = 0.47;       // Hoellkurven-CV der OFDM-Gruppe (auf dem
                                 // Puls-Support); QAM16/64/256 mit RRC-Formung
                                 // bleiben unter ~0.44, OFDM liegt bei ~0.5

    // ---- OFDM: zyklisches Praefix
    long ofdmTauMin = 16;        // kleinste Kandidatenlaenge des Nutzteils
    long ofdmTauMax = 1024;      // groesste Kandidatenlaenge des Nutzteils
    std::size_t ofdmMinBandBins = 32;
    double tCpPeak = 0.09;       // CP-Autokorrelationsspitze
    long tCpMinTau = 48;         // minimale Nutzteillaenge (nfft >= 48)
    double tCpContrast = 3.0;    // Spitze dominiert ihre Nachbarschaft
    double tCpClean = 0.80;      // Talreinheit um die Spitze
    double tCpDeepFrac = 0.30;   // Anteil unterhalb dessen ein Lag als Tal gilt
    double tCpCleanSure = 0.95; // Sauberkeit, die ohne Halbtest akzeptiert
    long cpCleanWin = 48;        // +-Lagfenster des Sauberkeitstests
    long cpHalfTol = 4;          // Lagtoleranz zwischen den Haelften
    double cpHalfRhoRel = 0.5;   // Mindestspitzenverhaeltnis der Haelften
    long cpIsolation = 8;        // Lags nahe der Spitze zaehlen nicht als zweite

    // ---- Symboltiming
    std::size_t timingMinSyms = 24;
    double tRsProm = 5.0;        // Prominenz der zyklischen Leistungslinie
    double rsBwDivLo = 1.5;      // untere K-Grenze der Symbolratensuche:
                                 // K ab bw/rsBwDivLo (fr = K/nft); kurze Pulse
                                 // haben ein relativ breites Band -> dort weiter
                                 // nach unten oeffnen (siehe shortPulseProfile)
    double rsBwDivHi = 1.05;     // obere K-Grenze: K bis bw/rsBwDivHi
    double mfAlpha = 0.22;       // Empfangs-RRC-Rolloff fuer Symbolabtastung
    std::size_t mfSpan = 8;      // Empfangsfilterlaenge in Symbolen
    double mfMinRel = 0.30;      // Symbolamplituden-Gate relativ zum Median

    // ---- Stufe 2: Phasenanalyse
    double tFold2 = 0.75;        // BPSK-Faltkonzentration
    double tFold4 = 0.75;        // QPSK-Faltkonzentration
    double tCvPskHi = 0.35;      // CV-Decke fuer PSK-Fallbacks
    double tCvConstMod = 0.18;    // darunter: konstanter Modulus, keine Entscheidung
    double k42Qam64 = 0.616;
    double k42Qam256 = 0.60;

    // ---- QAM-Ordnung (Rasterfit)
    double qamScoreStrong = 0.08;  // Score zur Akzeptanz des Argmax
    double qamScoreMargin = 0.03;   // erforderlicher Vorsprung vor Rang 2
    double qamDenseSnr = 20.0;       // SNR, ab dem unaufgeloeste Konstellationen
                                     // als QAM256 bewertet werden

    // ---- f_inst-Histogramm / Moden
    int histBins = 24;
    double histEnvRel = 0.4;     // Hoellkurven-Gate relativ zum Mittel
    double modeBinThr = 0.35;    // Bin muss diesen Anteil des Maximums erreichen
    int modeSplit = 2;           // Binluecke, die zwei Moden trennt

    // ---- Dwell (informativ)
    int tDwellRun = 4;

    // Opt-in: spektrale Suche zusaetzlich zum schnellen Energie-Segmenter.
    // In einer breitbandigen AWGN-Aufnahme sind schmale Pulse selbst bei
    // negativer Gesamtband-SNR detektierbar. Messmatrix in METHODOLOGY.md;
    // fuer kurze Pulse (< 2048 Samples) bleibt der Standardpfad erforderlich.
    bool weakSignalSearch = false;
    // Opt-in langsame Verstaerkungsschwankungen korrigieren, nur wenn
    // unabhaengige Phasen-Evidenz erhalten bleibt und CV sinkt (Messung in METHODOLOGY.md).
    bool adaptiveFading = false;

    static ClassifierConfig robustReceiverProfile() {
        ClassifierConfig config;
        config.weakSignalSearch = true;
        config.adaptiveFading = true;
        return config;
    }

    // Profil fuer sehr kurze Pulse (z. B. ~180-Sample-Puffer mit 13
    // BPSK-Bit bei sps=8): feinere Blocksegmentierung, kleinere
    // Mindestpulslaenge, niedrigere Symbolschwelle und kleinere
    // Analyse-Mindestlaenge. Default-Profil bleibt auf laengere Pulse
    // kalibriert (minPulseLen 400).
    static ClassifierConfig shortPulseProfile() {
        ClassifierConfig c;
        c.segWin = 16;
        c.segFloorGroup = 4;
        c.segMargin = 16;
        c.minPulseLen = 96;
        c.detectWin = 256;
        c.timingMinSyms = 8;
        c.minAnalyzeLen = 64;
        c.tRsProm = 3.0;
        c.rsBwDivLo = 2.0;  // kurze Pulse: Band relativ breit gegen Symbolrate
        // Kurze Pulse werden auf dem Puls-Support gemessen (kein Einfluss der
        // Crop-Polsterung); die OFDM-Schwelle wird fuer dieses Profil
        // zusaetzlich angehoben, weil ein kurzer Ausschnitt die
        // Rayleigh-Statistik der Huellkurve nicht sicher ausbildet - lieber
        // "keine OFDM-Aussage" als ein Fehlalarm auf einem kurzen PSK-Puls.
        c.tPaprOfdmDb = 9.0;
        return c;
    }
};

}  // namespace iqclassify
