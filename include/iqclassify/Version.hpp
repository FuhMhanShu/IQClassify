// IQClassify - Versionskennung der Bibliothek.
//
// Warum eine eigene Kopfdatei: eine statisch gelinkte Bibliothek traegt keine
// Versionsinformation im Binaerformat, die ein Anwender auslesen koennte. Wer
// IQClassify einbindet (als Unterprojekt, per find_package oder ueber die
// qmake-.pri) muss aber zur Laufzeit *und* zur Uebersetzungszeit pruefen
// koennen, welche Version er vor sich hat - sonst faellt ein ABI-/API-Mismatch
// erst als undefiniertes Symbol oder, schlimmer, als still falsches Ergebnis
// auf.
//
// Die Datei ist bewusst von Hand gepflegt (kein configure_file aus CMake):
// sonst koennte der qmake-Build sie nicht erzeugen und die .pro-Dateien
// haetten eine Quelle, die es nur im CMake-Build gibt. Damit die Zahlen nicht
// auseinanderlaufen, vergleicht der CTest `iqclassify_project_files` diese
// Makros mit `set(IQCLASSIFY_VERSION ...)` in CMakeLists.txt.
//
// Versionsschema (Semantic Versioning, auf die oeffentliche API bezogen):
//   MAJOR - Bruch in der API oder im Verhalten bestehender Ergebnisse
//   MINOR - neue Funktionen/Felder, bestehende Aufrufe bleiben gueltig
//   PATCH - Fehlerkorrekturen ohne API-Aenderung
//
// Beispiel:
//   #include "iqclassify/Version.hpp"
//   static_assert(IQCLASSIFY_VERSION_MAJOR >= 1, "IQClassify zu alt");
//   std::printf("%s\n", IQCLASSIFY_VERSION_STRING);

#pragma once

#define IQCLASSIFY_VERSION_MAJOR 1
#define IQCLASSIFY_VERSION_MINOR 1
#define IQCLASSIFY_VERSION_PATCH 0

// "1.1.0" - als Zeichenkette fuer Logging und Diagnose.
#define IQCLASSIFY_VERSION_STRING "1.1.0"

// Vergleichbare Zahl: MAJOR*10000 + MINOR*100 + PATCH. Nuetzlich fuer
// Laufzeitpruefungen der Form "mindestens 1.1.0":
//   if (IQCLASSIFY_VERSION_CODE >= IQCLASSIFY_VERSION_CODE_OF(1, 1, 0)) ...
#define IQCLASSIFY_VERSION_CODE_OF(ma, mi, pa) ((ma) * 10000 + (mi) * 100 + (pa))
#define IQCLASSIFY_VERSION_CODE                                            \
    IQCLASSIFY_VERSION_CODE_OF(IQCLASSIFY_VERSION_MAJOR,                   \
                               IQCLASSIFY_VERSION_MINOR,                   \
                               IQCLASSIFY_VERSION_PATCH)
