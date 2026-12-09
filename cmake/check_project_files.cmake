# IQClassify - Konsistenzpruefung der Projektdateien.
#
# Aufruf (aus CTest, siehe CMakeLists.txt):
#
#   cmake -DROOT=<repo-wurzel> -P cmake/check_project_files.cmake
#
# Warum es diesen Test gibt: das Projekt pflegt seine Quellenlisten an vier
# Stellen (CMakeLists.txt, IQClassify.pro, tests/IQClassifyTests.pro,
# tests/IQClassifyQuality.pro). Genau dort entsteht der stille Fehler, den
# niemand im CMake-Build sieht: eine neu hinzugefuegte Quelldatei fehlt in
# einer .pro-Datei, CMake und CI bleiben gruen, und erst ein Anwender mit
# qmake bekommt `undefined reference`. Genau das war der Zustand vor diesem
# Test (tests/IQClassifyQuality.pro ohne SymbolSync.cpp und Demodulator.cpp).
#
# Geprueft wird gegen die *Verzeichnisinhalte*, nicht gegen eine der Listen:
# damit ist die Wirklichkeit (src/*.cpp, include/iqclassify/*.hpp) die
# Referenz, und keine Liste kann sich selbst bestaetigen.
#
# Geprueft werden beide Richtungen:
#   1. fehlend  - eine vorhandene Datei steht nicht in einer Liste
#                 -> qmake baut unvollstaendig bzw. linkt nicht
#   2. veraltet - eine gelistete Datei existiert nicht mehr
#                 -> qmake bricht mit "No rule to make target" ab
#
# Der Test aendert nichts; er meldet mit Exitcode 1 und listet alle Befunde.
#
# Umsetzungshinweis: die Pruefung arbeitet bewusst *ohne* regulaere Ausdruecke.
# Die .pro-Eintraege sind eine durch Leerzeichen, Backslash und Zeilenumbruch
# getrennte Tokenliste; die wird zu einer Liste normalisiert und dann als
# Ganzes verglichen. Ein Regex auf den Dateitext waere hier fehleranfaellig,
# weil in CMake-Skripten jede Schraegstrich-Ebene doppelt geschuetzt werden
# muesste.

if(NOT DEFINED ROOT)
    message(FATAL_ERROR "ROOT nicht gesetzt (-DROOT=<repo-wurzel>)")
endif()

# Sammelstelle fuer Befunde. Ein globales Property, weil CMake-Variablen in
# Funktionsscope lokal sind und die Pruefungen in Hilfsfunktionen stehen.
set_property(GLOBAL PROPERTY iqclassify_problems "")

function(_report _msg)
    set_property(GLOBAL APPEND PROPERTY iqclassify_problems "${_msg}")
endfunction()

# Ein Backslash als Zeichen (Bracket-Argument: keine Escape-Verarbeitung).
set(_bs [[\]])

# Datei einlesen; fehlt sie, ist das ein Befund (kein Abbruch).
function(_read_project_file _path _out)
    if(NOT EXISTS "${_path}")
        _report("FEHLT: Projektdatei ${_path}")
        set(${_out} "" PARENT_SCOPE)
        return()
    endif()
    file(READ "${_path}" _text)
    # Normalisieren: Zeilenfortsetzungen (Backslash + Umbruch), Klammern und
    # sonstiger Weissraum werden zu einzelnen Leerzeichen. Klammern deshalb,
    # weil in CMakeLists.txt der letzte Eintrag einer Liste direkt vor der
    # schliessenden Klammer steht ("src/SymbolSync.cpp)") - ohne diese
    # Ersetzung wuerde er als fehlend gemeldet. Danach ist der Text eine reine
    # Tokenliste.
    string(REPLACE "${_bs}\n" " " _text "${_text}")
    string(REPLACE "\n" " " _text "${_text}")
    string(REPLACE "\t" " " _text "${_text}")
    string(REPLACE "\r" " " _text "${_text}")
    string(REPLACE ")" " " _text "${_text}")
    string(REPLACE "(" " " _text "${_text}")
    string(REGEX REPLACE " +" " " _text "${_text}")
    set(${_out} " ${_text} " PARENT_SCOPE)
endfunction()

# Prueft eine Namensliste gegen den Text einer Projektdatei.
#   _text   : normalisierter Dateitext (beginnt und endet mit einem Leerzeichen)
#   _names  : Dateinamen ohne Pfad (z. B. Dsp.cpp)
#   _prefix : Pfadpraefix des Eintrags (z. B. "src/" oder "../src/")
# Der Eintrag muss als eigenstaendiges Token vorkommen - so passt
# "Classifier.cpp" nicht versehentlich auf "IQClassifyClassifier.cpp".
function(_check_entries _pro_file _text _names _prefix _kind)
    get_filename_component(_pro_name "${_pro_file}" NAME)
    foreach(_name IN LISTS _names)
        set(_needle " ${_prefix}${_name} ")
        string(FIND "${_text}" "${_needle}" _pos)
        if(_pos EQUAL -1)
            _report("FEHLT in ${_pro_name}: ${_prefix}${_name}  (${_kind})")
        endif()
    endforeach()
endfunction()

# ---------------------------------------------------------------------------
# Referenz: der tatsaechliche Inhalt von src/ und include/iqclassify/
# ---------------------------------------------------------------------------

file(GLOB _src_files RELATIVE "${ROOT}/src" "${ROOT}/src/*.cpp")
file(GLOB _hdr_files RELATIVE "${ROOT}/include/iqclassify"
     "${ROOT}/include/iqclassify/*.hpp")
list(SORT _src_files)
list(SORT _hdr_files)

if(NOT _src_files)
    message(FATAL_ERROR "Keine Quellen in ${ROOT}/src gefunden")
endif()

# ---------------------------------------------------------------------------
# 1. CMakeLists.txt: die Bibliothek muss alle Quellen bauen
# ---------------------------------------------------------------------------

_read_project_file("${ROOT}/CMakeLists.txt" _cmake_text)
_check_entries("${ROOT}/CMakeLists.txt" "${_cmake_text}" "${_src_files}"
               "src/" "Bibliotheksquelle")

# ---------------------------------------------------------------------------
# 2. qmake-Projektdateien: Bibliothek und beide Testsuiten
# ---------------------------------------------------------------------------

# Bibliotheksprojekt: Pfade relativ zur Repo-Wurzel.
_read_project_file("${ROOT}/IQClassify.pro" _lib_pro)
_check_entries("${ROOT}/IQClassify.pro" "${_lib_pro}" "${_src_files}"
               "src/" "Bibliotheksquelle")
_check_entries("${ROOT}/IQClassify.pro" "${_lib_pro}" "${_hdr_files}"
               "include/iqclassify/" "Bibliotheksheader")

# Testprojekte: Pfade mit ../ relativ zum tests/-Verzeichnis. Beide Suiten
# kompilieren die Bibliotheksquellen direkt ein (kein Link gegen die
# Bibliothek) und brauchen daher dieselbe Liste.
set(_test_pros IQClassifyTests.pro IQClassifyQuality.pro)
foreach(_test_pro IN LISTS _test_pros)
    set(_path "${ROOT}/tests/${_test_pro}")
    _read_project_file("${_path}" _text)
    _check_entries("${_path}" "${_text}" "${_src_files}"
                   "../src/" "Bibliotheksquelle")
    _check_entries("${_path}" "${_text}" "${_hdr_files}"
                   "../include/iqclassify/" "Bibliotheksheader")
endforeach()

# ---------------------------------------------------------------------------
# 3. Gegenrichtung: veraltete Eintraege (Datei existiert nicht mehr)
# ---------------------------------------------------------------------------

set(_all_pros
    IQClassify.pro
    tests/IQClassifyTests.pro
    tests/IQClassifyQuality.pro)
foreach(_pro IN LISTS _all_pros)
    _read_project_file("${ROOT}/${_pro}" _text)
    if(_text STREQUAL "")
        continue()
    endif()
    string(STRIP "${_text}" _flat)
    string(REPLACE " " ";" _tokens "${_flat}")
    foreach(_tok IN LISTS _tokens)
        # Nur Quellen-Eintraege betrachten; ../ abschneiden.
        if(_tok MATCHES "^[.][.]/")
            string(SUBSTRING "${_tok}" 3 -1 _tok)
        endif()
        string(LENGTH "${_tok}" _len)
        if(_len LESS 8)
            continue()
        endif()
        string(SUBSTRING "${_tok}" 0 4 _head)
        math(EXPR _tail_index "${_len} - 4")
        string(SUBSTRING "${_tok}" ${_tail_index} 4 _tail)
        if(NOT _head STREQUAL "src/" OR NOT _tail STREQUAL ".cpp")
            continue()
        endif()
        if(NOT EXISTS "${ROOT}/${_tok}")
            _report("VERALTET in ${_pro}: ${_tok}  (Datei existiert nicht)")
        endif()
    endforeach()
endforeach()

# ---------------------------------------------------------------------------
# Ergebnis
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# 4. Versionsnummer: CMakeLists.txt gegen include/iqclassify/Version.hpp
#
# Die Nummer steht zwangslaeufig an zwei Stellen: CMake braucht sie fuer
# project() und das Paket, qmake-Nutzer (und jedes andere Buildsystem) koennen
# nur den Header lesen. Der Abgleich verhindert, dass eine Bibliothek sich
# nach aussen als 1.0.0 ausgibt, waehrend der Header 1.1.0 meldet.
# ---------------------------------------------------------------------------

# Wert hinter "<Marker> <Name> <Wert>" suchen (Tokenliste). Marker und Name
# muessen unmittelbar aufeinander folgen, damit ein Vorkommen in einem
# Kommentar (z. B. "static_assert(IQCLASSIFY_VERSION_MAJOR >= 1)") den Wert
# nicht verfaelscht.
function(_value_after_marker _text _marker _name _out)
    string(REPLACE " " ";" _tokens "${_text}")
    set(_result "")
    set(_prev "")
    set(_prev_prev "")
    foreach(_tok IN LISTS _tokens)
        if(_prev_prev STREQUAL _marker AND _prev STREQUAL _name)
            set(_result "${_tok}")
            break()
        endif()
        set(_prev_prev "${_prev}")
        set(_prev "${_tok}")
    endforeach()
    set(${_out} "${_result}" PARENT_SCOPE)
endfunction()

_read_project_file("${ROOT}/CMakeLists.txt" _cmake_flat)
_read_project_file("${ROOT}/include/iqclassify/Version.hpp" _hdr_flat)

if(_hdr_flat STREQUAL "")
    _report("FEHLT: include/iqclassify/Version.hpp (Versionskennung)")
else()
    _value_after_marker("${_cmake_flat}" "set" "IQCLASSIFY_VERSION"
                        _cmake_version)
    _value_after_marker("${_hdr_flat}" "#define" "IQCLASSIFY_VERSION_MAJOR"
                        _hdr_major)
    _value_after_marker("${_hdr_flat}" "#define" "IQCLASSIFY_VERSION_MINOR"
                        _hdr_minor)
    _value_after_marker("${_hdr_flat}" "#define" "IQCLASSIFY_VERSION_PATCH"
                        _hdr_patch)
    set(_hdr_version "${_hdr_major}.${_hdr_minor}.${_hdr_patch}")
    if(NOT _cmake_version STREQUAL _hdr_version)
        _report(
            "VERSION inkonsistent: CMakeLists.txt ${_cmake_version} != Version.hpp ${_hdr_version}")
    endif()
    _value_after_marker("${_hdr_flat}" "#define" "IQCLASSIFY_VERSION_STRING"
                        _hdr_string)
    string(REPLACE "\"" "" _hdr_string_clean "${_hdr_string}")
    if(NOT _hdr_string_clean STREQUAL _hdr_version)
        _report(
            "VERSION inkonsistent: IQCLASSIFY_VERSION_STRING \"${_hdr_string_clean}\" != ${_hdr_version}")
    endif()
endif()

get_property(_problems GLOBAL PROPERTY iqclassify_problems)
if(_problems)
    message("Projektdateien sind nicht konsistent:")
    foreach(_p IN LISTS _problems)
        message("  - ${_p}")
    endforeach()
    message(FATAL_ERROR
        "Die Quellenlisten in CMakeLists.txt und den .pro-Dateien weichen von "
        "src/ bzw. include/iqclassify/ ab. Bitte die oben genannten Eintraege "
        "ergaenzen bzw. entfernen (Hinweise in docs/EINBAU.md).")
endif()

message("Projektdateien konsistent (Quellen und Header in allen Listen).")
