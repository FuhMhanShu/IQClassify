#!/bin/sh
# IQClassify - baut eine Testsuite genau mit der Quellenliste ihrer
# qmake-Projektdatei und fuehrt sie aus.
#
#   sh tools/check_qmake_build.sh tests/IQClassifyQuality.pro
#
# Warum: die qmake-Dateien kompilieren die Bibliotheksquellen direkt in die
# Suite (kein Link gegen libIQClassify.a). Fehlt dort eine Quelle, faellt das
# *nur* beim Linken auf - und nur fuer qmake-Nutzer, weil die CI sonst CMake
# baut. Genau so war tests/IQClassifyQuality.pro ohne SymbolSync.cpp und
# Demodulator.cpp und liess sich nicht linken, waehrend alle CMake-Jobs gruen
# blieben.
#
# Der Aufruf braucht deshalb kein qmake: er liest SOURCES und INCLUDEPATH aus
# der .pro-Datei und linkt dieselbe Liste mit dem vorhandenen Compiler. Damit
# ist die Pruefung hermetisch (keine Qt-Installation, kein Netz) und prueft
# genau den Schritt, der kaputtging.
#
# Aufruf aus der Repo-Wurzel; Ausgabe- und Objektdateien landen in einem
# temporaeren Verzeichnis und werden nicht im Repo abgelegt.

set -eu

PRO=${1:-}
if [ -z "$PRO" ] || [ ! -f "$PRO" ]; then
    echo "Aufruf: sh tools/check_qmake_build.sh <pfad/zur/suite.pro>" >&2
    exit 2
fi

PRO_DIR=$(CDPATH= cd -- "$(dirname -- "$PRO")" && pwd)
PRO_NAME=$(basename -- "$PRO")
WORK=$(mktemp -d "${TMPDIR:-/tmp}/iqclassify-qmake.XXXXXX")
trap 'rm -rf "$WORK"' EXIT INT TERM

# Eintraege einer Liste (SOURCES/INCLUDEPATH) aus der .pro lesen: Zeilen bis
# zur ersten Leerzeile, Fortsetzungs-Backslashes, Schluesselwort und
# Einrueckung entfernen.
list_entries() {
    awk -v key="$1" '
        $0 ~ "^" key { inside = 1
                       line = $0
                       sub("^" key "[ \t]*\\+?=[ \t]*", "", line)
                       if (line != "\\" && line != "") print line
                       next }
        inside && /^[ \t]*$/ { inside = 0; next }
        inside { line = $0
                 gsub(/\\/, "", line)
                 gsub(/^[ \t]+/, "", line)
                 gsub(/[ \t]+$/, "", line)
                 if (line != "") print line }
    ' "$PRO"
}

SOURCES=$(list_entries SOURCES)
INCLUDES=$(list_entries INCLUDEPATH)
if [ -z "$SOURCES" ]; then
    echo "Keine SOURCES in $PRO gefunden" >&2
    exit 2
fi

# Quellen in absolute Pfade umrechnen (relativ zum Verzeichnis der .pro) und
# dabei gleich pruefen, dass sie existieren.
SRC_PATHS=""
for entry in $SOURCES; do
    case "$entry" in
        /*) path=$entry ;;
        *) path=$PRO_DIR/$entry ;;
    esac
    if [ ! -f "$path" ]; then
        echo "FEHLT: $PRO_NAME listet $entry, die Datei existiert nicht" >&2
        exit 1
    fi
    SRC_PATHS="$SRC_PATHS $path"
done

# Include-Pfade ebenfalls umrechnen und als -I uebergeben.
INC_FLAGS=""
for entry in $INCLUDES; do
    case "$entry" in
        /*) path=$entry ;;
        *) path=$PRO_DIR/$entry ;;
    esac
    INC_FLAGS="$INC_FLAGS -I$path"
done

# Zielname aus TARGET lesen (Fallback: Dateiname der .pro).
TARGET=$(awk '/^TARGET/ { sub(/^TARGET[ \t]*\+?=[ \t]*/, ""); gsub(/[ \t]/, ""); print; exit }' "$PRO")
[ -n "${TARGET:-}" ] || TARGET=$(basename "$PRO" .pro)
BINARY="$WORK/$TARGET"

echo "Baue $PRO_NAME ($(printf '%s\n' $SOURCES | wc -l) Quellen) mit g++ ..."
# -O1: die Suiten laufen damit in Sekunden, waehrend die Uebersetzung schnell
# bleibt; -g aus, damit die Objektdateien klein sind.
# -ffp-contract=off: dieselbe Numerik-Regel wie in CMakeLists.txt und den
# .pro-Dateien, damit die Pruefung nicht an der Auswertung scheitert.
# shellcheck disable=SC2086
g++ -std=c++17 -O1 -ffp-contract=off -w $INC_FLAGS $SRC_PATHS -o "$BINARY"

echo "Linken erfolgreich: die Quellenliste in $PRO_NAME ist vollstaendig."

# Ausfuehren ueber die Auswertung mehrerer Rauschrealisierungen, damit hier
# dieselbe Bewertungsregel gilt wie in CTest (kein Ein-Zug-Urteil; Details in
# tools/suite_realizations.sh). Die Qualitaetsmatrix wird als Familienquote
# gepoolt, die Hauptsuite ueber einzelne Testfaelle.
SCRIPT_DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
RUNNER="$SCRIPT_DIR/suite_realizations.sh"
MODE=""
case "$TARGET" in
    *Quality*|*quality*) MODE="--families" ;;
esac

echo "Fuehre $TARGET aus ($RUNNER $MODE) ..."
# Die Suiten geben ihre Quote selbst aus; der Exitcode ist das Ergebnis.
(cd "$PRO_DIR" && sh "$RUNNER" $MODE -- "$BINARY") > "$WORK/run.log" 2>&1 || {
    rc=$?
    tail -40 "$WORK/run.log" >&2
    echo "FEHLER: $TARGET endete mit Exitcode $rc" >&2
    exit "$rc"
}
tail -6 "$WORK/run.log"
echo "OK: $TARGET laeuft mit der Quellenliste aus $PRO_NAME."
