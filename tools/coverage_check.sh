#!/bin/sh
# IQClassify - Coverage-Gate fuer die Bibliothek.
#
# Aufruf (aus dem Build-Verzeichnis, das mit --coverage uebersetzt wurde):
#
#   sh tools/coverage_check.sh <build-verzeichnis> <mindestprozent>
#
# Warum: die Testsuite deckt die Bibliothek praktisch vollstaendig ab
# (Zeilen 91..100 % je Uebersetzungseinheit, Zweige 92..100 %). Diese Quote
# ist ein echter Qualitaetswert und soll nicht unbemerkt sinken - ein neuer
# Zweig ohne Test faellt sonst erst auf, wenn er in der Praxis falsch
# entscheidet. Das Gate prueft deshalb die *Zeilen*quote ueber alle
# Bibliotheksquellen zusammen, nicht je Datei: eine neue Datei mit wenigen
# Zeilen soll die Gesamtquote nicht rechnerisch heben oder senken.
#
# Die Ausgabe von gcov wird geparst; ein fehlendes .gcda gilt als 0 Prozent
# (dann wurde die Datei nie ausgefuehrt - genau der Fall, den das Gate fangen
# soll).

set -eu

BUILD_DIR=${1:-build}
MIN_PERCENT=${2:-90}

if [ ! -d "$BUILD_DIR" ]; then
    echo "Build-Verzeichnis fehlt: $BUILD_DIR" >&2
    exit 2
fi

OBJECT_DIR="$BUILD_DIR/CMakeFiles/IQClassify.dir/src"
if [ ! -d "$OBJECT_DIR" ]; then
    echo "Keine Instrumentierung gefunden: $OBJECT_DIR" >&2
    echo "Baum mit -DCMAKE_CXX_FLAGS=--coverage uebersetzen." >&2
    exit 2
fi

total_lines=0
total_hit=0
summary=""

for obj in "$OBJECT_DIR"/*.cpp.o; do
    [ -e "$obj" ] || continue
    name=$(basename "$obj" .cpp.o)
    # gcov legt die .gcov-Dateien im aktuellen Verzeichnis ab.
    out=$(gcov -n "$obj" 2>/dev/null || true)
    line=$(printf '%s\n' "$out" | grep -A1 "File '.*/src/${name}.cpp'" | grep 'Lines executed' | tail -1)
    if [ -z "$line" ]; then
        summary="$summary\n  $name: keine Coverage-Daten"
        continue
    fi
    percent=$(printf '%s\n' "$line" | sed 's/.*Lines executed:\([0-9.]*\)%.*/\1/')
    count=$(printf '%s\n' "$line" | sed 's/.*of \([0-9]*\)$/\1/')
    # Ausgefuehrte Zeilen = Quote * Anzahl, auf ganze Zeilen gerundet.
    hit=$(awk -v p="$percent" -v c="$count" 'BEGIN { printf "%d", (p * c / 100.0) + 0.5 }')
    total_lines=$((total_lines + count))
    total_hit=$((total_hit + hit))
    summary="$summary\n  $name: ${percent}% von ${count}"
done

if [ "$total_lines" -eq 0 ]; then
    echo "Keine Coverage-Daten gefunden (Tests gelaufen?)" >&2
    exit 2
fi

overall=$(awk -v h="$total_hit" -v t="$total_lines" \
    'BEGIN { printf "%.2f", 100.0 * h / t }')

echo "Zeilen-Coverage der Bibliothek (src/):"
printf '%b\n' "$summary"
echo "Gesamt: ${overall}% von ${total_lines} Zeilen (Mindestwert ${MIN_PERCENT}%)"

if awk -v o="$overall" -v m="$MIN_PERCENT" 'BEGIN { exit !(o + 0 >= m + 0) }'; then
    echo "Coverage-Gate erfuellt."
else
    echo "Coverage-Gate verletzt: ${overall}% < ${MIN_PERCENT}%" >&2
    exit 1
fi
