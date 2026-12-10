#!/bin/sh
# IQClassify - Testsuite ueber mehrere Rauschrealisierungen auswerten.
#
# Warum das noetig ist
# --------------------
# Ein Testfall mit Rauschen ist eine *Stichprobe*: bei 6 oder 10 dB SNR
# entscheidet der Klassifikator an Schwellen, und dieselbe Szene kann mit
# einem anderen Rauschzug anders ausgehen. Wird eine Schwelle auf genau einen
# Zufallsstrom kalibriert, passt die Suite fuer diesen Strom - und kippt bei
# jedem anderen. Genau das war messbar: nach dem Wechsel auf einen
# standardisierten, bibliotheksunabhaengigen Zufallsstrom (siehe
# tests/SignalGenerator.hpp) kippten rund 20 von 477 Faellen, ohne dass sich
# an der Bibliothek etwas geaendert haette.
#
# Die Gegenmassnahme ist eine Monte-Carlo-Auswertung: derselbe Fall laeuft
# ueber mehrere unabhaengige, aber reproduzierbare Realisierungen.
#
# Bewertet wird nach zwei Regeln (Standard, siehe unten `--max-fail-rate`):
#
#   1. Kein Fall darf *systematisch* scheitern, also in allen Realisierungen.
#      Das ist die Regressionsregel: ein echter Defekt trifft jeden Zug, seine
#      Trefferquote faellt auf 0. Sie wird erst ab 8 Realisierungen angewendet:
#      ein Grenzfall mit Trefferquote 0,5 scheitert sonst mit 1/2^n zufaellig
#      in allen Zuegen (bei 6 Zuegen 1,6 % je Fall - bei rund einem Dutzend
#      solcher Faelle waere jeder fuenfte Lauf rot, ohne dass etwas kaputt
#      ist). Bei weniger Realisierungen gilt nur Regel 2, und das Skript sagt
#      das auch.
#   2. Die gepoolte Ausfallquote bleibt unter einer Obergrenze (Standard 6 %;
#      gemessener Referenzwert 3,1 %, Streuung rund 0,3 Prozentpunkte).
#      Sie faengt breite Rueckschritte (viele Faelle gleichzeitig schlechter),
#      ohne dass ein einzelner Grenzfall den Lauf kippt.
#
# Ein Fall, der in *einigen* Realisierungen kippt, wird als "instabil"
# berichtet - sichtbar, aber kein Fehlschlag. Fuer die vier Klassen mit
# ausgesprochen niedriger Ein-Zug-Quote (Frank M=8, Barker 7/11/13) pruefen
# die Testfaelle selbst bereits eine Quote ueber 24 Rauschzuege
# (tests/test_main.cpp), so dass dort keine Ein-Zug-Wette mehr steht.
#
# Prozessabstuerze, unvollstaendige Berichte und wechselnde Testinventare
# sind keine statistischen Ausfaelle. Ebenso muss jeder deterministische
# Vertragstest (Fallname regression-...) in jedem Lauf bestehen.
#
# Alternativ laesst sich mit `--needed N` die strenge Mehrheitsregel
# ("Fall muss in N von RUNS Realisierungen bestehen") anfordern. Sie ist fuer
# Grenzfaelle mit Trefferquote um 50 % statistisch nicht stabil und deshalb
# nicht der Standard.
#
# Aufruf
# ------
#   tools/suite_realizations.sh [Optionen] -- <Binaerdatei> [Argumente...]
#
#   --runs N          Anzahl der Realisierungen (Standard 8)
#   --max-fail-rate P Obergrenze der gepoolten Ausfallquote in Prozent
#                     (Standard 6, gemessener Referenzwert 3,1 %); nur im
#                     Fall-Modus
#   --needed N        strenge Mehrheitsregel statt der Standardbewertung:
#                     ein Fall muss in N von RUNS Realisierungen bestehen
#   --families        Ausgabe der Qualitaetsmatrix auswerten (Familienquoten)
#                     statt einzelner Testfaelle
#   --keep            Logdateien behalten und den Pfad ausgeben
#
# Das Skript ruft die Binaerdatei mit `--realization K` auf; jede Auswertung
# ist damit einzeln reproduzierbar (K laesst sich direkt an die Binaerdatei
# geben, um einen Ausreisser nachzustellen).
#
# Rueckgabewert: 0 = alles im Rahmen, 1 = mindestens ein Fall/Familie verfehlt,
# 2 = Aufruffehler.

set -u

runs=8
needed=0
max_fail_rate=6
families=0
keep=0

usage() {
    sed -n '3,40p' "$0" | sed 's/^# \{0,1\}//'
    exit 2
}

while [ $# -gt 0 ]; do
    case "$1" in
        --runs) shift; [ $# -gt 0 ] || usage; runs=$1 ;;
        --runs=*) runs=${1#--runs=} ;;
        --needed) shift; [ $# -gt 0 ] || usage; needed=$1 ;;
        --needed=*) needed=${1#--needed=} ;;
        --max-fail-rate) shift; [ $# -gt 0 ] || usage; max_fail_rate=$1 ;;
        --max-fail-rate=*) max_fail_rate=${1#--max-fail-rate=} ;;
        --families) families=1 ;;
        --keep) keep=1 ;;
        --help|-h) usage ;;
        --) shift; break ;;
        *) break ;;
    esac
    shift
done

[ $# -ge 1 ] || usage
bin=$1
shift

case "$runs" in ''|*[!0-9]*) echo "Fehler: --runs erwartet eine Zahl" >&2; exit 2 ;; esac
[ "$runs" -ge 1 ] || { echo "Fehler: --runs muss >= 1 sein" >&2; exit 2; }
if [ "$needed" != 0 ]; then
    [ "$needed" -ge 1 ] && [ "$needed" -le "$runs" ] || {
        echo "Fehler: --needed muss zwischen 1 und --runs liegen" >&2; exit 2; }
fi
[ -x "$bin" ] || { echo "Fehler: '$bin' ist nicht ausfuehrbar" >&2; exit 2; }

tmp=$(mktemp -d "${TMPDIR:-/tmp}/iqclassify-realisations.XXXXXX") || exit 2
trap 'if [ "$keep" = 1 ]; then echo "Logs: $tmp"; else rm -rf "$tmp"; fi' EXIT

# Nur regulaere, vollstaendige Berichte duerfen statistisch gepoolt werden.
# Exit 1 bedeutet einen fachlichen Testfehler, nicht notwendigerweise einen
# Prozessabbruch: Abschlusszeile, Summen und Fall-/Familienbestand muessen
# den Bericht bestaetigen. Andernfalls wuerden fehlende Daten als Treffer
# zaehlen (im Extremfall 0/0 Tests). Das Inventar ist statusunabhaengig.
validate_report() {
    awk -v families="$families" -v status="$2" -v realization="$3" '
        NF { last = $0 }
        /^Rauschrealisierung: [0-9]+$/ {
            headers++
            if ($2 != realization) invalid = 1
        }
        !families && (/^\[OK \] / || /^\[FAIL\] /) {
            isOk = ($0 ~ /^\[OK \] /)
            line = $0
            sub(/^\[(OK |FAIL)\] +/, "", line)
            split(line, a, /[ \t]+/)
            if (a[1] == "") invalid = 1
            cases++
            passed += isOk
            print a[1]
        }
        !families && /^score: [0-9]+\/[0-9]+$/ {
            summaries++
            split($2, totals, "/")
            summaryPassed = totals[1]
            summaryCases = totals[2]
        }
        families && /^==== Qualitaetsmatrix: Familien ====$/ {
            tables++
            inTable = 1
            next
        }
        families && inTable && (/^==== / || NF == 0) {
            inTable = 0
            next
        }
        families && inTable && $1 == "Familie" { next }
        families && inTable {
            if (NF < 5 || $2 !~ /^[0-9]+$/ || $3 !~ /^[0-9]+$/ ||
                $2 == 0 || $3 > $2 ||
                $4 !~ /^[0-9]+(\.[0-9]+)?%$/ ||
                $5 !~ /^[0-9]+(\.[0-9]+)?%$/ || seen[$1]++) {
                invalid = 1
                next
            }
            familyCount++
            cases += $2
            passed += $3
            print $1, $2, $5
        }
        families && /^Qualitaetsmatrix: [0-9]+\/[0-9]+ Faelle, [0-9]+ Familien$/ {
            summaries++
            split($2, totals, "/")
            summaryPassed = totals[1]
            summaryCases = totals[2]
            summaryFamilies = $4
        }
        END {
            if (families) {
                expected = status == 0 ? "QUALITY MATRIX PASSED" : "QUALITY MATRIX FAILED (Mindestquote verfehlt)"
                if (tables != 1 || familyCount != summaryFamilies ||
                    familyCount == 0) invalid = 1
            } else {
                expected = status == 0 ? "ALL TESTS PASSED" : "TEST FAILURES PRESENT"
                if ((passed == cases) != (status == 0)) invalid = 1
            }
            if (invalid || headers != 1 || summaries != 1 || cases == 0 ||
                cases != summaryCases || passed != summaryPassed ||
                last != expected) exit 1
        }
    ' "$1"
}

k=0
while [ "$k" -lt "$runs" ]; do
    report="$tmp/run$k.log"
    if "$bin" --realization "$k" "$@" > "$report" 2>&1; then
        status=0
    else
        status=$?
    fi
    if [ "$status" -gt 1 ] ||
       ! validate_report "$report" "$status" "$k" > "$tmp/inventory.unsorted"; then
        echo "Fehler: Realisierung $k - Prozessfehler oder unvollstaendiger Testbericht (Exit $status)." >&2
        tail -n 20 "$report" >&2
        exit 1
    fi
    sort "$tmp/inventory.unsorted" > "$tmp/inventory$k" || exit 1
    if [ "$k" -gt 0 ] && ! cmp -s "$tmp/inventory0" "$tmp/inventory$k"; then
        echo "Fehler: Realisierung $k - abweichender Testfall-/Familienbestand." >&2
        diff -u "$tmp/inventory0" "$tmp/inventory$k" >&2
        exit 1
    fi
    k=$((k + 1))
done

if [ "$families" = 1 ]; then
    # Familienzeilen der Qualitaetsmatrix: "name faelle ok quote% ziel% note".
    # Ueber alle Realisierungen werden Faelle und Treffer summiert; die
    # Mindestquote wird auf die gepoolte Quote angewendet. Das ist die
    # eigentliche Aussage der Matrix (eine Rate), nur mit N-fachem Stichproben-
    # umfang - und damit deutlich stabiler als eine einzelne Realisierung.
    awk -v runs="$runs" -v needed="$needed" '
        # Nur Zeilen nach der Kopfzeile "Familie ..." und vor der
        # Konfusionsmatrix betrachten.
        FNR == 1 { inTable = 0 }
        /==== Qualitaetsmatrix: Familien/ { inTable = 1; next }
        /==== Konfusionsmatrix/ { inTable = 0 }
        inTable && $1 == "Familie" { next }
        inTable && NF >= 5 && $4 ~ /%$/ {
            name = $1
            cases[name] += $2
            ok[name] += $3
            target[name] = $5
            order[name] = 1
            if (!(name in seen)) { seen[name] = 1; names[++n] = name }
        }
        END {
            bad = 0
            printf "%-18s %7s %7s %8s %7s  %s\n", "Familie", "Faelle", "OK", "Quote", "Ziel", "Bewertung"
            for (i = 1; i <= n; ++i) {
                f = names[i]
                rate = (cases[f] > 0) ? 100.0 * ok[f] / cases[f] : 0
                tgt = target[f] + 0
                pass = (rate + 1e-9 >= tgt)
                if (!pass) ++bad
                printf "%-18s %7d %7d %7.1f%% %6.0f%%  %s\n", f, cases[f], ok[f], rate, tgt, pass ? "ok" : "<< ZIEL VERFEHLT"
            }
            printf "\nRealisierungen: %d (jede einzeln reproduzierbar mit --realization K)\n", runs
            printf "%s\n", bad == 0 ? "ALLE FAMILIEN IM RAHMEN" : "FAMILIEN VERFEHLT"
            exit bad == 0 ? 0 : 1
        }
    ' "$tmp"/run*.log
    exit $?
fi

# Einzelne Testfaelle: je Lauf und Fall die schlechteste Zeile zaehlen.
for f in "$tmp"/run*.log; do
    idx=${f##*/run}
    idx=${idx%.log}
    awk -v run="$idx" '
        # Namensfeld hinter dem Statusblock; der Statusblock selbst enthaelt
        # ein Leerzeichen ("[OK ]"), deshalb wird er per sub() entfernt statt
        # ueber Feldnummern adressiert.
        /^\[OK \] / || /^\[FAIL\] / {
            ok = ($0 ~ /^\[OK \] /)
            line = $0
            sub(/^\[OK \] */, "", line)
            sub(/^\[FAIL\] */, "", line)
            split(line, a, /[ \t]+/)
            name = a[1]
            if (name == "") next
            st[name] = st[name] (ok ? "o" : "f")
            next
        }
        END { for (n in st) printf "%s\t%s\t%s\n", run, n, st[n] }
    ' "$f"
done > "$tmp/cases.tsv"

awk -v runs="$runs" -v needed="$needed" -v maxrate="$max_fail_rate" '
    BEGIN { FS = "\t" }
    {
        run = $1; name = $2; st = $3
        if (!(name in seen)) { seen[name] = 1; names[++n] = name }
        # ein Lauf zaehlt als Treffer, wenn keine Zeile dieses Falls FAIL war
        if (index(st, "f") == 0) pass[name]++
        else {
            fail[name]++
            failsPerRun[run]++
            totalFails++
        }
    }
    END {
        # Regel 1 wird erst ab 8 Realisierungen bewertet (siehe Kopf); darunter
        # waere "in allen Zuegen gescheitert" nicht von Zufall zu unterscheiden.
        rule1_on = (runs >= 8)
        instable = 0; systematic = 0; regressionFailures = 0
        for (i = 1; i <= n; ++i) {
            f = names[i]
            if (f ~ /^regression-/ && fail[f] > 0) {
                regressionFailures++
                printf "  REGRESSION  : %-30s in %d/%d Realisierungen gescheitert\n", f, fail[f], runs
            } else if (fail[f] > 0 && pass[f] == 0 && rule1_on) {
                systematic++
                printf "  SYSTEMATISCH: %-30s in %d/%d Realisierungen gescheitert\n", f, fail[f], runs
            } else if (fail[f] > 0) {
                instable++
                printf "  instabil    : %-30s %d/%d Realisierungen bestanden\n", f, pass[f], runs
            }
        }
        printf "\nRealisierungen: %d, Faelle: %d, gepoolte Pruefungen: %d\n", runs, n, n * runs
        for (r = 0; r < runs; ++r)
            printf "  Realisierung %d: %d Ausfaelle\n", r, failsPerRun[r] + 0

        if (needed > 0) {
            # Strenge Mehrheitsregel: jeder Fall muss in `needed` Zuegen bestehen.
            hard = regressionFailures
            for (i = 1; i <= n; ++i) {
                f = names[i]
                if (pass[f] < needed && !(f ~ /^regression-/ && fail[f] > 0)) {
                    ++hard
                    printf "  VERFEHLT    : %-30s %d/%d (Ziel %d)\n", f, pass[f], runs, needed
                }
            }
            printf "\nRegel: Mehrheit (%d von %d). Verfehlte Faelle: %d\n", needed, runs, hard
            printf "%s\n", hard == 0 ? "SUITE IM RAHMEN" : "SUITE VERFEHLT"
            exit hard == 0 ? 0 : 1
        }

        rate = (n * runs > 0) ? 100.0 * totalFails / (n * runs) : 0
        printf "\nAusfallquote gepoolt: %.2f %% (Obergrenze %.1f %%), instabile Faelle: %d\n", rate, maxrate, instable
        rule1 = rule1_on
        if (!rule1)
            printf "Hinweis: Regel 1 (systematische Ausfaelle) wird erst ab 8 Realisierungen geprueft;\n         bei %d Zuegen koennte ein Grenzfall zufaellig in allen scheitern.\n", runs
        bad = (regressionFailures > 0) || (rule1 && systematic > 0) || (rate > maxrate)
        if (rule1 && systematic > 0)
            printf "Regel 1 verletzt: %d Fall/Faelle scheitern systematisch.\n", systematic
        if (regressionFailures > 0)
            printf "Deterministische Regressionen fehlgeschlagen: %d\n", regressionFailures
        if (rate > maxrate)
            printf "Regel 2 verletzt: Ausfallquote ueber der Obergrenze.\n"
        printf "%s\n", bad ? "SUITE VERFEHLT" : "SUITE IM RAHMEN"
        exit bad ? 1 : 0
    }
' "$tmp/cases.tsv"
exit $?
