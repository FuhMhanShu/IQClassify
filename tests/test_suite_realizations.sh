#!/bin/sh
# Regressionstests fuer die Berichtsauswertung, ohne echte IQ-Signale.
# Simulierte Testprogramme unterscheiden regulaere fachliche Fehler von
# Prozessabbruch, fehlenden bzw. inkonsistenten Berichten.
set -eu

scriptDir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
runner="$scriptDir/../tools/suite_realizations.sh"
tmp=$(mktemp -d "${TMPDIR:-/tmp}/iqclassify-runner-test.XXXXXX")
trap 'rm -rf "$tmp"' EXIT
export TMPDIR="$tmp"

cat > "$tmp/fixture" <<'FIXTURE'
#!/bin/sh
realization=$2
mode=$3
echo "Rauschrealisierung: $realization"
case "$mode" in
    crash) kill -TERM "$$" ;;
    empty) exit 1 ;;
    bad-exit) exit 2 ;;
    bad-exit-complete)
        echo '[OK ] case-a'
        echo 'score: 1/1'
        echo 'ALL TESTS PASSED'
        exit 2 ;;
    truncated)
        echo '[OK ] case-a'
        exit 0 ;;
    short-score)
        echo '[OK ] case-a'
        echo 'score: 2/2'
        echo 'ALL TESTS PASSED'
        exit 0 ;;
    changed-inventory)
        echo "[OK ] case-$realization"
        echo 'score: 1/1'
        echo 'ALL TESTS PASSED'
        exit 0 ;;
    regression|statistical)
        name=case-a
        [ "$mode" != regression ] || name=regression-a
        if [ "$realization" -eq 1 ]; then
            echo "[FAIL] $name"
            echo 'score: 0/1'
            echo 'TEST FAILURES PRESENT'
            exit 1
        fi
        echo "[OK ] $name"
        echo 'score: 1/1'
        echo 'ALL TESTS PASSED'
        exit 0 ;;
    family|family-bad|family-changed)
        echo '==== Qualitaetsmatrix: Familien ===='
        echo 'Familie Faelle OK Quote Ziel Hinweis'
        name=family-a
        [ "$mode" != family-changed ] || name="family-$realization"
        if [ "$realization" -eq 0 ]; then
            echo "$name 1 1 100.0% 50.0% fixture"
            passed=1
        else
            echo "$name 1 0 0.0% 50.0% fixture"
            passed=0
        fi
        echo '==== Konfusionsmatrix (Einzelpuls-Faelle) ===='
        if [ "$mode" != family-bad ]; then
            echo "Qualitaetsmatrix: $passed/1 Faelle, 1 Familien"
        else
            echo "Qualitaetsmatrix: $passed/2 Faelle, 2 Familien"
        fi
        if [ "$passed" -eq 1 ]; then
            echo 'QUALITY MATRIX PASSED'
            exit 0
        fi
        echo 'QUALITY MATRIX FAILED (Mindestquote verfehlt)'
        exit 1 ;;
esac
exit 2
FIXTURE
chmod +x "$tmp/fixture"

expect_status() {
    expected=$1
    shift
    actual=0
    sh "$runner" "$@" > "$tmp/result.log" 2>&1 || actual=$?
    if [ "$actual" -ne "$expected" ]; then
        echo "Test-Runner: erwarteter Exit $expected, erhalten $actual ($*)" >&2
        cat "$tmp/result.log" >&2
        exit 1
    fi
}

# Ein regulaerer, einzelner fachlicher Fehlschlag ist weiterhin poolbar.
expect_status 0 --runs 2 --max-fail-rate 100 -- "$tmp/fixture" statistical
expect_status 0 --runs 2 --families -- "$tmp/fixture" family
# Deterministische Regressionen muessen auch bei wenigen Zuegen scheitern.
expect_status 1 --runs 2 --max-fail-rate 100 -- "$tmp/fixture" regression
expect_status 1 --runs 2 --needed 1 -- "$tmp/fixture" regression
# Historischer Extremfall: das Programm schreibt ueberhaupt nichts.
expect_status 1 --runs 1 -- /bin/false
expect_status 1 --runs 1 -- /bin/true
expect_status 1 --runs 1 --families -- /bin/false
expect_status 1 --runs 1 --families -- /bin/true
for mode in crash empty bad-exit bad-exit-complete truncated short-score changed-inventory; do
    expect_status 1 --runs 2 -- "$tmp/fixture" "$mode"
done
for mode in crash empty bad-exit truncated family-bad family-changed; do
    expect_status 1 --runs 2 --families -- "$tmp/fixture" "$mode"
done
echo "Test-Runner: alle Regressionstests bestanden."
