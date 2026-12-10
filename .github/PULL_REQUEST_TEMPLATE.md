## Zusammenfassung

<!-- Was aendert dieser PR? Ein bis drei Saetze, keine Aufzaehlung des Diffs. -->

## Anlass

<!-- Bug, Messung, offene Grenze, Nutzerwunsch? Bei einem Bug: was war das
     beobachtete Verhalten, was das erwartete, und wie laesst es sich
     reproduzieren (Modulationsart, SNR, Oversampling, Pulslaenge, threads)? -->

## Was habe ich gemessen

<!-- Zahlen, nicht Absichten. Betroffen sind mindestens:
     - beide Suiten: iqclassify_tests (x/477), iqclassify_quality (x/858)
     - bei Laufzeit-Aenderungen: Benchmark-Zeilen aus docs/PERFORMANCE.md
     - bei Schwellen-Aenderungen: die betroffene Qualitaetsfamilie vorher/nachher
     - bei Coverage-Aenderungen: tools/coverage_check.sh build 90 -->

## Was habe ich *nicht* geprueft

<!-- Die ehrliche Grenze: welche Faelle deckt der PR nicht ab, welche
     Annahme steht ungetestet da? Dieses Feld ist Pflicht. -->

## Pruefungen

- [ ] `ctest --test-dir build --output-on-failure` (3 Tests gruen)
- [ ] `-DIQCLASSIFY_WARNINGS_AS_ERRORS=ON` baut warnungsfrei
- [ ] `cmake -DROOT=$PWD -P cmake/check_project_files.cmake`
- [ ] neue/geaenderte Quelldateien in `CMakeLists.txt` **und** allen `.pro`
- [ ] Doku aktualisiert (`docs/API.md`, `METHODOLOGY.md`, `TESTSZENARIEN.md`,
      `PERFORMANCE.md`, `CHANGELOG.md` - was zutrifft)

## Verwandte Issues

<!-- Closes #123 -->
