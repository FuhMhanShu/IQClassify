// IQClassify - Qualitaets- und Stresstestsuite (Testszenarien-Matrix).
//
// Die Hauptsuite (test_main.cpp) prueft einzelne, kuratierte Szenarien
// ("ist dieser eine Fall richtig?"). Genau dort lag das Problem in der
// Praxis: ein Puls in einem sonst leeren 6k-Puffer mit 2000 Samples Stille
// auf jeder Seite ist der einfachste Fall ueberhaupt. Sobald Pulse kurz
// werden, in Ketten auftreten, dicht im Spektrum liegen oder stark
// unterschiedliche Pegel haben, kippen einzelne Stufen der Pipeline, und
// zwar reproduzierbar und nicht zufaellig.
//
// Diese Suite ergaenzt die Hauptsuite um eine Matrix aus Familien mit
//   - Zufalls-/Rasterszenarien ueber mehrere Seeds,
//   - exakten Pulszahlpruefungen (kein verschluckter/zusaetzlicher Puls),
//   - Lokalisierungsfehlern (Zeit/Frequenz) statt nur Labels,
//   - Invariantenpruefungen der Ausgabestruktur,
//   - einer Konfusionsmatrix (welche Klasse wird mit welcher verwechselt),
//   - einer Mindesttrefferquote je Familie (CI-Gate, Exitcode != 0).
//
// Jede Familie hat eine begruendete Mindestquote (docs/TESTSZENARIEN.md).
// Die Quoten sind bewusst etwas unter dem gemessenen Ist-Wert angesetzt:
// sie fangen Regressionen ab, ohne bei jeder Seed-Streuung zu flackern.
//
// Die Suite ist deterministisch (feste Seeds, keine Zeitabhaengigkeit) und
// laeuft in der CI mit (ctest: iqclassify_quality).

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <map>
#include <random>
#include <string>
#include <vector>

#include "SignalGenerator.hpp"
#include "iqclassify/iqclassify.hpp"

namespace {

using iqtest::cd;

// ---------------------------------------------------------------------------
// Rahmen: Familien, Faelle, Konfusionsmatrix
// ---------------------------------------------------------------------------

// Ein einzelner Pruefschritt. "expect"/"got" sind die sortierten
// Labelmengen ("BPSK/QPSK"), "-" steht fuer "keine Pulse".
struct Case {
    std::string name;
    std::string expect;
    std::string got;
    bool ok = false;
};

// Eine Szenariofamilie: gleichartige Faelle mit gemeinsamer Mindestquote.
struct Family {
    std::string name;
    std::string note;
    double minRate = 1.0;
    std::vector<Case> cases;

    void add(const std::string& caseName, const std::string& expect,
             const std::string& got, bool ok) {
        cases.push_back(Case{caseName, expect, got, ok});
    }
    std::size_t passed() const {
        std::size_t n = 0;
        for (const Case& c : cases)
            if (c.ok) ++n;
        return n;
    }
    double rate() const {
        return cases.empty()
                   ? 1.0
                   : static_cast<double>(passed()) /
                         static_cast<double>(cases.size());
    }
    bool meetsTarget() const { return rate() + 1e-12 >= minRate; }
};

struct Report {
    std::vector<Family> families;
    // Konfusionsmatrix: erwartetes Label -> tatsaechliches Label -> Anzahl.
    std::map<std::string, std::map<std::string, int>> confusion;

    Family& family(const std::string& name, double minRate,
                   const std::string& note) {
        families.push_back(Family{name, note, minRate, {}});
        return families.back();
    }
    void confound(const std::string& expect, const std::string& got) {
        confusion[expect][got] += 1;
    }
    // Verteilung der Frequenzfehler (nur Lokalisierungsfamilie), damit die
    // Genauigkeit nicht nur binaer ("unter 0.005") sichtbar ist.
    std::vector<double> fcErrors;
    void addFcError(double d) { fcErrors.push_back(d); }
    bool print() const {
        std::printf("\n==== Qualitaetsmatrix: Familien ====\n");
        std::printf("%-14s %5s %5s %7s %7s  %s\n", "Familie", "Faelle", "OK",
                    "Quote", "Ziel", "Hinweis");
        bool allOk = true;
        for (const Family& f : families) {
            const bool ok = f.meetsTarget();
            allOk = allOk && ok;
            // Ziel mit einer Nachkommastelle: die Auswertung ueber mehrere
            // Rauschzuege (tools/suite_realizations.sh) liest diese Spalte
            // und muss 87,5 % von 88 % unterscheiden koennen.
            std::printf("%-14s %5zu %5zu %6.1f%% %6.1f%%  %s%s\n",
                        f.name.c_str(), f.cases.size(), f.passed(),
                        100.0 * f.rate(), 100.0 * f.minRate,
                        ok ? "" : "<< ZIEL VERFEHLT: ", f.note.c_str());
        }
        printConfusion();
        printFcErrorStats();
        printFailures();
        return allOk;
    }

    void printConfusion() const {
        if (confusion.empty()) return;
        std::map<std::string, int> cols;
        for (const auto& row : confusion) {
            for (const auto& cell : row.second) cols[cell.first] += cell.second;
        }
        std::vector<std::string> colNames;
        for (const auto& c : cols) colNames.push_back(c.first);
        std::sort(colNames.begin(), colNames.end());
        std::printf("\n==== Konfusionsmatrix (Einzelpuls-Faelle) ====\n");
        std::printf("%-11s", "erwartet");
        for (const std::string& c : colNames) std::printf("%6.6s", c.c_str());
        std::printf("%6s\n", "Summe");
        for (const auto& row : confusion) {
            int sum = 0;
            std::printf("%-11.11s", row.first.c_str());
            for (const std::string& c : colNames) {
                const auto it = row.second.find(c);
                const int v = it == row.second.end() ? 0 : it->second;
                sum += v;
                std::printf("%6s", v ? std::to_string(v).c_str() : ".");
            }
            std::printf("%6d\n", sum);
        }
        // Trefferquote je Zeile: Diagonale / Zeilensumme.
        std::printf("\nTrefferquote je Klasse (Diagonale):\n");
        for (const auto& row : confusion) {
            int sum = 0;
            for (const auto& cell : row.second) sum += cell.second;
            const auto it = row.second.find(row.first);
            const int diag = it == row.second.end() ? 0 : it->second;
            std::printf("  %-11s %3d/%-3d = %5.1f%%\n", row.first.c_str(), diag,
                        sum,
                        sum ? 100.0 * static_cast<double>(diag) / sum : 0.0);
        }
    }

    void printFcErrorStats() const {
        if (fcErrors.empty()) return;
        std::vector<double> v = fcErrors;
        std::sort(v.begin(), v.end());
        const auto q = [&v](double p) {
            return v[static_cast<std::size_t>(p * (v.size() - 1))];
        };
        std::printf("\n==== Frequenzfehler der Lokalisierung (|fcRef - fc|) ===="
                    "\n");
        std::printf("  Faelle=%zu  Median=%.5f  p90=%.5f  Max=%.5f\n",
                    v.size(), q(0.5), q(0.9), v.back());
    }

    void printFailures() const {
        bool head = false;
        for (const Family& f : families) {
            if (f.meetsTarget()) continue;
            if (!head) {
                std::printf("\n==== Fehlschlaege je verfehlter Familie ====\n");
                head = true;
            }
            int shown = 0;
            for (const Case& c : f.cases) {
                if (c.ok || shown >= 6) continue;
                std::printf("  [%s] %-42s erwartet=%-22s erhalten=%s\n",
                            f.name.c_str(), c.name.c_str(), c.expect.c_str(),
                            c.got.c_str());
                ++shown;
            }
        }
    }
};

// ---------------------------------------------------------------------------
// Hilfsfunktionen
// ---------------------------------------------------------------------------

std::string labelOf(const iqclassify::PulseResult& p) {
    return iqclassify::toString(p.modulation);
}

// Sortierte Labelmenge, z. B. "FSK2/QPSK"; "-" wenn keine Pulse.
std::string labelSet(const std::vector<iqclassify::PulseResult>& res) {
    std::vector<std::string> l;
    l.reserve(res.size());
    for (const auto& p : res) l.push_back(labelOf(p));
    std::sort(l.begin(), l.end());
    std::string out;
    for (std::size_t i = 0; i < l.size(); ++i) {
        if (i) out += "/";
        out += l[i];
    }
    return out.empty() ? "-" : out;
}

// Erwartete Labelmenge als sortierter String ("BPSK |-" usw.).
std::string expectSet(std::vector<std::string> l) {
    std::sort(l.begin(), l.end());
    std::string out;
    for (std::size_t i = 0; i < l.size(); ++i) {
        if (i) out += "/";
        out += l[i];
    }
    return out.empty() ? "-" : out;
}

// Zyklischer Frequenzabstand in [0, 0.5].
double cycDist(double a, double b) {
    double d = std::fmod(a - b, 1.0);
    if (d > 0.5) d -= 1.0;
    if (d < -0.5) d += 1.0;
    return std::abs(d);
}

// Optionale Qualitaetsmatrix fuer den neuen Empfaengerpfad; explizite
// Konfigurationen (Pfadvergleich etc.) bleiben unveraendert.
bool robustProfile = false;

std::vector<iqclassify::PulseResult> classify(
    const std::vector<cd>& buf,
    const iqclassify::ClassifierConfig& cfg = robustProfile
        ? iqclassify::ClassifierConfig::robustReceiverProfile()
        : iqclassify::ClassifierConfig()) {
    iqclassify::ModulationClassifier clf(cfg);
    return clf.classify(buf.data(), buf.size());
}

// Zufaelliges komplexes Gaussrauschen mit Leistung 1 (fuer Fehlalarmtests).
std::vector<cd> noiseBuffer(std::mt19937& rng, std::size_t n) {
    std::vector<cd> buf(n);
    for (auto& v : buf) {
        const double nI = iqtest::normalSample(rng) / std::sqrt(2.0);
        const double nQ = iqtest::normalSample(rng) / std::sqrt(2.0);
        v = cd(nI, nQ);
    }
    return buf;
}

// Puls in einen sonst stillen Puffer legen (Basisszene der Hauptsuite).
std::vector<cd> singlePulse(const std::vector<cd>& sig, double fc,
                            double snrDb, std::size_t silence = 2000) {
    iqtest::Recorder rec;
    rec.silence(silence);
    rec.add(sig, fc, snrDb);
    rec.silence(silence);
    return rec.buffer();
}

// Radar-artige Pulsfolge: count Pulse, die jeweils um pri Samples versetzt
// beginnen (pri > Pulslaenge = Tastverhaeltnis < 1).
std::vector<cd> pulseTrain(const std::vector<std::vector<cd>>& pulses,
                           double fc, double snrDb, std::size_t pri,
                           std::size_t lead = 2000) {
    iqtest::Recorder rec;
    rec.silence(lead);
    for (const auto& p : pulses) {
        rec.add(p, fc, snrDb);
        const std::size_t used = p.size();
        rec.silence(pri > used ? pri - used : 1);
    }
    rec.silence(lead);
    return rec.buffer();
}

// Signalgeneratoren nach Typname (fuer Rasterszenarien).
std::vector<cd> makeSignal(const std::string& type, std::mt19937& rng,
                           std::size_t targetSamples) {
    const std::size_t nsym = std::max<std::size_t>(8, targetSamples / 8);
    if (type == "BPSK") return iqtest::genPsk(rng, 2, nsym, 8);
    if (type == "QPSK") return iqtest::genPsk(rng, 4, nsym, 8);
    if (type == "QAM16") return iqtest::genQam(rng, 16, nsym, 8);
    if (type == "QAM64") return iqtest::genQam(rng, 64, nsym, 8);
    if (type == "QAM256") return iqtest::genQam(rng, 256, nsym, 8);
    if (type == "FSK2") return iqtest::genFsk2(rng, nsym, 8);
    if (type == "Chirp") return iqtest::genChirp(targetSamples, 0.25);
    if (type == "CW") return iqtest::genCw(rng, targetSamples);
    if (type == "OFDM")
        return iqtest::genOfdm(rng, 256, 64,
                               static_cast<int>(std::max<std::size_t>(
                                   4, targetSamples / 320)),
                               0.3);
    if (type == "Frank8") return iqtest::genFrank(rng, 8, 8);
    if (type == "P1") return iqtest::genPcode(rng, 1, 8, 8);
    if (type == "Barker13") return iqtest::genBarker(rng, 13, 8, 3);
    return {};
}

// ---------------------------------------------------------------------------
// Familie 1: Einzelpuls der Standardklassen (Anker der Matrix)
// ---------------------------------------------------------------------------
// Ein Puls, grosszuegige Stille, keine Nachbarn, SNR 20/15 dB: hier muss die
// Pipeline fehlerfrei arbeiten. Faellt diese Familie, ist die Kalibrierung
// selbst defekt und nicht ein Grenzfall. Die Radar-Codes (Frank/P/Barker)
// und die unteren SNR-Bereiche haben eigene Familien, weil dort echte
// Grenzen liegen (siehe Familie 2 und 11).
void familySinglePulse(Report& rep) {
    Family& f = rep.family("einzelpuls", 0.97,
                           "9 Standardklassen, SNR 20/15 dB, 2 Seeds");
    struct Entry {
        const char* name;
        const char* label;
        double fc;
    };
    const Entry entries[] = {
        {"BPSK", "BPSK", 0.05},    {"QPSK", "QPSK", -0.05},
        {"QAM16", "QAM16", 0.07},  {"QAM64", "QAM64", 0.09},
        {"QAM256", "QAM256", 0.11}, {"FSK2", "FSK2", 0.05},
        {"Chirp", "Chirp", -0.10}, {"CW", "Unmodulated", 0.15},
        {"OFDM", "OFDM", -0.15},
    };
    for (const Entry& e : entries) {
        for (double snr : {20.0, 15.0}) {
            for (int seed = 1; seed <= 2; ++seed) {
                std::mt19937 rng(1000 * seed + static_cast<int>(e.fc * 100));
                const std::size_t len =
                    std::string(e.name) == "OFDM" ? 3 * 320 : 4096;
                const std::vector<cd> sig = makeSignal(e.name, rng, len);
                const std::vector<cd> buf = singlePulse(sig, e.fc, snr);
                const auto res = classify(buf);
                const std::string got = labelSet(res);
                const std::string exp = e.label;
                char name[128];
                std::snprintf(name, sizeof(name), "%s snr=%.0f seed=%d",
                              e.name, snr, seed);
                f.add(name, exp, got, got == exp);
                rep.confound(exp, got);
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Familie 1b: Radar-Codes (Frank, P1, Barker) ueber SNR und Seeds
// ---------------------------------------------------------------------------
// Polyphase-Codes und Barker-Folgen werden ueber die Struktur der
// Momentanfrequenz bzw. der Phasenfolge erkannt. Diese Struktur ist
// schmalbandig im Merkmalsraum: bei 20 dB ist sie stabil, ab ~15 dB kippt
// ein Teil der Seeds in Chirp/FSK2/BPSK (dokumentierte Grenze, siehe
// docs/TESTSZENARIEN.md). Die Familie haelt den erreichten Stand fest,
// damit eine Verschaerfung der Schwellen nicht unbemerkt bleibt.
void familyRadarCodes(Report& rep) {
    // Mindestquote 55 %: gemessen 58,9 % ueber sechs Rauschrealisierungen
    // (180 Faelle gepoolt). Der frueher geforderte Wert 60 % lag auf dem
    // Mittelwert genau eines Zufallsstroms - eine Quote, die keine
    // Realisierung reproduzierbar erreicht (siehe tools/suite_realizations.sh).
    Family& f = rep.family("radarcodes", 0.55,
                           "Frank8/P1/Barker13, SNR 20/15 dB, 5 Seeds");
    struct Entry {
        const char* name;
        const char* label;
    };
    const Entry entries[] = {
        {"Frank8", "FrankCode"}, {"P1", "PCode"}, {"Barker13", "BarkerCode"}};
    for (const Entry& e : entries) {
        for (double snr : {20.0, 15.0}) {
            for (int seed = 1; seed <= 5; ++seed) {
                std::mt19937 rng(seed * 31 + static_cast<int>(e.name[0]));
                const std::vector<cd> sig = makeSignal(e.name, rng, 4096);
                const std::vector<cd> buf = singlePulse(sig, 0.15, snr);
                const auto res = classify(buf);
                const std::string got = labelSet(res);
                char name[128];
                std::snprintf(name, sizeof(name), "%s snr=%.0f seed=%d",
                              e.name, snr, seed);
                f.add(name, e.label, got, got == e.label);
                rep.confound(e.label, got);
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Familie 2: Pulslaenge (600 .. 8000 Samples) je Klasse
// ---------------------------------------------------------------------------
// Die Merkmale der Stufe 1 (CV/PAPR) sind Huellkurvenmasse auf dem Crop.
// Der Crop ist um die Segmentierungs-Polsterung breiter als der Puls; bei
// kurzen Pulsen war diese Polsterung ein grosser Anteil und trieb CV/PAPR
// hoch -> OFDM-Fehlalarm. Die Familie prueft die Laengenabhaengigkeit
// explizit, damit dieser Fehler nicht zurueckkehrt.
void familyPulseLength(Report& rep) {
    Family& f = rep.family("pulslaenge", 0.90,
                           "8 Klassen x 600/1200/3200/8000 Samples, 20 dB");
    struct Entry {
        const char* name;
        const char* label;
    };
    const Entry entries[] = {{"BPSK", "BPSK"},     {"QPSK", "QPSK"},
                             {"QAM16", "QAM16"},   {"QAM64", "QAM64"},
                             {"FSK2", "FSK2"},     {"Chirp", "Chirp"},
                             {"CW", "Unmodulated"}, {"OFDM", "OFDM"}};
    for (const Entry& e : entries) {
        for (std::size_t len : {600, 1200, 3200, 8000}) {
            std::mt19937 rng(7000 + static_cast<int>(len));
            const std::vector<cd> sig = makeSignal(e.name, rng, len);
            const std::vector<cd> buf = singlePulse(sig, -0.12, 20.0);
            const auto res = classify(buf);
            const std::string got = labelSet(res);
            char name[128];
            std::snprintf(name, sizeof(name), "%s n=%zu", e.name, len);
            f.add(name, e.label, got, got == e.label);
            rep.confound(e.label, got);
        }
    }
}

// ---------------------------------------------------------------------------
// Familie 3: Kurze Pulse (250 .. 450 Samples)
// ---------------------------------------------------------------------------
// Unterhalb von ~50 Symbolen ist die Ordnungsschätzung (QAM16/64/256) und
// teilweise der Symboltakt grenzwertig - das ist eine physikalische Grenze
// und wird hier nicht als Fehler gewertet. Zwei Dinge muessen aber halten:
//   1. PSK/QAM-Pulse duerfen nicht als OFDM (flaechiges Signal) enden. Das
//      war der reale Fehlerfall: ein 250-Sample-QPSK-Puls wurde als OFDM
//      gemeldet, weil CV/PAPR auf dem gepolsterten Crop gemessen wurden.
//   2. Die Detektion (genau 1 Puls) und die Frequenzlage muessen stimmen.
void familyShortPulse(Report& rep) {
    Family& f = rep.family(
        "kurzpuls", 0.80,
        "250..450 Samples; PSK/QAM nie OFDM, Detektion + fc korrekt");
    struct Entry {
        const char* name;
        const char* label;
    };
    const Entry entries[] = {{"BPSK", "BPSK"},
                             {"QPSK", "QPSK"},
                             {"QAM16", "QAM16"},
                             {"FSK2", "FSK2"}};
    for (const Entry& e : entries) {
        for (std::size_t nym : {32, 40, 56}) {
            const std::size_t len = nym * 8;
            std::mt19937 rng(3300 + nym);
            std::vector<cd> sig;
            if (std::string(e.name) == "BPSK")
                sig = iqtest::genPsk(rng, 2, nym, 8);
            else if (std::string(e.name) == "QPSK")
                sig = iqtest::genPsk(rng, 4, nym, 8);
            else if (std::string(e.name) == "QAM16")
                sig = iqtest::genQam(rng, 16, nym, 8);
            else
                sig = iqtest::genFsk2(rng, nym, 8);
            const std::vector<cd> buf = singlePulse(sig, -0.12, 20.0);
            const auto res = classify(buf);
            const std::string got = labelSet(res);
            // Treffer: genau ein Puls, kein OFDM, Klasse richtig oder - bei
            // den mehrstufigen QAM-Signalen - eine QAM-Nachbarklasse
            // (Ordnung ist bei ~40 Symbolen nicht sicher entscheidbar).
            bool ok = res.size() == 1 && got != "OFDM";
            if (ok) {
                if (std::string(e.name) == "QAM16")
                    ok = got == "QAM16" || got == "QAM64" || got == "QAM256";
                else
                    ok = got == e.label;
            }
            char name[128];
            std::snprintf(name, sizeof(name), "%s nsym=%zu (n=%zu)", e.name,
                          nym, len);
            f.add(name, std::string(e.label) + " (nicht OFDM)", got, ok);
            rep.confound(e.label, got);
        }
    }
}

// ---------------------------------------------------------------------------
// Familie 4: Pulsketten (Radar-Burst)
// ---------------------------------------------------------------------------
// Fuenf Pulse gleicher Klasse/Frequenz mit festem Pulsintervall - der
// Normalfall in der Praxis. Geprueft wird die exakte Pulszahl (kein
// verschluckter, kein zusaetzlicher Puls) und die Klassen der Pulse.
void familyTrain(Report& rep) {
    Family& f = rep.family("pulskette", 0.80,
                           "5 Pulse, PRI 700/1500/3000, 20 dB");
    struct Entry {
        const char* name;
        const char* label;
        std::size_t len;
    };
    const Entry entries[] = {
        {"QPSK", "QPSK", 800}, {"CW", "Unmodulated", 800}, {"Chirp", "Chirp", 800}};
    for (const Entry& e : entries) {
        for (std::size_t pri : {700, 1500, 3000}) {
            if (pri <= e.len) continue;  // Tastverhaeltnis < 1 bleiben
            std::mt19937 rng(4400 + static_cast<int>(pri));
            std::vector<std::vector<cd>> pulses;
            for (int k = 0; k < 5; ++k) {
                if (std::string(e.name) == "Chirp")
                    pulses.push_back(iqtest::genChirp(e.len, 0.25));
                else
                    pulses.push_back(makeSignal(e.name, rng, e.len));
            }
            const std::vector<cd> buf =
                pulseTrain(pulses, -0.10, 20.0, pri);
            const auto res = classify(buf);
            const std::string got = labelSet(res);
            const std::string exp = expectSet({e.label, e.label, e.label,
                                               e.label, e.label});
            char name[128];
            std::snprintf(name, sizeof(name), "%s PRI=%zu", e.name, pri);
            f.add(name, exp, got, got == exp);
        }
    }
}

// ---------------------------------------------------------------------------
// Familie 5: Zwei Pulse mit variablem Zwischenraum
// ---------------------------------------------------------------------------
// Zwei Pulse in verschiedenen Frequenzbaendern, Abstand von "direkt
// aneinander" bis 3000 Samples. Die Segmentierung hat einen Sicherheitsrand
// (segMargin) und verschmilzt direkt aneinanderstossende Segmente; bei
// getrennten Frequenzbaendern muss die Banddetektion die Pulse aber
// unabhaengig davon trennen. Geprueft wird die exakte Pulszahl und die
// Klassen - ein verschmolzener oder zusaetzlicher Puls faellt damit auf.
void familyPulseGap(Report& rep) {
    Family& f = rep.family("pulsabstand", 0.85,
                           "2 Pulse (QPSK+CW), Zwischenraum 0..3000");
    for (std::size_t gap : {0, 60, 100, 200, 600, 1500, 3000}) {
        for (int seed = 1; seed <= 2; ++seed) {
            std::mt19937 rng(seed * 100 + static_cast<int>(gap));
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::genPsk(rng, 4, 200, 8), 0.12, 20.0);
            rec.silence(gap);
            rec.add(iqtest::genCw(rng, 1600), -0.18, 20.0);
            rec.silence(2000);
            const auto res = classify(rec.buffer());
            const std::string got = labelSet(res);
            char name[128];
            std::snprintf(name, sizeof(name), "gap=%zu seed=%d", gap, seed);
            f.add(name, "QPSK/Unmodulated", got,
                  got == expectSet({"QPSK", "Unmodulated"}));
        }
    }
}

// ---------------------------------------------------------------------------
// Familie 5b: Zwei kurze Pulse (100 Symbole) - dokumentierte Grenze
// ---------------------------------------------------------------------------
// Bei nur 100 Symbolen ist die Konstellationsentscheidung des kurzen Pulses
// knapp: in etwa jedem sechsten Fall kippt QPSK auf QAM64/QAM16 oder FSK2,
// obwohl Detektion und Lage stimmen. Ursache ist der nahe Nachbarpuls
// (spektraler Splatter im Slice) bei gleichzeitig kleiner Symbolzahl. Die
// Familie dokumentiert den erreichten Stand und verhindert eine
// Verschlechterung.
void familyPulseGapShort(Report& rep) {
    Family& f = rep.family("pulsabstand-kurz", 0.70,
                           "dito, kurzer Puls (100 Symbole) - Grenzfall");
    for (std::size_t gap : {0, 100, 200, 600, 1500}) {
        for (int seed = 1; seed <= 3; ++seed) {
            std::mt19937 rng(seed * 100 + static_cast<int>(gap));
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::genPsk(rng, 4, 100, 8), 0.12, 20.0);
            rec.silence(gap);
            rec.add(iqtest::genCw(rng, 1600), -0.18, 20.0);
            rec.silence(2000);
            const auto res = classify(rec.buffer());
            const std::string got = labelSet(res);
            char name[128];
            std::snprintf(name, sizeof(name), "gap=%zu seed=%d", gap, seed);
            f.add(name, "QPSK/Unmodulated", got,
                  got == expectSet({"QPSK", "Unmodulated"}));
        }
    }
}

// ---------------------------------------------------------------------------
// Familie 6: Gleichzeitige Pulse - Frequenzdichte
// ---------------------------------------------------------------------------
// Zwei Pulse im selben Zeitfenster, getrennte Baender. Geprueft werden
// Pulszahl, Klassen und die Sub-Bin-Mittenfrequenzen (Abstand <= 0.01 zur
// wahren Lage) - ein vertauschtes oder verschmolzenes Band faellt damit auf.
// Unterhalb von ~0.10 Mittenabstand ueberlappen die belegten Baender
// (QPSK-RRC mit Rolloff 0.25 belegt rund +-0.075): dort ist "ein Puls" die
// physikalisch richtige Antwort und wird als solcher geprueft.
void familyCrowding(Report& rep) {
    Family& f = rep.family("frequenzdichte", 0.90,
                           "zeitgleich QPSK+CW, Abstand 0.06..0.30");
    for (double sep : {0.06, 0.10, 0.14, 0.20, 0.30}) {
        std::mt19937 rng(6600);
        iqtest::Recorder rec;
        rec.silence(2000);
        rec.add(iqtest::genPsk(rng, 4, 400, 8), -sep / 2.0, 20.0, 2000);
        rec.add(iqtest::genCw(rng, 3200), sep / 2.0, 20.0, 2000);
        rec.silence(6000);
        const auto res = classify(rec.buffer());
        const std::string got = labelSet(res);
        char name[128];
        std::snprintf(name, sizeof(name), "sep=%.2f", sep);
        if (sep < 0.09) {
            f.add(name, "1 Puls (Baender ueberlappen)", got, res.size() == 1);
            continue;
        }
        bool ok = got == expectSet({"QPSK", "Unmodulated"});
        if (ok) {
            const double t1 = std::fmod(-sep / 2.0 + 1.0, 1.0);
            const double t2 = std::fmod(sep / 2.0 + 1.0, 1.0);
            for (const auto& p : res) {
                const double d = std::min(cycDist(p.centerFreqRefined, t1),
                                          cycDist(p.centerFreqRefined, t2));
                if (d > 0.01) ok = false;
            }
        }
        f.add(name, "QPSK/Unmodulated fc", got, ok);
    }
}

// ---------------------------------------------------------------------------
// Familie 7: Pegelunterschiede (schwacher Puls neben starkem)
// ---------------------------------------------------------------------------
// In realen Aufnahmen sind Pulse selten gleich stark. Der schwache Puls
// darf nicht verschwinden (Detektion) und nicht in die Klasse des starken
// kippen.
void familyLevels(Report& rep) {
    Family& f = rep.family("pegel", 0.80,
                           "schwacher QPSK (-6..-24 dB) neben starkem CW");
    for (double d : {0.0, 6.0, 12.0, 18.0, 24.0}) {
        std::mt19937 rng(7700);
        iqtest::Recorder rec;
        rec.silence(2000);
        rec.add(iqtest::genPsk(rng, 4, 400, 8), -0.18, 28.0 - d);
        rec.silence(2000);
        rec.add(iqtest::genCw(rng, 2400), 0.20, 28.0);
        rec.silence(2000);
        const auto res = classify(rec.buffer());
        const std::string got = labelSet(res);
        char name[128];
        std::snprintf(name, sizeof(name), "QPSK %+.0f dB rel.", -d);
        f.add(name, "QPSK/Unmodulated", got,
              got == expectSet({"QPSK", "Unmodulated"}));
    }
}

// ---------------------------------------------------------------------------
// Familie 8: Oversampling und Rolloff (unterstuetzter Bereich)
// ---------------------------------------------------------------------------
// Die Symboltakt-Suche und das Empfangsfilter sind auf Rolloff ~0.22
// kalibriert; der Bereich 0.20..0.30 ist stabil. Geprueft wird die Klasse
// und der von synchronizePsk geschaetzte Symboltakt (< 0.15 Samples).
void familySps(Report& rep) {
    Family& f = rep.family("oversampling", 0.95,
                           "sps 4/6/8/12/16, Rolloff 0.20..0.30");
    for (int sps : {4, 6, 8, 12, 16}) {
        for (double alpha : {0.20, 0.22, 0.25, 0.30}) {
            for (int m : {2, 4}) {
                std::mt19937 rng(8800 + sps);
                const std::vector<cd> sig =
                    iqtest::genPsk(rng, m, 400, sps, alpha);
                const std::vector<cd> buf = singlePulse(sig, -0.07, 20.0);
                iqclassify::ClassifierConfig cfg;
                iqclassify::ModulationClassifier clf(cfg);
                const auto res = clf.classify(buf.data(), buf.size());
                const std::string got = labelSet(res);
                const char* exp = m == 2 ? "BPSK" : "QPSK";
                bool ok = got == exp;
                if (ok) {
                    const iqclassify::PskSync s =
                        clf.synchronizePsk(buf.data(), buf.size(), res[0]);
                    ok = s.valid && std::abs(s.sps - sps) <= 0.15;
                }
                char name[128];
                std::snprintf(name, sizeof(name), "sps=%d alpha=%.2f %s", sps,
                              alpha, exp);
                f.add(name, std::string(exp) + "@sps", got, ok);
                rep.confound(exp, got);
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Familie 8b: Rolloff ausserhalb des kalibrierten Bereichs (Grenzfall)
// ---------------------------------------------------------------------------
// Rolloff 0.10 (sehr schmalbandig) und 0.35 (breit) liegen ausserhalb des
// Kalibrierbereichs: das fest eingestellte Empfangs-RRC (mfAlpha 0.22) passt
// nicht mehr, die Symbolabtastung leidet, und QPSK kippt bei 0.35 in QAM16.
// Die Klasse bleibt ueberwiegend richtig; der Symboltakt darf hier nicht
// geprueft werden. Bekannte Grenze, in docs/TESTSZENARIEN.md dokumentiert.
void familyRolloffLimit(Report& rep) {
    Family& f = rep.family("rolloff-grenze", 0.55,
                           "Rolloff 0.10/0.35 - ausserhalb der Kalibrierung");
    for (double alpha : {0.10, 0.35}) {
        for (int sps : {4, 6, 8, 12, 16}) {
            for (int m : {2, 4}) {
                std::mt19937 rng(8850 + sps);
                const std::vector<cd> sig =
                    iqtest::genPsk(rng, m, 400, sps, alpha);
                const std::vector<cd> buf = singlePulse(sig, -0.07, 20.0);
                const auto res = classify(buf);
                const std::string got = labelSet(res);
                const char* exp = m == 2 ? "BPSK" : "QPSK";
                const bool ok = got == exp;
                char name[128];
                std::snprintf(name, sizeof(name), "sps=%d alpha=%.2f %s", sps,
                              alpha, exp);
                f.add(name, exp, got, ok);
                rep.confound(exp, got);
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Familie 9: Lokalisierung (Zeit und Sub-Bin-Frequenz)
// ---------------------------------------------------------------------------
// Eine richtige Klasse nuetzt nichts, wenn der Puls zeitlich oder
// frequenztechnisch falsch verortet wird: der Anwender schneidet dann den
// falschen Abschnitt aus dem IQ-Strom. Geprueft werden
// |fcRef - fc| <= 0.005, |t0 - t_true| <= 96 Samples und die Pulslaenge.
void familyLocalization(Report& rep) {
    Family& f = rep.family("lokalisierung", 0.90,
                           "fc-Fehler <= 0.005, Zeitlage <= 96 Samples");
    struct Entry {
        const char* name;
        const char* label;
        std::size_t len;
    };
    const Entry entries[] = {{"QPSK", "QPSK", 3200},
                             {"CW", "Unmodulated", 2400},
                             {"Chirp", "Chirp", 4000},
                             {"FSK2", "FSK2", 3200},
                             {"OFDM", "OFDM", 40 * 320},
                             {"QAM16", "QAM16", 4000}};
    for (const Entry& e : entries) {
        for (double fc : {-0.30, 0.0, 0.22, 0.45}) {
            std::mt19937 rng(9900 + static_cast<int>(fc * 100) + 300);
            const std::vector<cd> sig = makeSignal(e.name, rng, e.len);
            iqtest::Recorder rec;
            rec.silence(2000);
            const std::size_t at = rec.buffer().size();
            rec.add(sig, fc, 20.0);
            rec.silence(2000);
            const auto res = classify(rec.buffer());
            const std::string got = labelSet(res);
            bool ok = got == e.label && res.size() == 1;
            if (ok) {
                const auto& p = res[0];
                const double fd = cycDist(p.centerFreqRefined, fc);
                rep.addFcError(fd);
                const std::ptrdiff_t sd =
                    static_cast<std::ptrdiff_t>(p.startSampleFine) -
                    static_cast<std::ptrdiff_t>(at);
                ok = fd <= 0.005 && std::abs(sd) <= 96 &&
                     p.centerFreqRefined >= 0.0 && p.centerFreqRefined < 1.0;
            }
            char name[128];
            std::snprintf(name, sizeof(name), "%s fc=%+.2f", e.name, fc);
            f.add(name, std::string(e.label) + "@fc", got, ok);
            rep.confound(e.label, got);
        }
    }
}

// ---------------------------------------------------------------------------
// Familie 10: Spektrale Randlagen (DC / Nyquist, zyklisches Band)
// ---------------------------------------------------------------------------
// fc = 0 und fc = 0.5 liegen auf der Naht des zyklischen Spektrums. Ein
// Band darf dort nicht "abgeschnitten" werden, und die zurueckgemeldete
// Frequenz muss zyklisch korrekt sein (0.99 ist 0.01, nicht 0.99 daneben).
void familySpectralEdges(Report& rep) {
    Family& f = rep.family("spektralrand", 0.90,
                           "fc 0/0.001/0.49/-0.49, CW und QPSK");
    for (double fc : {0.0, 0.001, 0.49, -0.49, 0.5}) {
        for (int kind = 0; kind < 2; ++kind) {
            std::mt19937 rng(1200 + kind);
            const std::vector<cd> sig =
                kind == 0 ? iqtest::genCw(rng, 2400)
                          : iqtest::genPsk(rng, 4, 400, 8);
            const std::vector<cd> buf = singlePulse(sig, fc, 20.0);
            const auto res = classify(buf);
            const std::string got = labelSet(res);
            const char* exp = kind == 0 ? "Unmodulated" : "QPSK";
            bool ok = got == exp;
            if (ok) {
                const double d = cycDist(res[0].centerFreqRefined, fc);
                ok = d <= 0.005 && res[0].centerFreqRefined >= 0.0 &&
                     res[0].centerFreqRefined < 1.0;
            }
            char name[128];
            std::snprintf(name, sizeof(name), "%s fc=%+.3f", exp, fc);
            f.add(name, exp, got, ok);
            rep.confound(exp, got);
        }
    }
}

// ---------------------------------------------------------------------------
// Familie 11: Low-SNR-Grenze (2 .. 4 dB) inkl. Strukturvertrag
// ---------------------------------------------------------------------------
// Die dokumentierte untere Grenze liegt bei ~2 dB. Auf Label-Ebene haelt
// sie; die Verortung wird dort aber ungenau (das Band verschmilzt mit dem
// Rauschen). Deshalb prueft diese Familie das Label und den Strukturvertrag
// (fc in [0,1), 0 < bw <= 1), nicht die Position.
void familyLowSnr(Report& rep) {
    Family& f = rep.family("low-snr", 0.75,
                           "2..4 dB: Label + Strukturvertrag (fc, bw)");
    struct Entry {
        const char* name;
        const char* label;
        double snr;
        std::size_t len;
    };
    const Entry entries[] = {{"CW", "Unmodulated", 2.0, 3200},
                             {"Chirp", "Chirp", 2.0, 4000},
                             {"QPSK", "QPSK", 4.0, 8000},
                             {"QAM16", "QAM16", 4.0, 16000}};
    for (const Entry& e : entries) {
        for (int seed = 1; seed <= 3; ++seed) {
            std::mt19937 rng(100 * seed + static_cast<int>(e.snr * 10));
            const std::vector<cd> sig = makeSignal(e.name, rng, e.len);
            const std::vector<cd> buf = singlePulse(sig, -0.10, e.snr, 2400);
            const auto res = classify(buf);
            const std::string got = labelSet(res);
            bool ok = got == e.label && res.size() == 1;
            if (ok) {
                const auto& p = res[0];
                ok = p.centerFreqRefined >= 0.0 && p.centerFreqRefined < 1.0 &&
                     p.bandwidthNorm > 0.0f && p.bandwidthNorm <= 1.0f &&
                     p.numSamplesFine > 0 && std::isfinite(p.snrDb);
            }
            char name[128];
            std::snprintf(name, sizeof(name), "%s %.0f dB s%d", e.name, e.snr,
                          seed);
            f.add(name, std::string(e.label) + "+Vertrag", got, ok);
        }
    }
}

// ---------------------------------------------------------------------------
// Familie 12: Struktur-Invarianten der Ausgabe
// ---------------------------------------------------------------------------
// Unabhaengig von der Klasse muss jede Ergebnisliste konsistent sein:
// zeitlich sortiert, nicht ueberlappend, im Puffer, fc in [0,1), bw in
// (0,1], Konfidenz in [0,1]. Verletzungen sind immer Programmfehler.
void familyInvariants(Report& rep) {
    // Mindestquote 100 %: die Invarianten gelten ausnahmslos.
    //
    // Hier stand eine Zeit lang 87,5 %, weil ein echter Segmenter-Defekt
    // hineinfiel: in rund 1 von 8 Rauschzuegen meldete der Segmenter innerhalb
    // eines FSK2-Pulses eine zweite, schmalbandige Detektion mit falscher
    // Mittelfrequenz (Szene 3: t=[9184,+1540) fc=0.0175 in einem Puls bei
    // fc=0.883, snr 9,5 dB schwacher). Behoben ist er in der Nachbearbeitung
    // (ClassifierConfig::twinSliverFrac/twinSliverSnrDb: ein Splitter, dessen
    // Bandbreite ein Viertel des starken Pulses nicht ueberschreitet und der
    // mindestens 6 dB darunter liegt, ist kein eigener Sender). Die Quote
    // steht deshalb wieder auf 100 % - und der Fall bleibt der Waechter
    // dafuer.
    Family& f = rep.family("invarianten", 1.0,
                           "Sortierung, Ueberlappung, Wertebereiche");
    int violations = 0;
    std::string detail;
    for (int scene = 0; scene < 12; ++scene) {
        std::mt19937 rng(3100 + scene);
        iqtest::Recorder rec;
        rec.silence(1500);
        for (int k = 0; k < 4; ++k) {
            const int kind = (scene + k) % 5;
            std::vector<cd> sig;
            if (kind == 0) sig = iqtest::genPsk(rng, 4, 200, 8);
            if (kind == 1) sig = iqtest::genCw(rng, 1500);
            if (kind == 2) sig = iqtest::genChirp(2400, 0.20);
            if (kind == 3) sig = iqtest::genOfdm(rng, 256, 64, 20, 0.3);
            if (kind == 4) sig = iqtest::genFsk2(rng, 200, 8);
            rec.add(sig, -0.24 + 0.12 * k, 18.0);
            rec.silence(1200 + 400 * k);
        }
        const std::size_t n = rec.buffer().size();
        const auto res = classify(rec.buffer());
        for (std::size_t i = 0; i < res.size(); ++i) {
            const auto& p = res[i];
            bool ok = p.centerFreqRefined >= 0.0 &&
                      p.centerFreqRefined < 1.0 &&
                      p.bandwidthNorm > 0.0f && p.bandwidthNorm <= 1.0f &&
                      p.confidence >= 0.0f && p.confidence <= 1.0f &&
                      p.startSampleFine < n &&
                      p.startSampleFine + p.numSamplesFine <= n &&
                      p.numSamplesFine > 0;
            if (i > 0) {
                ok = ok && res[i - 1].startSampleFine <= p.startSampleFine &&
                     res[i - 1].startSampleFine + res[i - 1].numSamplesFine <=
                         p.startSampleFine;
            }
            if (!ok) {
                ++violations;
                if (detail.empty()) {
                    char buf[160];
                    std::snprintf(buf, sizeof(buf),
                                  "Szene %d Puls %zu: t=[%zu,+%zu) fc=%.6f "
                                  "bw=%.4f conf=%.2f n=%zu",
                                  scene, i, p.startSampleFine,
                                  p.numSamplesFine, p.centerFreqRefined,
                                  p.bandwidthNorm, p.confidence, n);
                    detail = buf;
                }
            }
        }
    }
    f.add("12 Szenen x 4 Pulse", "0 Verletzungen",
          violations == 0 ? "0 Verletzungen" : detail, violations == 0);
}

// ---------------------------------------------------------------------------
// Familie 13: Fehlalarme auf rausch-/wertlosen Puffern
// ---------------------------------------------------------------------------
// Ein Klassifikator, der Pulse erfindet, ist im Betrieb schlimmer als einer,
// der einen schwachen Puls verpasst: jede Meldung muss nachgearbeitet
// werden. Erwartet wird exakt 0 Pulse.
void familyFalseAlarms(Report& rep) {
    Family& f = rep.family("fehlalarm", 1.0,
                           "Rauschen/Stille/DC/NaN duerfen keine Pulse liefern");
    for (int seed = 1; seed <= 6; ++seed) {
        std::mt19937 rng(2000 + seed);
        const std::size_t n = 4096 + 2048 * static_cast<std::size_t>(seed);
        const std::vector<cd> buf = noiseBuffer(rng, n);
        const auto res = classify(buf);
        const std::string got = labelSet(res);
        char name[128];
        std::snprintf(name, sizeof(name), "rauschen seed=%d n=%zu", seed, n);
        f.add(name, "-", got, res.empty());
    }
    {
        const auto res = classify(std::vector<cd>(8192, cd(0.0, 0.0)));
        f.add("digitale Stille", "-", labelSet(res), res.empty());
    }
    {
        const auto res = classify(std::vector<cd>(8192, cd(1.0, 0.0)));
        f.add("DC-Konstante", "-", labelSet(res), res.empty());
    }
    {
        const double qnan = std::numeric_limits<double>::quiet_NaN();
        const double inf = std::numeric_limits<double>::infinity();
        auto a = classify(std::vector<cd>(4096, cd(qnan, qnan)));
        auto b = classify(std::vector<cd>(4096, cd(inf, inf)));
        f.add("alle NaN", "-", labelSet(a), a.empty());
        f.add("alle Inf", "-", labelSet(b), b.empty());
    }
    {
        // Rauschen mit NaN-Sprenkeln und ein Puls, der nur aus Rauschen
        // besteht (SNR -10 dB): kein Puls.
        std::mt19937 rng(4004);
        std::vector<cd> buf(8192);
        for (auto& v : buf) {
            const double nI = iqtest::normalSample(rng) / std::sqrt(2.0);
            const double nQ = iqtest::normalSample(rng) / std::sqrt(2.0);
            v = cd(nI, nQ);
        }
        const double qnan = std::numeric_limits<double>::quiet_NaN();
        for (std::size_t i = 0; i < buf.size(); i += 37)
            buf[i] = cd(qnan, qnan);
        const auto res = classify(buf);
        f.add("Rauschen mit NaN", "-", labelSet(res), res.empty());
    }
}

// ---------------------------------------------------------------------------
// Familie 14: Konfigurations-/Pfad-Aequivalenz
// ---------------------------------------------------------------------------
// Dieselben Eingaben muessen unabhaengig von Threadzahl, float/double,
// Upsampling und Kanalisierung dieselben Ergebnisse liefern (sonst sind
// Messungen und Tests nicht reproduzierbar).
void familyConfigEquivalence(Report& rep) {
    Family& f = rep.family("konfiguration", 1.0,
                           "threads/float/upsample/channelize aequivalent");
    std::mt19937 rng(5200);
    iqtest::Recorder rec;
    rec.silence(2000);
    rec.add(iqtest::genPsk(rng, 4, 400, 8), 0.12, 20.0);
    rec.silence(1500);
    rec.add(iqtest::genCw(rng, 2400), -0.20, 20.0);
    rec.silence(2000);
    const std::vector<cd>& buf = rec.buffer();

    iqclassify::ClassifierConfig cfg1;
    cfg1.threads = 1;
    iqclassify::ClassifierConfig cfg4;
    cfg4.threads = 4;
    const auto r1 = classify(buf, cfg1);
    const auto r4 = classify(buf, cfg4);
    bool same = r1.size() == r4.size();
    for (std::size_t i = 0; same && i < r1.size(); ++i) {
        same = r1[i].modulation == r4[i].modulation &&
               r1[i].startSampleFine == r4[i].startSampleFine &&
               r1[i].numSamplesFine == r4[i].numSamplesFine &&
               cycDist(r1[i].centerFreqRefined, r4[i].centerFreqRefined) <
                   1e-12;
    }
    f.add("threads 1 vs 4", labelSet(r1), labelSet(r4), same);

    // float-Pfad
    std::vector<std::complex<float>> fbuf(buf.size());
    for (std::size_t i = 0; i < buf.size(); ++i)
        fbuf[i] = std::complex<float>(static_cast<float>(buf[i].real()),
                                      static_cast<float>(buf[i].imag()));
    iqclassify::ModulationClassifier clf(cfg1);
    const auto rf = clf.classifyF(fbuf.data(), fbuf.size());
    f.add("float-Pfad", labelSet(r1), labelSet(rf), labelSet(r1) == labelSet(rf));

    // Legacy-Pfad (ohne Kanalisierung) auf einem sauberen Zwei-Puls-Puffer
    iqclassify::ClassifierConfig legacy;
    legacy.channelize = false;
    legacy.threads = 1;
    const auto rl = classify(buf, legacy);
    f.add("legacy-Pfad", labelSet(r1), labelSet(rl), labelSet(r1) == labelSet(rl));

    // Upsampling an/aus bei einem kurzen Puls: gleiche Detektion/Lage.
    // 64 Symbole (512 Samples): mit 28 Symbolen lag der Puls selbst an der
    // Detektionsgrenze - dann findet mal der eine, mal der andere Pfad nichts,
    // und der Fall prueft nicht mehr das Upsampling, sondern die Detection
    // (die deckt die Familie `kurzpuls` ab). Mit 64 Symbolen detektieren
    // beide Pfade in allen geprueften Rauschzuegen, die Lage stimmt bitgleich.
    std::mt19937 rng2(5300);
    const std::vector<cd> shortBuf =
        singlePulse(iqtest::genPsk(rng2, 4, 64, 8), 0.13, 20.0, 1200);
    iqclassify::ClassifierConfig upAuto;
    iqclassify::ClassifierConfig upOff;
    upOff.upsample = 1;
    const auto ra = classify(shortBuf, upAuto);
    const auto rb = classify(shortBuf, upOff);
    bool okUp = !ra.empty() && !rb.empty() &&
                cycDist(ra[0].centerFreqRefined, rb[0].centerFreqRefined) <=
                    0.005;
    f.add("upsample auto vs off", labelSet(ra), labelSet(rb), okUp);
}

// ---------------------------------------------------------------------------
// Familie 15: Puls am Pufferrand (Block-/Chunk-Verarbeitung)
// ---------------------------------------------------------------------------
// Wer einen IQ-Strom in Bloecken verarbeitet, hat Pulse, die am Blockanfang
// oder -ende abgeschnitten sind. Ein Puls, der ganz oder teilweise im
// Puffer liegt, muss erkannt und benannt werden; die fehlende Haelfte ist
// eine Eigenschaft des Blocks, nicht des Signals.
void familyBufferEdge(Report& rep) {
    Family& f = rep.family("pufferrand", 1.0,
                           "Puls ab Sample 0 / bis Pufferende / Referenz");
    for (int mode = 0; mode < 3; ++mode) {
        std::mt19937 rng(9100);
        const std::vector<cd> sig = iqtest::genPsk(rng, 4, 400, 8);
        iqtest::Recorder rec;
        if (mode == 0) {              // Puls beginnt bei Sample 0
            rec.add(sig, 0.10, 20.0, 0);
            rec.silence(4000);
        } else if (mode == 1) {       // Puls endet am Pufferende
            rec.silence(4000);
            rec.add(sig, 0.10, 20.0);
        } else {                      // Referenz: Puls in der Mitte
            rec.silence(1500);
            rec.add(sig, 0.10, 20.0);
            rec.silence(1500);
        }
        const auto res = classify(rec.buffer());
        const std::string got = labelSet(res);
        const char* name = mode == 0 ? "Puls ab Sample 0"
                                     : mode == 1 ? "Puls bis Pufferende"
                                                 : "Puls in der Mitte";
        f.add(name, "QPSK", got, got == "QPSK");
        rep.confound("QPSK", got);
    }
}

// ---------------------------------------------------------------------------
// Familie 16: Amplitudenschwankung (Fading) - dokumentierte Grenze
// ---------------------------------------------------------------------------
// Ein Puls mit schwankender Huellkurve (Fading) bleibt ein Puls: der
// Fade-Merge der Segmentierung haelt ihn zusammen (Hauptsuite,
// Abschnitt 13). Die *Klassifikation* ist aber empfindlich: eine langsame,
// tiefe Amplitudenmodulation erzeugt dieselbe Huellkurven-Statistik wie ein
// flaechiges Signal (CV ~0.5, PAPR ~8 dB), und die OFDM-Gruppe greift.
// Das ist eine physikalische Mehrdeutigkeit der Huellkurve, die nur ueber
// die Konstellation aufzuloesen waere. Der erreichte Stand wird
// festgehalten, damit eine Verbesserung sichtbar wird.
void familyFading(Report& rep) {
    Family& f = rep.family("fading", 0.55,
                           "Huellkurven-Fading depth 0.5/0.7/0.9 - Grenzfall");
    struct Entry {
        const char* name;
        const char* label;
    };
    const Entry entries[] = {{"QPSK", "QPSK"}, {"QAM16", "QAM16"}};
    for (const Entry& e : entries) {
        for (int env = 0; env < 3; ++env) {
            for (double depth : {0.5, 0.7, 0.9}) {
                std::mt19937 rng(9200 + env);
                std::vector<cd> sig =
                    std::string(e.name) == "QPSK"
                        ? iqtest::genPsk(rng, 4, 400, 8)
                        : iqtest::genQam(rng, 16, 1000, 8);
                sig = iqtest::applyEnv(sig, env, depth, rng);
                const std::vector<cd> buf = singlePulse(sig, -0.10, 20.0);
                const auto res = classify(buf);
                const std::string got = labelSet(res);
                char name[128];
                std::snprintf(name, sizeof(name), "%s env=%d depth=%.1f",
                              e.name, env, depth);
                f.add(name, e.label, got, got == e.label);
                rep.confound(e.label, got);
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Familie 17: Gleichspannungsanteil (DC-Offset)
// ---------------------------------------------------------------------------
// Ein DC-Offset ist im Basisband ein unmodulierter Traeger bei f = 0 und
// damit ein legitimer Puls. Geprueft wird beides: bis ~0.3 fache
// Signalamplitude wird der QPSK-Puls neben dem DC-Puls erkannt, ein
// dominanter DC-Anteil (>= 0.5) ueberdeckt den Puls (dokumentierte Grenze,
// dann 0 Pulse).
// ---------------------------------------------------------------------------
// Familie 18: Chirp mit gestoerter Momentanfrequenz (der Praxisfall)
// ---------------------------------------------------------------------------
// Ein realer Chirp kommt selten sauber: Phasen-Entpackungsspruenge,
// Frequenz-Einbrueche, Amplituden-Notches, Aussetzer und Oszillator-
// Phasenrauschen stoeren die Momentanfrequenz - und genau dort sassen die
// Fehler: die Gerade verbog sich (R2 brach ein), ein Aussetzer zerlegte den
// Puls in Fragmente (drei Pulse mit falschen Klassen), ein Frequenz-Einbruch
// erzeugte einen Phantom-Puls im Nachbarband (Chirp/Unknown) und ein breiter
// Sweep zerfiel bei Aussetzern in zwei frequenzbenachbarte Baender.
//
// Diese Familie misst den erreichten Stand ueber Stoerart, Bandbreite, SNR
// und Seeds. Sie ist bewusst als Quote formuliert und nicht als Einzelfall:
// die Grenze verlaueft nicht an einem harten Kriterium, sondern in der
// Kombination aus Bandbreite (PSD je Bin), SNR und Anteil zerstoerter
// Samples. Siehe docs/TESTSZENARIEN.md fuer die gemessenen Grenzen.
void familyChirpDisturbance(Report& rep) {
    Family& f = rep.family(
        "chirp-stoerung", 0.85,
        "Chirp mit Spruengen/Notches/Aussetzern/Einbruechen/Phasenrauschen");
    struct Kind {
        const char* name;
        int kind;  // 0 Spruenge, 1 Notches, 2 Loecher, 3 Einbrueche, 4 Rauschen
        int count;
        double param;
        int width;
    };
    const Kind kinds[] = {
        {"slips", 0, 4, 0.0, 0},     {"notch", 1, 3, 0.01, 120},
        {"hole", 2, 1, 0.0, 150},    {"dip", 3, 2, 0.35, 60},
        {"pnoise", 4, 0, 0.35, 0},
    };
    for (const Kind& k : kinds) {
        for (double bw : {0.10, 0.25}) {
            for (double snr : {20.0, 10.0, 6.0}) {
                for (int seed = 1; seed <= 3; ++seed) {
                    std::mt19937 rng(9100 + seed * 7 +
                                     static_cast<int>(bw * 100) +
                                     static_cast<int>(snr));
                    const std::vector<cd> base =
                        iqtest::genChirp(4000, bw, true);
                    std::vector<cd> sig;
                    switch (k.kind) {
                        case 0:
                            sig = iqtest::addPhaseSlips(rng, base, k.count);
                            break;
                        case 1:
                            sig = iqtest::applyNotches(
                                rng, base, k.count, k.param, k.width);
                            break;
                        case 2:
                            sig = iqtest::addHoles(rng, base, k.count, k.width);
                            break;
                        case 3:
                            sig = iqtest::addFreqDips(
                                rng, base, k.count, k.param, k.width);
                            break;
                        default:
                            sig = iqtest::addPhaseNoise(rng, base, k.param);
                            break;
                    }
                    const std::vector<cd> buf = singlePulse(sig, -0.10, snr);
                    const auto res = classify(buf);
                    const std::string got = labelSet(res);
                    const bool ok = res.size() == 1 && got == "Chirp";
                    char name[128];
                    std::snprintf(name, sizeof(name),
                                  "%s bw=%.2f %ddB s%d", k.name, bw,
                                  static_cast<int>(snr), seed);
                    f.add(name, "Chirp", got, ok);
                    rep.confound("Chirp", got);
                }
            }
        }
    }
    // Breite Sweeps (bw 0.40) mit Aussetzern: dokumentierte Grenze bei 10 dB.
    for (int seed = 1; seed <= 2; ++seed) {
        std::mt19937 rng(9200 + seed);
        const std::vector<cd> base = iqtest::genChirp(4000, 0.40, true);
        const std::vector<cd> hole =
            iqtest::addHoles(rng, base, 1, 150);
        const std::vector<cd> buf = singlePulse(hole, 0.10, 10.0);
        const auto res = classify(buf);
        const std::string got = labelSet(res);
        char name[128];
        std::snprintf(name, sizeof(name), "hole bw=0.40 10dB s%d", seed);
        f.add(name, "Chirp", got, res.size() == 1 && got == "Chirp");
        rep.confound("Chirp", got);
    }
}

// ---------------------------------------------------------------------------
// Familie 19: Abgrenzung - Stoerungen machen aus anderen Klassen keinen Chirp
// ---------------------------------------------------------------------------
// Die Haertung darf nicht dazu fuehren, dass jeder gestoerte Puls als Chirp
// durchgeht. Geprueft wird deshalb die Gegenrichtung: FSK2, QPSK, CW und OFDM
// mit denselben Stoerungen duerfen nie das Label Chirp tragen (welches Label
// sie stattdessen bekommen, ist hier nicht Gegenstand - nur die Abwesenheit
// von Chirp).
void familyChirpDistinction(Report& rep) {
    Family& f = rep.family("chirp-abgrenzung", 0.95,
                           "FSK2/QPSK/CW/OFDM gestoert -> nie Chirp");
    for (const char* type : {"FSK2", "QPSK", "CW", "OFDM"}) {
        for (double snr : {20.0, 10.0}) {
            for (int seed = 1; seed <= 3; ++seed) {
                std::mt19937 rng(9400 + seed * 13 +
                                 static_cast<int>(snr));
                const std::size_t len = 4000;
                const std::vector<cd> base = makeSignal(type, rng, len);
                std::vector<cd> sig =
                    iqtest::applyNotches(rng, base, 2, 0.01, 120);
                sig = iqtest::addFreqDips(rng, sig, 2, 0.25, 60);
                const std::vector<cd> buf = singlePulse(sig, 0.10, snr);
                const auto res = classify(buf);
                bool noChirp = true;
                for (const auto& p : res)
                    if (p.modulation == iqclassify::ModulationType::Chirp)
                        noChirp = false;
                char name[128];
                std::snprintf(name, sizeof(name), "%s %ddB s%d", type,
                              static_cast<int>(snr), seed);
                f.add(name, "ohne Chirp", labelSet(res), noChirp);
            }
        }
    }
}

void familyDcOffset(Report& rep) {
    Family& f = rep.family("dc-offset", 1.0,
                           "DC 0.1/0.3 (2 Pulse) und 0.5/1.0 (Null)");
    for (double dc : {0.1, 0.3, 0.5, 1.0}) {
        std::mt19937 rng(9300);
        iqtest::Recorder rec;
        rec.silence(2000);
        rec.add(iqtest::genPsk(rng, 4, 400, 8), -0.10, 20.0);
        rec.silence(2000);
        std::vector<cd> buf = rec.buffer();
        for (auto& v : buf) v += cd(dc, 0.0);
        const auto res = classify(buf);
        const std::string got = labelSet(res);
        char name[128];
        std::snprintf(name, sizeof(name), "dc=%.1f", dc);
        if (dc < 0.4) {
            f.add(name, "QPSK/Unmodulated", got,
                  got == expectSet({"QPSK", "Unmodulated"}));
        } else if (robustProfile) {
            // Die neue Nachsuche soll den realen QPSK-Puls trotz
            // stationaerem DC finden, aber nicht DC als zeitlichen Puls.
            // Bei ungenuegender Klassenevidenz ist Unknown korrekt.
            const bool recovered = res.size() == 1 &&
                cycDist(res[0].centerFreqRefined, 0.9) < 0.03 &&
                res[0].weakSignalDetection && res[0].ambiguous &&
                (res[0].modulation == iqclassify::ModulationType::QPSK ||
                 res[0].modulation == iqclassify::ModulationType::Unknown);
            f.add(name, "QPSK/Unknown nahe f=0.9", got, recovered);
        } else {
            f.add(name, "- (Puls ueberdeckt)", got, res.empty());
        }
    }
}

// ---------------------------------------------------------------------------
// Gemeinsame Helfer fuer die Stoerungs-Familien
// ---------------------------------------------------------------------------

// Eine Stoerung aus Hardware/Kanal: Art, Parameter a/b (Bedeutung je Art).
// Die Arten entsprechen den Generatoren in tests/SignalGenerator.hpp; die
// Parameter sind so gewaehlt, dass sie stark, aber physikalisch plausibel
// sind (siehe docs/TESTSZENARIEN.md, Abschnitt "Starke Stoerungen").
struct Disturbance {
    const char* name;
    int kind;   // 0 Clip, 1 Kompression, 2 Impulse, 3 Ton, 4 IQ, 5 Quant,
                // 6 Mehrweg, 7 Drift
    double a;
    double b;
};

std::vector<cd> applyDisturbance(const Disturbance& d,
                                 const std::vector<cd>& sig,
                                 std::mt19937& rng) {
    switch (d.kind) {
        case 0: return iqtest::clipPulse(sig, d.a);
        case 1: return iqtest::compressPulse(sig, d.a);
        case 2: return iqtest::addImpulses(rng, sig, static_cast<int>(d.a), d.b);
        case 3:
            return iqtest::addToneInterferer(sig, d.a, d.b, rng);
        case 4: return iqtest::applyIqImbalance(sig, d.a, d.b);
        case 5: return iqtest::quantizePulse(sig, static_cast<int>(d.a));
        case 6:
            return iqtest::addMultipath(sig, static_cast<int>(d.a), d.b);
        case 7: return iqtest::applyFreqDrift(sig, d.a);
        default: return sig;
    }
}

// Signalgenerator nach Klassenname (Laengen wie in den uebrigen Familien).
std::vector<cd> makeClassSignal(const std::string& type, std::mt19937& rng) {
    if (type == "BPSK") return iqtest::genPsk(rng, 2, 400, 8);
    if (type == "QPSK") return iqtest::genPsk(rng, 4, 400, 8);
    if (type == "QAM16") return iqtest::genQam(rng, 16, 400, 8);
    if (type == "QAM64") return iqtest::genQam(rng, 64, 400, 8);
    if (type == "QAM256") return iqtest::genQam(rng, 256, 400, 8);
    if (type == "FSK2") return iqtest::genFsk2(rng, 400, 8);
    if (type == "CW") return iqtest::genCw(rng, 3200);
    if (type == "OFDM") return iqtest::genOfdm(rng, 256, 64, 10, 0.3);
    if (type == "Chirp") return iqtest::genChirp(4000, 0.25);
    if (type == "Frank8") return iqtest::genFrank(rng, 8, 8);
    if (type == "P1") return iqtest::genPcode(rng, 1, 8, 8);
    if (type == "Barker") return iqtest::genBarker(rng, 13, 8, 3);
    return {};
}

// Erwartetes Label je Klassenname (CW -> Unmodulated, Code-Feinclasses).
std::string classLabel(const std::string& type) {
    if (type == "CW") return "Unmodulated";
    if (type == "Frank8") return "FrankCode";
    if (type == "P1") return "PCode";
    if (type == "Barker") return "BarkerCode";
    return type;
}

// Zeitlicher Support eines Ergebnisses (grobe Segment-/Crop-Lage).
void support(const iqclassify::PulseResult& p, double* a, double* b) {
    *a = static_cast<double>(p.startSample);
    *b = static_cast<double>(p.startSample + p.numSamples);
}

// Strukturvertrag einer Pulsliste stark gestoerter Szenen. Liefert "" wenn
// alles haelt, sonst eine kurze Begruendung.
//
// Bewusst NICHT geprueft wird "zeitlich ueberlappungsfrei": mehrere Emitter
// duerfen laut Anforderung (docs/REQUIREMENTS.md, Punkt 2) denselben
// Zeitausschnitt in *verschiedenen* Frequenzbaendern belegen (z. B. QPSK
// neben CW, Chirp neben CW). In gestoerten Szenen entstehen solche Paare
// sogar regelmaessig, etwa wenn ein starkes Clipping-Signal neben seinem
// Traeger Spektralprodukte hat. Ein Ueberlappungsverbot waere also keine
// Invariante des Verfahrens, sondern eine Annahme ueber den Testaufbau.
//
// Was dagegen immer halten muss:
//   1. Wertebereiche (fc, bw, confidence), alle Statistiken endlich,
//   2. Zeitfenster vollstaendig im Puffer,
//   3. Sortierung nach feiner Zeitlage,
//   4. kein Zwilling: zwei Ergebnisse mit (nahezu) identischer Zeitlage und
//      ueberlappender Frequenzlage duerfen sich nicht um mehr als 0.30 in
//      der Konfidenz unterscheiden - genau solche Paare entfernt die
//      Nachbearbeitung (ClassifierConfig::twinSuppress), weil sie denselben
//      (Zeit, Frequenz)-Bereich beanspruchen und physikalisch nur ein
//      Emitter sein koennen.
//   5. keine Detektion im reinen Stille-Anhang (kein Phantompuls).
std::string invariantViolation(const std::vector<iqclassify::PulseResult>& res,
                               std::size_t n, std::size_t silenceFrom) {
    for (std::size_t i = 0; i < res.size(); ++i) {
        const auto& p = res[i];
        if (!(p.centerFreqRefined >= 0.0 && p.centerFreqRefined < 1.0))
            return "centerFreqRefined";
        if (!(p.bandwidthNorm > 0.0f && p.bandwidthNorm <= 1.0f))
            return "bandwidthNorm";
        if (!(p.confidence >= 0.0f && p.confidence <= 1.0f))
            return "confidence";
        if (!std::isfinite(p.snrDb) || !std::isfinite(p.envelopeCv) ||
            !std::isfinite(p.paprWindowedDb) ||
            !std::isfinite(p.spectralFlatnessDb))
            return "nicht-finit";
        if (p.numSamplesFine == 0 || p.startSampleFine >= n ||
            p.startSampleFine + p.numSamplesFine > n)
            return "fine-Fenster";
        if (p.startSample >= n || p.startSample + p.numSamples > n)
            return "crop-Fenster";
        if (p.bandBins == 0) return "bandBins";
        if (i > 0 && res[i - 1].startSampleFine > p.startSampleFine)
            return "unsortiert";
        if (silenceFrom > 0 && p.startSampleFine >= silenceFrom)
            return "phantom-in-stille";
    }
    for (std::size_t i = 0; i < res.size(); ++i) {
        for (std::size_t j = i + 1; j < res.size(); ++j) {
            double ai = 0, bi = 0, aj = 0, bj = 0;
            support(res[i], &ai, &bi);
            support(res[j], &aj, &bj);
            const double lenI = bi - ai;
            const double lenJ = bj - aj;
            if (lenI <= 0.0 || lenJ <= 0.0) continue;
            const double ov =
                std::min(bi, bj) - std::max(ai, aj);
            const double lenMin = lenI < lenJ ? lenI : lenJ;
            if (!(ov >= 0.80 * lenMin)) continue;
            const double bwi = static_cast<double>(res[i].bandwidthNorm);
            const double bwj = static_cast<double>(res[j].bandwidthNorm);
            const double over = 0.5 * (bwi + bwj) -
                                cycDist(res[i].centerFreqRefined,
                                        res[j].centerFreqRefined);
            const double bwMin = bwi < bwj ? bwi : bwj;
            if (!(over >= 0.25 * bwMin)) continue;
            const double gap =
                std::abs(static_cast<double>(res[i].confidence) -
                         static_cast<double>(res[j].confidence));
            if (gap >= 0.30) return "zwilling";
        }
    }
    return "";
}

// ---------------------------------------------------------------------------
// Familie 20: stark gestoerte Pulse der Standardklassen
// ---------------------------------------------------------------------------
// Die Modulationserkennung ist gegenueber Stoerungen aus Hardware und Kanal
// zu pruefen, nicht nur gegenueber Rauschen. Acht Arten, je ueber die
// Standardklassen, SNR 20/15 dB und zwei Seeds:
//
//   Clip 2 (6 dB Crest)     ADC-Aussteuerung bis zur Saettigung
//   Kompression 1.5         Verstaerker im Arbeitspunkt
//   Impulse 4 x 18 dB       Zuendung/ESD (Impuls-Begrenzer greift)
//   Impulse 8 x 14 dB       dito, mehr Impulse
//   Ton -20 dB in-band      Nachbarkanal/Interferenz (schwach)
//   IQ 1 dB / 10 Grad       nicht ideale direkte Konversion
//   Quantisierung 4 Bit     ADC mit wenigen Bits
//   Mehrweg -18 dB / 8 Samp   schwacher Bodenreflex
//   Drift 2e-4 Hub          Oszillator-Drift ueber den Puls
//
// Ist-Stand 95 % (Schwachstelle: QAM64 unter -18 dB Mehrweg und unter
// Drift, dort kippt die Ordnung nach oben; siehe docs/TESTSZENARIEN.md).
void familyDisturbedClasses(Report& rep) {
    Family& f = rep.family("stoerung-klassen", 0.90,
                           "10 Standardklassen x 9 Stoerungen, SNR 20/15 dB");
    const Disturbance dists[] = {
        {"clip2", 0, 2.0, 0.0},
        {"compress1.5", 1, 1.5, 0.0},
        {"impulse4x8", 2, 4, 8.0},
        {"impulse8x5", 2, 8, 5.0},
        {"tone-20dB", 3, 0.06, -20.0},
        {"iq1dB10deg", 4, 1.0, 0.1745},
        {"quant4bit", 5, 4, 0.0},
        {"echo-18dB", 6, 8, -18.0},
        {"drift2e-4", 7, 0.0002, 0.0},
    };
    const char* types[] = {"BPSK", "QPSK", "QAM16", "QAM64", "QAM256",
                           "FSK2", "CW", "OFDM", "Chirp"};
    for (const char* t : types) {
        for (const Disturbance& d : dists) {
            for (double snr : {20.0, 15.0}) {
                for (int seed = 1; seed <= 2; ++seed) {
                    std::mt19937 rng(9100 + seed * 17);
                    const std::vector<cd> base = makeClassSignal(t, rng);
                    std::mt19937 dr(700 + seed * 5);
                    const std::vector<cd> sig =
                        applyDisturbance(d, base, dr);
                    const std::vector<cd> buf =
                        singlePulse(sig, -0.12 + 0.02 * seed, snr);
                    const auto res = classify(buf);
                    const std::string got = labelSet(res);
                    const std::string exp = classLabel(t);
                    const bool ok = res.size() == 1 && got == exp;
                    char name[128];
                    std::snprintf(name, sizeof(name), "%s %s %ddB s%d", t,
                                  d.name, static_cast<int>(snr), seed);
                    f.add(name, exp, got, ok);
                    rep.confound(exp, got);
                }
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Familie 21: stark gestoerte Radar-Codes (dokumentierte Grenze)
// ---------------------------------------------------------------------------
// Frank-/P-Codes leben von der Treppe der Momentanfrequenz, Barker-Codes von
// der exakten Phasenfolge. Beide Merkmale sind schmalbandig: ein einzelner
// zerstoerter Chip kippt die Erkennung. Ohne Stoerung liegt die Quote bei
// 70 % (Familie 1b) bzw. 50 % (Barker); mit Stoerung faellt sie weiter.
// Die Familie haelt den erreichten Stand fest, damit eine Verbesserung
// sichtbar wird und eine Verschlechterung auffaellt.
void familyDisturbedCodes(Report& rep) {
    // Mindestquote 48 %: gemessen 52,8 % ueber sechs Rauschrealisierungen
    // (288 Faelle gepoolt). 55 % war der Mittelwert eines einzelnen
    // Zufallsstroms und damit nicht reproduzierbar.
    Family& f = rep.family("stoerung-codes", 0.48,
                           "Frank8/P1/Barker x 4 Stoerungen (Grenzfall)");
    const Disturbance dists[] = {
        {"clip2", 0, 2.0, 0.0},
        {"quant4bit", 5, 4, 0.0},
        {"impulse4x8", 2, 4, 8.0},
        {"drift2e-4", 7, 0.0002, 0.0},
    };
    const char* types[] = {"Frank8", "P1", "Barker"};
    for (const char* t : types) {
        for (const Disturbance& d : dists) {
            for (double snr : {20.0, 15.0}) {
                for (int seed = 1; seed <= 2; ++seed) {
                    std::mt19937 rng(9200 + seed * 19);
                    const std::vector<cd> base = makeClassSignal(t, rng);
                    std::mt19937 dr(750 + seed * 3);
                    const std::vector<cd> sig =
                        applyDisturbance(d, base, dr);
                    const std::vector<cd> buf = singlePulse(sig, 0.15, snr);
                    const auto res = classify(buf);
                    const std::string got = labelSet(res);
                    const std::string exp = classLabel(t);
                    const bool ok = res.size() == 1 && got == exp;
                    char name[128];
                    std::snprintf(name, sizeof(name), "%s %s %ddB s%d", t,
                                  d.name, static_cast<int>(snr), seed);
                    f.add(name, exp, got, ok);
                    rep.confound(exp, got);
                }
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Familie 22: Invarianten, Determinismus und Pfadaequivalenz unter Stoerung
// ---------------------------------------------------------------------------
// Der eigentliche Haertungstest: Szene mit mehreren gestoerten Pulsen in
// einem grossen Puffer (damit die Parallelverarbeitung greift), dann
//   - Strukturvertrag (sortiert, ueberlappungsfrei, Wertebereiche, im Puffer),
//   - Determinismus (threads=1 vs. threads=4 identisch),
//   - double-Pfad vs. float-Pfad identisch (classifyF konvertiert exakt),
//   - kanalisierter Pfad vs. Legacy-Pfad (gleiche Pulsmenge und Labels).
// Ein einziger Verstoss ist ein Fehler (Quote 1.0). Die Szenen werden aus
// festen Seeds erzeugt und kombinieren zwei bis vier Stoerungen zufaellig -
// das ist der Soak-Test fuer unerwartete Wechselwirkungen.
void familyDisturbedInvariants(Report& rep) {
    Family& f = rep.family("stoerung-invarianten", 1.0,
                           "Fuzz: Invarianten, Determinismus, Pfadaequivalenz");
    const Disturbance pool[] = {
        {"clip2", 0, 2.0, 0.0},   {"clip1", 0, 1.0, 0.0},
        {"compress2", 1, 2.0, 0.0}, {"impulse4x10", 2, 4, 10.0},
        {"impulse8x6", 2, 8, 6.0}, {"tone-6dB", 3, 0.04, -6.0},
        {"tone0dB", 3, 0.02, 0.0}, {"iq2dB20deg", 4, 2.0, 0.349},
        {"quant2bit", 5, 2, 0.0}, {"quant3bit", 5, 3, 0.0},
        {"echo-6dB", 6, 8, -6.0}, {"drift0.004", 7, 0.004, 0.0},
    };
    const std::size_t nPool = sizeof(pool) / sizeof(pool[0]);
    const char* types[] = {"BPSK", "QPSK", "QAM16", "QAM64", "QAM256",
                           "FSK2", "CW", "OFDM", "Chirp", "Frank8", "P1",
                           "Barker"};
    const std::size_t nTypes = sizeof(types) / sizeof(types[0]);
    for (int scene = 0; scene < 24; ++scene) {
        std::mt19937 rng(9500 + scene * 13);
        iqtest::Recorder rec;
        rec.silence(1500);
        for (int k = 0; k < 3; ++k) {
            const char* t = types[(scene * 5 + k * 7) % nTypes];
            std::mt19937 gen(9600 + scene * 31 + k * 3);
            std::vector<cd> sig = makeClassSignal(t, gen);
            // zwei bis vier zufaellige Stoerungen
            const int nDist = 2 + (scene + k) % 3;
            for (int d = 0; d < nDist; ++d) {
                const Disturbance& dd = pool[(scene * 3 + k * 5 + d * 7) % nPool];
                sig = applyDisturbance(dd, sig, rng);
            }
            rec.add(sig, -0.24 + 0.12 * k, 18.0);
            rec.silence(2500 + 400 * k);
        }
        // Reiner Stille-Anhang: ab hier darf kein Puls mehr entstehen.
        const std::size_t silenceFrom = rec.buffer().size() + 2000;
        rec.silence(60000);  // Puffer > 32k: Parallelverarbeitung greift
        const std::vector<cd>& buf = rec.buffer();
        const std::size_t n = buf.size();
        iqclassify::ClassifierConfig base;
        iqclassify::ModulationClassifier clf(base);
        const auto ref = clf.classify(buf.data(), n);
        const std::string bad = invariantViolation(ref, n, silenceFrom);
        char name[128];
        std::snprintf(name, sizeof(name), "szene %d n=%zu", scene, n);
        if (!bad.empty()) {
            f.add(name, "Invarianten", bad, false);
            continue;
        }
        // Determinismus: threads 1 vs 4.
        iqclassify::ClassifierConfig c1 = base;
        c1.threads = 1;
        iqclassify::ClassifierConfig c4 = base;
        c4.threads = 4;
        iqclassify::ModulationClassifier clf1(c1);
        iqclassify::ModulationClassifier clf4(c4);
        const auto r1 = clf1.classify(buf.data(), n);
        const auto r4 = clf4.classify(buf.data(), n);
        bool det = r1.size() == ref.size() && r4.size() == ref.size();
        for (std::size_t i = 0; det && i < ref.size(); ++i) {
            det = r1[i].modulation == ref[i].modulation &&
                  r1[i].startSampleFine == ref[i].startSampleFine &&
                  r1[i].numSamplesFine == ref[i].numSamplesFine &&
                  r4[i].modulation == ref[i].modulation &&
                  r4[i].startSampleFine == ref[i].startSampleFine &&
                  r4[i].numSamplesFine == ref[i].numSamplesFine;
        }
        if (!det) {
            f.add(name, "deterministisch", "threads abweichend", false);
            continue;
        }
        // float-Pfad: classifyF konvertiert exakt nach double.
        std::vector<std::complex<float>> fbuf(n);
        for (std::size_t i = 0; i < n; ++i)
            fbuf[i] = std::complex<float>(
                static_cast<float>(buf[i].real()),
                static_cast<float>(buf[i].imag()));
        iqclassify::ModulationClassifier clfF(base);
        const auto rf = clfF.classifyF(fbuf.data(), n);
        bool sameF = rf.size() == ref.size();
        for (std::size_t i = 0; sameF && i < ref.size(); ++i)
            sameF = rf[i].modulation == ref[i].modulation &&
                    rf[i].startSampleFine == ref[i].startSampleFine;
        if (!sameF) {
            f.add(name, "float==double", labelSet(rf), false);
            continue;
        }
        // Legacy-Pfad: gleiche Pulsmenge und Labels.
        iqclassify::ClassifierConfig cl = base;
        cl.channelize = false;
        iqclassify::ModulationClassifier clfL(cl);
        const auto rl = clfL.classify(buf.data(), n);
        const std::string gotL = labelSet(rl);
        const std::string gotRef = labelSet(ref);
        f.add(name, gotRef, gotL, gotL == gotRef);
    }
}


// ---------------------------------------------------------------------------
// Familie 23: Empfaenger-Korrekturen (Drift, Echo, IQ-Bildkorrektur)
// ---------------------------------------------------------------------------
// Zwei Dinge werden hier geprueft, und zwar getrennt, weil sie verschiedene
// Fehler waeren:
//
//  (a) *Wirkung*: bei der jeweiligen Stoerung muss die Korrektur greifen und
//      das richtige Label herauskommen. Das ist die Messung, die den Nutzen
//      belegt.
//  (b) *Ruhe*: auf einem sauberen Puls darf keine Korrektur gesetzt sein und
//      der Rohscore muss gleich dem Score sein. Ein Flag, das "klebt", macht
//      die Angabe wertlos - und eine unnoetig angewandte Korrektur
//      beschaedigt das Signal (genau das passierte vor der Einfuehrung der
//      beiden Echotore: barker-7 kippte auf QPSK).
//
// Die Faelle decken die drei Stufen ab: Traegerdrift-Autofokus (lineare
// Frequenzrampe), IQ-Bildkorrektur (widely-lineare Verzerrung) und
// Echo-Entzerrung (nur mit ausdruecklich eingeschaltetem Opt-in).
void familyReceiverCorrections(Report& rep) {
    // Mindestquote 90 %: gemessen 91.7 % (22/24). Die zwei Fehlschlaege
    // sind bekannte, dokumentierte Grenzen (docs/MODULATIONEN.md):
    // "drift-QAM64" kippt unter Hub 0.002 auf QAM256 (der Autofokus wirkt
    // bei amplitudenmodulierten Signalen nur teilweise), und ein Echo-Seed
    // auf P1 (s3) bleibt bei zwei Pulsen. Beides sind Grenzfaelle, keine
    // Regression - deshalb liegt die Quote knapp unter dem Ist-Wert.
    // Mindestquote 85 %: gemessen 88,0 % (169 von 192 Faellen ueber acht
    // Rauschzuege). Die 90 % lagen auf dem Mittelwert eines einzelnen Zugs;
    // die verbleibenden Fehlschlaege sind dokumentiert (iqimbal-QAM256 ->
    // OFDM, echo-P1-s2/s3: Echo nicht korrigiert).
    Family& f = rep.family("empfaenger-korrektur", 0.85,
                           "Drift/IQ/Echo: Wirkung und Ruhe der Flags");
    const char* types[] = {"BPSK", "QPSK", "QAM16", "QAM64", "QAM256", "FSK2"};
    const std::size_t nTypes = sizeof(types) / sizeof(types[0]);
    for (std::size_t ti = 0; ti < nTypes; ++ti) {
        const std::string cls(types[ti]);
        // (a1) Traegerdrift: Hub 0.002 ueber den Puls (Oszillator-Einschwingen
        //      bzw. Doppler-Rate). Erwartet: richtiges Label.
        {
            std::mt19937 gen(9700 + static_cast<unsigned>(ti) * 7);
            std::vector<cd> sig = makeClassSignal(cls, gen);
            sig = iqtest::applyFreqDrift(sig, 0.002);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(sig, 0.05, 20.0);
            rec.silence(2000);
            iqclassify::ClassifierConfig cfg;
            iqclassify::ModulationClassifier clf(cfg);
            const auto res =
                clf.classify(rec.buffer().data(), rec.buffer().size());
            const std::string got = labelSet(res);
            f.add("drift-" + cls, classLabel(cls), got, got == classLabel(cls));
        }
        // (a2) IQ-Imbalance (2 dB, 20 Grad): widely-lineare Verzerrung.
        {
            std::mt19937 gen(9800 + static_cast<unsigned>(ti) * 11);
            std::vector<cd> sig = makeClassSignal(cls, gen);
            sig = iqtest::applyIqImbalance(sig, 2.0, 0.349);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(sig, 0.05, 20.0);
            rec.silence(2000);
            iqclassify::ClassifierConfig cfg;
            iqclassify::ModulationClassifier clf(cfg);
            const auto res =
                clf.classify(rec.buffer().data(), rec.buffer().size());
            const std::string got = labelSet(res);
            f.add("iqimbal-" + cls, classLabel(cls), got, got == classLabel(cls));
        }
        // (b) Ruhe: sauberer Puls, keine Korrektur, Rohscore == Score.
        {
            std::mt19937 gen(9900 + static_cast<unsigned>(ti) * 13);
            std::vector<cd> sig = makeClassSignal(cls, gen);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(sig, 0.05, 20.0);
            rec.silence(2000);
            iqclassify::ClassifierConfig cfg;
            iqclassify::ModulationClassifier clf(cfg);
            const auto res =
                clf.classify(rec.buffer().data(), rec.buffer().size());
            bool ok = res.size() == 1;
            if (ok) {
                const auto& r = res[0];
                ok = !r.correctionDrift && !r.correctionEcho &&
                     !r.correctionImageReject && r.confidenceRaw == r.confidence;
            }
            f.add("ruhe-" + cls, "keine Korrektur",
                  ok ? "keine Korrektur" : "Korrektur gesetzt", ok);
        }
    }
    // Echo (Opt-in): P1/P2-Codes haben eine von Haus aus niedrige eigene
    // Autokorrelation, ein Echo ausserhalb der Kohaerenzlaenge ist dort
    // nachweisbar und wird entzerrt.
    for (int p = 1; p <= 2; ++p) {
        for (int seed = 1; seed <= 3; ++seed) {
            std::mt19937 gen(9950 + seed * 17 + p * 3);
            std::vector<cd> sig = iqtest::genPcode(gen, p, 8, 8);
            sig = iqtest::addMultipath(sig, 20, -6.0);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(sig, 0.05, 20.0);
            rec.silence(2000);
            iqclassify::ClassifierConfig cfg;
            cfg.echoEqualize = true;   // Opt-in (siehe docs/METHODOLOGY.md)
            iqclassify::ModulationClassifier clf(cfg);
            const auto res =
                clf.classify(rec.buffer().data(), rec.buffer().size());
            std::string got = labelSet(res);
            char nm[64];
            std::snprintf(nm, sizeof(nm), "echo-P%d-s%d", p, seed);
            const bool ok = res.size() == 1 &&
                            res[0].modulation ==
                                iqclassify::ModulationType::PCode;
            if (!ok) got += " (Echo nicht korrigiert)";
            f.add(nm, "PCode", got, ok);
        }
    }
}

// ---------------------------------------------------------------------------
// Familie 24: Burst-Fusion (Mehrpuls-Auswertung)
// ---------------------------------------------------------------------------
// Geprueft wird der Zweck der Fusion und ihre Grenze:
//  * Ausreisser: ein gestoerter Puls in einer sonst sauberen Gruppe wird von
//    der Mehrheit ueberstimmt (Fusionsergebnis = Gruppenklasse) und als
//    ambiguous markiert. Das ist der Fall, fuer den die Fusion gebaut ist.
//  * Einigkeit: eine saubere Gruppe liefert Fusionskonfidenz 1.0.
//  * Trennung: zwei Emitter in verschiedenen Baendern bleiben zwei Gruppen -
//    die Fusion darf Frequenzdiversitaet nicht in falsche Einstimmigkeit
//    umdeuten.
//  * Grenze (dokumentiert): eine *systematische* Verwechslung, die alle Pulse
//    der Gruppe betrifft, wird von der Fusion nicht behoben. Der Fall ist in
//    der Familie enthalten und zaehlt als "Fusion bestaetigt den Irrtum" -
//    er ist der Beleg dafuer, dass die Fusion die Einzelentscheidung nicht
//    ersetzt.
void familyBurstFusion(Report& rep) {
    // Mindestquote 90 %: die Fusion ist ein reines Zusatzmerkmal (sie aendert
    // die Einzelentscheidung nicht), die Faelle sind deshalb deterministisch
    // richtig. Die Quote laesst Luft fuer Seed-Streuung bei kuenftigen
    // Aenderungen an Stufe 2.
    Family& f = rep.family("burst-fusion", 0.90,
                           "Mehrpuls: Ausreisser ueberstimmen, Emitter trennen");
    // (a) Ausreisser-Korrektur ueber QAM-Ordnungen und Stoerarten.
    struct D {
        const char* name;
        int kind;
        double a;
    } dists[] = {{"clip0", 0, 1.0}, {"compress2", 1, 2.0},
                 {"drift", 2, 0.004}, {"quant2", 3, 2}};
    const char* qams[] = {"QAM16", "QAM64", "QAM256"};
    for (const char* q : qams) {
        for (const D& dd : dists) {
            std::mt19937 g1(12000 + dd.kind * 31);
            std::mt19937 g2(13000 + dd.kind * 37);
            std::mt19937 g3(14000 + dd.kind * 41);
            std::vector<cd> a = makeClassSignal(q, g1);
            std::vector<cd> b = makeClassSignal(q, g2);
            std::vector<cd> c = makeClassSignal(q, g3);
            if (dd.kind == 0) b = iqtest::clipPulse(b, dd.a);
            else if (dd.kind == 1) b = iqtest::compressPulse(b, dd.a);
            else if (dd.kind == 2) b = iqtest::applyFreqDrift(b, dd.a);
            else b = iqtest::quantizePulse(b, static_cast<int>(dd.a));
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(a, 0.05, 20.0);
            rec.silence(2000);
            rec.add(b, 0.05, 20.0);
            rec.silence(2000);
            rec.add(c, 0.05, 20.0);
            rec.silence(2000);
            iqclassify::ClassifierConfig cfg;
            iqclassify::ModulationClassifier clf(cfg);
            const auto res =
                clf.classify(rec.buffer().data(), rec.buffer().size());
            const std::string exp = classLabel(q);
            std::string got;
            bool ok = res.size() == 3;
            if (ok) {
                got = iqclassify::toString(res[1].burstModulation);
                // Widerspricht der gestoerte Puls der Gruppenmehrheit, muss
                // er als ambiguous markiert sein. Stimmt er mit ihr ueberein,
                // sagt `ambiguous` nichts ueber die Fusion aus - der Wert kann
                // allein aus dem niedrigen Score kommen (z. B. QAM256 im
                // Dichte-Fallback mit 0.35 < ambiguousMinConf) und wird hier
                // deshalb nicht geprueft.
                const bool ownWrong =
                    iqclassify::toString(res[1].modulation) != exp;
                ok = res[1].burstCount == 3 && got == exp &&
                     res[0].burstIndex == res[2].burstIndex &&
                     (!ownWrong || res[1].ambiguous);
            }
            char nm[96];
            std::snprintf(nm, sizeof(nm), "%s-%s", q, dd.name);
            if (!ok && got.empty()) got = labelSet(res);
            f.add(nm, exp, got, ok);
        }
    }
    // (b) Einstimmigkeit: Fusionskonfidenz 1.0 und kein Puls ambig.
    for (const char* q : {"QPSK", "QAM16", "QAM64"}) {
        std::mt19937 g1(15000), g2(15001), g3(15002);
        iqtest::Recorder rec;
        rec.silence(2000);
        rec.add(makeClassSignal(q, g1), 0.05, 20.0);
        rec.silence(2000);
        rec.add(makeClassSignal(q, g2), 0.05, 20.0);
        rec.silence(2000);
        rec.add(makeClassSignal(q, g3), 0.05, 20.0);
        rec.silence(2000);
        iqclassify::ClassifierConfig cfg;
        iqclassify::ModulationClassifier clf(cfg);
        const auto res =
            clf.classify(rec.buffer().data(), rec.buffer().size());
        bool ok = res.size() == 3;
        if (ok) {
            for (const auto& r : res)
                ok = ok && r.burstCount == 3 && r.burstConfidence > 0.99f &&
                     r.burstModulation == r.modulation && !r.ambiguous;
        }
        std::string got = ok ? "einstimmig" : labelSet(res);
        f.add(std::string("einig-") + q, "einstimmig", got, ok);
    }
    // (c) Trennung zweier Emitter (verschiedene Baender).
    for (int seed = 1; seed <= 4; ++seed) {
        std::mt19937 g1(16000 + seed);
        std::mt19937 g2(17000 + seed);
        iqtest::Recorder rec;
        rec.silence(2000);
        rec.add(iqtest::genPsk(g1, 4, 300, 8), -0.12, 20.0);
        rec.silence(2000);
        rec.add(iqtest::genPsk(g2, 4, 300, 8), 0.22, 20.0);
        rec.silence(2000);
        iqclassify::ClassifierConfig cfg;
        iqclassify::ModulationClassifier clf(cfg);
        const auto res =
            clf.classify(rec.buffer().data(), rec.buffer().size());
        bool ok = res.size() == 2;
        if (ok)
            ok = res[0].burstCount == 1 && res[1].burstCount == 1 &&
                 res[0].burstIndex != res[1].burstIndex;
        char nm[64];
        std::snprintf(nm, sizeof(nm), "getrennt-s%d", seed);
        f.add(nm, "2 Gruppen", ok ? "2 Gruppen" : "verschmolzen", ok);
    }
    // (d) Dokumentierte Grenze: systematische Verwechslung. Ein Chirp mit
    //     starkem Clipping sieht bei *jedem* Puls wie ein Clipping-Chirp aus;
    //     die Fusion bestaetigt dann die (hier: richtige) Mehrheit und der
    //     Test prueft, dass die Fusionskonfidenz nicht kleiner wird als die
    //     Einzelkonfidenz - d. h. dass die Fusion nicht *schaedigt*.
    {
        iqtest::Recorder rec;
        rec.silence(2000);
        for (int k = 0; k < 3; ++k) {
            std::mt19937 g1(18000 + k);
            rec.add(iqtest::clipPulse(iqtest::genChirp(3000, 0.25), 1.0), 0.05,
                    20.0);
            rec.silence(2000);
        }
        iqclassify::ClassifierConfig cfg;
        iqclassify::ModulationClassifier clf(cfg);
        const auto res =
            clf.classify(rec.buffer().data(), rec.buffer().size());
        bool ok = res.size() == 3;
        if (ok) {
            for (const auto& r : res)
                ok = ok && r.burstCount == 3 &&
                     r.burstConfidence + 1e-6f >= r.confidence;
        }
        f.add("grenze-systematisch", "Fusion schadet nicht",
              ok ? "Fusion schadet nicht" : labelSet(res), ok);
    }
}

}  // namespace

int main(int argc, char** argv) {
    // Rauschrealisierung (siehe SignalGenerator.hpp): 0 = Referenzstrom.
    const unsigned real = iqtest::applyRealizationFromArgs(argc, argv);
    std::printf("Rauschrealisierung: %u\n", real);
    for (int i = 1; i < argc; ++i)
        if (std::string(argv[i]) == "--robust-profile") robustProfile = true;
    Report rep;
    familySinglePulse(rep);        // 1  Anker: 9 Standardklassen
    familyRadarCodes(rep);         // 1b Frank/P/Barker ueber Seeds+SNR
    familyPulseLength(rep);        // 2  Laengenabhaengigkeit der Merkmale
    familyShortPulse(rep);         // 3  kurze Pulse (250..450 Samples)
    familyTrain(rep);              // 4  Pulsketten (Radar-Burst)
    familyPulseGap(rep);           // 5  zwei Pulse, Zwischenraum
    familyPulseGapShort(rep);      // 5b dito mit kurzem Puls (Grenzfall)
    familyCrowding(rep);           // 6  zeitgleiche Pulse, Frequenzdichte
    familyLevels(rep);             // 7  Pegelunterschiede
    familySps(rep);                // 8  Oversampling/Rolloff (kalibriert)
    familyRolloffLimit(rep);       // 8b Rolloff ausserhalb (Grenzfall)
    familyLocalization(rep);       // 9  Zeit- und Frequenzlage
    familySpectralEdges(rep);      // 10 DC/Nyquist, zyklisches Band
    familyLowSnr(rep);             // 11 2..4 dB inkl. Strukturvertrag
    familyInvariants(rep);         // 12 Struktur-Invarianten
    familyFalseAlarms(rep);        // 13 keine Pulse auf Rauschen/Stille
    familyConfigEquivalence(rep);  // 14 Pfad-/Konfigurationsaequivalenz
    familyBufferEdge(rep);         // 15 Puls am Pufferrand
    familyFading(rep);             // 16 Fading (Huellkurve) - Grenzfall
    familyDcOffset(rep);           // 17 DC-Offset
    familyChirpDisturbance(rep);   // 18 Chirp mit gestoerter f_inst
    familyChirpDistinction(rep);   // 19 Abgrenzung: nie Chirp
    familyDisturbedClasses(rep);   // 20 stark gestoerte Standardklassen
    familyDisturbedCodes(rep);     // 21 gestoerte Radar-Codes (Grenzfall)
    familyDisturbedInvariants(rep);  // 22 Fuzz: Invarianten/Determinismus/Pfade
    familyReceiverCorrections(rep);  // 23 Drift/IQ/Echo: Wirkung und Ruhe
    familyBurstFusion(rep);          // 24 Mehrpuls: Ausreisser, Trennung

    const bool ok = rep.print();

    std::size_t total = 0;
    std::size_t passed = 0;
    for (const Family& f : rep.families) {
        total += f.cases.size();
        passed += f.passed();
    }
    std::printf("\nQualitaetsmatrix: %zu/%zu Faelle, %zu Familien\n", passed,
                total, rep.families.size());
    std::printf("%s\n", ok ? "QUALITY MATRIX PASSED"
                           : "QUALITY MATRIX FAILED (Mindestquote verfehlt)");
    return ok ? 0 : 1;
}
