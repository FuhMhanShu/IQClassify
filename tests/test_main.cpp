// IQClassify - Testsuite.
//
// Szenarien (jeweils gegen die Python-Referenzmatrix mit mehreren Seeds
// abgesichert; siehe docs/METHODOLOGY.md):
//   1. Basiskalibrierung: 9 Modulationen, SNR 20 dB, sps 8
//   2. SNR 15 dB: alle 9 Typen
//   3. SNR 10 dB: 8 Typen (ohne FSK2: ab ~12 dB erst zuverlaessig),
//      QAM256 als QAM64-Fallback dokumentiert
//   4. Sequenzen: drei Pulse hintereinander; 2x BPSK mit vertauschten fc
//   5. Gleichzeitige Pulse in getrennten Frequenzbaendern (5 Kombinationen)
//   6. Oversampling: BPSK/QPSK/QAM16 bei sps 4, 16, 32; FSK2 bei sps 4
//   7. Frequenzlagen: fc 0.0 bis 0.45 und -0.30
//   8. Chirp up/down, Bandbreiten 0.10/0.25/0.40, SNR 20/10 dB
//   9. Pulslaengen: QPSK 150/1000 Symbole, CW 500/8000 Samples
//  10. Seed-Streuung: QPSK @10 dB und QAM16 @20 dB, je 3 Seeds
//  11. Haertung: Nullzeiger, leere/miniature Eingaben, reines Rauschen,
//      Nullen-, DC-, NaN- und Inf-Eingaben, Dropouts,.float-Pfad,
//      kurzer CW-Puls
//  12. Lokalisierung: samplegenaue Zeitlage + Sub-Bin-Frequenz der
//      detektierten Pulse (QPSK/CW/Chirp/FSK2/OFDM, 2-Puls-Szene) und
//      extractPulse/extractPulseF (Wiederfinden im IQ-Puffer)
//  13. Amplitudenschwankende Pulse: Fade-Merge (ein Puls bleibt ein Puls),
//      korrekte Klassifikation und Lokalisierung trotz schwankender Amplitude
//  14. Low-SNR bis 2 dB: lange Pulse werden erkannt, lokalisiert und
//      klassifiziert (Default-Gate minSnrDb=2, Low-SNR-Bruecke im Banddetektor)
//  15. Analyse-API: PSK-Synchronisation (phasenrichtiger Pulsanfang ohne
//      Clocksync-Einschwingen), Chirp-Parameter, Symbol-Schnittstelle PSK/FSK
//  16. Spektrale Kanalisierung (erster Pipelineschritt): adaptive Kanaele um
//      die Energiebereiche, Extract/Mix/Resample je Kanal, Aequivalenz zum
//      Legacy-Pfad, Resampling in classify, breiter Chirp bleibt ein Puls
//  17. Skalierung/Performance: 2 Mio Samples in einem Durchlauf klassifizieren
//      (Laufzeit wird ausgegeben, nur gegen Pathologien abgesichert)
//  18. Haertung II: Extremamplituden (1e150/1e-300), Nyquist-Muster, Puls am
//      Pufferanfang/-ende, 60 dB SNR, Mini-Puffer (n=1..70), Puffer vollstaendig
//      vom Puls ausgefuellt (dokumentierte Segmenter-Grenze: 0 Pulse)
//  19. Parallelverarbeitung: threads=1 vs. threads=4 liefern identische
//      Ergebnisse (kanalisierte Pipeline + Channelizer)
//  20. Sehr kurze Pulse (~180 Samples, 13 BPSK-Bit bei sps=8): Detektion und
//      Lokalisierung via automatischem Slice-Upsampling (cfg.upsample) +
//      shortPulseProfile; Rauschboden bei wenigen Bloecken per Perzentil;
//      CW/FSK2/QPSK ebenso; Default-Profil erwartet laengere Pulse (0 Pulse)
//  21. Frank-Codes (polyphase Radar-Codes, Ordnung M, Laenge M^2): Detektion
//      als FrankCode via Treppenstruktur der Momentanfrequenz (Stufen gleich-
//      abstaendig, lange Runs, R^2 der Stufen-Mitten), M=8/16 bei 20/15 dB,
//      Mehrpuls-Szene Frank+CW, Analyse-API analyzeFrank (Ordnung, Chip-Rate,
//      Code-Phasen); Chirp/FSK2/QPSK duerfen nicht als FrankCode durchgehen
//  22. P-Codes P1..P4 (anknuepfend an Frank): P1/P2 -> PCode (f_inst-Treppe +
//      Matched-Filter der Phasen-Gesetze, Subtyp/Ordnung via analyzePcode),
//      P3/P4 -> Chirp (P3 gefaltet als Saegezahn); Negativtest FSK2
//  23. Barker-Codes (BPSK mit Barker-Folge 7/11/13, wiederholt) ->
//      BarkerCode via barkerMatchSlice + analyzeBarker; Negativtest BPSK
//  24. Chirp bei stark verrauschter f_inst (niedriges SNR): Chirp-Fit auf
//      geglaetteter f_inst (finstSm) + absoluter Hub (chirpSweepAbs);
//      Chirps bei 0 dB (bw 0.10-0.40, up/dn, 3 Seeds), bw 0.40 bei -2 dB;
//      Negativ: FSK2/Rauschen bei 0 dB nie Chirp
//  25. Chirp mit gestoerter Momentanfrequenz (der Praxisfall): Phasen-
//      Entpackungsspruenge, Frequenz-Einbrueche, Amplituden-Notches,
//      Aussetzer und Oszillator-Phasenrauschen - einzeln und kombiniert,
//      ueber Bandbreiten und SNR. Geprueft wird: genau EIN Puls, Label Chirp,
//      robuste Fitqualitaet (R2/Inlieranteil), Zeitlage und Mittenfrequenz.
//      Dazu die Negativfaelle: FSK2 mit Einbruechen bleibt FSK2, ein echter
//      zweiter Puls neben einem gestoerten Chirp verschwindet nicht, und der
//      robuste Geradenfit (robustLineFit) selbst wird gegen Ausreisser,
//      Zwei-Ton-Verlauf und Ausreisseranteile geprueft.
//  26. Staerker gestoerte Pulse (Haertung): Begrenzer (despike) gegen
//      Impulsstoerungen, Zwillinge (zeitgleiche Doppeldetektion), Clipping/
//      Kompression/Quantisierung/IQ-Imbalance/Mehrweg/Traegerdrift.
//  27. Empfaenger-Korrekturen und Entscheidungsmetriken:
//      * correctionDrift / correctionEcho / correctionImageReject werden nur
//        gesetzt, wenn die jeweilige Stufe das Signal tatsaechlich ersetzt
//        hat (sauberer Puls: alle false);
//      * confidenceRaw ist der Score vor den Korrekturen - bei sauberen
//        Pulsgleich und bei korrigierten kleiner als confidence;
//      * ambiguous trennt schwach belegte Entscheidungen (Unknown);
//      * Burst-Fusion: Gruppierung nach Mittenfrequenz/Bandbreite,
//        Stimmgewichtung, Ausreisser-Korrektur (ein gestoerter Puls in einer
//        sonst sauberen Gruppe wird von der Mehrheit ueberstimmt und als
//        ambiguous markiert), getrennte Emitter in getrennten Gruppen,
//        Determinismus und Abschaltbarkeit (cfg.burstFuse).
//
// Ein Szenario besteht genau dann den Test, wenn die sortierte Labelmenge
// der erkannten Pulse der erwarteten entspricht. Fuer
// Robustheitsfaelle gilt: definiertes Ergebnis ohne Absturz,bei
// Bedeutungslosigkeit der Eingabe exakt keine Pulse.

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <limits>
#include <random>
#include <string>
#include <vector>

#include "SignalGenerator.hpp"
#include "iqclassify/Dsp.hpp"
#include "iqclassify/iqclassify.hpp"

namespace {

int g_total = 0;
int g_ok = 0;

std::string joinLabels(std::vector<std::string> labels) {
    std::sort(labels.begin(), labels.end());
    std::string out;
    for (std::size_t i = 0; i < labels.size(); ++i) {
        if (i) out += "/";
        out += labels[i];
    }
    return out;
}

void printPulse(const iqclassify::PulseResult& r) {
    std::printf("        start=%zu n=%zu fc=%.5f bw=%.5f snr=%.1f "
                "cv=%.3f papr=%.1f flat=%.2f modes=%d conf=%.2f "
                "fine=[%zu,+%zu) fcRef=%.6f\n",
                r.startSample, r.numSamples, r.centerFreqNorm,
                r.bandwidthNorm, r.snrDb, r.envelopeCv, r.paprWindowedDb,
                r.spectralFlatnessDb, r.freqModes, r.confidence,
                r.startSampleFine, r.numSamplesFine, r.centerFreqRefined);
}

// Zyklischer Abstand zweier normierter Frequenzen in [0,1).
double cycDist(double a, double b) {
    double d = std::fmod(a - b, 1.0);
    if (d > 0.5) d -= 1.0;
    if (d < -0.5) d += 1.0;
    return std::abs(d);
}

// Winkeldistanz in [-pi, pi).
double wrapPi(double a) {
    a = std::fmod(a, 2.0 * M_PI);
    if (a > M_PI) a -= 2.0 * M_PI;
    if (a < -M_PI) a += 2.0 * M_PI;
    return a;
}

// Winkeldistanz modulo des M-PSK-Rasters 2*pi/M (Restambiguität).
double modGridDist(double a, double b, int M) {
    double d = wrapPi(a - b);
    const double g = 2.0 * M_PI / M;
    d = std::fmod(d, g);
    if (d > g / 2) d -= g;
    if (d < -g / 2) d += g;
    return std::abs(d);
}

bool scenario(const char* name, const std::vector<iqtest::cd>& buf,
              const std::string& expect) {
    ++g_total;
    iqclassify::ClassifierConfig cfg;
    iqclassify::ModulationClassifier clf(cfg);
    const std::vector<iqclassify::PulseResult> res =
        clf.classify(buf.data(), buf.size());
    std::vector<std::string> labels;
    labels.reserve(res.size());
    for (const auto& r : res)
        labels.push_back(iqclassify::toString(r.modulation));
    const std::string got = joinLabels(labels);
    const bool ok = got == expect && res.size() >= 1;
    if (ok) {
        ++g_ok;
        std::printf("[OK ] %-24s expect=%-24s n_pulses=%zu\n", name,
                    expect.c_str(), res.size());
    } else {
        std::printf("[FAIL] %-24s expect=%-24s got=%-24s n_pulses=%zu\n",
                    name, expect.c_str(), got.c_str(), res.size());
        for (const auto& r : res) printPulse(r);
    }
    return ok;
}

// Lokalisierungs-Szenario: ein einzelner Puls an bekannter Position.
// Prueft feine Zeitlage, Sub-Bin-Frequenz und extractPulse (Wiederfinden
// des Pulses im IQ-Puffer).
bool scenarioLocate(const char* name, const std::vector<iqtest::cd>& buf,
                    const char* expectLabel, double trueFc,
                    std::size_t trueAt, std::size_t trueLen) {
    ++g_total;
    iqclassify::ClassifierConfig cfg;
    iqclassify::ModulationClassifier clf(cfg);
    const std::vector<iqclassify::PulseResult> res =
        clf.classify(buf.data(), buf.size());
    bool ok = res.size() == 1 &&
              std::string(iqclassify::toString(res[0].modulation)) ==
                  expectLabel;
    if (ok) {
        const iqclassify::PulseResult& p = res[0];
        const double fd = cycDist(p.centerFreqRefined, trueFc);
        const std::ptrdiff_t sd = static_cast<std::ptrdiff_t>(
                                      p.startSampleFine) -
                                  static_cast<std::ptrdiff_t>(trueAt);
        const std::ptrdiff_t ld = static_cast<std::ptrdiff_t>(
                                      p.numSamplesFine) -
                                  static_cast<std::ptrdiff_t>(trueLen);
        const bool inRange = p.centerFreqRefined >= 0.0 &&
                             p.centerFreqRefined < 1.0;
        ok = fd <= 0.01 && inRange && std::abs(sd) <= 160 &&
             std::abs(ld) <= 320;
        // extractPulse: Slice deckt das feine Fenster, behaelt den Grossteil
        // der Energie und liegt spektral auf DC (Basisband).
        const std::vector<std::complex<double>> slice =
            clf.extractPulse(buf.data(), buf.size(), p);
        double eSlice = 0.0;
        for (const auto& v : slice) eSlice += std::norm(v);
        double eRaw = 0.0;
        for (std::size_t i = p.startSampleFine;
             i < p.startSampleFine + p.numSamplesFine && i < buf.size();
             ++i)
            eRaw += std::norm(buf[i]);
        bool exOk = slice.size() == p.numSamplesFine && eRaw > 0.0 &&
                    eSlice > 0.8 * eRaw;
        if (exOk && slice.size() >= 16) {
            std::vector<iqclassify::detail::cd> sp = slice;
            iqclassify::detail::fftInPlace(sp, false);
            std::size_t am = 0;
            double mv = -1.0;
            for (std::size_t k = 0; k < sp.size(); ++k) {
                const double v = std::norm(sp[k]);
                if (v > mv) {
                    mv = v;
                    am = k;
                }
            }
            double fpeak = static_cast<double>(am) /
                           static_cast<double>(sp.size());
            if (fpeak > 0.5) fpeak -= 1.0;
            exOk = std::abs(fpeak) <= 0.5 * p.bandwidthNorm + 0.02;
        }
        // float-Pfad und Nullzeiger-Haertung von extractPulse
        std::vector<std::complex<float>> fbuf(buf.size());
        for (std::size_t i = 0; i < buf.size(); ++i)
            fbuf[i] = std::complex<float>(static_cast<float>(buf[i].real()),
                                          static_cast<float>(buf[i].imag()));
        const std::vector<std::complex<float>> fslice =
            clf.extractPulseF(fbuf.data(), fbuf.size(), p);
        exOk = exOk && fslice.size() == p.numSamplesFine &&
               clf.extractPulse(nullptr, 0, p).empty() &&
               clf.extractPulseF(nullptr, 0, p).empty();
        ok = ok && exOk;
        if (ok) {
            ++g_ok;
            std::printf("[OK ] %-24s %s fine=[%zu,+%zu) fcRef=%.6f "
                        "(true at=%zu fc=%.4f)\n",
                        name, expectLabel, p.startSampleFine,
                        p.numSamplesFine, p.centerFreqRefined, trueAt,
                        trueFc);
        } else {
            std::printf("[FAIL] %-24s label=%s fine=[%zu,+%zu) fcRef=%.6f "
                        "(true at=%zu len=%zu fc=%.4f) extract=%s\n",
                        name,
                        res.empty() ? "-"
                                    : iqclassify::toString(res[0].modulation),
                        res.empty() ? 0 : res[0].startSampleFine,
                        res.empty() ? 0 : res[0].numSamplesFine,
                        res.empty() ? 0.0 : res[0].centerFreqRefined, trueAt,
                        trueLen, trueFc, exOk ? "ok" : "BAD");
            for (const auto& r : res) printPulse(r);
        }
    } else {
        std::printf("[FAIL] %-24s expect=%s got=%zu pulses\n", name,
                    expectLabel, res.size());
        for (const auto& r : res) printPulse(r);
    }
    return ok;
}

// Erwartet die Erkennung von exakt null Pulsen (Robustheitsfaelle).
bool scenarioEmpty(const char* name, const std::vector<iqtest::cd>& buf) {
    ++g_total;
    iqclassify::ClassifierConfig cfg;
    iqclassify::ModulationClassifier clf(cfg);
    const std::vector<iqclassify::PulseResult> res =
        clf.classify(buf.data(), buf.size());
    const bool ok = res.empty();
    if (ok) {
        ++g_ok;
        std::printf("[OK ] %-24s expect=0 pulses\n", name);
    } else {
        std::printf("[FAIL] %-24s expect=0 pulses        n_pulses=%zu\n",
                    name, res.size());
        for (const auto& r : res) printPulse(r);
    }
    return ok;
}

// Modulationsfamilie mit wahlweisem SNR und OFDM/Symbolparametern.
// Der OFDM-Referenzfall nutzt 40 Symbole: bei 20 Symbolen und Traglast
// 0.3 liegt der CP-Autokorrelationspeak zu knapp an der Schwelle
// (dokumentierte Grenze, siehe METHODOLOGY.md).
void runFamily(const char* family, std::mt19937& rng, double snrDb,
               bool includeQam256, bool includeFsk2, int ofdmNsym,
               double ofdmLoad, std::size_t qamNsym, int sps) {
    std::vector<iqtest::cd> bpsk = iqtest::genPsk(rng, 2, 400, sps);
    std::vector<iqtest::cd> qpsk = iqtest::genPsk(rng, 4, 400, sps);
    std::vector<iqtest::cd> fsk = iqtest::genFsk2(rng, 400, sps);
    std::vector<iqtest::cd> chirp = iqtest::genChirp(4000, 0.20);
    std::vector<iqtest::cd> cw = iqtest::genCw(rng, 3000);
    std::vector<iqtest::cd> ofdm =
        iqtest::genOfdm(rng, 256, 64, ofdmNsym, ofdmLoad);
    std::vector<iqtest::cd> qam16 = iqtest::genQam(rng, 16, qamNsym, sps);
    struct Item {
        const char* name;
        const std::vector<iqtest::cd>* sig;
        const char* label;
        double fc;
    };
    std::vector<Item> items = {
        {"BPSK", &bpsk, "BPSK", 0.05},
        {"QPSK", &qpsk, "QPSK", -0.05},
        {"CHIRP", &chirp, "Chirp", -0.10},
        {"CW", &cw, "Unmodulated", 0.15},
        {"OFDM", &ofdm, "OFDM", -0.15},
        {"QAM16", &qam16, "QAM16", 0.07},
    };
    if (includeFsk2) items.insert(items.begin() + 2,
                                  Item{"FSK2", &fsk, "FSK2", 0.05});
    for (const Item& it : items) {
        iqtest::Recorder rec;
        rec.silence(2000);
        rec.add(*it.sig, it.fc, snrDb);
        rec.silence(2000);
        scenario((std::string(family) + "-" + it.name).c_str(),
                 rec.buffer(), it.label);
    }
    if (includeQam256) {
        std::vector<iqtest::cd> qam64 = iqtest::genQam(rng, 64, qamNsym, sps);
        std::vector<iqtest::cd> qam256 =
            iqtest::genQam(rng, 256, qamNsym, sps);
        iqtest::Recorder rec64;
        rec64.silence(2000);
        rec64.add(qam64, 0.07, snrDb);
        rec64.silence(2000);
        scenario((std::string(family) + "-QAM64").c_str(),
                 rec64.buffer(), "QAM64");
        iqtest::Recorder rec256;
        rec256.silence(2000);
        rec256.add(qam256, 0.07, snrDb);
        rec256.silence(2000);
        // QAM256 ist erst ab ~15-20 dB sicher von QAM64 trennbar; bei
        // 10 dB ist der QAM64-Fallback die dokumentierte Grenze.
        const char* expect256 = snrDb >= 15.0 ? "QAM256" : "QAM64";
        scenario((std::string(family) + "-QAM256").c_str(),
                 rec256.buffer(), expect256);
    }
}

}  // namespace

int main() {
    // 1. Basiskalibrierung (SNR 20 dB)
    {
        std::mt19937 rng(42);
        runFamily("base", rng, 20.0, true, true, 40, 0.3, 4000, 8);
    }
    // 2. SNR 15 dB: alle Typen
    {
        std::mt19937 rng(314);
        runFamily("snr15", rng, 15.0, true, true, 40, 0.3, 1000, 8);
    }
    // 3. SNR 10 dB: ohne FSK2 (erst ab ~12 dB zuverlaessig, siehe
    //    METHODOLOGY.md); QAM256-Fallback dokumentiert.
    {
        std::mt19937 rng(271);
        runFamily("snr10", rng, 10.0, true, false, 40, 0.3, 1000, 8);
    }
    // 4. Sequenzen
    {
        std::mt19937 rng(7);
        iqtest::Recorder rec;
        rec.silence(2000);
        rec.add(iqtest::genPsk(rng, 4, 400, 8), 0.05, 20.0);
        rec.silence(2000);
        rec.add(iqtest::genFsk2(rng, 400, 8), -0.05, 20.0);
        rec.silence(2000);
        rec.add(iqtest::genCw(rng, 3000), 0.15, 20.0);
        rec.silence(2000);
        scenario("seq-3pulses", rec.buffer(),
                 "FSK2/QPSK/Unmodulated");
    }
    {
        // gleicher Typ, vertauschte Frequenzen
        std::mt19937 rng(6002);
        iqtest::Recorder rec;
        rec.silence(2000);
        rec.add(iqtest::genPsk(rng, 2, 400, 8), 0.10, 20.0);
        rec.silence(2000);
        rec.add(iqtest::genPsk(rng, 2, 400, 8), -0.10, 20.0);
        rec.silence(2000);
        scenario("seq-2xbpsk", rec.buffer(), "BPSK/BPSK");
    }
    // 5. Gleichzeitige Pulse in getrennten Frequenzbaendern
    {
        std::mt19937 rng(11);
        iqtest::Recorder rec;
        rec.silence(2000);
        rec.add(iqtest::genQam(rng, 16, 1000, 8), 0.15, 20.0, 2000);
        rec.add(iqtest::genPsk(rng, 2, 400, 8), -0.15, 20.0, 2000);
        rec.silence(6000);
        scenario("overlap-qam16-bpsk", rec.buffer(), "BPSK/QAM16");
    }
    {
        // QPSK und FSK2 gleichzeitig. Mittenabstand 0.30: FSK2 hat bei
        // sps 8 eine halbe Bandbreite von ~0.145, QPSK ~0.075; bei
        // Abstand 0.20 ueberlappen die halben Bandbreiten und die Baender
        // sind nach dokumentierter Grenze (METHODOLOGY.md) nicht trennbar.
        std::mt19937 rng(12);
        iqtest::Recorder rec;
        rec.silence(2000);
        rec.add(iqtest::genPsk(rng, 4, 400, 8), 0.15, 20.0, 2000);
        rec.add(iqtest::genFsk2(rng, 400, 8), -0.15, 20.0, 2000);
        rec.silence(6000);
        scenario("overlap-qpsk-fsk2", rec.buffer(), "FSK2/QPSK");
    }
    {
        std::mt19937 rng(13);
        iqtest::Recorder rec;
        rec.silence(2000);
        rec.add(iqtest::genCw(rng, 3200), 0.20, 20.0, 2000);
        rec.add(iqtest::genPsk(rng, 4, 400, 8), -0.20, 20.0, 2000);
        rec.silence(6000);
        scenario("overlap-cw-qpsk", rec.buffer(), "QPSK/Unmodulated");
    }
    {
        std::mt19937 rng(6100);
        iqtest::Recorder rec;
        rec.silence(2000);
        rec.add(iqtest::genChirp(4000, 0.25), 0.0, 20.0, 2000);
        rec.add(iqtest::genCw(rng, 3200), 0.25, 20.0, 2000);
        rec.silence(6000);
        scenario("overlap-chirp-cw", rec.buffer(), "Chirp/Unmodulated");
    }
    {
        std::mt19937 rng(6104);
        iqtest::Recorder rec;
        rec.silence(2000);
        rec.add(iqtest::genOfdm(rng, 256, 64, 40, 0.3), 0.18, 20.0, 2000);
        rec.add(iqtest::genPsk(rng, 4, 400, 8), -0.12, 20.0, 2000);
        rec.silence(10000);
        scenario("overlap-ofdm-qpsk", rec.buffer(), "OFDM/QPSK");
    }
    // 6. Oversampling (FSK2 nur sps 4: ab sps 16 zerfallen die
    //    Tonscheiben in Satelliten, dokumentierte Grenze)
    {
        std::mt19937 rng(2024);
        for (int sps : {4, 16, 32}) {
            for (auto& mc : std::vector<std::pair<int, const char*>>{
                     {2, "BPSK"}, {4, "QPSK"}}) {
                iqtest::Recorder rec;
                rec.silence(2000);
                rec.add(iqtest::genPsk(rng, mc.first, 400, sps), 0.05,
                        20.0);
                rec.silence(2000);
                scenario((std::string("sps") + std::to_string(sps) + "-" +
                          mc.second)
                             .c_str(),
                         rec.buffer(), mc.second);
            }
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::genQam(rng, 16, 1000, sps), 0.05, 20.0);
            rec.silence(2000);
            scenario((std::string("sps") + std::to_string(sps) + "-QAM16")
                         .c_str(),
                     rec.buffer(), "QAM16");
        }
        {
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::genFsk2(rng, 400, 4), 0.05, 20.0);
            rec.silence(2000);
            scenario("sps4-FSK2", rec.buffer(), "FSK2");
        }
    }
    // 7. Frequenzlagen (SNR 20 dB)
    {
        std::mt19937 rng(61);
        const double fcs[] = {0.0, 0.15, 0.30, 0.45, -0.30};
        for (double fc : fcs) {
            char name[64];
            std::snprintf(name, sizeof(name), "freq%+.2f-qpsk", fc);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::genPsk(rng, 4, 400, 8), fc, 20.0);
            rec.silence(2000);
            scenario(name, rec.buffer(), "QPSK");

            std::snprintf(name, sizeof(name), "freq%+.2f-cw", fc);
            iqtest::Recorder recCw;
            recCw.silence(2000);
            recCw.add(iqtest::genCw(rng, 3000), fc, 20.0);
            recCw.silence(2000);
            scenario(name, recCw.buffer(), "Unmodulated");

            std::snprintf(name, sizeof(name), "freq%+.2f-chirp", fc);
            iqtest::Recorder recChirp;
            recChirp.silence(2000);
            recChirp.add(iqtest::genChirp(4000, 0.25), fc, 20.0);
            recChirp.silence(2000);
            scenario(name, recChirp.buffer(), "Chirp");
        }
    }
    // 8. Chirp-Varianten
    {
        std::mt19937 rng(62);
        for (int upI = 0; upI < 2; ++upI) {
            const bool up = upI == 0;
            for (double bw : {0.10, 0.25, 0.40}) {
                for (double snr : {20.0, 10.0}) {
                    char name[64];
                    std::snprintf(name, sizeof(name), "chirp-%s-bw%.2f-%ddB",
                                  up ? "up" : "dn", bw,
                                  static_cast<int>(snr));
                    iqtest::Recorder rec;
                    rec.silence(2000);
                    rec.add(iqtest::genChirp(4000, bw, up), -0.10, snr);
                    rec.silence(2000);
                    scenario(name, rec.buffer(), "Chirp");
                }
            }
        }
    }
    // 9. Pulslaengen (SNR 20 dB)
    {
        std::mt19937 rng(63);
        for (std::size_t nsym : {150, 1000}) {
            char name[64];
            std::snprintf(name, sizeof(name), "len-nsym%zu", nsym);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::genPsk(rng, 4, nsym, 8), -0.05, 20.0);
            rec.silence(2000);
            scenario(name, rec.buffer(), "QPSK");
        }
        for (std::size_t nsamp : {500, 8000}) {
            char name[64];
            std::snprintf(name, sizeof(name), "len-cw%zu", nsamp);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::genCw(rng, nsamp), 0.15, 20.0);
            rec.silence(2000);
            scenario(name, rec.buffer(), "Unmodulated");
        }
    }
    // 10. Seed-Streuung
    {
        for (int i = 0; i < 3; ++i) {
            std::mt19937 rng(7000 + i);
            char name[64];
            std::snprintf(name, sizeof(name), "seed%d-qpsk-10dB", i);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::genPsk(rng, 4, 400, 8), -0.05, 10.0);
            rec.silence(2000);
            scenario(name, rec.buffer(), "QPSK");

            std::mt19937 rng2(7100 + i);
            std::snprintf(name, sizeof(name), "seed%d-qam16-20dB", i);
            iqtest::Recorder rec2;
            rec2.silence(2000);
            rec2.add(iqtest::genQam(rng2, 16, 1000, 8), 0.07, 20.0);
            rec2.silence(2000);
            scenario(name, rec2.buffer(), "QAM16");
        }
    }
    // 11. Haertungs- und Robustheitsfaelle
    {
        iqclassify::ClassifierConfig cfg;
        iqclassify::ModulationClassifier clf(cfg);
        // Nullzeiger und Laenge 0: definiert leer
        ++g_total;
        if (clf.classify(nullptr, 0).empty() &&
            clf.classify(nullptr, 1234).empty()) {
            ++g_ok;
            std::printf("[OK ] %-24s expect=0 pulses\n", "null-input");
        } else {
            std::printf("[FAIL] %-24s expect=0 pulses\n", "null-input");
        }
        // leere Eingabe, Miniatureingabe
        scenarioEmpty("empty-buffer", {});
        scenarioEmpty("tiny-buffer", {iqtest::cd(1.0, 2.0),
                                      iqtest::cd(3.0, 1.0),
                                      iqtest::cd(2.0, 2.0)});
        // reines Rauschen
        {
            std::mt19937 rng(404);
            std::normal_distribution<double> nd(0.0, 1.0);
            std::vector<iqtest::cd> buf(8192);
            for (auto& v : buf) v = iqtest::cd(nd(rng), nd(rng));
            scenarioEmpty("pure-noise", buf);
        }
        // alles Null / konstanter DC-Puffer
        scenarioEmpty("all-zero", std::vector<iqtest::cd>(8192));
        scenarioEmpty("dc-constant",
                      std::vector<iqtest::cd>(8192, iqtest::cd(1.0, 0.0)));
        // kompletter NaN/Inf-Puffer
        {
            const double qnan = std::numeric_limits<double>::quiet_NaN();
            const double inf = std::numeric_limits<double>::infinity();
            scenarioEmpty("all-nan",
                          std::vector<iqtest::cd>(4096,
                                                  iqtest::cd(qnan, qnan)));
            scenarioEmpty("all-inf",
                          std::vector<iqtest::cd>(4096,
                                                  iqtest::cd(inf, inf)));
        }
        // NaN/Inf/Dropout mitten in einem Puls: wirken wie Stille;
        // der Puls muss weiterhin erkannt werden.
        {
            const double qnan = std::numeric_limits<double>::quiet_NaN();
            const double inf = std::numeric_limits<double>::infinity();
            for (int k = 0; k < 3; ++k) {
                std::mt19937 rng(90 + k);
                iqtest::Recorder rec;
                rec.silence(2000);
                rec.add(iqtest::genPsk(rng, 4, 400, 8), -0.05, 20.0);
                rec.silence(2000);
                std::vector<iqtest::cd> buf = rec.buffer();
                const char* nm = "nan-dropout";
                for (std::size_t i = 2500; i < 2600 && i < buf.size(); ++i) {
                    if (k == 0) buf[i] = iqtest::cd(qnan, qnan);
                    if (k == 1) buf[i] = iqtest::cd(inf, 0.0);
                    if (k == 2) buf[i] = iqtest::cd(0.0, 0.0);
                }
                if (k == 1) nm = "inf-dropout";
                if (k == 2) nm = "zero-dropout";
                scenario(nm, buf, "QPSK");
            }
        }
        // NaN-Salat ueber den ganzen Puffer: darf nicht abstuerzen und
        // darf keine Geisterpulse erzeugen.
        {
            const double qnan = std::numeric_limits<double>::quiet_NaN();
            std::mt19937 rng(404);
            std::normal_distribution<double> nd(0.0, 1.0);
            std::vector<iqtest::cd> buf(8192);
            for (std::size_t i = 0; i < buf.size(); ++i) {
                if (i % 37 == 0)
                    buf[i] = iqtest::cd(qnan, qnan);
                else
                    buf[i] = iqtest::cd(nd(rng), nd(rng));
            }
            scenarioEmpty("nan-sprinkled-noise", buf);
        }
        // float-Pfad (classifyF) auf dem Basisszenario
        {
            std::mt19937 rng(4242);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::genPsk(rng, 4, 400, 8), -0.05, 20.0);
            rec.silence(2000);
            const std::vector<iqtest::cd>& buf = rec.buffer();
            std::vector<std::complex<float>> fbuf(buf.size());
            for (std::size_t i = 0; i < buf.size(); ++i)
                fbuf[i] = std::complex<float>(
                    static_cast<float>(buf[i].real()),
                    static_cast<float>(buf[i].imag()));
            ++g_total;
            const std::vector<iqclassify::PulseResult> res =
                clf.classifyF(fbuf.data(), fbuf.size());
            std::vector<std::string> labels;
            for (const auto& r : res)
                labels.push_back(iqclassify::toString(r.modulation));
            const bool okf =
                joinLabels(labels) == "QPSK" && res.size() == 1;
            if (okf) {
                ++g_ok;
                std::printf("[OK ] %-24s expect=%-24s\n", "float-path",
                            "QPSK");
            } else {
                std::printf("[FAIL] %-24s expect=%-24s\n", "float-path",
                            "QPSK");
            }
        }
        // kurzer CW-Puls (1000 Samples): ohne Resttraeger-Entfernung
        // haette die Traegerkohaerenz auf dieser Laenge versagt.
        {
            std::mt19937 rng(909);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::genCw(rng, 1000), 0.15, 20.0);
            rec.silence(2000);
            scenario("cw-short-1000", rec.buffer(), "Unmodulated");
        }
    }
    // 12. Lokalisierung: detektierte Pulse zeitlich (samplegenau) und
    //     frequenztechnisch (Sub-Bin) im IQ-Signal wiederfinden
    {
        std::mt19937 rng(500);
        iqtest::Recorder rec;
        rec.silence(2000);
        rec.add(iqtest::genPsk(rng, 4, 400, 8), 0.15, 20.0);
        rec.silence(2000);
        scenarioLocate("locate-qpsk", rec.buffer(), "QPSK", 0.15, 2000,
                       3200);
    }
    {
        std::mt19937 rng(501);
        iqtest::Recorder rec;
        rec.silence(3000);
        rec.add(iqtest::genCw(rng, 2500), -0.20, 20.0);
        rec.silence(2000);
        scenarioLocate("locate-cw-neg-fc", rec.buffer(), "Unmodulated",
                       -0.20, 3000, 2500);
    }
    {
        std::mt19937 rng(503);
        iqtest::Recorder rec;
        rec.silence(2000);
        rec.add(iqtest::genChirp(4000, 0.25), 0.05, 20.0);
        rec.silence(2000);
        scenarioLocate("locate-chirp", rec.buffer(), "Chirp", 0.05, 2000,
                       4000);
    }
    {
        std::mt19937 rng(504);
        iqtest::Recorder rec;
        rec.silence(2000);
        rec.add(iqtest::genFsk2(rng, 400, 8), 0.20, 20.0);
        rec.silence(2000);
        scenarioLocate("locate-fsk2", rec.buffer(), "FSK2", 0.20, 2000,
                       3200);
    }
    {
        std::mt19937 rng(505);
        iqtest::Recorder rec;
        rec.silence(2000);
        rec.add(iqtest::genOfdm(rng, 256, 64, 40, 0.3), -0.15, 20.0);
        rec.silence(2000);
        scenarioLocate("locate-ofdm", rec.buffer(), "OFDM", -0.15, 2000,
                       40 * 320);
    }
    {
        // zwei sequenzielle Pulse: beide muessen lokalisierbar sein,
        // die feinen Fenster duerfen sich nicht ueberlappen und muessen
        // den jeweiligen wahren Puls zu >= 80 % enthalten.
        std::mt19937 rng(502);
        iqtest::Recorder rec;
        rec.silence(2000);
        rec.add(iqtest::genPsk(rng, 2, 300, 8), 0.10, 20.0);  // [2000,4400)
        rec.silence(2500);
        rec.add(iqtest::genCw(rng, 2000), -0.15, 20.0);       // [6900,8900)
        rec.silence(2000);
        ++g_total;
        iqclassify::ClassifierConfig cfg;
        iqclassify::ModulationClassifier clf(cfg);
        const std::vector<iqclassify::PulseResult> res =
            clf.classify(rec.buffer().data(), rec.buffer().size());
        bool ok = res.size() == 2;
        if (ok) {
            std::vector<iqclassify::PulseResult> sorted = res;
            std::sort(sorted.begin(), sorted.end(),
                      [](const iqclassify::PulseResult& a,
                         const iqclassify::PulseResult& b) {
                          return a.startSampleFine < b.startSampleFine;
                      });
            const auto& res2 = sorted;
            const std::pair<double, std::pair<std::size_t, std::size_t>>
                truth[2] = {{0.10, {2000, 4400}}, {-0.15, {6900, 8900}}};
            for (std::size_t i = 0; i < 2 && ok; ++i) {
                const iqclassify::PulseResult& p = res2[i];
                const double fd = cycDist(p.centerFreqRefined, truth[i].first);
                const std::size_t lo = std::max(p.startSampleFine,
                                                truth[i].second.first);
                const std::size_t hi = std::min(
                    p.startSampleFine + p.numSamplesFine,
                    truth[i].second.second);
                const double cover =
                    hi > lo ? static_cast<double>(hi - lo) /
                                  static_cast<double>(
                                      truth[i].second.second -
                                      truth[i].second.first)
                            : 0.0;
                ok = fd <= 0.01 && cover >= 0.8;
            }
            ok = ok && res2[0].startSampleFine + res2[0].numSamplesFine <=
                           res2[1].startSampleFine;
        }
        if (ok) {
            ++g_ok;
            std::printf("[OK ] %-24s 2 Pulse lokalisiert, Fenster "
                        "disjunkt\n",
                        "locate-2pulses");
        } else {
            std::printf("[FAIL] %-24s n_pulses=%zu\n", "locate-2pulses",
                        res.size());
            for (const auto& r : res) printPulse(r);
        }
    }
    // 13. Amplitudenschwankende Pulse (Fading): ein Puls mit schwankender
    //     Amplitude darf nicht in mehrere Pulse zerlegt werden (Fade-Merge)
    //     und muss korrekt klassifiziert/lokaliert bleiben.
    {
        std::mt19937 rng(600);
        iqtest::Recorder rec;
        rec.silence(2000);
        rec.add(iqtest::applyEnv(iqtest::genPsk(rng, 4, 400, 8), 0, 0.7,
                                 rng),
                0.15, 20.0);
        rec.silence(2000);
        scenarioLocate("fade-qpsk-rand", rec.buffer(), "QPSK", 0.15, 2000,
                       3200);
    }
    {
        std::mt19937 rng(601);
        iqtest::Recorder rec;
        rec.silence(2000);
        rec.add(iqtest::applyEnv(iqtest::genPsk(rng, 4, 400, 8), 2, 0.7,
                                 rng),
                -0.10, 20.0);
        rec.silence(2000);
        scenarioLocate("fade-qpsk-mid", rec.buffer(), "QPSK", -0.10, 2000,
                       3200);
    }
    {
        // tiefe Mitten-Fade (-20 dB) bei hohem SNR: Luecke bleibt ueber dem
        // Rauschboden -> Fade-Merge liefert genau einen Puls.
        std::mt19937 rng(602);
        iqtest::Recorder rec;
        rec.silence(2000);
        rec.add(iqtest::applyEnv(iqtest::genCw(rng, 3000), 2, 0.9, rng),
                -0.20, 40.0);
        rec.silence(2000);
        scenarioLocate("fade-cw-deep-40dB", rec.buffer(), "Unmodulated",
                       -0.20, 2000, 3000);
    }
    {
        std::mt19937 rng(603);
        iqtest::Recorder rec;
        rec.silence(2000);
        rec.add(iqtest::applyEnv(iqtest::genCw(rng, 3000), 1, 0.5, rng),
                0.20, 20.0);
        rec.silence(2000);
        scenarioLocate("fade-cw-sinus6dB", rec.buffer(), "Unmodulated",
                       0.20, 2000, 3000);
    }
    {
        // FSK2 mit langsamer 6-dB-Amplitudenschwankung (Sinus): die beiden
        // Tonscheiben bleiben als ein Band erkennbar.
        std::mt19937 rng(604);
        iqtest::Recorder rec;
        rec.silence(2000);
        rec.add(iqtest::applyEnv(iqtest::genFsk2(rng, 400, 8), 1, 0.5, rng),
                0.05, 20.0);
        rec.silence(2000);
        scenario("fade-fsk2-sinus", rec.buffer(), "FSK2");
    }
    {
        // Rampe (leiser Anfang ist am Detektionslimit): Puls wird als
        // genau ein Puls erkannt und korrekt klassifiziert.
        std::mt19937 rng(605);
        iqtest::Recorder rec;
        rec.silence(2000);
        rec.add(iqtest::applyEnv(iqtest::genPsk(rng, 2, 400, 8), 1, 0.8,
                                 rng),
                0.10, 20.0);
        rec.silence(2000);
        scenario("fade-bpsk-ramp", rec.buffer(), "BPSK");
    }
    // 14. Low-SNR (bis 2 dB): lange Pulse (mehr Symbole/Energie) werden
    //     erkannt, lokalisiert und klassifiziert; Default-Gate minSnrDb=2.
    {
        // Hilfspruefung: genau ein Puls, korrekte Frequenzlage und Zeitlage.
        auto lowSnrCheck = [](const char* name,
                              const std::vector<iqtest::cd>& buf,
                              const char* expectLabel, double trueFc,
                              std::size_t trueAt) {
            ++g_total;
            iqclassify::ClassifierConfig cfg;
            iqclassify::ModulationClassifier clf(cfg);
            const auto res = clf.classify(buf.data(), buf.size());
            bool ok = res.size() == 1 &&
                      std::string(iqclassify::toString(res[0].modulation)) ==
                          expectLabel &&
                      cycDist(res[0].centerFreqRefined, trueFc) <= 0.02 &&
                      std::abs(static_cast<std::ptrdiff_t>(
                                   res[0].startSampleFine) -
                               static_cast<std::ptrdiff_t>(trueAt)) <= 200;
            if (ok) {
                ++g_ok;
                std::printf("[OK ] %-24s %s f=%.4f @%zu (snr est %.1f dB)\n",
                            name, expectLabel, res[0].centerFreqRefined,
                            res[0].startSampleFine, res[0].snrDb);
            } else {
                std::printf("[FAIL] %-24s expect=%s@%.3f/%zu got n=%zu\n", name,
                            expectLabel, trueFc, trueAt, res.size());
                for (const auto& r : res) printPulse(r);
            }
            return ok;
        };
        {
            std::mt19937 rng(810);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::genCw(rng, 8000), 0.20, 2.0);
            rec.silence(2500);
            lowSnrCheck("lowsnr-cw-2dB", rec.buffer(), "Unmodulated", 0.20,
                        2000);
        }
        {
            std::mt19937 rng(811);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::genChirp(4000, 0.25), -0.10, 2.0);
            rec.silence(2500);
            lowSnrCheck("lowsnr-chirp-2dB", rec.buffer(), "Chirp", -0.10,
                        2000);
        }
        {
            std::mt19937 rng(813);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::genPsk(rng, 4, 1000, 8), 0.15, 2.0);
            rec.silence(2500);
            lowSnrCheck("lowsnr-qpsk-2dB", rec.buffer(), "QPSK", 0.15, 2000);
        }
        {
            std::mt19937 rng(813);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::genPsk(rng, 2, 1000, 8), 0.10, 2.0);
            rec.silence(2500);
            lowSnrCheck("lowsnr-bpsk-2dB", rec.buffer(), "BPSK", 0.10, 2000);
        }
        {
            std::mt19937 rng(817);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::genQam(rng, 16, 2000, 8), 0.07, 4.0);
            rec.silence(2500);
            lowSnrCheck("lowsnr-qam16-4dB", rec.buffer(), "QAM16", 0.07,
                        2000);
        }
        {
            // zwei Pulse bei niedrigem SNR in getrennten Baendern
            std::mt19937 rng(815);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::genCw(rng, 6000), 0.25, 3.0, 2000);
            rec.add(iqtest::genPsk(rng, 4, 800, 8), -0.20, 5.0, 2000);
            rec.silence(6000);
            scenario("lowsnr-2pulses", rec.buffer(), "QPSK/Unmodulated");
        }
    }
    // 15. Analyse-API: PSK-Synchronisation (phasenrichtiger Pulsanfang),
    //     Chirp-Parameter, Symbol-Schnittstelle (PSK/FSK)
    {
        // PSK-Signal mit bekanntem Traeger fc und Startphase phi0 aufbauen.
        auto makePsk = [](int m, int seed, double fc, double phi0,
                          std::size_t nsym, int sps) {
            std::mt19937 rng(seed);
            const std::vector<iqtest::cd> psk =
                iqtest::genPsk(rng, m, nsym, sps);
            std::vector<iqtest::cd> x(psk.size());
            for (std::size_t i = 0; i < psk.size(); ++i) {
                const double ph =
                    2.0 * M_PI * fc * static_cast<double>(2000 + i) + phi0;
                x[i] = psk[i] * iqtest::cd(std::cos(ph), std::sin(ph));
            }
            return x;
        };
        // Phasen-Faltung: Konzentration der M-ten Potenz der Symbole.
        // Liegt nahe 1, wenn alle Symbole phasenrichtig auf dem M-PSK-Raster
        // liegen (unabhaengig von etwa durch das MF-Gate verworfenen Symbolen).
        auto foldConc = [](const std::vector<std::complex<double>>& syms,
                           int m) {
            if (syms.empty())
                return 0.0;
            std::complex<double> acc(0.0, 0.0);
            for (const auto& v : syms) {
                std::complex<double> p = v;
                for (int i = 1; i < m; ++i)
                    p *= v;
                acc += p;
            }
            return std::abs(acc) / static_cast<double>(syms.size());
        };
        // PSK-Synchronisation: BPSK und QPSK mit bekanntem Traeger/Phase.
        for (int mc = 0; mc < 2; ++mc) {
            const int m = mc == 0 ? 2 : 4;
            const char* label = mc == 0 ? "BPSK" : "QPSK";
            const char* name = mc == 0 ? "sync-bpsk" : "sync-qpsk";
            const double fc = mc == 0 ? 0.12 : -0.08;
            const double phi0 = mc == 0 ? 0.7 : -1.1;
            const int seed = mc == 0 ? 4242 : 777;
            std::vector<iqtest::cd> x = makePsk(m, seed, fc, phi0, 400, 8);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(x, 0.0, 20.0, 2000);
            rec.silence(2000);
            ++g_total;
            iqclassify::ClassifierConfig cfg;
            iqclassify::ModulationClassifier clf(cfg);
            const auto res =
                clf.classify(rec.buffer().data(), rec.buffer().size());
            bool ok = res.size() == 1 &&
                      std::string(iqclassify::toString(res[0].modulation)) ==
                          label;
            if (ok) {
                const iqclassify::PskSync s =
                    clf.synchronizePsk(rec.buffer().data(),
                                       rec.buffer().size(), res[0]);
                const double expectedPhi =
                    phi0 + 2.0 * M_PI * fc *
                               static_cast<double>(res[0].startSampleFine);
                const double phiErr =
                    modGridDist(s.carrierPhaseAtStart, expectedPhi, m);
                const double fold = foldConc(s.symbols, m);
                ok = s.valid && std::abs(s.sps - 8.0) < 0.6 &&
                     s.timingOffset >= 0.0 && s.timingOffset < s.sps &&
                     cycDist(s.carrierFreqNorm, fc) < 0.01 && phiErr < 0.35 &&
                     s.symbols.size() >= 300 && fold > 0.9;
                if (ok) {
                    ++g_ok;
                    std::printf("[OK ] %-24s sps=%.2f fc=%.4f phiErr=%.3f "
                                "fold=%.2f nsym=%zu\n",
                                name, s.sps, s.carrierFreqNorm, phiErr, fold,
                                s.symbols.size());
                } else {
                    std::printf("[FAIL] %-24s valid=%d sps=%.3f off=%.2f "
                                "fc=%.5f phiErr=%.3f fold=%.2f nsym=%zu\n",
                                name, (int)s.valid, s.sps, s.timingOffset,
                                s.carrierFreqNorm, phiErr, fold,
                                s.symbols.size());
                }
            } else {
                std::printf("[FAIL] %-24s classify n=%zu\n", name, res.size());
                for (const auto& r : res) printPulse(r);
            }
        }
        // Chirp-Parameter (up und down)
        for (int up = 0; up < 2; ++up) {
            const char* name = up == 0 ? "chirp-params-up" : "chirp-params-dn";
            const double fc = up == 0 ? -0.10 : 0.05;
            const double bw = 0.25;
            std::mt19937 rng(62 + up);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::genChirp(4000, bw, up == 0), fc, 20.0);
            rec.silence(2000);
            ++g_total;
            iqclassify::ClassifierConfig cfg;
            iqclassify::ModulationClassifier clf(cfg);
            const auto res =
                clf.classify(rec.buffer().data(), rec.buffer().size());
            bool ok = res.size() == 1 &&
                      res[0].modulation == iqclassify::ModulationType::Chirp;
            if (ok) {
                const iqclassify::ChirpParams c =
                    clf.analyzeChirp(rec.buffer().data(), rec.buffer().size(),
                                     res[0]);
                const double fStartTrue =
                    up == 0 ? fc - bw / 2 : fc + bw / 2;
                const double fEndTrue = up == 0 ? fc + bw / 2 : fc - bw / 2;
                const double slopeTrue = bw / 4000.0 * (up == 0 ? 1.0 : -1.0);
                ok = c.valid && c.up == (up == 0) && c.r2 > 0.95 &&
                     cycDist(c.fStartNorm, fStartTrue) < 0.01 &&
                     cycDist(c.fEndNorm, fEndTrue) < 0.01 &&
                     std::abs(c.bandwidthNorm - bw) < 0.03 &&
                     std::abs(c.slopeNorm / slopeTrue - 1.0) < 0.15 &&
                     std::abs(static_cast<std::ptrdiff_t>(c.startSample) -
                              2000) <= 200;
                if (ok) {
                    ++g_ok;
                    std::printf("[OK ] %-24s f0=%.4f f1=%.4f bw=%.4f "
                                "slope=%.3e r2=%.3f @%zu\n",
                                name, c.fStartNorm, c.fEndNorm, c.bandwidthNorm,
                                c.slopeNorm, c.r2, c.startSample);
                } else {
                    std::printf("[FAIL] %-24s valid=%d up=%d r2=%.3f f0=%.4f "
                                "f1=%.4f bw=%.4f slope=%.3e start=%zu\n",
                                name, (int)c.valid, (int)c.up, c.r2, c.fStartNorm,
                                c.fEndNorm, c.bandwidthNorm, c.slopeNorm,
                                c.startSample);
                }
            } else {
                std::printf("[FAIL] %-24s classify n=%zu\n", name, res.size());
                for (const auto& r : res) printPulse(r);
            }
        }
        // Symbol-Schnittstelle FSK2: Takt, Frequenzen, Ton-Entscheidungen
        {
            std::mt19937 rng(31);
            const std::vector<iqtest::cd> fsk = iqtest::genFsk2(rng, 400, 8);
            std::mt19937 rngTx(31);
            std::uniform_real_distribution<double> u01(0.0, 1.0);
            std::vector<int> bits(400);
            for (int k = 0; k < 400; ++k) bits[k] = u01(rngTx) < 0.5 ? 1 : 0;
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(fsk, 0.05, 20.0, 2000);
            rec.silence(2000);
            ++g_total;
            iqclassify::ClassifierConfig cfg;
            iqclassify::ModulationClassifier clf(cfg);
            const auto res =
                clf.classify(rec.buffer().data(), rec.buffer().size());
            bool ok = res.size() == 1 &&
                      res[0].modulation == iqclassify::ModulationType::FSK2;
            if (ok) {
                const iqclassify::SymbolStream ss =
                    clf.extractSymbols(rec.buffer().data(),
                                       rec.buffer().size(), res[0]);
                double m1 = 0, m0 = 0;
                int c1 = 0, c0 = 0;
                int best = 0;
                std::size_t tot = 0;
                for (std::size_t k = 0; k < ss.symbolFreqs.size(); ++k) {
                    if (ss.fskTone[k]) {
                        m1 += ss.symbolFreqs[k];
                        ++c1;
                    } else {
                        m0 += ss.symbolFreqs[k];
                        ++c0;
                    }
                }
                const double sep =
                    (c1 > 0 && c0 > 0) ? m1 / c1 - m0 / c0 : 0.0;
                for (int sh = -8; sh <= 8; ++sh) {
                    int match = 0;
                    std::size_t t = 0;
                    for (std::size_t k = 0; k < ss.fskTone.size(); ++k) {
                        const long b = static_cast<long>(k) + sh;
                        if (b >= 0 && b < 400) {
                            ++t;
                            if (ss.fskTone[k] == bits[static_cast<std::size_t>(b)])
                                ++match;
                        }
                    }
                    if (t > 0 && match > best) {
                        best = match;
                        tot = t;
                    }
                }
                const double bitMatch =
                    tot ? static_cast<double>(best) / static_cast<double>(tot)
                        : 0.0;
                ok = ss.valid && ss.type == iqclassify::ModulationType::FSK2 &&
                     std::abs(ss.sps - 8.0) < 0.6 && ss.symbolFreqs.size() >= 350 &&
                     std::abs(sep - 0.125) < 0.03 && bitMatch >= 0.9;
                if (ok) {
                    ++g_ok;
                    std::printf("[OK ] %-24s sps=%.2f nsym=%zu sep=%.4f "
                                "bitmatch=%.2f\n",
                                "symbols-fsk2", ss.sps, ss.symbolFreqs.size(),
                                sep, bitMatch);
                } else {
                    std::printf("[FAIL] %-24s valid=%d sps=%.3f nsym=%zu "
                                "sep=%.4f bitmatch=%.2f\n",
                                "symbols-fsk2", (int)ss.valid, ss.sps,
                                ss.symbolFreqs.size(), sep, bitMatch);
                }
            } else {
                std::printf("[FAIL] %-24s classify n=%zu\n", "symbols-fsk2",
                            res.size());
                for (const auto& r : res) printPulse(r);
            }
        }
        // Symbol-Schnittstelle PSK: Symbole direkt verfuegbar
        {
            std::vector<iqtest::cd> x = makePsk(4, 777, -0.08, -1.1, 400, 8);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(x, 0.0, 20.0, 2000);
            rec.silence(2000);
            ++g_total;
            iqclassify::ClassifierConfig cfg;
            iqclassify::ModulationClassifier clf(cfg);
            const auto res =
                clf.classify(rec.buffer().data(), rec.buffer().size());
            bool ok = res.size() == 1 &&
                      res[0].modulation == iqclassify::ModulationType::QPSK;
            if (ok) {
                const iqclassify::SymbolStream ss =
                    clf.extractSymbols(rec.buffer().data(),
                                       rec.buffer().size(), res[0]);
                const double fold = foldConc(ss.symbols, 4);
                ok = ss.valid &&
                     ss.type == iqclassify::ModulationType::QPSK &&
                     ss.symbols.size() >= 300 && fold > 0.9;
                if (ok) {
                    ++g_ok;
                    std::printf("[OK ] %-24s nsym=%zu fold=%.2f sps=%.2f\n",
                                "symbols-qpsk", ss.symbols.size(), fold,
                                ss.sps);
                } else {
                    std::printf("[FAIL] %-24s valid=%d nsym=%zu fold=%.2f\n",
                                "symbols-qpsk", (int)ss.valid, ss.symbols.size(),
                                fold);
                }
            } else {
                std::printf("[FAIL] %-24s classify n=%zu\n", "symbols-qpsk",
                            res.size());
            }
        }
        // Auf CW-Puls sind die Analyse-Methoden definiert invalid.
        {
            std::mt19937 rng(5);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::genCw(rng, 3000), 0.20, 20.0);
            rec.silence(2000);
            ++g_total;
            iqclassify::ClassifierConfig cfg;
            iqclassify::ModulationClassifier clf(cfg);
            const auto res =
                clf.classify(rec.buffer().data(), rec.buffer().size());
            bool ok = res.size() == 1;
            if (ok) {
                ok = !clf.synchronizePsk(rec.buffer().data(),
                                         rec.buffer().size(), res[0])
                          .valid &&
                     !clf.analyzeChirp(rec.buffer().data(), rec.buffer().size(),
                                       res[0])
                          .valid &&
                     !clf.extractSymbols(rec.buffer().data(),
                                         rec.buffer().size(), res[0])
                          .valid;
            }
            if (ok) {
                ++g_ok;
                std::printf("[OK ] %-24s auf CW-Puls definiert invalid\n",
                            "api-invalid-on-cw");
            } else {
                std::printf("[FAIL] %-24s\n", "api-invalid-on-cw");
            }
        }
    }
    // 16. Spektrale Kanalisierung: adaptive Kanaele um die Energiebereiche.
    {
        // QPSK@0.15 und CW@-0.20 gleichzeitig: zwei Kanaele um die
        // Energiebereiche, Mitten nahe den wahren fc.
        std::mt19937 rng(11);
        iqtest::Recorder rec;
        rec.silence(2000);
        rec.add(iqtest::genPsk(rng, 4, 400, 8), 0.15, 20.0);
        rec.add(iqtest::genCw(rng, 3000), -0.20, 20.0, 2000);
        rec.silence(2000);
        const std::vector<iqtest::cd>& buf = rec.buffer();
        ++g_total;
        {
            iqclassify::ClassifierConfig cfg;
            iqclassify::Channelizer chz(cfg);
            const auto chans =
                chz.channelize(buf.data(), buf.size(), 1);
            bool ok = chans.size() == 2;
            bool hasQ = false;
            bool hasC = false;
            for (const auto& ch : chans) {
                if (ch.y.size() != buf.size()) ok = false;
                if (cycDist(ch.centerNorm, 0.15) < 0.03) hasQ = true;
                if (cycDist(ch.centerNorm, 0.80) < 0.03) hasC = true;
            }
            ok = ok && hasQ && hasC;
            if (ok) {
                ++g_ok;
                std::printf("[OK ] %-24s nchan=%zu (%.4f, %.4f)\n",
                            "chan-centers", chans.size(), chans[0].centerNorm,
                            chans[1].centerNorm);
            } else {
                std::printf("[FAIL] %-24s nchan=%zu hasQ=%d hasC=%d\n",
                            "chan-centers", chans.size(), (int)hasQ, (int)hasC);
            }
        }
        // Extract/Mix: im CW-Kanal liegt der Ton nahe DC (Mittenfrequenz ~0).
        ++g_total;
        {
            iqclassify::ClassifierConfig cfg;
            iqclassify::Channelizer chz(cfg);
            const auto chans = chz.channelize(buf.data(), buf.size(), 1);
            bool ok = false;
            for (const auto& ch : chans) {
                if (cycDist(ch.centerNorm, 0.80) >= 0.03) continue;
                iqtest::cd acc(0.0, 0.0);
                for (std::size_t i = 2000; i + 1 < 5000 && i + 1 < ch.y.size();
                     ++i)
                    acc += ch.y[i + 1] * std::conj(ch.y[i]);
                const double f = std::arg(acc) / (2.0 * M_PI);
                if (std::fabs(f) < 0.02) {
                    ok = true;
                    ++g_ok;
                    std::printf("[OK ] %-24s CW im Kanal nahe DC (f_inst=%.5f)\n",
                                "chan-extract-mix", f);
                    break;
                }
            }
            if (!ok) {
                std::printf("[FAIL] %-24s Ton nicht nahe DC im Kanal\n",
                            "chan-extract-mix");
            }
        }
        // Resample: Kanal mit decimate=4 -> Laenge n/4, Puls weiterhin da.
        ++g_total;
        {
            iqclassify::ClassifierConfig cfg;
            iqclassify::Channelizer chz(cfg);
            const auto chans = chz.channelize(buf.data(), buf.size(), 1);
            bool ok = false;
            for (const auto& ch : chans) {
                if (cycDist(ch.centerNorm, 0.80) >= 0.03) continue;
                auto ch4 = chz.extract(buf.data(), buf.size(), ch.band,
                                      ch.nft, 4);
                double e = 0.0;
                for (std::size_t m = 500; m < 1250 && m < ch4.y.size(); ++m)
                    e += std::norm(ch4.y[m]);
                ok = ch4.decimate == 4 &&
                     ch4.y.size() == (buf.size() + 3) / 4 && e > 100.0;
                if (ok) break;
            }
            if (ok) {
                ++g_ok;
                std::printf("[OK ] %-24s decimate=4 -> Laenge n/4, Puls drin\n",
                            "chan-resample");
            } else {
                std::printf("[FAIL] %-24s Resample-Faktor/Laenge/Puls\n",
                            "chan-resample");
            }
        }
        // Aequivalenz: kanalisierter Default-Pfad == Legacy-Pfad (Labels).
        ++g_total;
        {
            std::mt19937 rng2(7);
            iqtest::Recorder rec2;
            rec2.silence(2000);
            rec2.add(iqtest::genPsk(rng2, 4, 400, 8), 0.05, 20.0);
            rec2.silence(2000);
            rec2.add(iqtest::genFsk2(rng2, 400, 8), -0.05, 20.0);
            rec2.silence(2000);
            rec2.add(iqtest::genCw(rng2, 3000), 0.15, 20.0);
            rec2.silence(2000);
            const std::vector<iqtest::cd>& b2 = rec2.buffer();
            iqclassify::ClassifierConfig cOn;   // Default: channelize = true
            iqclassify::ClassifierConfig cOff;
            cOff.channelize = false;
            auto lab = [&](const iqclassify::ClassifierConfig& c) {
                iqclassify::ModulationClassifier clf(c);
                const auto res = clf.classify(b2.data(), b2.size());
                std::vector<std::string> l;
                for (const auto& r : res)
                    l.push_back(iqclassify::toString(r.modulation));
                return joinLabels(l);
            };
            const std::string a = lab(cOn);
            const std::string b = lab(cOff);
            const bool ok = a == b && a == "FSK2/QPSK/Unmodulated";
            if (ok) {
                ++g_ok;
                std::printf("[OK ] %-24s channelized==legacy: %s\n",
                            "chan-eq-legacy", a.c_str());
            } else {
                std::printf("[FAIL] %-24s chan=%s legacy=%s\n",
                            "chan-eq-legacy", a.c_str(), b.c_str());
            }
        }
        // Resampling in classify (channelDecimate=2): gleiche Labels.
        ++g_total;
        {
            iqclassify::ClassifierConfig cfg;
            cfg.channelDecimate = 2;
            iqclassify::ModulationClassifier clf(cfg);
            const auto res = clf.classify(buf.data(), buf.size());
            std::vector<std::string> l;
            for (const auto& r : res)
                l.push_back(iqclassify::toString(r.modulation));
            const std::string got = joinLabels(l);
            const bool ok = got == "QPSK/Unmodulated" && res.size() == 2;
            if (ok) {
                ++g_ok;
                std::printf("[OK ] %-24s channelDecimate=2: %s\n",
                            "chan-decimate-classify", got.c_str());
            } else {
                std::printf("[FAIL] %-24s got=%s n=%zu\n",
                            "chan-decimate-classify", got.c_str(), res.size());
            }
        }
        // Breiter Chirp (Hub 0.40, wuerde gleichverteilte Kanaele zerteilen):
        // adaptiver Kanal deckt den ganzen Hub ab -> genau ein Puls.
        ++g_total;
        {
            std::mt19937 rng3(31);
            iqtest::Recorder rec3;
            rec3.silence(2000);
            rec3.add(iqtest::genChirp(4000, 0.40, true), 0.0, 20.0);
            rec3.silence(2000);
            iqclassify::ClassifierConfig cfg;
            iqclassify::ModulationClassifier clf(cfg);
            const auto res =
                clf.classify(rec3.buffer().data(), rec3.buffer().size());
            const bool ok = res.size() == 1 &&
                            res[0].modulation ==
                                iqclassify::ModulationType::Chirp;
            if (ok) {
                ++g_ok;
                std::printf("[OK ] %-24s breiter Chirp = 1 Puls (%s)\n",
                            "chan-chirp-wide", iqclassify::toString(res[0].modulation));
            } else {
                std::printf("[FAIL] %-24s n=%zu\n", "chan-chirp-wide",
                            res.size());
                for (const auto& r : res) printPulse(r);
            }
        }
    }
    // 17. Skalierung: 2 Mio Samples, 3 Pulse sequenziell -> ein classify-Lauf.
    {
        ++g_total;
        std::mt19937 rng(20240607);
        iqtest::Recorder rec;
        rec.silence(2000000);
        rec.add(iqtest::genPsk(rng, 4, 400, 8), 0.15, 20.0, 200000);
        rec.add(iqtest::genCw(rng, 3000), -0.20, 20.0, 900000);
        rec.add(iqtest::genFsk2(rng, 400, 8), 0.05, 20.0, 1600000);
        const std::vector<iqtest::cd>& buf = rec.buffer();
        iqclassify::ClassifierConfig cfg;
        iqclassify::ModulationClassifier clf(cfg);
        const auto t0 = std::chrono::steady_clock::now();
        const auto res = clf.classify(buf.data(), buf.size());
        const double ms =
            std::chrono::duration<double, std::milli>(
                std::chrono::steady_clock::now() - t0)
                .count();
        std::vector<std::string> l;
        for (const auto& r : res)
            l.push_back(iqclassify::toString(r.modulation));
        const std::string got = joinLabels(l);
        // Laufzeit nur gegen Pathologien absichern (CI-Rechner variieren).
        const bool ok = got == "FSK2/QPSK/Unmodulated" && res.size() == 3 &&
                        ms < 120000.0;
        if (ok) {
            ++g_ok;
            std::printf("[OK ] %-24s n=%zu -> %s in %.0f ms (%.2f MS/s)\n",
                        "scale-2M", buf.size(), got.c_str(), ms,
                        buf.size() / 1e6 / (ms / 1e3));
        } else {
            std::printf("[FAIL] %-24s got=%s n=%zu ms=%.0f\n", "scale-2M",
                        got.c_str(), res.size(), ms);
            for (const auto& r : res) printPulse(r);
        }
    }
    // 18. Haertung II: Extremfaelle mit definiertem Ergebnis.
    {
        auto check = [](const char* name, const std::vector<iqtest::cd>& buf,
                        const std::string& expect, std::size_t maxFine0 = 0) {
            ++g_total;
            iqclassify::ClassifierConfig cfg;
            iqclassify::ModulationClassifier clf(cfg);
            const auto res = clf.classify(buf.data(), buf.size());
            std::vector<std::string> l;
            for (const auto& r : res)
                l.push_back(iqclassify::toString(r.modulation));
            const std::string got = joinLabels(l);
            bool ok = got == expect;
            if (ok && maxFine0 > 0 && !res.empty())
                ok = res[0].startSampleFine < maxFine0;
            if (ok) {
                ++g_ok;
                std::printf("[OK ] %-24s n=%zu -> %s\n", name, buf.size(),
                            got.empty() ? "(leer)" : got.c_str());
            } else {
                std::printf("[FAIL] %-24s expect=%s got=%s n=%zu\\n", name,
                            expect.c_str(), got.c_str(), res.size());
            }
        };
        {   // Extremamplitude 1e150: skaliert korrekt (QPSK), kein inf/NaN.
            std::mt19937 rng(1);
            iqtest::Recorder rec;
            rec.silence(2000);
            auto p = iqtest::genPsk(rng, 4, 400, 8);
            for (auto& v : p) v *= 1e150;
            rec.add(p, 0.12, 20.0);
            rec.silence(2000);
            check("hard-amp-1e150", rec.buffer(), "QPSK");
        }
        {   // Extrem kleine Amplitude 1e-300: im Rauschen unsichtbar -> leer.
            std::mt19937 rng(2);
            iqtest::Recorder rec;
            rec.silence(2000);
            auto p = iqtest::genPsk(rng, 4, 400, 8);
            for (auto& v : p) v *= 1e-300;
            rec.add(p, 0.12, 20.0);
            rec.silence(2000);
            check("hard-amp-1e-300", rec.buffer(), "");
        }
        {   // Nyquist-Muster (+-1 alternierend): definiert, keine Pulse.
            std::vector<iqtest::cd> b(8000);
            for (std::size_t i = 0; i < b.size(); ++i)
                b[i] = iqtest::cd(i % 2 ? 1.0 : -1.0, 0.0);
            check("hard-nyquist-alt", b, "");
        }
        {   // Puls beginnt bei Sample 0.
            std::mt19937 rng(3);
            iqtest::Recorder rec;
            rec.silence(500);
            rec.add(iqtest::genPsk(rng, 4, 400, 8), 0.12, 20.0, 0);
            rec.silence(2000);
            check("hard-pulse-at-0", rec.buffer(), "QPSK", 200);
        }
        {   // Puls endet exakt am Pufferende.
            std::mt19937 rng(4);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::genCw(rng, 3000), -0.20, 20.0, rec.buffer().size());
            check("hard-pulse-at-end", rec.buffer(), "Unmodulated");
        }
        {   // Sehr hohes SNR (60 dB).
            std::mt19937 rng(5);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::genPsk(rng, 4, 400, 8), 0.12, 60.0);
            rec.silence(2000);
            check("hard-snr-60dB", rec.buffer(), "QPSK");
        }
        {   // Mini-Puffer n = 1..70 (Rauschen): definiert leer, kein Absturz.
            ++g_total;
            bool ok = true;
            for (std::size_t n : {1u, 2u, 3u, 15u, 16u, 17u, 63u, 64u, 65u, 70u}) {
                std::mt19937 rng(6);
                std::normal_distribution<double> g(0.0, 0.008);
                std::vector<iqtest::cd> b(n);
                for (auto& v : b) v = iqtest::cd(g(rng), g(rng));
                iqclassify::ClassifierConfig cfg;
                iqclassify::ModulationClassifier clf(cfg);
                if (!clf.classify(b.data(), b.size()).empty()) ok = false;
            }
            if (ok) {
                ++g_ok;
                std::printf("[OK ] %-24s n=1..70 Rauschen -> leer\\n",
                            "hard-mini-sweep");
            } else {
                std::printf("[FAIL] %-24s Mini-Puffer lieferte Pulse\\n",
                            "hard-mini-sweep");
            }
        }
        {   // Puffer vollstaendig vom Puls ausgefuellt (keine stille Referenz):
            // dokumentierte Segmenter-Grenze -> definiert 0 Pulse.
            std::mt19937 rng(7);
            auto p = iqtest::genPsk(rng, 4, 400, 8);
            std::vector<iqtest::cd> b(p.size());
            std::mt19937 r2(8);
            std::normal_distribution<double> g(0.0, 0.01);
            for (std::size_t i = 0; i < b.size(); ++i)
                b[i] = p[i] + iqtest::cd(g(r2), g(r2));
            check("hard-full-buffer", b, "");
        }
    }
    // 19. Parallelverarbeitung: identische Ergebnisse unabhaengig von der
    //     Threadanzahl (kanalisierte Pipeline und Channelizer).
    {
        // Puffer >= 32k mit mehreren Pulsen (aktiviert die Parallelpfade).
        std::mt19937 rng(99);
        iqtest::Recorder rec;
        rec.silence(60000);
        rec.add(iqtest::genPsk(rng, 4, 400, 8), 0.15, 20.0, 5000);
        rec.add(iqtest::genCw(rng, 3000), -0.20, 20.0, 20000);
        rec.add(iqtest::genFsk2(rng, 400, 8), 0.05, 20.0, 35000);
        rec.add(iqtest::genChirp(4000, 0.25, true), -0.05, 20.0, 50000);
        rec.silence(20000);
        const std::vector<iqtest::cd>& buf = rec.buffer();
        ++g_total;
        {
            iqclassify::ClassifierConfig c1;
            c1.threads = 1;
            iqclassify::ClassifierConfig c4;
            c4.threads = 4;
            iqclassify::ModulationClassifier f1(c1);
            iqclassify::ModulationClassifier f4(c4);
            const auto r1 = f1.classify(buf.data(), buf.size());
            const auto r4 = f4.classify(buf.data(), buf.size());
            bool ok = r1.size() == r4.size() && r1.size() == 4;
            for (std::size_t i = 0; ok && i < r1.size(); ++i) {
                ok = r1[i].modulation == r4[i].modulation &&
                     r1[i].startSampleFine == r4[i].startSampleFine &&
                     r1[i].numSamplesFine == r4[i].numSamplesFine &&
                     r1[i].centerFreqRefined == r4[i].centerFreqRefined;
            }
            if (ok) {
                ++g_ok;
                std::printf("[OK ] %-24s threads=1 == threads=4 (%zu Pulse)\n",
                            "par-identical", r1.size());
            } else {
                std::printf("[FAIL] %-24s n1=%zu n4=%zu\n", "par-identical",
                            r1.size(), r4.size());
            }
        }
        ++g_total;
        {
            iqclassify::ClassifierConfig c1;
            c1.threads = 1;
            iqclassify::ClassifierConfig c4;
            c4.threads = 4;
            iqclassify::Channelizer z1(c1);
            iqclassify::Channelizer z4(c4);
            const auto a = z1.channelize(buf.data(), buf.size(), 1);
            const auto b = z4.channelize(buf.data(), buf.size(), 1);
            bool ok = a.size() == b.size() && a.size() >= 1;
            for (std::size_t i = 0; ok && i < a.size(); ++i)
                ok = a[i].centerNorm == b[i].centerNorm &&
                     a[i].y.size() == b[i].y.size();
            if (ok) {
                ++g_ok;
                std::printf("[OK ] %-24s channelize seriell == parallel (%zu Kanaele)\n",
                            "par-channelize", a.size());
            } else {
                std::printf("[FAIL] %-24s n1=%zu n4=%zu\n", "par-channelize",
                            a.size(), b.size());
            }
        }
    }
    // 20. Sehr kurze Pulse (~180-Sample-Puffer, 13 BPSK-Bit bei sps=8):
    //     automatisches Upsampling des Basisband-Slices + shortPulseProfile.
    //     Default-Profil bleibt auf laengere Pulse kalibriert (0 Pulse).
    {
        // kind: 0 = PSK(m), 1 = FSK2, 2 = CW
        auto checkShort = [&](const char* name, int seed, int kind, int m,
                              const char* expectMod, double fcTrue) {  // expectMod may be nullptr
            ++g_total;
            std::mt19937 rng(seed);
            iqtest::Recorder rec;
            rec.silence(20);
            if (kind == 2) {
                rec.add(iqtest::genCw(rng, 120), fcTrue, 20.0);
            } else if (kind == 1) {
                rec.add(iqtest::genFsk2(rng, 13, 8), fcTrue, 20.0);
            } else {
                rec.add(iqtest::genPsk(rng, m, 13, 8), fcTrue, 20.0);
            }
            rec.silence(24);
            const auto& buf = rec.buffer();
            iqclassify::ClassifierConfig cfg =
                iqclassify::ClassifierConfig::shortPulseProfile();
            iqclassify::ModulationClassifier clf(cfg);
            const auto res = clf.classify(buf.data(), buf.size());
            // Default-Profil: minPulseLen=400 -> kurzer Puls wird nicht erwartet
            iqclassify::ModulationClassifier clfDef{iqclassify::ClassifierConfig()};
            const auto resDef =
                clfDef.classify(buf.data(), buf.size());
            const double fcExp = fcTrue;
            bool ok = res.size() == 1 && resDef.empty();
            if (ok) {
                const auto& r = res[0];
                // expectMod == nullptr: nur Detektion + Frequenzlage pruefen
                // (bei 13 Symbolen ist die Feinklasse PSK/QAM-Nachbarn).
                ok = (expectMod == nullptr ||
                      std::string(iqclassify::toString(r.modulation)) ==
                          expectMod) &&
                     cycDist(r.centerFreqRefined, fcExp) < 0.02 &&
                     r.startSampleFine < 156 &&
                     r.startSampleFine + r.numSamplesFine > 20;
            }
            if (ok) {
                ++g_ok;
                std::printf("[OK ] %-24s n=%zu -> %s fc=%.4f @%zu+%zu\n", name,
                            buf.size(),
                            iqclassify::toString(res[0].modulation),
                            res[0].centerFreqRefined, res[0].startSampleFine,
                            res[0].numSamplesFine);
            } else {
                std::printf("[FAIL] %-24s n=%zu nRes=%zu nDef=%zu", name,
                            buf.size(), res.size(), resDef.size());
                for (const auto& r : res)
                    std::printf(" %s(fc=%.4f @%zu+%zu)",
                                iqclassify::toString(r.modulation),
                                r.centerFreqRefined, r.startSampleFine,
                                r.numSamplesFine);
                std::printf("\n");
            }
        };
        // BPSK 13 Bit: Detektion + Frequenzlage; die Feinklassifikation bei
        // nur 13 Symbolen ist grenzwertig (PSK/QAM-Nachbarn), daher wird nur
        // die Detektion und Lokalisierung hart geprueft.
        ++g_total;
        {
            bool allDetected = true;
            double fcErr = 0.0;
            for (int seed : {123, 7, 42}) {
                std::mt19937 rng(seed);
                iqtest::Recorder rec;
                rec.silence(20);
                rec.add(iqtest::genPsk(rng, 2, 13, 8), 0.13, 20.0);
                rec.silence(24);
                iqclassify::ClassifierConfig cfg =
                    iqclassify::ClassifierConfig::shortPulseProfile();
                iqclassify::ModulationClassifier clf(cfg);
                const auto res = clf.classify(rec.buffer().data(),
                                             rec.buffer().size());
                if (res.size() != 1) {
                    allDetected = false;
                    break;
                }
                fcErr = std::max(fcErr, cycDist(res[0].centerFreqRefined, 0.13));
                if (res[0].startSampleFine >= 156 ||
                    res[0].startSampleFine + res[0].numSamplesFine <= 20)
                    allDetected = false;
            }
            if (allDetected && fcErr < 0.02) {
                ++g_ok;
                std::printf("[OK ] %-24s 3 Seeds -> 1 Puls, fc=0.13+-%.4f\n",
                            "short-bpsk13", fcErr);
            } else {
                std::printf("[FAIL] %-24s detected=%d fcErr=%.4f\n",
                            "short-bpsk13", (int)allDetected, fcErr);
            }
        }
        checkShort("short-qpsk13", 5, 0, 4, nullptr, -0.10);
        // FSK2-Generator erzeugt zwei feste Frequenzen um fc; die
        // Mittenfrequenz liegt bei fc (Hub symmetrisch um fc).
        checkShort("short-fsk2-13", 6, 1, 0, "FSK2", 0.20);
        checkShort("short-cw120", 7, 2, 0, "Unmodulated", 0.30);
        // Upsampling explizit aus: Slice bleibt kurz, Detektion klappt ueber
        // das Profil, aber die Symbolanalyse hat weniger Samples zur Verfuegung.
        ++g_total;
        {
            std::mt19937 rng(123);
            iqtest::Recorder rec;
            rec.silence(20);
            rec.add(iqtest::genPsk(rng, 2, 13, 8), 0.13, 20.0);
            rec.silence(24);
            iqclassify::ClassifierConfig cfg =
                iqclassify::ClassifierConfig::shortPulseProfile();
            cfg.upsample = 1;
            iqclassify::ModulationClassifier clf(cfg);
            const auto res = clf.classify(rec.buffer().data(),
                                         rec.buffer().size());
            const bool ok = res.size() == 1 &&
                            cycDist(res[0].centerFreqRefined, 0.13) < 0.02;
            if (ok) {
                ++g_ok;
                std::printf("[OK ] %-24s upsample=1 -> %s fc=%.4f @%zu+%zu\n",
                            "short-noupsample",
                            iqclassify::toString(res[0].modulation),
                            res[0].centerFreqRefined, res[0].startSampleFine,
                            res[0].numSamplesFine);
            } else {
                std::printf("[FAIL] %-24s nRes=%zu\n", "short-noupsample",
                            res.size());
            }
        }
    }
    // 21. Frank-Codes (polyphase Radar-Code): Treppe der Momentanfrequenz.
    {
        // M=8, 20 dB und 15 dB, je 3 Seeds: genau 1 Puls, FrankCode, fc-Lage.
        for (double snr : {20.0, 15.0}) {
            ++g_total;
            int okc = 0;
            double fcErr = 0.0;
            for (int seed = 1; seed <= 3; ++seed) {
                std::mt19937 rng(seed * 10 + 8);
                iqtest::Recorder rec;
                rec.silence(2000);
                rec.add(iqtest::genFrank(rng, 8, 8), 0.15, snr);
                rec.silence(2000);
                iqclassify::ClassifierConfig cfg;
                iqclassify::ModulationClassifier clf(cfg);
                const auto res =
                    clf.classify(rec.buffer().data(), rec.buffer().size());
                if (res.size() == 1 &&
                    res[0].modulation == iqclassify::ModulationType::FrankCode) {
                    ++okc;
                    fcErr = std::max(fcErr, cycDist(res[0].centerFreqRefined, 0.15));
                }
            }
            if (okc == 3 && fcErr < 0.03) {
                ++g_ok;
                std::printf("[OK ] %-24s M=8 snr=%.0f: 3/3 FrankCode fcErr=%.4f\n",
                            "frank-M8", snr, fcErr);
            } else {
                std::printf("[FAIL] %-24s M=8 snr=%.0f: %d/3 fcErr=%.4f\n",
                            "frank-M8", snr, okc, fcErr);
            }
        }
        // M=16, 20 dB: mindestens ein FrankCode-Puls (das Kamm-Spektrum kann
        // bei hoeherer Ordnung in Subbaender zerfallen).
        {
            ++g_total;
            std::mt19937 rng(77);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::genFrank(rng, 16, 8), 0.15, 20.0);
            rec.silence(2000);
            iqclassify::ClassifierConfig cfg;
            iqclassify::ModulationClassifier clf(cfg);
            const auto res =
                clf.classify(rec.buffer().data(), rec.buffer().size());
            bool any = false;
            for (const auto& r : res)
                if (r.modulation == iqclassify::ModulationType::FrankCode)
                    any = true;
            if (any && !res.empty()) {
                ++g_ok;
                std::printf("[OK ] %-24s M=16 snr=20: %zu Pulse, mind. 1 FrankCode\n",
                            "frank-M16", res.size());
            } else {
                std::printf("[FAIL] %-24s M=16 snr=20: n=%zu\n", "frank-M16",
                            res.size());
                for (const auto& r : res) printPulse(r);
            }
        }
        // Mehrpuls: Frank + CW zeitlich getrennt in getrennten Baendern.
        {
            std::mt19937 rng(42);
            iqtest::Recorder rec;
            rec.silence(3000);
            rec.add(iqtest::genFrank(rng, 8, 8), 0.15, 20.0);
            rec.silence(800);
            rec.add(iqtest::genCw(rng, 4000), -0.35, 20.0);
            rec.silence(3000);
            scenario("frank-multi-cw", rec.buffer(), "FrankCode/Unmodulated");
        }
        // Analyse-API: Ordnung, Code-Laenge, Chip-Rate, R^2, Code-Phasen.
        {
            ++g_total;
            std::mt19937 rng(11);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::genFrank(rng, 8, 8), 0.15, 20.0);
            rec.silence(2000);
            iqclassify::ClassifierConfig cfg;
            iqclassify::ModulationClassifier clf(cfg);
            const auto res =
                clf.classify(rec.buffer().data(), rec.buffer().size());
            bool ok = res.size() == 1 &&
                      res[0].modulation == iqclassify::ModulationType::FrankCode;
            iqclassify::FrankParams fp;
            if (ok) {
                fp = clf.analyzeFrank(rec.buffer().data(), rec.buffer().size(),
                                      res[0]);
                ok = fp.valid && fp.order >= 3 && fp.order <= 16 &&
                     fp.codeLength ==
                         static_cast<std::size_t>(fp.order) * fp.order &&
                     fp.r2 > 0.9 && fp.chipRateNorm > 0.01 &&
                     fp.chipRateNorm < 0.5 && fp.codePhases.size() == fp.codeLength;
            }
            if (ok) {
                ++g_ok;
                std::printf("[OK ] %-24s M=8: order=%d N=%zu chipRate=%.4f r2=%.3f\n",
                            "frank-analyze", fp.order, fp.codeLength,
                            fp.chipRateNorm, fp.r2);
            } else {
                std::printf("[FAIL] %-24s nRes=%zu valid=%d order=%d r2=%.3f\n",
                            "frank-analyze", res.size(), (int)fp.valid, fp.order,
                            fp.r2);
            }
        }
        // Negativ: Chirp und FSK2 duerfen nicht als FrankCode durchgehen
        // (wird zusaetzlich durch die gesamte uebrige Suite abgesichert).
        {
            std::mt19937 rng(5);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::genChirp(8192, 0.25, true), 0.10, 20.0);
            rec.silence(2000);
            scenario("frank-neg-chirp", rec.buffer(), "Chirp");
        }
        {
            std::mt19937 rng(6);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::genFsk2(rng, 1024, 8), 0.10, 20.0);
            rec.silence(2000);
            scenario("frank-neg-fsk2", rec.buffer(), "FSK2");
        }
    }
    // 22. P-Codes (P1..P4, polyphase Radar-Codes anknuepfend an Frank):
    // P1/P2 -> PCode mit Subtyp/Ordnung, P3/P4 -> Chirp (P3 gefaltet).
    {
        // P1/P2, M=8, 20 dB: 3 Seeds je Subtyp -> genau 1 Puls PCode,
        // fc-Lage, analyzePcode: Subtyp (1=P1, 2=P2), Ordnung 8, N=64.
        for (int p = 1; p <= 2; ++p) {
            ++g_total;
            int okc = 0, subOk = 0;
            double fcErr = 0.0;
            for (int seed = 1; seed <= 3; ++seed) {
                std::mt19937 rng(500 + (p - 1) * 10 + seed);
                iqtest::Recorder rec;
                rec.silence(2000);
                rec.add(iqtest::genPcode(rng, p, 8, 8), 0.15, 20.0);
                rec.silence(2000);
                iqclassify::ClassifierConfig cfg;
                iqclassify::ModulationClassifier clf(cfg);
                const auto res =
                    clf.classify(rec.buffer().data(), rec.buffer().size());
                if (res.size() == 1 &&
                    res[0].modulation == iqclassify::ModulationType::PCode) {
                    ++okc;
                    fcErr = std::max(fcErr,
                                     cycDist(res[0].centerFreqRefined, 0.15));
                    const auto pp = clf.analyzePcode(
                        rec.buffer().data(), rec.buffer().size(), res[0]);
                    if (pp.valid && pp.subtype == p && pp.order == 8 &&
                        pp.codeLength == 64 && pp.chipRateNorm > 0.05 &&
                        pp.chipRateNorm < 0.5 &&
                        pp.codePhases.size() == pp.codeLength)
                        ++subOk;
                }
            }
            if (okc == 3 && subOk == 3 && fcErr < 0.03) {
                ++g_ok;
                std::printf("[OK ] %-24s P%d M=8 snr=20: 3/3 PCode+sub "
                            "M=8 fcErr=%.4f\n",
                            p == 1 ? "pcode-P1-M8" : "pcode-P2-M8", p, fcErr);
            } else {
                std::printf("[FAIL] %-24s P%d M=8 snr=20: %d/3 sub=%d "
                            "fcErr=%.4f\n",
                            p == 1 ? "pcode-P1-M8" : "pcode-P2-M8", p, okc,
                            subOk, fcErr);
            }
        }
        // P1/P2, M=8, 15 dB: nur Label PCode (Subtyp bei 15 dB nicht
        // zuverlaessig bestimmbar).
        for (int p = 1; p <= 2; ++p) {
            ++g_total;
            int okc = 0;
            for (int seed = 1; seed <= 3; ++seed) {
                std::mt19937 rng(500 + (p - 1) * 10 + seed);
                iqtest::Recorder rec;
                rec.silence(2000);
                rec.add(iqtest::genPcode(rng, p, 8, 8), 0.15, 15.0);
                rec.silence(2000);
                iqclassify::ClassifierConfig cfg;
                iqclassify::ModulationClassifier clf(cfg);
                const auto res =
                    clf.classify(rec.buffer().data(), rec.buffer().size());
                if (res.size() == 1 &&
                    res[0].modulation == iqclassify::ModulationType::PCode)
                    ++okc;
            }
            if (okc == 3) {
                ++g_ok;
                std::printf("[OK ] %-24s P%d M=8 snr=15: 3/3 PCode\n",
                            p == 1 ? "pcode-P1-M8-15" : "pcode-P2-M8-15", p);
            } else {
                std::printf("[FAIL] %-24s P%d M=8 snr=15: %d/3\n",
                            p == 1 ? "pcode-P1-M8-15" : "pcode-P2-M8-15", p,
                            okc);
            }
        }
        // P1/P2 mit M=16: Ordnung und Subtyp aus analyzePcode.
        for (int p = 1; p <= 2; ++p) {
            ++g_total;
            std::mt19937 rng(80 + p - 1);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::genPcode(rng, p, 16, 8), 0.15, 20.0);
            rec.silence(2000);
            iqclassify::ClassifierConfig cfg;
            iqclassify::ModulationClassifier clf(cfg);
            const auto res =
                clf.classify(rec.buffer().data(), rec.buffer().size());
            bool ok = res.size() == 1 &&
                      res[0].modulation == iqclassify::ModulationType::PCode;
            iqclassify::PcodeParams pp;
            if (ok) {
                pp = clf.analyzePcode(rec.buffer().data(), rec.buffer().size(),
                                      res[0]);
                ok = pp.valid && pp.subtype == p && pp.order == 16 &&
                     pp.codeLength == 256 &&
                     pp.codePhases.size() == pp.codeLength;
            }
            if (ok) {
                ++g_ok;
                std::printf("[OK ] %-24s P%d M=16: sub=%d order=%d N=%zu\n",
                            p == 1 ? "pcode-P1-M16" : "pcode-P2-M16", p,
                            pp.subtype, pp.order, pp.codeLength);
            } else {
                std::printf("[FAIL] %-24s P%d M=16: nRes=%zu valid=%d "
                            "sub=%d order=%d\n",
                            p == 1 ? "pcode-P1-M16" : "pcode-P2-M16", p,
                            res.size(), (int)pp.valid, pp.subtype, pp.order);
            }
        }
        // P3/P4 sind lineare Chirps der Laenge M (P3 erscheint durch die
        // Faltung am Chip-Rand als Saegezahn -> gefalteter Chirp).
        {
            std::mt19937 rng(70);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::genPcode(rng, 3, 64, 8), 0.15, 20.0);
            rec.silence(2000);
            scenario("pcode-P3-chirp", rec.buffer(), "Chirp");
        }
        {
            std::mt19937 rng(71);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::genPcode(rng, 4, 64, 8), 0.15, 20.0);
            rec.silence(2000);
            scenario("pcode-P4-chirp", rec.buffer(), "Chirp");
        }
        {
            std::mt19937 rng(72);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::genPcode(rng, 3, 64, 8), 0.15, 15.0);
            rec.silence(2000);
            scenario("pcode-P3-chirp-15", rec.buffer(), "Chirp");
        }
        // Negativ: FSK2 darf nicht als PCode durchgehen.
        {
            std::mt19937 rng(7);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::genFsk2(rng, 1024, 8), 0.10, 20.0);
            rec.silence(2000);
            scenario("pcode-neg-fsk2", rec.buffer(), "FSK2");
        }
    }
    // 23. Barker-Codes: BPSK-Pulse mit Barker-Folge (7/11/13, wiederholt)
    // werden als BarkerCode fein-klassifiziert; analyzeBarker liefert
    // Code, Wiederholungen und Chip-Rate.
    {
        // Barker13 x8, 3 Seeds: genau 1 Puls BarkerCode, Code == Barker13.
        {
            ++g_total;
            int okc = 0;
            for (int seed : {100, 101, 104}) {
                std::mt19937 rng(seed);
                iqtest::Recorder rec;
                rec.silence(2000);
                rec.add(iqtest::genBarker(rng, 13, 8, 8), 0.15, 20.0);
                rec.silence(2000);
                iqclassify::ClassifierConfig cfg;
                iqclassify::ModulationClassifier clf(cfg);
                const auto res =
                    clf.classify(rec.buffer().data(), rec.buffer().size());
                if (res.size() == 1 &&
                    res[0].modulation ==
                        iqclassify::ModulationType::BarkerCode) {
                    const auto bp = clf.analyzeBarker(
                        rec.buffer().data(), rec.buffer().size(), res[0]);
                    const std::vector<int>& b13 = iqtest::barkerSeq(13);
                    const bool codeOk = bp.valid && bp.length == 13 &&
                                        bp.code == b13 && bp.repeats >= 4 &&
                                        bp.sps > 6.0 && bp.sps < 10.0;
                    if (codeOk) ++okc;
                }
            }
            if (okc == 3) {
                ++g_ok;
                std::printf("[OK ] %-24s 3/3 BarkerCode len=13 code ok\n",
                            "barker-13");
            } else {
                std::printf("[FAIL] %-24s %d/3 BarkerCode len=13\n",
                            "barker-13", okc);
            }
        }
        // Barker11 x5: BarkerCode mit Code == Barker11.
        {
            ++g_total;
            std::mt19937 rng(415);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::genBarker(rng, 11, 8, 5), 0.15, 20.0);
            rec.silence(2000);
            iqclassify::ClassifierConfig cfg;
            iqclassify::ModulationClassifier clf(cfg);
            const auto res =
                clf.classify(rec.buffer().data(), rec.buffer().size());
            bool ok = res.size() == 1 &&
                      res[0].modulation ==
                          iqclassify::ModulationType::BarkerCode;
            if (ok) {
                const auto bp = clf.analyzeBarker(rec.buffer().data(),
                                                  rec.buffer().size(), res[0]);
                ok = bp.valid && bp.length == 11 &&
                     bp.code == iqtest::barkerSeq(11);
            }
            if (ok) {
                ++g_ok;
                std::printf("[OK ] %-24s BarkerCode len=11 code ok\n",
                            "barker-11");
            } else {
                std::printf("[FAIL] %-24s nRes=%zu\n", "barker-11", res.size());
                for (const auto& r : res) printPulse(r);
            }
        }
        // Barker7 x5: Label BarkerCode.
        {
            std::mt19937 rng(475);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::genBarker(rng, 7, 8, 5), 0.30, 20.0);
            rec.silence(2000);
            scenario("barker-7", rec.buffer(), "BarkerCode");
        }
        // Negativ: zufaelliger BPSK-Puls (104 Symbole) darf nie BarkerCode
        // werden; analyzeBarker auf einem BPSK-Puls ist invalid.
        {
            ++g_total;
            int okc = 0;
            for (int seed = 60; seed <= 63; ++seed) {
                std::mt19937 rng(seed);
                iqtest::Recorder rec;
                rec.silence(2000);
                rec.add(iqtest::genPsk(rng, 2, 104, 8), 0.15, 20.0);
                rec.silence(2000);
                iqclassify::ClassifierConfig cfg;
                iqclassify::ModulationClassifier clf(cfg);
                const auto res =
                    clf.classify(rec.buffer().data(), rec.buffer().size());
                bool ok = res.size() == 1 &&
                          res[0].modulation == iqclassify::ModulationType::BPSK;
                if (ok) {
                    const auto bp = clf.analyzeBarker(
                        rec.buffer().data(), rec.buffer().size(), res[0]);
                    ok = !bp.valid;
                }
                if (ok) ++okc;
            }
            if (okc == 4) {
                ++g_ok;
                std::printf("[OK ] %-24s 4/4 BPSK, kein BarkerCode\n",
                            "barker-neg-bpsk");
            } else {
                std::printf("[FAIL] %-24s %d/4\n", "barker-neg-bpsk", okc);
            }
        }
    }
    // 24. Chirp bei stark verrauschter Momentanfrequenz (niedriges SNR):
    //     Der Chirp-Fit laeuft auf der geglaetteten f_inst (finstSm,
    //     gleitendes Mittel ~n/32), der Hub wird zusaetzlich absolut
    //     geprueft (chirpSweepAbs), damit Chirps auch dann erkannt werden,
    //     wenn das Band die ganze Segmentbreite umfasst (Fallback-Band).
    {
        for (int upI = 0; upI < 2; ++upI) {
            const bool up = upI == 0;
            for (double bw : {0.10, 0.25, 0.40}) {
                for (double snr : {2.0, 0.0}) {
                    for (int seed = 1; seed <= 3; ++seed) {
                        char name[64];
                        std::snprintf(name, sizeof(name),
                                      "lowsnr-chirp-%s-bw%.2f-%ddB-s%d",
                                      up ? "up" : "dn", bw,
                                      static_cast<int>(snr), seed);
                        std::mt19937 rng(900 + seed);
                        iqtest::Recorder rec;
                        rec.silence(2000);
                        rec.add(iqtest::genChirp(4000, bw, up), -0.10, snr);
                        rec.silence(2000);
                        scenario(name, rec.buffer(), "Chirp");
                    }
                }
            }
        }
        // breiter Chirp (bw=0.40) noch bei -2 dB (alle Seeds Chirp)
        for (int seed = 1; seed <= 3; ++seed) {
            char name[64];
            std::snprintf(name, sizeof(name), "lowsnr-chirp-bw0.40--2dB-s%d",
                          seed);
            std::mt19937 rng(900 + seed);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::genChirp(4000, 0.40, true), -0.10, -2.0);
            rec.silence(2000);
            scenario(name, rec.buffer(), "Chirp");
        }
        // Negativ: FSK2 und reines Rauschen bei 0 dB duerfen nicht als
        // Chirp durchgehen (kein Puls mit Label Chirp).
        for (int seed = 1; seed <= 3; ++seed) {
            ++g_total;
            std::mt19937 rng(950 + seed);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::genFsk2(rng, 1024, 8), 0.10, 0.0);
            rec.silence(2000);
            iqclassify::ClassifierConfig cfg;
            iqclassify::ModulationClassifier clf(cfg);
            const auto res = clf.classify(rec.buffer().data(), rec.buffer().size());
            bool noChirp = true;
            for (const auto& r : res)
                if (r.modulation == iqclassify::ModulationType::Chirp)
                    noChirp = false;
            if (noChirp) {
                ++g_ok;
                std::printf("[OK ] %-24s s%d: kein Chirp (n=%zu)\n",
                            "chirp-neg-fsk2-0dB", seed, res.size());
            } else {
                std::printf("[FAIL] %-24s s%d: FSK2 als Chirp\n",
                            "chirp-neg-fsk2-0dB", seed);
                for (const auto& r : res) printPulse(r);
            }
        }
        for (int seed = 1; seed <= 2; ++seed) {
            ++g_total;
            std::mt19937 rng(980 + seed);
            iqtest::Recorder rec;
            rec.silence(4000);
            std::normal_distribution<double> nd(0.0, 1.0);
            std::vector<iqtest::cd> noise(8000);
            for (auto& v : noise) v = iqtest::cd(nd(rng), nd(rng));
            rec.add(noise, 0.0, 1000.0);
            rec.silence(2000);
            iqclassify::ClassifierConfig cfg;
            iqclassify::ModulationClassifier clf(cfg);
            const auto res = clf.classify(rec.buffer().data(), rec.buffer().size());
            bool noChirp = true;
            for (const auto& r : res)
                if (r.modulation == iqclassify::ModulationType::Chirp)
                    noChirp = false;
            if (noChirp) {
                ++g_ok;
                std::printf("[OK ] %-24s s%d: kein Chirp (n=%zu)\n",
                            "chirp-neg-noise", seed, res.size());
            } else {
                std::printf("[FAIL] %-24s s%d: Rauschen als Chirp\n",
                            "chirp-neg-noise", seed);
                for (const auto& r : res) printPulse(r);
            }
        }
    }
    // 25. Chirp mit gestoerter Momentanfrequenz - der Praxisfall.
    //     Ein Chirp ist in echten Aufnahmen selten "sauber":
    //       - Phasen-Entpackungsspruenge (ADC-Dropout, sehr steiler Sweep,
    //         niedriges SNR) erzeugen Ein-Sample-Ausreisser in f_inst,
    //       - Frequenz-Einbrueche (Kerbfilter, kurze Stoerung) lassen die
    //         Phase kurz rueckwaerts laufen,
    //       - Amplituden-Notches (Interferenz-Ausloeschung, Fading) machen die
    //         Phase fuer einige Samples unbrauchbar,
    //       - Aussetzer (Blanking) nehmen dem Puls Energie weg,
    //       - Oszillator-Phasenrauschen verrauscht f_inst ueber den ganzen Puls.
    //     Vor der Haertung kippten genau diese Faelle: der Ausreisser verbog
    //     die Gerade (R2 brach ein), der Aussetzer zerlegte den Puls in
    //     Fragmente (QAM256/Unknown/Chirp) und der Frequenz-Einbruch erzeugte
    //     einen zweiten Phantom-Puls (Chirp/Unknown).
    //
    //     Geprueft wird deshalb nicht nur das Label, sondern der ganze
    //     Ergebnisvertrag: genau EIN Puls, Label Chirp, robuste
    //     Fitqualitaet (R2 und Inlieranteil aus dem IRLS-Fit), Zeitlage im
    //     Puls und Mittenfrequenz auf 0.01 genau.
    {
        // Ein gestoerter Chirp-Puls: genau ein Puls, Label Chirp, robuste
        // Fitqualitaet, Zeitlage und Mittenfrequenz.
        // fcTol: Toleranz der Mittenfrequenz. Standard 0.01; bei fuenf
        // gleichzeitigen Stoerungen (mix) und 6 dB SNR verschiebt sich der
        // leistungsgewichtete Spektralschwerpunkt des Bandes messbar, weil
        // zerstoerte Samples fehlen - dort 0.02.
        auto disturbed = [&](const std::string& name,
                             const std::vector<iqtest::cd>& sig, double fc,
                             double snr, std::size_t trueLen,
                             double fcTol = 0.01) {
            ++g_total;
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(sig, fc, snr);
            rec.silence(2000);
            iqclassify::ClassifierConfig cfg;
            iqclassify::ModulationClassifier clf(cfg);
            const std::vector<iqclassify::PulseResult> res =
                clf.classify(rec.buffer().data(), rec.buffer().size());
            std::string why;
            bool ok = res.size() == 1;
            if (!ok) {
                why = "Pulszahl " + std::to_string(res.size());
            } else {
                const iqclassify::PulseResult& p = res[0];
                if (p.modulation != iqclassify::ModulationType::Chirp)
                    why = std::string("Label ") +
                          iqclassify::toString(p.modulation);
                else if (!(p.chirpR2 >= 0.5f))
                    why = "R2 " + std::to_string(p.chirpR2);
                // Der Inlieranteil sinkt mit dem Anteil zerstoerter Samples
                // (sechs Notches à 160 Samples in einem 4000-Sample-Puls
                // sind 24 % der Masse -> gemessen 0.76). Er wird hier als
                // Regressionsschwelle mitgeprueft, die Entscheidung selbst
                // verlangt tChirpInliers = 0.70.
                else if (!(p.chirpInliers >= 0.6f))
                    why = "Inlier " + std::to_string(p.chirpInliers);
                else if (cycDist(p.centerFreqRefined, fc) > fcTol)
                    why = "fc " + std::to_string(p.centerFreqRefined);
                // Lage: der gemeldete Puls muss den wahren Puls zum
                // Grossteil abdecken und darf nicht deutlich ueber ihn
                // hinauslaufen. Geprueft wird die grobe (Segment-/Crop-)Lage:
                // bei einem breiten Sweep schneidet die Bandmaske die
                // Raender ab, an denen der Sweep nur wenige Samples
                // verweilt - der gemeldete Puls beginnt dann legitim etwas
                // spaeter als der gesendete. Die feine Lage ist ohnehin eine
                // Huellkurven-Schwelle und liegt bei Aussetzern innerhalb des
                // Pulses.
                else if (p.startSample + p.numSamples <= 2000 ||
                         p.startSample >= 2000 + trueLen)
                    why = "Lage ausserhalb " + std::to_string(p.startSample) +
                          "+" + std::to_string(p.numSamples);
                else if (p.numSamples < trueLen / 2)
                    why = "Laenge " + std::to_string(p.numSamples);
                ok = why.empty();
            }
            if (ok) {
                ++g_ok;
                std::printf("[OK ] %-32s Chirp, 1 Puls\n", name.c_str());
            } else {
                std::printf("[FAIL] %-32s want=Chirp/1 Puls (%s)\n",
                            name.c_str(), why.c_str());
                for (const auto& r : res) printPulse(r);
            }
        };
        char nm[96];
        for (double bw : {0.10, 0.25}) {
            for (double snr : {20.0, 10.0, 6.0}) {
                for (int seed = 1; seed <= 2; ++seed) {
                    const std::size_t len = 4000;
                    const std::string tag = std::to_string(seed);
                    std::mt19937 r(2400 + seed);
                    const std::vector<iqtest::cd> base =
                        iqtest::genChirp(len, bw, true);
                    std::snprintf(nm, sizeof(nm),
                                  "dis-slips3-bw%.2f-%ddB-s%s", bw,
                                  static_cast<int>(snr), tag.c_str());
                    disturbed(nm, iqtest::addPhaseSlips(r, base, 3), -0.10,
                              snr, len);
                    std::snprintf(nm, sizeof(nm),
                                  "dis-slips6-bw%.2f-%ddB-s%s", bw,
                                  static_cast<int>(snr), tag.c_str());
                    disturbed(nm, iqtest::addPhaseSlips(r, base, 6), -0.10,
                              snr, len);
                    std::snprintf(nm, sizeof(nm),
                                  "dis-notch3-bw%.2f-%ddB-s%s", bw,
                                  static_cast<int>(snr), tag.c_str());
                    disturbed(nm, iqtest::applyNotches(r, base, 3, 0.01, 120),
                              -0.10, snr, len);
                    std::snprintf(nm, sizeof(nm),
                                  "dis-notch6-bw%.2f-%ddB-s%s", bw,
                                  static_cast<int>(snr), tag.c_str());
                    disturbed(nm,
                              iqtest::applyNotches(r, base, 6, 0.003, 160),
                              -0.10, snr, len);
                    std::snprintf(nm, sizeof(nm),
                                  "dis-hole150-bw%.2f-%ddB-s%s", bw,
                                  static_cast<int>(snr), tag.c_str());
                    disturbed(nm, iqtest::addHoles(r, base, 1, 150), -0.10,
                              snr, len);
                    std::snprintf(nm, sizeof(nm),
                                  "dis-hole2x220-bw%.2f-%ddB-s%s", bw,
                                  static_cast<int>(snr), tag.c_str());
                    disturbed(nm, iqtest::addHoles(r, base, 2, 220), -0.10,
                              snr, len);
                    std::snprintf(nm, sizeof(nm),
                                  "dis-dip2-bw%.2f-%ddB-s%s", bw,
                                  static_cast<int>(snr), tag.c_str());
                    disturbed(nm,
                              iqtest::addFreqDips(r, base, 2, 0.35, 60),
                              -0.10, snr, len);
                    std::snprintf(nm, sizeof(nm),
                                  "dis-dip4-bw%.2f-%ddB-s%s", bw,
                                  static_cast<int>(snr), tag.c_str());
                    disturbed(nm,
                              iqtest::addFreqDips(r, base, 4, 0.25, 80),
                              -0.10, snr, len);
                    std::snprintf(nm, sizeof(nm),
                                  "dis-pn0.2-bw%.2f-%ddB-s%s", bw,
                                  static_cast<int>(snr), tag.c_str());
                    disturbed(nm, iqtest::addPhaseNoise(r, base, 0.2), -0.10,
                              snr, len);
                    std::snprintf(nm, sizeof(nm),
                                  "dis-pn0.35-bw%.2f-%ddB-s%s", bw,
                                  static_cast<int>(snr), tag.c_str());
                    disturbed(nm, iqtest::addPhaseNoise(r, base, 0.35), -0.10,
                              snr, len);
                    // Kombination: Spruenge + Einbrueche + Notch + Rauschen.
                    std::vector<iqtest::cd> mixSig = iqtest::addPhaseSlips(
                        r, base, 2);
                    mixSig = iqtest::addFreqDips(r, mixSig, 2, 0.25, 60);
                    mixSig = iqtest::applyNotches(r, mixSig, 2, 0.01, 120);
                    mixSig = iqtest::addPhaseNoise(r, mixSig, 0.2);
                    std::snprintf(nm, sizeof(nm),
                                  "dis-mix-bw%.2f-%ddB-s%s", bw,
                                  static_cast<int>(snr), tag.c_str());
                    disturbed(nm, mixSig, -0.10, snr, len, 0.02);
                }
            }
        }
        // Breite Sweeps (bw 0.40) mit Aussetzern und Einbruechen: hier
        // zerfiel die Emitter-Band im Max-Hold-Spektrum in zwei
        // frequenzbenachbarte Baender (Sweep-Bruecke der Banddetektion).
        // SNR 10 dB ist die dokumentierte Grenze fuer 0.40 breite Sweeps mit
        // Aussetzern: bei 6 dB reicht die PSD je Bin (0.40 breit -> rund
        // -26 dB je Bin bei 6 dB Gesamt-SNR) nicht mehr fuer eine stabile
        // Bandkante, ein Seed kippt dann auf QAM64 bzw. 0.02 im fc.
        for (double snr : {10.0}) {
            for (int seed = 1; seed <= 2; ++seed) {
                const std::size_t len = 4000;
                const std::string tag = std::to_string(seed);
                std::mt19937 r(2500 + seed);
                const std::vector<iqtest::cd> base =
                    iqtest::genChirp(len, 0.40, true);
                std::snprintf(nm, sizeof(nm), "dis-wide-hole-bw.40-%ddB-s%s",
                              static_cast<int>(snr), tag.c_str());
                disturbed(nm, iqtest::addHoles(r, base, 1, 150), 0.10, snr,
                          len);
                std::snprintf(nm, sizeof(nm), "dis-wide-notch-bw.40-%ddB-s%s",
                              static_cast<int>(snr), tag.c_str());
                disturbed(nm, iqtest::applyNotches(r, base, 6, 0.003, 160),
                          0.10, snr, len);
                std::snprintf(nm, sizeof(nm), "dis-wide-dip-bw.40-%ddB-s%s",
                              static_cast<int>(snr), tag.c_str());
                disturbed(nm, iqtest::addFreqDips(r, base, 2, 0.35, 60), 0.10,
                          snr, len);
            }
        }

        // Negativfall 1: ein FSK2-Puls mit denselben Einbruechen ist kein
        // Chirp. Der robuste Fit mit Inlieranteil muss das leisten, obwohl
        // die Ausreisser der Einbrueche die Gerade verzerren koennten.
        for (int seed = 1; seed <= 3; ++seed) {
            for (double snr : {20.0, 10.0}) {
                ++g_total;
                std::mt19937 r(2600 + seed);
                std::vector<iqtest::cd> sig =
                    iqtest::genFsk2(r, 512, 8);
                sig = iqtest::addFreqDips(r, sig, 3, 0.25, 60);
                iqtest::Recorder rec;
                rec.silence(2000);
                rec.add(sig, 0.05, snr);
                rec.silence(2000);
                iqclassify::ClassifierConfig cfg;
                iqclassify::ModulationClassifier clf(cfg);
                const std::vector<iqclassify::PulseResult> res =
                    clf.classify(rec.buffer().data(), rec.buffer().size());
                bool noChirp = true;
                for (const auto& p : res)
                    if (p.modulation == iqclassify::ModulationType::Chirp)
                        noChirp = false;
                if (noChirp) {
                    ++g_ok;
                    std::printf("[OK ] %-32s s%d %ddB: kein Chirp\n",
                                "dis-neg-fsk2", seed,
                                static_cast<int>(snr));
                } else {
                    std::printf("[FAIL] %-32s s%d %ddB: als Chirp gemeldet\n",
                                "dis-neg-fsk2", seed,
                                static_cast<int>(snr));
                    for (const auto& p : res) printPulse(p);
                }
            }
        }
        // Negativfall 2: eine echte Nebenemission darf nicht verschwinden.
        // Ein gestoerter Chirp (mit Einbruechen) und ein zeitgleicher,
        // gleich langer CW-Traeger in einem anderen Band sind zwei Emitter -
        // die Nachbearbeitung (nestedSuppress) darf den CW nicht als
        // Splatter verwerfen, weil er weder kuerzer noch verschachtelt ist.
        for (int seed = 1; seed <= 2; ++seed) {
            ++g_total;
            std::mt19937 r(2700 + seed);
            std::vector<iqtest::cd> chirp =
                iqtest::genChirp(4000, 0.10, true);
            chirp = iqtest::addFreqDips(r, chirp, 2, 0.35, 60);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(chirp, -0.10, 20.0, 2000);
            rec.add(iqtest::genCw(r, 4000), 0.20, 20.0, 2000);
            rec.silence(2000);
            iqclassify::ClassifierConfig cfg;
            iqclassify::ModulationClassifier clf(cfg);
            const std::vector<iqclassify::PulseResult> res =
                clf.classify(rec.buffer().data(), rec.buffer().size());
            std::vector<std::string> labels;
            for (const auto& p : res)
                labels.push_back(iqclassify::toString(p.modulation));
            std::vector<std::string> want = {"Chirp", "Unmodulated"};
            std::vector<std::string> got = labels;
            std::sort(want.begin(), want.end());
            std::sort(got.begin(), got.end());
            const bool ok = got == want;
            if (ok) {
                ++g_ok;
                std::printf("[OK ] %-32s s%d: %s\n", "dis-neg-neighbour", seed,
                            joinLabels(labels).c_str());
            } else {
                std::printf("[FAIL] %-32s s%d: want=Chirp/Unmodulated got=%s\n",
                            "dis-neg-neighbour", seed,
                            joinLabels(labels).c_str());
                for (const auto& p : res) printPulse(p);
            }
        }

        // 25b. Robuster Geradenfit selbst (robustLineFit): Ausreisser duerfen
        //      Steigung und Guete nicht verbiegen, ein Zwei-Ton-Verlauf muss
        //      einen niedrigen Inlieranteil liefern. Das ist die Annahme, auf
        //      der die ganze Chirp-Entscheidung aufsetzt.
        {
            ++g_total;
            const std::size_t n = 401;
            std::vector<double> x(n), y(n), w(n, 1.0);
            for (std::size_t i = 0; i < n; ++i) {
                x[i] = static_cast<double>(i);
                y[i] = 0.001 * static_cast<double>(i) + 0.30;
                if (i % 5 == 0) y[i] += 0.70;  // 20 % Ausreisser
            }
            const iqclassify::detail::RobustLine rl =
                iqclassify::detail::robustLineFit(x.data(), y.data(),
                                                 w.data(), n);
            const bool ok = std::abs(rl.slope - 0.001) < 1e-9 &&
                            std::abs(rl.intercept - 0.30) < 1e-6 &&
                            rl.r2 > 0.99 && rl.inlierFrac > 0.70 &&
                            rl.inlierFrac < 0.86;
            if (ok) {
                ++g_ok;
                std::printf("[OK ] %-32s slope=%.6f R2=%.4f in=%.2f\n",
                            "robustLine-outliers", rl.slope, rl.r2,
                            rl.inlierFrac);
            } else {
                std::printf("[FAIL] %-32s slope=%.6f ic=%.4f R2=%.4f in=%.2f\n",
                            "robustLine-outliers", rl.slope, rl.intercept,
                            rl.r2, rl.inlierFrac);
            }
        }
        {
            ++g_total;
            const std::size_t n = 400;
            std::vector<double> x(n), y(n), w(n, 1.0);
            for (std::size_t i = 0; i < n; ++i) {
                x[i] = static_cast<double>(i);
                // Zwei-Ton-Verlauf wie bei FSK2: zwei Lagen, je 50 %.
                y[i] = (i / 50) % 2 == 0 ? -0.05 : 0.05;
            }
            const iqclassify::detail::RobustLine rl =
                iqclassify::detail::robustLineFit(x.data(), y.data(),
                                                 w.data(), n);
            // Erwartung (gemessen): der robuste Fit sieht die Zwei-Lagen-
            // Streuung als "normale" Skala an, der Inlieranteil bleibt also
            // hoch - die Trennung gegen FSK2 leistet das R^2. Wichtig ist,
            // dass dieser Wert die Chirp-Schwelle (0.55) klar verfehlt.
            const bool ok = rl.r2 < 0.55;
            if (ok) {
                ++g_ok;
                std::printf("[OK ] %-32s R2=%.3f in=%.2f (kein Chirp)\n",
                            "robustLine-twotone", rl.r2, rl.inlierFrac);
            } else {
                std::printf("[FAIL] %-32s R2=%.3f (zu hoch)\n",
                            "robustLine-twotone", rl.r2);
            }
        }
    }
    // 26. Stark gestoerte Pulse der Standardklassen (Hardware und Kanal).
    //     Rauschen allein ist der harmloseste Stoerfall. In einer echten
    //     Empfaengerkette kommen dazu:
    //       - Clip 2 (6 dB Crest): ADC-Aussteuerung, Saettigung im LNA,
    //       - Clip 1 (0 dB Crest): harte Begrenzung (AGC-Regelschleife im
    //         Anschlag), erzeugt Harmonische und Intermodulation,
    //       - Kompression (AM/AM, Rapp-Modell): nichtlineare Endstufe,
    //       - Impulsstoerung (+10 dB, 4 Impulse): Zuendanlage, ESD, Schalten,
    //       - Ton-Stoerer (CW neben dem Puls): Nachbarkanal, unmodulierter
    //         Traeger, Leck des Lokaloszillators,
    //       - IQ-Imbalance (2 dB / 20 Grad): Analog-Frontend ohne Abgleich,
    //       - 3-Bit-Quantisierung: grober ADC oder digitaler Kanal,
    //       - Mehrweg (Echo -6 dB, 1 Symbol Verzoegerung): Boden/Gebaeude,
    //       - Frequenzdrift (linearer Hub ueber den Puls): Oszillator-
    //         einschwingen, Doppler-Rate.
    //
    //     Geprueft werden drei Stufen, abgestuft nach der Messung:
    //       (a) STABIL  - Label exakt. Diese Faelle sind bei 20 und 15 dB
    //                     ueber mehrere Seeds reproduzierbar.
    //       (b) STRUKTUR - Label darf abweichen (dokumentierte Grenze), der
    //                     Ergebnisvertrag muss aber halten: genau ein Puls,
    //                     plausible Mittenfrequenz und Bandbreite.
    //       (c) ZWEI EMITTER - ein Ton neben dem Puls ist ein zweiter Sender,
    //                     kein Splatter; er darf nicht verschwinden.
    //     Die gemessenen Quoten stehen in docs/TESTSZENARIEN.md,
    //     Abschnitt "Starke Stoerungen".
    {
        // Ein gestoerter Puls: Label exakt (a).
        auto exact = [&](const std::string& name,
                         const std::vector<iqtest::cd>& sig,
                         const char* expect) {
            ++g_total;
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(sig, -0.10, 20.0);
            rec.silence(2000);
            iqclassify::ClassifierConfig cfg;
            iqclassify::ModulationClassifier clf(cfg);
            const std::vector<iqclassify::PulseResult> res =
                clf.classify(rec.buffer().data(), rec.buffer().size());
            const std::string got =
                res.size() == 1 ? std::string(iqclassify::toString(
                                      res[0].modulation))
                                : "n=" + std::to_string(res.size());
            if (got == expect) {
                ++g_ok;
                std::printf("[OK ] %-24s expect=%-12s n=1\n", name.c_str(),
                            expect);
            } else {
                std::printf("[FAIL] %-24s expect=%-12s got=%-12s n=%zu\n",
                            name.c_str(), expect, got.c_str(), res.size());
                for (const auto& r : res) printPulse(r);
            }
        };
        // Ein gestoerter Puls, bei dem nur der Strukturvertrag geprueft wird
        // (b): genau ein Puls, |fc - trueFc| <= fcTol, 0 < bw <= 1.
        auto structure = [&](const std::string& name,
                             const std::vector<iqtest::cd>& sig,
                             double trueFc, double fcTol, const char* why) {
            ++g_total;
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(sig, trueFc, 20.0);
            rec.silence(2000);
            iqclassify::ClassifierConfig cfg;
            iqclassify::ModulationClassifier clf(cfg);
            const std::vector<iqclassify::PulseResult> res =
                clf.classify(rec.buffer().data(), rec.buffer().size());
            bool ok = res.size() == 1;
            if (ok) {
                ok = cycDist(res[0].centerFreqRefined, trueFc) <= fcTol &&
                     res[0].bandwidthNorm > 0.0f && res[0].bandwidthNorm <= 1.0f;
            }
            if (ok) {
                ++g_ok;
                std::printf("[OK ] %-24s Struktur: n=1 fc=%.4f (%s)\n",
                            name.c_str(),
                            static_cast<double>(res[0].centerFreqRefined), why);
            } else {
                std::printf("[FAIL] %-24s Struktur: n=%zu (%s)\n", name.c_str(),
                            res.size(), why);
                for (const auto& r : res) printPulse(r);
            }
        };

        // ---- (a) STABIL: Label exakt
        {
            std::mt19937 rng(6100);
            const auto qpsk = iqtest::genPsk(rng, 4, 400, 8);
            exact("clip2-qpsk", iqtest::clipPulse(qpsk, 2.0), "QPSK");
            exact("clip1-qpsk", iqtest::clipPulse(qpsk, 1.0), "QPSK");
            exact("compress-qpsk", iqtest::compressPulse(qpsk, 2.0), "QPSK");
            exact("quant3-qpsk", iqtest::quantizePulse(qpsk, 3), "QPSK");
            exact("iqimbal-qpsk", iqtest::applyIqImbalance(qpsk, 2.0, 0.349),
                  "QPSK");
        }
        {
            std::mt19937 rng(6110);
            const auto bpsk = iqtest::genPsk(rng, 2, 400, 8);
            exact("clip1-bpsk", iqtest::clipPulse(bpsk, 1.0), "BPSK");
            exact("compress-bpsk", iqtest::compressPulse(bpsk, 2.0), "BPSK");
            exact("quant3-bpsk", iqtest::quantizePulse(bpsk, 3), "BPSK");
            exact("iqimbal-bpsk", iqtest::applyIqImbalance(bpsk, 2.0, 0.349),
                  "BPSK");
        }
        {
            std::mt19937 rng(6120);
            const auto qam256 = iqtest::genQam(rng, 256, 400, 8);
            exact("clip2-qam256", iqtest::clipPulse(qam256, 2.0), "QAM256");
            exact("clip1-qam256", iqtest::clipPulse(qam256, 1.0), "QAM256");
            exact("compress-qam256", iqtest::compressPulse(qam256, 2.0),
                  "QAM256");
            exact("quant3-qam256", iqtest::quantizePulse(qam256, 3), "QAM256");
        }
        {
            std::mt19937 rng(6130);
            const auto qam16 = iqtest::genQam(rng, 16, 400, 8);
            exact("clip2-qam16", iqtest::clipPulse(qam16, 2.0), "QAM16");
            exact("quant3-qam16", iqtest::quantizePulse(qam16, 3), "QAM16");
            exact("impulse-qam16",
                  iqtest::addImpulses(rng, qam16, 4, 10.0), "QAM16");
            exact("drift-qam16", iqtest::applyFreqDrift(qam16, 0.001), "QAM16");
        }
        {
            std::mt19937 rng(6140);
            const auto fsk2 = iqtest::genFsk2(rng, 400, 8);
            exact("impulse-fsk2", iqtest::addImpulses(rng, fsk2, 4, 10.0),
                  "FSK2");
            exact("clip1-fsk2", iqtest::clipPulse(fsk2, 1.0), "FSK2");
            exact("drift-fsk2", iqtest::applyFreqDrift(fsk2, 0.001), "FSK2");
        }
        {
            // Der Impulsstoerer ist der Fall, der ohne Begrenzer am
            // staerksten kippte (gemessen: QPSK -> QAM256, Frank8 -> Chirp,
            // FSK2 -> zwei Pulse).
            std::mt19937 rng(6150);
            const auto ofdm = iqtest::genOfdm(rng, 256, 64, 10, 0.3);
            exact("impulse-ofdm", iqtest::addImpulses(rng, ofdm, 4, 10.0),
                  "OFDM");
            exact("clip1-ofdm", iqtest::clipPulse(ofdm, 1.0), "OFDM");
            exact("iqimbal-ofdm",
                  iqtest::applyIqImbalance(ofdm, 2.0, 0.349), "OFDM");
        }
        {
            std::mt19937 rng(6160);
            const auto cw = iqtest::genCw(rng, 3200);
            exact("clip1-cw", iqtest::clipPulse(cw, 1.0), "Unmodulated");
            exact("impulse-cw", iqtest::addImpulses(rng, cw, 4, 10.0),
                  "Unmodulated");
            exact("iqimbal-cw", iqtest::applyIqImbalance(cw, 2.0, 0.349),
                  "Unmodulated");
        }
        {
            // Chirps sind gegen alle neun Stoerarten unempfindlich - der
            // robuste Fit und die Trajektorien-Bruecke tragen.
            std::mt19937 rng(6170);
            const auto ch = iqtest::genChirp(4000, 0.25);
            exact("clip1-chirp", iqtest::clipPulse(ch, 1.0), "Chirp");
            exact("compress-chirp", iqtest::compressPulse(ch, 2.0), "Chirp");
            exact("impulse-chirp", iqtest::addImpulses(rng, ch, 4, 10.0),
                  "Chirp");
            exact("quant3-chirp", iqtest::quantizePulse(ch, 3), "Chirp");
            exact("echo-chirp", iqtest::addMultipath(ch, 8, -6.0), "Chirp");
            exact("drift-chirp", iqtest::applyFreqDrift(ch, 0.001), "Chirp");
        }
        {
            std::mt19937 rng(6180);
            const auto p1 = iqtest::genPcode(rng, 1, 8, 8);
            exact("clip2-p1", iqtest::clipPulse(p1, 2.0), "PCode");
            exact("quant3-p1", iqtest::quantizePulse(p1, 3), "PCode");
            exact("echo-p1", iqtest::addMultipath(p1, 8, -6.0), "PCode");
        }
        {
            std::mt19937 rng(6190);
            const auto bk = iqtest::genBarker(rng, 13, 8, 3);
            exact("clip2-barker", iqtest::clipPulse(bk, 2.0), "BarkerCode");
            exact("iqimbal-barker", iqtest::applyIqImbalance(bk, 2.0, 0.349),
                  "BarkerCode");
        }

        // ---- (b) STRUKTUR: dokumentierte Grenzen
        //
        // QAM64 unter harter Begrenzung oder Kompression: die aeusseren
        // Ringe werden abgeschnitten, die Amplitudenstaerke sinkt und der
        // Klassifikator meldet QAM256 (gemessen). Ein 64-QAM-Puls, dessen
        // Spitzen gekappt sind, ist von 256-QAM nicht mehr zu unterscheiden -
        // genau das ist der Effekt, den ein realer Empfaenger auch sieht.
        {
            std::mt19937 rng(6200);
            const auto qam64 = iqtest::genQam(rng, 64, 400, 8);
            structure("clip1-qam64", iqtest::clipPulse(qam64, 1.0), 0.90, 0.02,
                      "Grenze: QAM64->QAM256");
            structure("compress-qam64", iqtest::compressPulse(qam64, 2.0), 0.90,
                      0.02, "Grenze: QAM64->QAM256");
        }
        // Frequenzdrift bei BPSK/QPSK: ein linearer Frequenzhub ueber den
        // Puls ist fuer die PSK-Entscheidung ein Phasen-Sweep; die
        // Phasenfaltung (f2/f4) bricht ein und der Puls wird als
        // "konstanter Modulus ohne Faltstruktur" (Unknown) gemeldet. Die
        // amplitudenbasierten Klassen (QAM16/QAM256/OFDM/FSK2) tragen die
        // Drift dagegen. Dokumentierte Grenze, in docs/METHODOLOGY.md
        // beschrieben.
        {
            std::mt19937 rng(6210);
            const auto qpsk = iqtest::genPsk(rng, 4, 400, 8);
            structure("drift-qpsk", iqtest::applyFreqDrift(qpsk, 0.001), 0.90,
                      0.02, "Grenze: PSK ohne Traegerregelung");
            const auto bpsk = iqtest::genPsk(rng, 2, 400, 8);
            structure("drift-bpsk", iqtest::applyFreqDrift(bpsk, 0.001), 0.90,
                      0.02, "Grenze: PSK ohne Traegerregelung");
        }

        // ---- (c) ZWEI EMITTER: Ton neben dem Puls
        //
        // Ein unmodulierter Ton 0.15 neben der Pulsmitte ist ein *zweiter
        // Sender*, kein Splatter des Nutzpulses: er existiert ueber die
        // ganze Pulsdauer und hat eigene Leistung. Er muss als eigener Puls
        // gemeldet werden - die Nachbearbeitung (nestedSuppress,
        // twinSuppress) darf ihn nicht als Nebenemission verwerfen.
        for (int kind = 0; kind < 2; ++kind) {
            ++g_total;
            std::mt19937 rng(6220 + kind);
            const char* name = kind == 0 ? "tone-neben-qpsk" : "tone-neben-cw";
            const std::vector<iqtest::cd> base =
                kind == 0 ? iqtest::genPsk(rng, 4, 400, 8)
                          : iqtest::genCw(rng, 3200);
            const char* baseLabel = kind == 0 ? "QPSK" : "Unmodulated";
            const std::vector<iqtest::cd> sig =
                iqtest::addToneInterferer(base, 0.15, -6.0, rng);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(sig, -0.10, 20.0);
            rec.silence(2000);
            iqclassify::ClassifierConfig cfg;
            iqclassify::ModulationClassifier clf(cfg);
            const std::vector<iqclassify::PulseResult> res =
                clf.classify(rec.buffer().data(), rec.buffer().size());
            bool hasBase = false;
            bool hasTone = false;
            for (const auto& r : res) {
                if (std::string(iqclassify::toString(r.modulation)) ==
                    baseLabel)
                    hasBase = true;
                if (r.modulation == iqclassify::ModulationType::Unmodulated)
                    hasTone = true;
            }
            if (hasBase && hasTone) {
                ++g_ok;
                std::printf("[OK ] %-24s %s + Unmodulated (n=%zu)\n", name,
                            baseLabel, res.size());
            } else {
                std::printf("[FAIL] %-24s erwartet %s + Unmodulated, n=%zu\n",
                            name, baseLabel, res.size());
                for (const auto& r : res) printPulse(r);
            }
        }
        // Negativfall: der Begrenzer darf einen Puls ohne Impulse nicht
        // veraendern. Gemessen war genau das der Fehler der ersten Fassung:
        // zwei interpolierte *Rausch*spitzen im Segmentvorlauf kippten
        // Barker-7 von BarkerCode auf BPSK. Der Vergleich erfolgt deshalb
        // bitgenau (ein- und ausgeschalteter Begrenzer).
        {
            ++g_total;
            std::mt19937 rng(475);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::genBarker(rng, 7, 8, 5), 0.30, 20.0);
            rec.silence(2000);
            iqclassify::ClassifierConfig on;
            iqclassify::ClassifierConfig off;
            off.despike = false;
            iqclassify::ModulationClassifier clfOn(on);
            iqclassify::ModulationClassifier clfOff(off);
            const auto rOn = clfOn.classify(rec.buffer().data(),
                                            rec.buffer().size());
            const auto rOff = clfOff.classify(rec.buffer().data(),
                                              rec.buffer().size());
            const bool same = rOn.size() == rOff.size() && rOn.size() == 1 &&
                              rOn[0].modulation == rOff[0].modulation &&
                              rOn[0].startSampleFine == rOff[0].startSampleFine &&
                              rOn[0].numSamplesFine == rOff[0].numSamplesFine;
            if (same) {
                ++g_ok;
                std::printf("[OK ] %-24s Begrenzer neutral (%s)\n",
                            "despike-barker7",
                            iqclassify::toString(rOn[0].modulation));
            } else {
                std::printf("[FAIL] %-24s Begrenzer veraendert den Puls\n",
                            "despike-barker7");
                for (const auto& r : rOff) printPulse(r);
                for (const auto& r : rOn) printPulse(r);
            }
        }
    }
    // 27. Empfaenger-Korrekturen, Entscheidungsmetriken und Burst-Fusion.
    //
    // Die Korrekturflags sind ein Vertrag: sie duerfen nur dann gesetzt sein,
    // wenn die jeweilige Empfaengerstufe das Signal wirklich ersetzt hat. Ein
    // Flag, das "klebt", macht die Angabe wertlos - und eine falsch gesetzte
    // Korrektur beschaedigt den Puls (siehe estimateEcho: barker-7 fiel ohne
    // die zwei Tore auf QPSK). Deshalb wird hier beides geprueft: dass die
    // Flags bei einem sauberen Puls still bleiben und dass sie bei der
    // jeweiligen Stoerung anspringen.
    {
        // (a) Sauberer Puls: keine Korrektur, Rohscore == Score, nicht
        //     ambig (der Score liegt ueber ambiguousMinConf).
        {
            ++g_total;
            std::mt19937 rng(900);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::genPsk(rng, 4, 400, 8), 0.10, 20.0);
            rec.silence(2000);
            iqclassify::ClassifierConfig cfg;
            iqclassify::ModulationClassifier clf(cfg);
            const auto res =
                clf.classify(rec.buffer().data(), rec.buffer().size());
            bool ok = res.size() == 1;
            if (ok) {
                const auto& r = res[0];
                ok = r.modulation == iqclassify::ModulationType::QPSK &&
                     !r.correctionDrift && !r.correctionEcho &&
                     !r.correctionImageReject && r.confidenceRaw == r.confidence &&
                     !r.ambiguous;
            }
            if (ok) {
                ++g_ok;
                std::printf("[OK ] %-24s keine Korrektur, roh==score (%.2f)\n",
                            "corr-sauber", res[0].confidence);
            } else {
                std::printf("[FAIL] %-24s Korrekturflags/Rohscore falsch\n",
                            "corr-sauber");
                for (const auto& r : res) printPulse(r);
            }
        }
        // (b) Traegerdrift: der Autofokus traegt die Entscheidung -> Flag
        //     gesetzt und der Rohscore liegt darunter (das unkorrigierte
        //     Signal war nicht klassifizierbar).
        {
            ++g_total;
            std::mt19937 rng(901);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::applyFreqDrift(iqtest::genPsk(rng, 4, 400, 8),
                                           0.004),
                    0.10, 20.0);
            rec.silence(2000);
            iqclassify::ClassifierConfig cfg;
            iqclassify::ModulationClassifier clf(cfg);
            const auto res =
                clf.classify(rec.buffer().data(), rec.buffer().size());
            bool ok = res.size() == 1;
            if (ok) {
                const auto& r = res[0];
                ok = r.modulation == iqclassify::ModulationType::QPSK &&
                     r.correctionDrift && r.confidenceRaw < r.confidence;
            }
            if (ok) {
                ++g_ok;
                std::printf("[OK ] %-24s Drift-Korrektur, roh=%.2f -> %.2f\n",
                            "corr-drift", res[0].confidenceRaw,
                            res[0].confidence);
            } else {
                std::printf("[FAIL] %-24s Drift-Korrektur fehlt\n", "corr-drift");
                for (const auto& r : res) printPulse(r);
            }
        }
        // (c) Mehrweg: Echo ausserhalb der Kohaerenzlaenge (20 Samples = 2.5
        //     Symbole, damit der Peak nicht im Pulsform-Bereich liegt) auf
        //     einem P1-Code, der von Haus aus eine niedrige eigene
        //     Autokorrelation hat -> Echo-Flag.
        //
        //     Die Echo-Entzerrung ist standardmaessig AUS (Opt-in): sie kostet
        //     gemessen 27 % Laufzeit und aendert auf der Qualitaetsmatrix
        //     keinen einzigen Fall (siehe docs/METHODOLOGY.md,
        //     "Mehrweg-Entzerrung"). Hier wird sie deshalb explizit
        //     eingeschaltet - der Test dokumentiert, dass die Stufe
        //     funktioniert und ihr Flag korrekt setzt, wenn man sie nutzt.
        {
            ++g_total;
            std::mt19937 rng(902);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::addMultipath(iqtest::genPcode(rng, 1, 8, 8), 20,
                                         -6.0),
                    0.10, 20.0);
            rec.silence(2000);
            iqclassify::ClassifierConfig cfg;
            cfg.echoEqualize = true;
            iqclassify::ModulationClassifier clf(cfg);
            const auto res =
                clf.classify(rec.buffer().data(), rec.buffer().size());
            bool ok = res.size() == 1;
            if (ok) {
                const auto& r = res[0];
                ok = r.modulation == iqclassify::ModulationType::PCode &&
                     r.correctionEcho;
            }
            if (ok) {
                ++g_ok;
                std::printf("[OK ] %-24s Echo-Korrektur (%s)\n", "corr-echo",
                            iqclassify::toString(res[0].modulation));
            } else {
                std::printf("[FAIL] %-24s Echo-Korrektur fehlt\n", "corr-echo");
                for (const auto& r : res) printPulse(r);
            }
        }
        // (d) IQ-Imbalance auf QAM16: die blinde Bildkorrektur in der
        //     Ordnungsbestimmung greift -> Flag gesetzt.
        {
            ++g_total;
            std::mt19937 rng(903);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::applyIqImbalance(iqtest::genQam(rng, 16, 400, 8),
                                             2.0, 0.349),
                    0.10, 20.0);
            rec.silence(2000);
            iqclassify::ClassifierConfig cfg;
            iqclassify::ModulationClassifier clf(cfg);
            const auto res =
                clf.classify(rec.buffer().data(), rec.buffer().size());
            bool ok = res.size() == 1;
            if (ok) {
                const auto& r = res[0];
                ok = r.modulation == iqclassify::ModulationType::QAM16 &&
                     r.correctionImageReject;
            }
            if (ok) {
                ++g_ok;
                std::printf("[OK ] %-24s Bildkorrektur (%s)\n", "corr-iq",
                            iqclassify::toString(res[0].modulation));
            } else {
                std::printf("[FAIL] %-24s Bildkorrektur fehlt\n", "corr-iq");
                for (const auto& r : res) printPulse(r);
            }
        }
        // (e) Schwach belegte Entscheidung: bei 0 dB SNR und nur 2 Bit
        //     Quantisierung ist die Konstellation nicht mehr aufloesbar, das
        //     Ergebnis faellt in Unknown mit Score 0.10. Genau dieser Fall
        //     muss als ambiguous markiert sein - die Marke ist die einzige
        //     Warnung, die ein Nutzer bekommt, wenn keine Klasse belegt ist.
        {
            ++g_total;
            std::mt19937 rng(904);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::quantizePulse(iqtest::genQam(rng, 64, 400, 8), 2),
                    0.10, 0.0);
            rec.silence(2000);
            iqclassify::ClassifierConfig cfg;
            iqclassify::ModulationClassifier clf(cfg);
            const auto res =
                clf.classify(rec.buffer().data(), rec.buffer().size());
            bool ok = res.size() == 1;
            if (ok) {
                const auto& r = res[0];
                ok = r.confidence < static_cast<float>(cfg.ambiguousMinConf) &&
                     r.ambiguous;
            }
            if (ok) {
                ++g_ok;
                std::printf("[OK ] %-24s schwach belegt (score=%.2f) -> ambig\n",
                            "ambig-schwach", res[0].confidence);
            } else {
                std::printf("[FAIL] %-24s Ambiguitaet nicht markiert\n",
                            "ambig-schwach");
                for (const auto& r : res) printPulse(r);
            }
        }
        // (f) Ein einzelner Puls ist seine eigene Gruppe: burstCount == 1 und
        //     das Fusionsergebnis ist die eigene Entscheidung. Damit ist die
        //     Semantik fuer den Einzelpuls definiert (kein Sonderfall fuer
        //     den Nutzer).
        {
            ++g_total;
            std::mt19937 rng(905);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::genPsk(rng, 4, 300, 8), 0.10, 20.0);
            rec.silence(2000);
            iqclassify::ClassifierConfig cfg;
            iqclassify::ModulationClassifier clf(cfg);
            const auto res =
                clf.classify(rec.buffer().data(), rec.buffer().size());
            bool ok = res.size() == 1;
            if (ok) {
                const auto& r = res[0];
                ok = r.burstCount == 1 && r.burstIndex == 0 &&
                     r.burstModulation == r.modulation &&
                     r.burstConfidence > 0.99f;
            }
            if (ok) {
                ++g_ok;
                std::printf("[OK ] %-24s Einzelpuls = eigene Gruppe\n",
                            "burst-einzel");
            } else {
                std::printf("[FAIL] %-24s Einzelpuls-Gruppierung falsch\n",
                            "burst-einzel");
                for (const auto& r : res) printPulse(r);
            }
        }
        // (g) Drei gleichartige Pulse: eine Gruppe, alle Stimmen einig,
        //     Fusionskonfidenz 1.0.
        {
            ++g_total;
            std::mt19937 rng(906);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::genQam(rng, 64, 300, 8), 0.10, 20.0);
            rec.silence(2000);
            rec.add(iqtest::genQam(rng, 64, 300, 8), 0.10, 20.0);
            rec.silence(2000);
            rec.add(iqtest::genQam(rng, 64, 300, 8), 0.10, 20.0);
            rec.silence(2000);
            iqclassify::ClassifierConfig cfg;
            iqclassify::ModulationClassifier clf(cfg);
            const auto res =
                clf.classify(rec.buffer().data(), rec.buffer().size());
            bool ok = res.size() == 3;
            if (ok) {
                for (const auto& r : res)
                    ok = ok && r.burstCount == 3 && r.burstIndex == 0 &&
                         r.burstModulation == iqclassify::ModulationType::QAM64 &&
                         r.burstConfidence > 0.99f && !r.ambiguous;
            }
            if (ok) {
                ++g_ok;
                std::printf("[OK ] %-24s eine Gruppe, einstimmig, bcf=%.2f\n",
                            "burst-einig", res[0].burstConfidence);
            } else {
                std::printf("[FAIL] %-24s Gruppierung/Stimmen falsch\n",
                            "burst-einig");
                for (const auto& r : res) printPulse(r);
            }
        }
        // (h) Ausreisser-Korrektur (der eigentliche Zweck): drei QAM64-Pulse,
        //     der mittlere auf 0 dB begrenzt. Er allein wird als QAM256
        //     entschieden, die Gruppe fusioniert aber auf QAM64 - und genau
        //     dieser Puls muss danach als ambiguous markiert sein, weil die
        //     unabhaengigen Beobachtungen der Gruppe seine Entscheidung nicht
        //     stuetzen.
        {
            ++g_total;
            std::mt19937 rng(907);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::genQam(rng, 64, 300, 8), 0.10, 20.0);
            rec.silence(2000);
            rec.add(iqtest::clipPulse(iqtest::genQam(rng, 64, 300, 8), 1.0),
                    0.10, 20.0);
            rec.silence(2000);
            rec.add(iqtest::genQam(rng, 64, 300, 8), 0.10, 20.0);
            rec.silence(2000);
            iqclassify::ClassifierConfig cfg;
            iqclassify::ModulationClassifier clf(cfg);
            const auto res =
                clf.classify(rec.buffer().data(), rec.buffer().size());
            bool ok = res.size() == 3;
            if (ok) {
                ok = res[1].modulation == iqclassify::ModulationType::QAM256 &&
                     res[1].ambiguous &&
                     res[1].burstModulation == iqclassify::ModulationType::QAM64 &&
                     res[1].burstCount == 3 && res[0].burstIndex == res[1].burstIndex &&
                     res[1].burstIndex == res[2].burstIndex;
            }
            if (ok) {
                ++g_ok;
                std::printf("[OK ] %-24s Ausreisser %s -> Fusion %s (ambig)\n",
                            "burst-ausreisser",
                            iqclassify::toString(res[1].modulation),
                            iqclassify::toString(res[1].burstModulation));
            } else {
                std::printf("[FAIL] %-24s Ausreisser nicht ueberstimmt\n",
                            "burst-ausreisser");
                for (const auto& r : res) printPulse(r);
            }
        }
        // (i) Zwei Emitter in getrennten Baendern duerfen NICHT zu einer
        //     Gruppe verschmelzen - sonst wuerde die Fusion eine
        //     Frequenzdiversitaet in eine (falsche) Einstimmigkeit
        //     umdeuten.
        {
            ++g_total;
            std::mt19937 rng(908);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::genPsk(rng, 4, 300, 8), -0.10, 20.0);
            rec.silence(2000);
            rec.add(iqtest::genPsk(rng, 4, 300, 8), 0.20, 20.0);
            rec.silence(2000);
            iqclassify::ClassifierConfig cfg;
            iqclassify::ModulationClassifier clf(cfg);
            const auto res =
                clf.classify(rec.buffer().data(), rec.buffer().size());
            bool ok = res.size() == 2;
            if (ok)
                ok = res[0].burstCount == 1 && res[1].burstCount == 1 &&
                     res[0].burstIndex != res[1].burstIndex;
            if (ok) {
                ++g_ok;
                std::printf("[OK ] %-24s zwei Emitter, zwei Gruppen\n",
                            "burst-getrennt");
            } else {
                std::printf("[FAIL] %-24s Emitter zusammengelegt\n",
                            "burst-getrennt");
                for (const auto& r : res) printPulse(r);
            }
        }
        // (j) Abschaltbarkeit und Determinismus: mit cfg.burstFuse=false
        //     bleiben die Gruppenfelder auf ihrem Startwert, und zwei
        //     Durchlaeufe liefern bitgleiche Ergebnisse (keine Streuung
        //     durch die Threadanzahl).
        {
            ++g_total;
            std::mt19937 rng(909);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::genQam(rng, 16, 300, 8), 0.10, 20.0);
            rec.silence(2000);
            rec.add(iqtest::genQam(rng, 16, 300, 8), 0.10, 20.0);
            rec.silence(2000);
            iqclassify::ClassifierConfig off;
            off.burstFuse = false;
            iqclassify::ClassifierConfig on;
            iqclassify::ModulationClassifier clfOff(off);
            iqclassify::ModulationClassifier clfOn(on);
            const auto rOff =
                clfOff.classify(rec.buffer().data(), rec.buffer().size());
            const auto a =
                clfOn.classify(rec.buffer().data(), rec.buffer().size());
            const auto b =
                clfOn.classify(rec.buffer().data(), rec.buffer().size());
            bool ok = rOff.size() == 2 && a.size() == 2 && b.size() == 2;
            if (ok) {
                ok = rOff[0].burstModulation ==
                         iqclassify::ModulationType::Unknown &&
                     rOff[1].burstConfidence == 0.0f;
                for (std::size_t i = 0; ok && i < 2; ++i) {
                    ok = a[i].modulation == b[i].modulation &&
                         a[i].confidence == b[i].confidence &&
                         a[i].burstModulation == b[i].burstModulation &&
                         a[i].burstConfidence == b[i].burstConfidence &&
                         a[i].ambiguous == b[i].ambiguous;
                }
            }
            if (ok) {
                ++g_ok;
                std::printf("[OK ] %-24s abschaltbar + deterministisch\n",
                            "burst-schalter");
            } else {
                std::printf("[FAIL] %-24s Schalter/Determinismus verletzt\n",
                            "burst-schalter");
                for (const auto& r : rOff) printPulse(r);
            }
        }
    }
    std::printf("\nscore: %d/%d\n", g_ok, g_total);
    std::printf("%s\n", g_ok == g_total ? "ALL TESTS PASSED"
                                        : "TEST FAILURES PRESENT");
    return g_ok == g_total ? 0 : 1;
}
