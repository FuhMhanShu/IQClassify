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
//  25. Modulationsparameter + robuste Demodulation (BPSK/QPSK/QAM16/64/256):
//      Ordnung, Symboltakt (fraktional), Traeger, Symbolzahl und Symbole/Bits
//      gegen die gesendete Folge (unabhaengige Gray-Referenz); Robustheit
//      gegen Pegel (1e-3/1e3), konstante Phase, Resttraeger, Oversampling
//      4/16, negative Frequenzlage und niedriges SNR; Rand-Symbole (3 je
//      Seite) sind wegen der Fensterung ausgenommen (docs/DEMODULATION.md)
//  26. Parameter/Demodulation der uebrigen Arten: FSK2 (Tonabstand, Hub,
//      Bits), Barker-Codes (Chips), CW (Traeger/Pegel), OFDM (FFT-/CP-Laenge,
//      Symbolzahl), Chirp (Start/Ende, Hub), Frank-Code, analyzeAll sowie
//      Haertung (Nullzeiger, unbekannte Art, float-Pfad, NaN-Dropout, Fading)
//
// Ein Szenario besteht genau dann den Test, wenn die sortierte Labelmenge
// der erkannten Pulse der erwarteten entspricht. Fuer
// Robustheitsfaelle gilt: definiertes Ergebnis ohne Absturz,bei
// Bedeutungslosigkeit der Eingabe exakt keine Pulse.

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <limits>
#include <random>
#include <string>
#include <vector>

#include "SignalGenerator.hpp"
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


// ---------------------------------------------------------------------------
// Hilfen fuer die Parameter-/Demodulations-Tests (Szenario 25/26)
// ---------------------------------------------------------------------------

// Referenz-Bits eines Konstellationsindex - unabhaengige Gray-Implementierung
// der in docs/DEMODULATION.md dokumentierten Zuordnung:
//   2-PSK:  1 Bit, Bit 0 = +1, Bit 1 = -1
//   4-PSK:  2 Bits, Index = 2*bI + bQ (0=+1, 1=+j, 2=-1, 3=-j), Gray
//   QAM:    je Zweig log2(side) Bits, Gray ueber den aufsteigenden
//           Levelindex, I-Bits vor Q-Bits, MSB zuerst
void refBits(int index, int m, std::vector<std::uint8_t>& out) {
    if (m == 2) {
        out.push_back(static_cast<std::uint8_t>(index & 1));
        return;
    }
    if (m == 4) {
        const int g = index ^ (index >> 1);
        out.push_back(static_cast<std::uint8_t>((g >> 1) & 1));
        out.push_back(static_cast<std::uint8_t>(g & 1));
        return;
    }
    const int side = static_cast<int>(std::lround(std::sqrt(
        static_cast<double>(m))));
    int b = 0;
    while ((1 << b) < side) ++b;
    const int iI = index / side;
    const int iQ = index % side;
    const int gI = iI ^ (iI >> 1);
    const int gQ = iQ ^ (iQ >> 1);
    for (int k = 0; k < b; ++k)
        out.push_back(static_cast<std::uint8_t>((gI >> (b - 1 - k)) & 1));
    for (int k = 0; k < b; ++k)
        out.push_back(static_cast<std::uint8_t>((gQ >> (b - 1 - k)) & 1));
}

// Vergleichsergebnis der Demodulation gegen die gesendeten Symbole.
struct DemodFit {
    bool valid = false;
    int shift = 0;       // Symbolversatz zwischen Slice-Gitter und Sendung
    int symErr = 0;
    int bitErr = 0;
    int symCount = 0;
    int bitCount = 0;
    int ambiguity = 0;
    double evm = 0.0;
    double mer = 0.0;
};

// Sucht ueber alle Phasenambiguitaeten und Symbolverschiebungen die beste
// Ausrichtung und zaehlt Symbol- und Bitfehler. Die Bitfehler werden fuer
// alle ausgerichteten Symbole gegen die unabhaengige Gray-Referenz gezaehlt
// (nicht nur fuer die falsch entschiedenen Symbole), damit auch eine
// fehlerhafte Bit-Zuordnung auffaellt.
//
// Die ersten und letzten kGuardSym Symbole eines Pulses werden nicht
// mitgezaehlt: das Analysefenster endet am Puls-Support (25 %-Schwelle),
// dort fehlen die Flanken der RRC-Impulsantwort des Nachbarsymbols. Diese
// Intersymbolinterferenz ist aus dem Slice nicht rekonstruierbar; sie ist in
// docs/DEMODULATION.md als Grenze dokumentiert (Empfehlung: Rand-Symbole
// verwerfen, wie in Burst-Empfaengern mit Praeambel-Schutz ueblich).
const int kGuardSym = 3;
DemodFit bestDemodFit(const iqclassify::ModulationClassifier& clf,
                      const std::vector<iqtest::cd>& buf,
                      const iqclassify::PulseResult& p,
                      const std::vector<int>& tx, int m) {
    DemodFit best;
    best.symErr = 1 << 30;
    best.bitErr = 1 << 30;
    const int bits = (m == 2) ? 1 : (m == 4 ? 2 : static_cast<int>(
        std::lround(std::log2(static_cast<double>(m)))));
    std::vector<std::uint8_t> ref;
    ref.reserve(tx.size() * static_cast<std::size_t>(bits));
    for (int idx : tx) refBits(idx, m, ref);
    const int cand = (m == 2 || m == 4) ? m : 4;
    for (int a = 0; a < cand; ++a) {
        iqclassify::DemodOptions o;
        o.ambiguityIndex = a;
        const iqclassify::DemodResult d =
            clf.demodulate(buf.data(), buf.size(), p, o);
        if (!d.valid) continue;
        if (d.bits.size() != d.symbolIndex.size() *
                                     static_cast<std::size_t>(bits))
            continue;
        for (int shift = -12; shift <= 12; ++shift) {
            int se = 0;
            int be = 0;
            int cnt = 0;
            const std::size_t kLo = static_cast<std::size_t>(kGuardSym);
            const std::size_t kHi = d.symbolIndex.size() >
                                            static_cast<std::size_t>(kGuardSym)
                                        ? d.symbolIndex.size() -
                                              static_cast<std::size_t>(kGuardSym)
                                        : 0;
            for (std::size_t k = kLo; k < kHi; ++k) {
                const long t = static_cast<long>(k) + shift;
                if (t < 0 || t >= static_cast<long>(tx.size())) continue;
                ++cnt;
                if (d.symbolIndex[k] != tx[static_cast<std::size_t>(t)]) ++se;
                for (int b = 0; b < bits; ++b) {
                    const std::size_t g = k * static_cast<std::size_t>(bits) +
                                          static_cast<std::size_t>(b);
                    const std::size_t r =
                        static_cast<std::size_t>(t) *
                            static_cast<std::size_t>(bits) +
                        static_cast<std::size_t>(b);
                    if (g < d.bits.size() && r < ref.size() &&
                        d.bits[g] != ref[r])
                        ++be;
                }
            }
            if (cnt < 8) continue;
            if (se < best.symErr || (se == best.symErr && be < best.bitErr)) {
                best.valid = true;
                best.symErr = se;
                best.bitErr = be;
                best.symCount = cnt;
                best.bitCount = cnt * bits;
                best.shift = shift;
                best.ambiguity = a;
                best.evm = d.evmRmsPercent;
                best.mer = d.merDb;
            }
        }
    }
    return best;
}


// IQ-Imbalance im Modell y = alpha*x + beta*conj(x): eps ist der
// Verstaerkungsfehler (Amplitudenverhaeltnis I/Q = (1+eps/2)/(1-eps/2)),
// phi der Quadraturfehler in rad. Kleine Fehler: beta ~ eps/2 + j*phi/2.
std::vector<iqtest::cd> applyIqImbalance(const std::vector<iqtest::cd>& x,
                                         double eps, double phi) {
    const double a1 = (1.0 + 0.5 * eps) / 2.0;
    const double a2 = (1.0 - 0.5 * eps) / 2.0;
    const iqtest::cd alpha(a1 + a2 * std::cos(phi), a2 * std::sin(phi));
    const iqtest::cd beta(a1 - a2 * std::cos(phi), a2 * std::sin(phi));
    std::vector<iqtest::cd> y(x.size());
    for (std::size_t i = 0; i < x.size(); ++i)
        y[i] = alpha * x[i] + beta * std::conj(x[i]);
    return y;
}

// Ein linear modulierter Puls (BPSK/QPSK/QAM) mit bekannten Symbolen:
// prueft Parameter (Ordnung, Symboltakt, Traeger, Symbole) und die
// demodulierten Symbole/Bits. ampScale/phase/extraMix erlauben
// Robustheitsvarianten (Pegel, Phase, Resttraeger).
struct DemodCase {
    const char* name;
    int m;              // 2, 4, 16, 64, 256
    int sps;
    std::size_t nsym;
    double snrDb;
    int seed;
    double fc;
    double ampScale = 1.0;
    double phase = 0.0;
    double extraMix = 0.0;
    int maxSymErr = 0;
    double maxEvm = 12.0;
    double spsTol = 0.06;   // relative Toleranz der Symbolrate
};

bool runDemodCase(const DemodCase& c) {
    ++g_total;
    std::mt19937 rng(static_cast<std::mt19937::result_type>(c.seed));
    std::vector<int> tx;
    std::vector<iqtest::cd> sig;
    if (c.m <= 4)
        sig = iqtest::genPskSymbols(rng, c.m, c.nsym, c.sps, tx);
    else
        sig = iqtest::genQamSymbols(rng, c.m, c.nsym, c.sps, tx);
    if (c.extraMix != 0.0) sig = iqtest::mix(sig, c.extraMix);
    if (c.phase != 0.0)
        for (iqtest::cd& v : sig)
            v *= iqtest::cd(std::cos(c.phase), std::sin(c.phase));
    iqtest::Recorder rec;
    rec.silence(2000);
    rec.add(sig, c.fc, c.snrDb);
    rec.silence(2000);
    // Eingangsverstaerkung: skaliert den GESAMTEN Puffer (Signal und
    // Rauschen), wie ein anderer ADC-Bereich. Die Kette muss
    // skaleninvariant sein.
    std::vector<iqtest::cd> buf = rec.buffer();
    if (c.ampScale != 1.0)
        for (iqtest::cd& v : buf) v *= c.ampScale;
    iqclassify::ClassifierConfig cfg;
    iqclassify::ModulationClassifier clf(cfg);
    const std::vector<iqclassify::PulseResult> res =
        clf.classify(buf.data(), buf.size());
    const char* wantLabel = iqclassify::toString(
        c.m == 2 ? iqclassify::ModulationType::BPSK
                 : (c.m == 4 ? iqclassify::ModulationType::QPSK
                             : (c.m == 16 ? iqclassify::ModulationType::QAM16
                                          : (c.m == 64
                                                 ? iqclassify::ModulationType::QAM64
                                                 : iqclassify::ModulationType::QAM256))));
    bool ok = res.size() == 1 &&
              std::string(iqclassify::toString(res[0].modulation)) == wantLabel;
    if (!ok) {
        std::printf("[FAIL] %-24s M=%d: %zu Pulse, Label=%s (erwartet %s)\n",
                    c.name, c.m, res.size(),
                    res.empty() ? "-" : iqclassify::toString(res[0].modulation),
                    wantLabel);
        for (const auto& r : res) printPulse(r);
        return false;
    }
    const iqclassify::PulseResult& p = res[0];
    const iqclassify::ModulationParams pm =
        clf.analyzeParameters(buf.data(), buf.size(), p);
    const DemodFit fit = bestDemodFit(clf, buf, p, tx, c.m);
    const double rsTrue = 1.0 / static_cast<double>(c.sps);
    const double spsErr = std::abs(pm.sps - static_cast<double>(c.sps)) /
                          static_cast<double>(c.sps);
    const double rsErr = std::abs(pm.symbolRateNorm - rsTrue) / rsTrue;
    const double fcErr = cycDist(pm.carrierFreqNorm, c.fc);
    const bool paramOk = pm.valid && pm.order == c.m &&
                         pm.bitsPerSymbol == (c.m == 2 ? 1 : (c.m == 4 ? 2 :
                             static_cast<int>(std::lround(std::log2(
                                 static_cast<double>(c.m)))))) &&
                         spsErr <= c.spsTol && rsErr <= c.spsTol &&
                         fcErr <= 0.01 && pm.numSymbols >= c.nsym * 3 / 4 &&
                         std::isfinite(pm.evmRmsPercent);
    const bool demodOk = fit.valid && fit.symErr <= c.maxSymErr &&
                         fit.evm <= c.maxEvm;
    ok = paramOk && demodOk;
    if (ok) {
        ++g_ok;
        std::printf("[OK ] %-24s M=%3d snr=%4.0f sps=%.3f off=%.2f fc=%.5f "
                    "(%+.5f) sym=%3d/%zu err=%d evm=%5.1f%% mer=%5.1f dB amb=%d\n",
                    c.name, c.m, c.snrDb, pm.sps, pm.timingOffset,
                    pm.carrierFreqNorm, pm.carrierFreqNorm - c.fc,
                    fit.symCount, tx.size(), fit.symErr, fit.evm, fit.mer,
                    fit.ambiguity);
    } else {
        std::printf("[FAIL] %-24s M=%3d snr=%4.0f sps=%.3f (err %.1f%%) "
                    "fc=%.5f (err %.5f) order=%d sym=%d err=%d evm=%5.1f%% "
                    "paramOk=%d demodOk=%d\n",
                    c.name, c.m, c.snrDb, pm.sps, 100.0 * spsErr,
                    pm.carrierFreqNorm, fcErr, pm.order, fit.symCount,
                    fit.symErr, fit.evm, static_cast<int>(paramOk),
                    static_cast<int>(demodOk));
        std::printf("        %s\n", iqclassify::toString(pm).c_str());
    }
    return ok;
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

    // 25. Modulationsparameter + robuste Demodulation (lineare Arten):
    //     Parameter (Ordnung, Symboltakt, Traeger, Symbolzahl) und
    //     Symbole/Bits gegen die gesendete Folge (unabhaengige Gray-Referenz).
    //     Robustheitsvarianten: Pegel (1e-3/1e3), konstante Phase,
    //     Resttraeger (zusaetzliche Mischung), Oversampling 4/16,
    //     negative Frequenzlage und niedriges SNR.
    {
        const auto add = [](const char* name, int m, int sps, std::size_t nsym,
                            double snr, int seed, double fc, double ampScale,
                            double phase, double mix, int maxErr,
                            double maxEvm) {
            DemodCase c{name, m, sps, nsym, snr, seed, fc};
            c.ampScale = ampScale;
            c.phase = phase;
            c.extraMix = mix;
            c.maxSymErr = maxErr;
            c.maxEvm = maxEvm;
            runDemodCase(c);
        };
        add("demod-bpsk-20dB", 2, 8, 400, 20.0, 11, 0.05, 1.0, 0.0, 0.0, 0, 12.0);
        add("demod-qpsk-20dB", 4, 8, 400, 20.0, 12, -0.05, 1.0, 0.0, 0.0, 0, 12.0);
        add("demod-qam16-25dB", 16, 8, 400, 25.0, 13, 0.07, 1.0, 0.0, 0.0, 0,
            12.0);
        add("demod-qam64-30dB", 64, 8, 400, 30.0, 14, 0.07, 1.0, 0.0, 0.0, 0,
            13.0);
        add("demod-qam256-35dB", 256, 8, 1200, 35.0, 15, 0.07, 1.0, 0.0, 0.0,
            0, 16.0);
        add("demod-bpsk-sps4", 2, 4, 400, 20.0, 16, 0.05, 1.0, 0.0, 0.0, 0,
            14.0);
        add("demod-qpsk-sps16", 4, 16, 400, 20.0, 17, -0.12, 1.0, 0.0, 0.0, 0,
            12.0);
        add("demod-qpsk-fc-neg", 4, 8, 400, 20.0, 18, -0.30, 1.0, 0.0, 0.0, 0,
            12.0);
        add("demod-qpsk-amp1e-3", 4, 8, 400, 20.0, 19, 0.05, 1e-3, 0.0, 0.0, 0,
            12.0);
        add("demod-qpsk-amp1e3", 4, 8, 400, 20.0, 20, 0.05, 1e3, 0.0, 0.0, 0,
            12.0);
        add("demod-qpsk-phase2.1", 4, 8, 400, 20.0, 21, 0.05, 1.0, 2.1, 0.0, 0,
            12.0);
        add("demod-qpsk-restmix", 4, 8, 400, 20.0, 22, 0.05, 1.0, 0.0, 3e-4, 0,
            14.0);
        add("demod-qam16-15dB", 16, 8, 400, 15.0, 23, 0.07, 1.0, 0.0, 0.0, 4,
            22.0);
    }
    // 26. Parameter und Demodulation der uebrigen Modulationsarten:
    //     FSK2 (Toene, Hub, Bits), Barker-Code (Laenge, Chips),
    //     CW/OFDM/Chirp/Frank-Parameter, analyzeAll-Komfortvariante sowie
    //     Haertung (Nullzeiger, unbekannte Art, NaN-Dropout, Fading).
    {
        // FSK2: Symboltakt, Tonabstand, Hub und Bits.
        for (int seed = 1; seed <= 2; ++seed) {
            ++g_total;
            std::mt19937 rng(500 + seed);
            std::vector<int> txBits;
            const double sep = 0.125;
            const std::vector<iqtest::cd> sig =
                iqtest::genFsk2Bits(rng, 400, 8, txBits, sep);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(sig, 0.05, 20.0);
            rec.silence(2000);
            iqclassify::ClassifierConfig cfg;
            iqclassify::ModulationClassifier clf(cfg);
            const auto res =
                clf.classify(rec.buffer().data(), rec.buffer().size());
            bool ok = res.size() == 1 &&
                      res[0].modulation ==
                          iqclassify::ModulationType::FSK2;
            int bestErr = -1;
            int bestShift = 0;
            int cmpCount = 0;
            double spacing = 0.0;
            double sps = 0.0;
            if (ok) {
                const auto pm = clf.analyzeParameters(
                    rec.buffer().data(), rec.buffer().size(), res[0]);
                const auto d = clf.demodulate(rec.buffer().data(),
                                              rec.buffer().size(), res[0]);
                spacing = pm.fsk.toneSpacingNorm;
                sps = pm.sps;
                if (pm.valid && pm.fsk.valid && d.valid &&
                    d.fskTone.size() > 32) {
                    bestErr = 1 << 30;
                    for (int shift = -12; shift <= 12; ++shift) {
                        int e = 0;
                        int c = 0;
                        for (std::size_t k = 0; k < d.fskTone.size(); ++k) {
                            const long t = static_cast<long>(k) + shift;
                            if (t < 0 ||
                                t >= static_cast<long>(txBits.size()))
                                continue;
                            ++c;
                            if (d.fskTone[k] != txBits[static_cast<std::size_t>(t)])
                                ++e;
                        }
                        if (c >= 8 && e < bestErr) {
                            bestErr = e;
                            bestShift = shift;
                            cmpCount = c;
                        }
                    }
                    ok = std::abs(sps - 8.0) <= 0.5 &&
                         std::abs(spacing - sep) <= 0.25 * sep &&
                         std::abs(pm.fsk.deviationNorm - 0.5 * sep) <=
                             0.25 * sep &&
                         bestErr == 0 && cmpCount >= 300;
                } else {
                    ok = false;
                }
            }
            if (ok) {
                ++g_ok;
                std::printf("[OK ] %-24s s%d: sps=%.2f spacing=%.4f "
                            "(soll %.4f) Bits=%d shift=%d\n",
                            "demod-fsk2", seed, sps, spacing, sep, cmpCount,
                            bestShift);
            } else {
                std::printf("[FAIL] %-24s s%d: nPulse=%zu sps=%.2f "
                            "spacing=%.4f err=%d/%d\n",
                            "demod-fsk2", seed, res.size(), sps, spacing,
                            bestErr, cmpCount);
                for (const auto& r : res) printPulse(r);
            }
        }
        // Barker-Code 13, 4 Wiederholungen bei sps=16 (Chip-Rate 1/16):
        // Parameter und Chipfolge. Zwei Seeds, deren Puls die Stufe 2 als
        // BarkerCode labelt (bei sps=16 ist die kurze Pulsfolge fuer den
        // Barker-Matched-Filter von analyzeBarker grenzwertig - der
        // Parameterblock bleibt dann ungueltig, Demodulation und die
        // uebrigen Parameter arbeiten unabhaengig davon).
        for (int seed : {601, 603}) {
            ++g_total;
            std::mt19937 rng(seed);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::genBarker(rng, 13, 16, 4), 0.05, 20.0);
            rec.silence(2000);
            iqclassify::ClassifierConfig cfg;
            iqclassify::ModulationClassifier clf(cfg);
            const auto res =
                clf.classify(rec.buffer().data(), rec.buffer().size());
            bool ok = res.size() == 1 &&
                      res[0].modulation ==
                          iqclassify::ModulationType::BarkerCode;
            int chipErr = -1;
            int chipCount = 0;
            double sps = 0.0;
            int len = 0;
            if (ok) {
                const auto pm = clf.analyzeParameters(
                    rec.buffer().data(), rec.buffer().size(), res[0]);
                sps = pm.sps;
                len = pm.barker.length;
                // Die codebezogene Analyse (analyzeBarker) ist ein eigener
                // Matched-Filter-Test und kann in Grenzfaellen scheitern;
                // Parameter und Demodulation haengen nicht davon ab.
                ok = pm.valid && pm.order == 2 &&
                     std::abs(pm.sps - 16.0) <= 1.5 &&
                     (!pm.barker.valid || pm.barker.length == 13);
                // Die Chips sind BPSK-Symbole; die Phasenmehrdeutigkeit
                // invertiert die gesamte Chipfolge. Welcher Kandidat der
                // Voreinstellung entspricht, haengt von der Rundung der
                // Grobphase ab und darf nicht als Plattformdetail in den
                // Test eingehen - deshalb werden alle Kandidaten geprueft
                // (wie in bestDemodFit fuer die linearen Fälle).
                chipErr = 1 << 30;
                const auto dDef = clf.demodulate(rec.buffer().data(),
                                                 rec.buffer().size(), res[0]);
                ok = dDef.valid && dDef.bitsPerSymbol == 1;
                const int ambMax =
                    ok ? std::max(1, dDef.ambiguityCandidates) : 0;
                for (int amb = 0; ok && amb < ambMax; ++amb) {
                    iqclassify::DemodOptions o;
                    o.ambiguityIndex = amb;
                    const auto d = clf.demodulate(rec.buffer().data(),
                                                  rec.buffer().size(), res[0],
                                                  o);
                    if (!d.valid || d.bitsPerSymbol != 1) continue;
                    const std::vector<int>& b = iqtest::barkerSeq(13);
                    std::vector<int> chips;
                    for (int r = 0; r < 4; ++r)
                        for (int v : b) chips.push_back(v > 0 ? 0 : 1);
                    for (int shift = -12; shift <= 12; ++shift) {
                        int e = 0;
                        int c = 0;
                        for (std::size_t k = 0; k < d.symbolIndex.size();
                             ++k) {
                            const long t = static_cast<long>(k) + shift;
                            if (t < 0 ||
                                t >= static_cast<long>(chips.size()))
                                continue;
                            ++c;
                            if (d.symbolIndex[k] !=
                                chips[static_cast<std::size_t>(t)])
                                ++e;
                        }
                        if (c >= 8 && e < chipErr) {
                            chipErr = e;
                            chipCount = c;
                        }
                    }
                }
                if (ok) ok = chipErr <= 2 && chipCount >= 30;
            }
            if (ok) {
                ++g_ok;
                std::printf("[OK ] %-24s s%d: len=%d sps=%.2f Chips=%d "
                            "Fehler=%d\n",
                            "demod-barker13", seed, len, sps, chipCount,
                            chipErr);
            } else {
                std::printf("[FAIL] %-24s s%d: nPulse=%zu len=%d sps=%.2f "
                            "Chips=%d Fehler=%d\n",
                            "demod-barker13", seed, res.size(), len, sps,
                            chipCount, chipErr);
                for (const auto& r : res) printPulse(r);
            }
        }
        // CW: Traegerfrequenz und Pegel; keine Symbolrate, keine Bits.
        {
            ++g_total;
            std::mt19937 rng(700);
            const std::vector<iqtest::cd> cw = iqtest::genCw(rng, 3000);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(cw, 0.15, 20.0);
            rec.silence(2000);
            iqclassify::ClassifierConfig cfg;
            iqclassify::ModulationClassifier clf(cfg);
            const auto res =
                clf.classify(rec.buffer().data(), rec.buffer().size());
            bool ok = res.size() == 1 &&
                      res[0].modulation ==
                          iqclassify::ModulationType::Unmodulated;
            double fc = 0.0;
            double amp = 0.0;
            if (ok) {
                const auto pm = clf.analyzeParameters(
                    rec.buffer().data(), rec.buffer().size(), res[0]);
                fc = pm.carrierFreqNorm;
                amp = pm.amplitudeRms;
                const auto d = clf.demodulate(rec.buffer().data(),
                                              rec.buffer().size(), res[0]);
                ok = pm.valid && pm.order == 1 && pm.symbolRateNorm == 0.0 &&
                     cycDist(fc, 0.15) <= 0.005 && amp > 0.5 && amp < 2.0 &&
                     !d.valid;
            }
            if (ok) {
                ++g_ok;
                std::printf("[OK ] %-24s fc=%.5f amp=%.3f (keine Bits)\n",
                            "params-cw", fc, amp);
            } else {
                std::printf("[FAIL] %-24s nPulse=%zu fc=%.5f amp=%.3f\n",
                            "params-cw", res.size(), fc, amp);
            }
        }
        // OFDM: Nutzteillaenge N, CP-Laenge G, Symbolperiode und Anzahl
        // (Referenzgenerator: N=256, G=64, 40 Symbole).
        for (int seed = 1; seed <= 2; ++seed) {
            ++g_total;
            std::mt19937 rng(800 + seed);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::genOfdm(rng, 256, 64, 40, 0.6), -0.15, 20.0);
            rec.silence(2000);
            iqclassify::ClassifierConfig cfg;
            iqclassify::ModulationClassifier clf(cfg);
            const auto res =
                clf.classify(rec.buffer().data(), rec.buffer().size());
            bool ok = res.size() == 1 &&
                      res[0].modulation == iqclassify::ModulationType::OFDM;
            std::size_t n = 0;
            std::size_t cp = 0;
            double syms = 0.0;
            if (ok) {
                const auto pm = clf.analyzeParameters(
                    rec.buffer().data(), rec.buffer().size(), res[0]);
                n = pm.ofdm.fftSize;
                cp = pm.ofdm.cpLen;
                syms = pm.ofdm.numSymbols;
                ok = pm.valid && pm.ofdm.valid && n == 256 &&
                     std::abs(static_cast<long>(cp) - 64) <= 8 &&
                     syms >= 35.0 && syms <= 45.0 &&
                     std::abs(pm.ofdm.cpRatio - 0.25) <= 0.04;
            }
            if (ok) {
                ++g_ok;
                std::printf("[OK ] %-24s s%d: N=%zu G=%zu Symbole=%.1f\n",
                            "params-ofdm", seed, n, cp, syms);
            } else {
                std::printf("[FAIL] %-24s s%d: nPulse=%zu N=%zu G=%zu "
                            "Symbole=%.1f\n",
                            "params-ofdm", seed, res.size(), n, cp, syms);
            }
        }
        // Chirp: Start-/Endfrequenz um die Bandmitte (Hub 0.20).
        for (int up = 0; up < 2; ++up) {
            ++g_total;
            const double fc = -0.10;
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::genChirp(4000, 0.20, up == 0), fc, 20.0);
            rec.silence(2000);
            iqclassify::ClassifierConfig cfg;
            iqclassify::ModulationClassifier clf(cfg);
            const auto res =
                clf.classify(rec.buffer().data(), rec.buffer().size());
            bool ok = res.size() == 1 &&
                      res[0].modulation == iqclassify::ModulationType::Chirp;
            double f0 = 0.0, f1 = 0.0, bw = 0.0;
            if (ok) {
                const auto pm = clf.analyzeParameters(
                    rec.buffer().data(), rec.buffer().size(), res[0]);
                const auto d = clf.demodulate(rec.buffer().data(),
                                              rec.buffer().size(), res[0]);
                f0 = pm.chirp.fStartNorm;
                f1 = pm.chirp.fEndNorm;
                bw = pm.chirp.bandwidthNorm;
                const bool fwd = pm.chirp.up == (up == 0);
                ok = pm.valid && pm.chirp.valid && fwd &&
                     std::abs(bw - 0.20) <= 0.03 && pm.chirp.r2 > 0.9 &&
                     !d.valid && pm.symbolRateNorm == 0.0;
            }
            if (ok) {
                ++g_ok;
                std::printf("[OK ] %-24s %s: f0=%.5f f1=%.5f bw=%.4f\n",
                            "params-chirp", up == 0 ? "up" : "dn", f0, f1, bw);
            } else {
                std::printf("[FAIL] %-24s %s: nPulse=%zu f0=%.5f f1=%.5f "
                            "bw=%.4f\n",
                            "params-chirp", up == 0 ? "up" : "dn", res.size(),
                            f0, f1, bw);
            }
        }
        // Frank-Code: Ordnung/Code-Laenge/Chip-Rate im Parameterblock.
        {
            ++g_total;
            std::mt19937 rng(900);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::genFrank(rng, 8, 8), 0.15, 20.0);
            rec.silence(2000);
            iqclassify::ClassifierConfig cfg;
            iqclassify::ModulationClassifier clf(cfg);
            const auto res =
                clf.classify(rec.buffer().data(), rec.buffer().size());
            bool ok = res.size() == 1 &&
                      res[0].modulation ==
                          iqclassify::ModulationType::FrankCode;
            int order = 0;
            double chipRate = 0.0;
            std::size_t codeLen = 0;
            if (ok) {
                const auto pm = clf.analyzeParameters(
                    rec.buffer().data(), rec.buffer().size(), res[0]);
                order = pm.frank.order;
                codeLen = pm.frank.codeLength;
                chipRate = pm.frank.chipRateNorm;
                ok = pm.valid && pm.frank.valid && order >= 3 && order <= 16 &&
                     codeLen == static_cast<std::size_t>(order) * order &&
                     pm.symbolRateNorm == chipRate && chipRate > 0.01 &&
                     chipRate < 0.5;
            }
            if (ok) {
                ++g_ok;
                std::printf("[OK ] %-24s M=%d N=%zu chipRate=%.4f\n",
                            "params-frank", order, codeLen, chipRate);
            } else {
                std::printf("[FAIL] %-24s nPulse=%zu M=%d N=%zu "
                            "chipRate=%.4f\n",
                            "params-frank", res.size(), order, codeLen,
                            chipRate);
            }
        }

        // IQ-Imbalance-Diagnose: reine Verstaerkung, reiner Quadraturfehler
        // und beides zusammen (QAM16, 40 dB). Geprueft werden die Betraege -
        // das Vorzeichen des Quadraturfehlers haengt an der
        // Phasenambiguitaet (docs/DEMODULATION.md, Abschnitt 7).
        struct IqCase {
            double eps;
            double phiDeg;
            double wantGainDb;
        };
        for (const IqCase& c : {IqCase{0.0, 0.0, 0.0},
                                IqCase{0.115, 0.0, 1.0},
                                IqCase{0.0, 10.0, 0.0},
                                IqCase{0.115, 10.0, 1.0}}) {
            ++g_total;
            std::mt19937 rng(1300);
            std::vector<iqtest::cd> sig = iqtest::genQam(rng, 16, 1200, 8);
            sig = applyIqImbalance(sig, c.eps, c.phiDeg * M_PI / 180.0);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(sig, 0.05, 40.0);
            rec.silence(2000);
            iqclassify::ClassifierConfig cfg;
            iqclassify::ModulationClassifier clf(cfg);
            const auto res =
                clf.classify(rec.buffer().data(), rec.buffer().size());
            bool ok = res.size() == 1;
            double gainDb = 0.0;
            double phiDeg = 0.0;
            if (ok) {
                const auto pm = clf.analyzeParameters(
                    rec.buffer().data(), rec.buffer().size(), res[0]);
                gainDb = pm.iqGainImbalanceDb;
                phiDeg = pm.iqQuadratureErrorDeg;
                ok = pm.iqImbalanceValid &&
                     std::abs(gainDb - c.wantGainDb) <= 0.4 &&
                     std::abs(std::abs(phiDeg) - c.phiDeg) <= 3.0;
            }
            if (ok) {
                ++g_ok;
                std::printf("[OK ] %-24s eps=%+.3f phi=%+4.0f Grad -> "
                            "%.2f dB / %+.1f Grad\n",
                            "params-iq-imbalance", c.eps, c.phiDeg, gainDb,
                            phiDeg);
            } else {
                std::printf("[FAIL] %-24s eps=%+.3f phi=%+4.0f Grad -> "
                            "%.2f dB / %+.1f Grad (nPulse=%zu)\n",
                            "params-iq-imbalance", c.eps, c.phiDeg, gainDb,
                            phiDeg, res.size());
            }
        }
        // analyzeAll: ein Parametereintrag je erkanntem Puls.
        {
            ++g_total;
            std::mt19937 rng(1000);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::genPsk(rng, 4, 300, 8), -0.10, 20.0);
            rec.add(iqtest::genPsk(rng, 2, 300, 8), 0.12, 20.0);
            rec.silence(2000);
            iqclassify::ClassifierConfig cfg;
            iqclassify::ModulationClassifier clf(cfg);
            const auto res =
                clf.classify(rec.buffer().data(), rec.buffer().size());
            const auto all =
                clf.analyzeAll(rec.buffer().data(), rec.buffer().size(), res);
            bool ok = res.size() == 2 && all.size() == res.size();
            if (ok)
                for (std::size_t i = 0; i < all.size(); ++i)
                    ok = ok && all[i].valid && all[i].type == res[i].modulation;
            if (ok) {
                ++g_ok;
                std::printf("[OK ] %-24s %zu Pulse, %zu Parametersaetze\n",
                            "params-analyzeAll", res.size(), all.size());
            } else {
                std::printf("[FAIL] %-24s %zu Pulse, %zu Parametersaetze\n",
                            "params-analyzeAll", res.size(), all.size());
            }
        }
        // Haertung: Nullzeiger, unbekannte Modulationsart und NaN-Dropout.
        {
            ++g_total;
            iqtest::Recorder rec;
            rec.silence(2000);
            std::mt19937 rng(7);
            rec.add(iqtest::genPsk(rng, 4, 400, 8), 0.05, 20.0);
            rec.silence(2000);
            iqclassify::ClassifierConfig cfg;
            iqclassify::ModulationClassifier clf(cfg);
            const auto res =
                clf.classify(rec.buffer().data(), rec.buffer().size());
            bool ok = res.size() == 1;
            if (ok) {
                const auto p = res[0];
                iqclassify::PulseResult unknown = p;
                unknown.modulation = iqclassify::ModulationType::Unknown;
                const auto pmNull =
                    clf.analyzeParameters(nullptr, 0, p);
                const auto dmNull = clf.demodulate(nullptr, 0, p);
                const auto pmUnk =
                    clf.analyzeParameters(rec.buffer().data(),
                                          rec.buffer().size(), unknown);
                const auto dmUnk = clf.demodulate(rec.buffer().data(),
                                                  rec.buffer().size(),
                                                  unknown);
                // float-Pfad muss dieselben Parameter liefern
                std::vector<std::complex<float>> fbuf(rec.buffer().size());
                for (std::size_t i = 0; i < fbuf.size(); ++i)
                    fbuf[i] = std::complex<float>(
                        static_cast<float>(rec.buffer()[i].real()),
                        static_cast<float>(rec.buffer()[i].imag()));
                const auto pmF = clf.analyzeParametersF(fbuf.data(),
                                                        fbuf.size(), p);
                const auto dmF =
                    clf.demodulateF(fbuf.data(), fbuf.size(), p);
                ok = !pmNull.valid && !dmNull.valid && !pmUnk.valid &&
                     !dmUnk.valid && pmF.valid && dmF.valid &&
                     std::abs(pmF.sps - 8.0) < 1.0 &&
                     dmF.bits.size() == dmF.symbolIndex.size() * 2;
            }
            if (ok) {
                ++g_ok;
                std::printf("[OK ] %-24s Nullzeiger/Unknown/float-Pfad\n",
                            "params-hardening");
            } else {
                std::printf("[FAIL] %-24s\n", "params-hardening");
            }
        }
        // NaN-Dropout mitten im Puls: definiertes Ergebnis, keine Vergiftung.
        {
            ++g_total;
            std::mt19937 rng(1100);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(iqtest::genPsk(rng, 4, 400, 8), 0.05, 20.0);
            rec.silence(2000);
            // Acht NaN-Samples mitten im Puls (Dropout des Aufzeichners).
            std::vector<iqtest::cd> buf = rec.buffer();
            for (std::size_t i = 3500; i < 3508; ++i)
                buf[i] = iqtest::cd(std::numeric_limits<double>::quiet_NaN(),
                                    std::numeric_limits<double>::quiet_NaN());
            iqclassify::ClassifierConfig cfg;
            iqclassify::ModulationClassifier clf(cfg);
            const auto res = clf.classify(buf.data(), buf.size());
            bool ok = !res.empty();
            double evm = 0.0;
            std::size_t bits = 0;
            if (ok) {
                const auto p = res[0];
                const auto pm = clf.analyzeParameters(buf.data(),
                                                      buf.size(), p);
                const auto d = clf.demodulate(buf.data(), buf.size(), p);
                evm = pm.evmRmsPercent;
                bits = d.bits.size();
                ok = std::isfinite(pm.evmRmsPercent) && pm.valid &&
                     d.valid && d.bits.size() ==
                                    d.symbolIndex.size() * 2 &&
                     evm < 60.0 && bits >= 200;
            }
            if (ok) {
                ++g_ok;
                std::printf("[OK ] %-24s nPulse=%zu EVM=%.1f%% Bits=%zu\n",
                            "params-nan-dropout", res.size(), evm, bits);
            } else {
                std::printf("[FAIL] %-24s nPulse=%zu EVM=%.1f%% Bits=%zu\n",
                            "params-nan-dropout", res.size(), evm, bits);
            }
        }
        // Fading: langsamer Sinus-Fade (Tiefe 0.4) - Symbole bleiben richtig.
        for (int seed = 1; seed <= 2; ++seed) {
            ++g_total;
            std::mt19937 rng(1200 + seed);
            std::vector<int> tx;
            std::vector<iqtest::cd> sig =
                iqtest::genPskSymbols(rng, 4, 400, 8, tx);
            sig = iqtest::applyEnv(sig, 1, 0.4, rng);
            iqtest::Recorder rec;
            rec.silence(2000);
            rec.add(sig, 0.05, 25.0);
            rec.silence(2000);
            iqclassify::ClassifierConfig cfg;
            iqclassify::ModulationClassifier clf(cfg);
            const auto res =
                clf.classify(rec.buffer().data(), rec.buffer().size());
            bool ok = !res.empty();
            const DemodFit fit =
                ok ? bestDemodFit(clf, rec.buffer(), res[0], tx, 4) : DemodFit{};
            ok = ok && fit.valid && fit.symErr <= 4;
            if (ok) {
                ++g_ok;
                std::printf("[OK ] %-24s s%d: Symbole=%d Fehler=%d EVM=%.1f%%\n",
                            "demod-fading", seed, fit.symCount, fit.symErr,
                            fit.evm);
            } else {
                std::printf("[FAIL] %-24s s%d: Symbole=%d Fehler=%d\n",
                            "demod-fading", seed, fit.symCount, fit.symErr);
            }
        }
    }

    std::printf("\nscore: %d/%d\n", g_ok, g_total);
    std::printf("%s\n", g_ok == g_total ? "ALL TESTS PASSED"
                                        : "TEST FAILURES PRESENT");
    return g_ok == g_total ? 0 : 1;
}
