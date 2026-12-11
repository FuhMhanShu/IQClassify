// IQClassify - Stufe 1 (grobe Klasse), Stufe 2 (Modulationsart) und
// Klassifikator-Fassade.
//
// Alle Schwellwerte und Entscheidungsequenzen entsprechen eins zu eins der
// gegen simulierten Pulsen (SNR 5..20 dB, sps 4/8/16) validierten
// Referenzimplementierung; siehe docs/METHODOLOGY.md.

#include "iqclassify/Classifier.hpp"

#include "iqclassify/PulseSegmenter.hpp"
#include "iqclassify/SymbolSync.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <iomanip>
#include <locale>
#include <sstream>
#include <utility>
#include <vector>

namespace iqclassify {

const char* toString(ModulationType t) {
    switch (t) {
        case ModulationType::Unknown: return "Unknown";
        case ModulationType::Unmodulated: return "Unmodulated";
        case ModulationType::BPSK: return "BPSK";
        case ModulationType::QPSK: return "QPSK";
        case ModulationType::FSK2: return "FSK2";
        case ModulationType::Chirp: return "Chirp";
        case ModulationType::OFDM: return "OFDM";
        case ModulationType::QAM16: return "QAM16";
        case ModulationType::QAM64: return "QAM64";
        case ModulationType::QAM256: return "QAM256";
        case ModulationType::FrankCode: return "FrankCode";
        case ModulationType::PCode: return "PCode";
        case ModulationType::BarkerCode: return "BarkerCode";
    }
    return "Unknown";
}

namespace {

// Exportwerte gleich formatieren; JSON kennt weder NaN noch Infinity.
void writePulseNumber(std::ostream& out, double value, bool json) {
    if (std::isfinite(value)) out << value;
    else if (json) out << "null";
}

void writePulseFields(std::ostream& out, const PulseResult& pulse, bool json) {
    const auto key = [&](const char* name) {
        if (json) out << '"' << name << "\":";
    };
    const auto number = [&](const char* name, double value) {
        out << ','; key(name); writePulseNumber(out, value, json);
    };
    const auto flag = [&](const char* name, bool value) {
        out << ','; key(name); out << (value ? "true" : "false");
    };
    if (json) out << '{';
    key("startSample"); out << pulse.startSampleFine;
    out << ','; key("numSamples"); out << pulse.numSamplesFine;
    out << ','; key("modulation");
    if (json) out << '"';
    out << toString(pulse.modulation);
    if (json) out << '"';
    number("centerFreqNorm", pulse.centerFreqRefined);
    number("bandwidthNorm", static_cast<double>(pulse.bandwidthNorm));
    number("snrDb", static_cast<double>(pulse.snrDb));
    number("confidence", static_cast<double>(pulse.confidence));
    number("confidenceRaw", static_cast<double>(pulse.confidenceRaw));
    flag("ambiguous", pulse.ambiguous);
    flag("weakSignalDetection", pulse.weakSignalDetection);
    flag("truncated", pulse.truncated);
    flag("correctionDrift", pulse.correctionDrift);
    flag("correctionEcho", pulse.correctionEcho);
    flag("correctionImageReject", pulse.correctionImageReject);
    flag("correctionFading", pulse.correctionFading);
    out << ','; key("burstIndex"); out << pulse.burstIndex;
    out << ','; key("burstCount"); out << pulse.burstCount;
    if (json) out << '}';
}

} // namespace

std::string pulsesToJson(const std::vector<PulseResult>& pulses) {
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << std::setprecision(std::numeric_limits<double>::max_digits10) << '[';
    for (std::size_t i = 0; i < pulses.size(); ++i) {
        if (i != 0) out << ',';
        writePulseFields(out, pulses[i], true);
    }
    out << ']';
    return out.str();
}

std::string pulsesToCsv(const std::vector<PulseResult>& pulses) {
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << std::setprecision(std::numeric_limits<double>::max_digits10)
        << "startSample,numSamples,modulation,centerFreqNorm,bandwidthNorm,snrDb,"
           "confidence,confidenceRaw,ambiguous,weakSignalDetection,truncated,"
           "correctionDrift,correctionEcho,correctionImageReject,correctionFading,burstIndex,burstCount\n";
    for (const auto& pulse : pulses) {
        writePulseFields(out, pulse, false);
        out << '\n';
    }
    return out.str();
}

const char* toString(CoarseClass c) {
    switch (c) {
        case CoarseClass::Unknown: return "Unknown";
        case CoarseClass::Tone: return "Tone";
        case CoarseClass::FrequencyModulated: return "FrequencyModulated";
        case CoarseClass::PhaseModulated: return "PhaseModulated";
        case CoarseClass::NoiseLike: return "NoiseLike";
    }
    return "Unknown";
}

namespace {

const double kPi = 3.14159265358979323846;

using cd = detail::cd;

// Rundung fuer Ausgabewerte (Paritaet mit der Referenzausgabe).
double roundTo(double v, int decimals) {
    const double f = std::pow(10.0, decimals);
    return std::round(v * f) / f;
}

// Zyklische Normierung einer fraktionalen Frequenz nach [0, 1).
double wrap01(double f) {
    f = std::fmod(f, 1.0);
    if (f < 0.0) f += 1.0;
    return f;
}

// Skaliert die sample-basierten Schwellwerte fuer ein um U hochgesampletes
// Signal (Folgestufen sehen die Rate U); symbol- und bin-relative Groessen
// bleiben unveraendert (Bin-Schwellen skalieren mit nft automatisch).
ClassifierConfig scaleForUpsample(const ClassifierConfig& c, std::size_t U) {
    if (U <= 1) return c;
    ClassifierConfig r = c;
    const auto m = [U](std::size_t v) { return v * U; };
    const auto ml = [U](long v) { return v * static_cast<long>(U); };
    // Sample-basierte Groessen skalieren mit U. segFloorGroup zaehlt Bloecke
    // (n/segWin ist rateninvariant) und bleibt unveraendert; ebenso Symbol-
    // und Histogramm-Anzahlen.
    r.segWin = m(c.segWin);
    r.segMargin = m(c.segMargin);
    r.minPulseLen = m(c.minPulseLen);
    r.minAnalyzeLen = m(c.minAnalyzeLen);
    r.detectWin = m(c.detectWin);
    // Bin-basierte Groessen skalieren mit U (nft waechst mit detectWin).
    r.tBwCwBins = m(c.tBwCwBins);
    r.ofdmMinBandBins = m(c.ofdmMinBandBins);
    r.satMergeMin = ml(c.satMergeMin);
    r.ofdmTauMin = ml(c.ofdmTauMin);
    r.ofdmTauMax = ml(c.ofdmTauMax);
    r.tCpMinTau = ml(c.tCpMinTau);
    r.cpCleanWin = ml(c.cpCleanWin);
    r.cpHalfTol = ml(c.cpHalfTol);
    r.cpIsolation = ml(c.cpIsolation);
    return r;
}

// Skaliert die sample-basierten Schwellwerte fuer einen um D dezimierten
// Kanal (die Folgestufen sehen den Kanal mit Rate 1/D); symbol- und
// verhaeltnisbasierte Groessen bleiben unveraendert.
ClassifierConfig scaleForDecimation(const ClassifierConfig& c,
                                    std::size_t D) {
    if (D <= 1) return c;
    ClassifierConfig r = c;
    const auto sd = [D](std::size_t v) {
        const std::size_t q = v / D;
        return q > 0 ? q : 1;
    };
    const auto sl = [D](long v) {
        const long q = v / static_cast<long>(D);
        return q > 0 ? q : 1;
    };
    // segFloorGroup zaehlt Bloecke (n/segWin ist rateninvariant) -> unveraendert.
    r.segWin = sd(c.segWin);
    r.segMargin = sd(c.segMargin);
    r.minPulseLen = sd(c.minPulseLen);
    r.detectWin = sd(c.detectWin);
    r.tBwCwBins = sd(c.tBwCwBins);
    r.ofdmTauMin = sl(c.ofdmTauMin);
    r.ofdmTauMax = sl(c.ofdmTauMax);
    r.ofdmMinBandBins = sd(c.ofdmMinBandBins);
    r.tCpMinTau = sl(c.tCpMinTau);
    r.cpCleanWin = sl(c.cpCleanWin);
    r.cpHalfTol = sl(c.cpHalfTol);
    r.cpIsolation = sl(c.cpIsolation);
    r.satMergeMin = sl(c.satMergeMin);
    return r;
}

// Gemeinsame Batch-Schaetzer (Symboltakt, Augenoeffnung, Resttraeger,
// CP-Evidenz): eine Implementierung in src/SymbolSync.cpp, die auch die
// Parameter-/Demodulations-API (src/Demodulator.cpp) nutzt.
using detail::carrierFromSymbols;
using detail::cpAutocorrPeak;
using detail::CpEvidence;
using detail::cpHalfConsistency;
using detail::estimateSymbolsRobust;
using detail::eyeOffset;
using detail::mfSymbols;
using detail::rsFromCyclic;
using detail::sanitizeSlice;

// --------------------------------------------------------------------------
// Konstellationsstatistik
// --------------------------------------------------------------------------
double foldConc(const std::vector<double>& ph, int m) {
    cd acc(0.0, 0.0);
    for (double p : ph) {
        const double a = static_cast<double>(m) * p;
        acc += cd(std::cos(a), std::sin(a));
    }
    return std::abs(acc) / static_cast<double>(ph.size());
}

// 2-PSK-Faltkonzentration auf den energie-tragenden Samples (env-gefiltert):
// robust gegen Rausch-Guards am Crop-Rand (BPSK/Barker vs. OFDM/CP).
double fold2Gated(const Features& f, const ClassifierConfig& cfg) {
    double me = 0.0;
    for (double e : f.env) me += e;
    me /= static_cast<double>(f.env.size());
    std::vector<double> ph;
    ph.reserve(f.ph.size());
    for (std::size_t i = 0; i < f.ph.size(); ++i)
        if (f.env[i] >= cfg.histEnvRel * me) ph.push_back(f.ph[i]);
    return ph.size() >= 8 ? foldConc(ph, 2) : 0.0;
}

double kappa(const std::vector<cd>& s) {
    const double n = static_cast<double>(s.size());
    double m2 = 0.0;
    double m4 = 0.0;
    cd m22(0.0, 0.0);
    for (const cd& v : s) {
        const double a = std::abs(v);
        m2 += a * a;
        m4 += a * a * a * a;
        m22 += v * v;
    }
    m2 /= n;
    m4 /= n;
    m22 /= n;
    const double c42 = m4 - std::norm(m22) - 2.0 * m2 * m2;
    return -c42 / (m2 * m2);
}

double snrCorrectK42(double k42Obs, double snrDb) {
    const double r = std::pow(10.0, snrDb / 10.0);
    return k42Obs * (1.0 + 1.0 / r) * (1.0 + 1.0 / r);
}

// --------------------------------------------------------------------------
// Frank-Code-Test (polyphase Radar-Code)
// --------------------------------------------------------------------------
// Die Momentanfrequenz eines Frank-Codes der Ordnung M ist eine Treppe mit
// M Stufen: jede Stufe dauert M*sps Samples, die Stufen-Mitten liegen
// gleichabstaendig auf dem Frequenzkreis und werden in der Zeit monoton
// durchlaufen. Rueckgabe: Ordnung M (>= tFrankMinModes) oder 0; r2Out
// erhaelt das R^2 der Stufen-Mitten gegen den Stufen-Index.
int detectFrankOrder(const Features& f, const ClassifierConfig& cfg,
                     double* r2Out = nullptr, double* platLenOut = nullptr,
                     double* dirOut = nullptr) {
    if (r2Out) *r2Out = 0.0;
    if (platLenOut) *platLenOut = 0.0;
    if (dirOut) *dirOut = 1.0;
    const std::size_t n = f.n;
    if (n < 96) return 0;
    const std::size_t n1 = n - 1;
    double me = 0.0;
    for (double e : f.env) me += e;
    me /= static_cast<double>(n);
    const double gate = cfg.histEnvRel * me;
    // Median-Filter ueber finst (killt die Spruenge an den Chipgrenzen).
    const std::size_t W = n1 / 256 > 3 ? n1 / 256 : 3;
    std::vector<double> fm(n1);
    for (std::size_t i = 0; i < n1; ++i) {
        std::vector<double> w;
        w.reserve(2 * W + 1);
        const std::size_t lo = i >= W / 2 ? i - W / 2 : 0;
        const std::size_t hi = std::min(n1 - 1, i + W / 2);
        for (std::size_t j = lo; j <= hi; ++j)
            if (f.env[j] >= gate) w.push_back(f.finst[j]);
        if (w.empty()) {
            fm[i] = f.finst[i];
            continue;
        }
        std::sort(w.begin(), w.end());
        fm[i] = w[w.size() / 2];
    }
    // Histogramm der gefilterten Werte ueber den beobachteten Bereich
    // [fmin, fmax] (der Sweep eines Frank-Codes belegt nur einen Teil des
    // Frequenzkreises).
    double fmin = 1e300, fmax = -1e300;
    std::size_t tot = 0;
    for (std::size_t i = 0; i < n1; ++i) {
        if (f.env[i] < gate) continue;
        fmin = std::min(fmin, fm[i]);
        fmax = std::max(fmax, fm[i]);
        ++tot;
    }
    if (tot < 48 || !(fmax - fmin > 1e-9)) return 0;
    const int Q = 64;
    const double scale = Q / (fmax - fmin);
    std::vector<double> hist(static_cast<std::size_t>(Q), 0.0);
    for (std::size_t i = 0; i < n1; ++i) {
        if (f.env[i] < gate) continue;
        int b = static_cast<int>((fm[i] - fmin) * scale);
        if (b >= Q) b = Q - 1;
        hist[static_cast<std::size_t>(b)] += 1.0;
    }
    // geglaettete Gruppen (wie das Moden-Histogramm in extractFeatures)
    std::vector<double> sm(static_cast<std::size_t>(Q), 0.0);
    for (int i = 0; i < Q; ++i) {
        double acc = hist[static_cast<std::size_t>(i)];
        if (i > 0) acc += hist[static_cast<std::size_t>(i - 1)];
        if (i < Q - 1) acc += hist[static_cast<std::size_t>(i + 1)];
        sm[static_cast<std::size_t>(i)] = acc / 3.0;
    }
    const double hmax = *std::max_element(sm.begin(), sm.end());
    if (hmax <= 0.0) return 0;
    struct Grp {
        double mass;
        double center;
    };
    std::vector<Grp> groups;
    {
        int i = 0;
        while (i < Q) {
            if (sm[static_cast<std::size_t>(i)] > cfg.modeBinThr * hmax) {
                int j = i;
                while (j + 1 < Q &&
                       sm[static_cast<std::size_t>(j + 1)] > cfg.modeBinThr * hmax)
                    ++j;
                double mass = 0.0, csum = 0.0;
                for (int k = i; k <= j; ++k) {
                    mass += hist[static_cast<std::size_t>(k)];
                    csum += hist[static_cast<std::size_t>(k)] *
                            (fmin + (k + 0.5) / scale);
                }
                groups.push_back({mass, mass > 0 ? csum / mass : 0.0});
                i = j + 1;
            } else {
                ++i;
            }
        }
    }
    if (groups.size() < 2) return 0;
    // Sweep ueber die +-0.5-Grenze: ins lineare Frame aufdrehen
    if (fmax - fmin > 0.4)
        for (Grp& g : groups)
            if (g.center < 0.0) g.center += 1.0;
    std::sort(groups.begin(), groups.end(),
              [](const Grp& a, const Grp& b) { return a.center < b.center; });
    // fein aufgeteilte Stufen (Rausch-Splits) verschmelzen
    {
        bool merged = true;
        while (merged && groups.size() > 2) {
            merged = false;
            std::vector<double> g0;
            for (std::size_t k = 0; k + 1 < groups.size(); ++k)
                g0.push_back(groups[k + 1].center - groups[k].center);
            std::vector<double> gs = g0;
            std::sort(gs.begin(), gs.end());
            const double med = gs[gs.size() / 2];
            for (std::size_t k = 0; k + 1 < groups.size(); ++k) {
                if (g0[k] < 0.45 * med) {
                    Grp& a = groups[k];
                    const Grp b = groups[k + 1];
                    const double m = a.mass + b.mass;
                    a.center = (a.center * a.mass + b.center * b.mass) / m;
                    a.mass = m;
                    groups.erase(groups.begin() + static_cast<std::ptrdiff_t>(k + 1));
                    merged = true;
                    break;
                }
            }
        }
    }
    // mediane Stufendauer (vor dem Verschmelzen fein geteilter Stufen):
    // eine Stufe dauert ~ M Chips -> Chip-Laenge = platLen/M
    if (platLenOut)
        *platLenOut = static_cast<double>(tot) /
                      static_cast<double>(groups.size());
    const int P = static_cast<int>(groups.size());
    if (P < cfg.tFrankMinModes || P > cfg.tFrankMaxModes) return 0;
    // Coverage: Anteil der gated Samples in Stufen
    double msum = 0.0;
    for (const Grp& g : groups) msum += g.mass;
    if (msum < cfg.tFrankCover * static_cast<double>(tot)) return 0;
    // interne Stufen-Abstaende gleichmaessig?
    std::vector<double> gaps;
    for (int k = 0; k < P - 1; ++k)
        gaps.push_back(groups[static_cast<std::size_t>(k) + 1].center -
                       groups[static_cast<std::size_t>(k)].center);
    const double gmin = *std::min_element(gaps.begin(), gaps.end());
    const double gmax = *std::max_element(gaps.begin(), gaps.end());
    if (gmin <= 0.0 || gmax > 2.2 * gmin) return 0;
    // R^2 der Stufen-Mitten gegen den Index
    double sx = 0.0, sy = 0.0, sxx = 0.0, sxy = 0.0;
    for (int k = 0; k < P; ++k) {
        const double x = k, y = groups[static_cast<std::size_t>(k)].center;
        sx += x; sy += y; sxx += x * x; sxy += x * y;
    }
    const double den = P * sxx - sx * sx;
    double r2 = 0.0;
    if (std::abs(den) > 1e-30) {
        const double b = (P * sxy - sx * sy) / den;
        const double a = (sy - b * sx) / P;
        double ssr = 0.0, sst = 0.0;
        for (int k = 0; k < P; ++k) {
            const double x = k, y = groups[static_cast<std::size_t>(k)].center;
            const double yh = a + b * x;
            ssr += (y - yh) * (y - yh);
            sst += (y - sy / P) * (y - sy / P);
        }
        r2 = sst > 1e-30 ? 1.0 - ssr / sst : 0.0;
    }
    if (r2 < cfg.tFrankR2) return 0;
    if (r2Out) *r2Out = r2;
    // Stufendauer in der Zeit: jeder Stufe ein langer Run (beim Frank-Code
    // M*sps Samples; beim PSK-Rauschen nur kurze Runs).
    {
        std::vector<std::size_t> maxRun(static_cast<std::size_t>(P), 0);
        int prev = -1;
        std::size_t run = 0;
        // Zeitfolge der Stufen: Run-Mittel der gefilterten finst je
        // zusammenhaengendem Run (liefert die Richtung der Treppe).
        std::vector<double> runMean;
        std::vector<double> runPos;
        std::size_t runStart = 0;
        double runSum = 0.0;
        for (std::size_t i = 0; i < n1; ++i) {
            if (f.env[i] < gate) continue;
            int best = 0;
            double bd = 1e300;
            for (int k = 0; k < P; ++k) {
                double d = fm[i] - groups[static_cast<std::size_t>(k)].center;
                d = std::fmod(d + 1.5, 1.0) - 0.5;
                d = std::abs(d);
                if (d < bd) { bd = d; best = k; }
            }
            if (prev >= 0 && best != prev) {
                maxRun[static_cast<std::size_t>(prev)] =
                    std::max(maxRun[static_cast<std::size_t>(prev)], run);
                runMean.push_back(runSum / static_cast<double>(run));
                runPos.push_back(static_cast<double>(runStart));
                run = 0;
                runStart = i;
                runSum = 0.0;
            }
            ++run;
            runSum += fm[i];
            prev = best;
        }
        if (prev >= 0) {
            maxRun[static_cast<std::size_t>(prev)] =
                std::max(maxRun[static_cast<std::size_t>(prev)], run);
            runMean.push_back(runSum / static_cast<double>(run));
            runPos.push_back(static_cast<double>(runStart));
        }
        const std::size_t lMin = tot / (3 * static_cast<std::size_t>(P)) > 8
                                     ? tot / (3 * static_cast<std::size_t>(P))
                                     : 8;
        for (int k = 0; k < P; ++k)
            if (maxRun[static_cast<std::size_t>(k)] < lMin) return 0;
        // Richtung der Treppe in der Zeit: die Run-Mittel werden mit der
        // Chip-Periode p = 1/sps entwrappt (sonst kippt das Vorzeichen am
        // Faltungsrand +/-0.5/sps), dann linear gegen die Run-Position
        // gefittet. sps kommt aus der Run-Struktur: eine Stufe (Zeile des
        // Codes) ist ein langer Run der Laenge M*sps, also sps ~ rowLen^2 /
        // span. Frank steigt (> 0), P1/P2 fallen (< 0).
        if (dirOut && runMean.size() >= 3) {
            std::vector<double> lm, lp;
            for (std::size_t k = 0; k < runMean.size(); ++k) {
                const double len =
                    (k + 1 < runMean.size() ? runPos[k + 1]
                                            : static_cast<double>(n1)) -
                    runPos[k];
                if (len >= static_cast<double>(lMin)) {
                    lm.push_back(runMean[k]);
                    lp.push_back(runPos[k]);
                }
            }
            if (lm.size() >= 3) {
                std::vector<double> ls;
                for (std::size_t k = 0; k + 1 < lm.size(); ++k)
                    ls.push_back(lp[k + 1] - lp[k]);
                std::sort(ls.begin(), ls.end());
                const double rowLen = ls[ls.size() / 2];
                const double span = lp.back() - lp.front() + rowLen;
                double p = span / (rowLen * rowLen);
                std::vector<double> steps;
                for (std::size_t k = 0; k + 1 < lm.size(); ++k) {
                    const double d =
                        std::fmod(lm[k + 1] - lm[k] + 1.5, 1.0) - 0.5;
                    steps.push_back(std::abs(d));
                }
                std::sort(steps.begin(), steps.end());
                const double medStep = steps[steps.size() / 2];
                if (p < 2.0 * medStep || p > 0.45) p = 1.0;
                std::vector<double> u(lm.size());
                u[0] = lm[0];
                for (std::size_t k = 1; k < lm.size(); ++k) {
                    const double d = lm[k] - u[k - 1];
                    double r = std::fmod(d + p / 2.0, p);
                    if (r < 0.0) r += p;
                    r -= p / 2.0;
                    u[k] = u[k - 1] + r;
                }
                // Eigene Namen (dir*): die Summen des Ganzpuls-Chirp-Fits
                // heissen sx/sy/... und dienen einer anderen Geraden.
                double dirSumX = 0.0, dirSumY = 0.0, dirSumXX = 0.0,
                       dirSumXY = 0.0;
                const double R = static_cast<double>(lm.size());
                for (std::size_t k = 0; k < lm.size(); ++k) {
                    dirSumX += lp[k];
                    dirSumY += u[k];
                    dirSumXX += lp[k] * lp[k];
                    dirSumXY += lp[k] * u[k];
                }
                const double dirDet = R * dirSumXX - dirSumX * dirSumX;
                if (std::abs(dirDet) > 1e-30)
                    *dirOut =
                        (R * dirSumXY - dirSumX * dirSumY) / dirDet;
            }
        }
    }
    return P;
}

// --------------------------------------------------------------------------
// Phasen-Gesetze der M x M polyphase Codes (Chip k = i*M + j)
// --------------------------------------------------------------------------
double polyLawPhase(int law, int M, int i, int j) {
    switch (law) {
        case 0:
            return 2.0 * kPi * i * j / M;               // Frank
        case 1:
            return -(kPi / M) * (M - 2 * i) * (M - 2 * j);  // P1
        default:
            return -(kPi / M) * (M - 2 * i) * (M - 2 * j - 1);  // P2
    }
}

// RMS-Phasenfehler der an den Chip-Mitten rekonstruierten Phasen gegen ein
// Phasen-Gesetz (Offset-frei ueber den zirkularen Mittelwert).
double lawErr(const std::vector<cd>& y, const Features& f, double chipLen,
              int M, int law) {
    const std::size_t N = static_cast<std::size_t>(M) * M;
    double me = 0.0;
    for (double e : f.env) me += e;
    me /= static_cast<double>(f.env.size());
    std::vector<cd> z;
    z.reserve(N);
    for (std::size_t k = 0; k < N; ++k) {
        std::size_t ci =
            static_cast<std::size_t>((static_cast<double>(k) + 0.5) * chipLen);
        if (ci >= y.size()) ci = y.size() - 1;
        if (ci >= f.env.size() || f.env[ci] < 0.4 * me) continue;  // Rand-Chips
        double ph = std::atan2(y[ci].imag(), y[ci].real()) -
                    2.0 * kPi * f.residF * static_cast<double>(ci);
        ph -= polyLawPhase(law, M, static_cast<int>(k / M),
                           static_cast<int>(k % M));
        z.push_back(cd(std::cos(ph), std::sin(ph)));
    }
    if (z.size() < 9) return 1e300;
    cd acc(0.0, 0.0);
    for (const cd& v : z) acc += v;
    const double meanPh = std::atan2(acc.imag(), acc.real());
    double err = 0.0;
    for (const cd& v : z) {
        double d = std::atan2(v.imag(), v.real()) - meanPh;
        d = std::fmod(d + 3.0 * kPi, 2.0 * kPi) - kPi;
        err += d * d;
    }
    return std::sqrt(err / static_cast<double>(z.size()));
}

// Bestes Phasen-Gesetz fuer die Code-Phasen des Slices: probiert Frank/P1/P2
// mit Ordnungen um Mapprox und gibt 0/1/2 zurueck (0 = Frank).
int polyLawMatch(const std::vector<cd>& y, const Features& f, int Mapprox,
                 double platLen, int* Mbest = nullptr,
                 double* errBest = nullptr) {
    (void)platLen;  // Chip-Laenge wird aus y.size()/M^2 geschaetzt
    int bestLaw = 0;
    int bestM = Mapprox > 3 ? Mapprox : 3;
    double bestErr = 1e300;
    double bestFrankErr = 1e300;
    int bestFrankM = bestM;
    const int lo = Mapprox > 4 ? Mapprox : 4;  // Merging unterschaetzt M nie
    const int hi = 2 * Mapprox + 2 < 48 ? 2 * Mapprox + 2 : 48;
    for (int M = lo; M <= hi; ++M) {
        const std::size_t N = static_cast<std::size_t>(M) * M;
        if (N > y.size() || N < 9) continue;
        // Chip-Laenge: der Crop enthaelt ca. M^2 Chips; um n/N fein suchen
        // (1%-Schritte, damit die Drift ueber M^2 Chips klein bleibt).
        const double chip0 = static_cast<double>(y.size()) / N;
        for (int law = 0; law < 3; ++law) {
            double bestE = 1e300;
            for (int o = -8; o <= 8; ++o) {
                double chipLen = chip0 * (1.0 + 0.01 * o);
                if (chipLen < 1.0) chipLen = 1.0;
                bestE = std::min(bestE, lawErr(y, f, chipLen, M, law));
            }
            const double err = bestE;
            if (err < bestErr) {
                bestErr = err;
                bestLaw = law;
                bestM = M;
            }
            if (law == 0 && err < bestFrankErr) {
                bestFrankErr = err;
                bestFrankM = M;
            }
        }
    }
    if (Mbest) *Mbest = bestM;
    if (errBest) *errBest = bestErr;
    // Nur bei klarem Vorsprung gegen das beste Frank-Gesetz (sonst FrankCode)
    if (bestLaw != 0 && bestFrankErr < bestErr + 0.25) {
        if (Mbest) *Mbest = bestFrankM;
        if (errBest) *errBest = bestFrankErr;
        return 0;
    }
    return bestLaw;
}

// --------------------------------------------------------------------------
// Matched-Filter-Vergleich der Phasen-Gesetze (robust gegen Impulsformung):
// gleitende Korrelation des Slices mit dem ungefilterten Chip-Template.
// --------------------------------------------------------------------------
double mfLawScore(const std::vector<cd>& y, int M, int law, double chipLen,
                  double offDiv = 4.0) {
    const std::size_t N = static_cast<std::size_t>(M) * M;
    if (N < 9 || chipLen < 1.0) return 0.0;
    const std::size_t T =
        static_cast<std::size_t>(static_cast<double>(N) * chipLen + chipLen);
    // Template darf laenger als der Slice sein (Rand-Guards): Korrelation
    // laeuft ueber den verfuegbaren Ueberlapp, solange der groesste Teil des
    // Templates abgedeckt ist.
    if (static_cast<double>(T) > 2.0 * static_cast<double>(y.size())) return 0.0;
    std::vector<cd> t(T, cd(0.0, 0.0));
    for (std::size_t k = 0; k < N; ++k) {
        const double ph =
            polyLawPhase(law, M, static_cast<int>(k / M),
                         static_cast<int>(k % M));
        const std::size_t c = static_cast<std::size_t>(k * chipLen);
        if (c < T) t[c] = cd(std::cos(ph), std::sin(ph));
    }
    double ey = 0.0;
    for (const cd& v : y) ey += std::norm(v);
    if (ey < 1e-30) return 0.0;
    double step = chipLen / offDiv;
    if (step < 1.0) step = 1.0;
    double best = 0.0;
    for (double off = 0.0; off < static_cast<double>(y.size()); off += step) {
        const std::size_t o0 = static_cast<std::size_t>(off);
        const std::size_t W = std::min(T, y.size() - o0);
        if (static_cast<double>(W) < 0.6 * static_cast<double>(T)) break;
        cd acc(0.0, 0.0);
        for (std::size_t i = 0; i < W; ++i)
            acc += y[o0 + i] * std::conj(t[i]);
        const double s =
            std::abs(acc) /
            std::sqrt(ey * static_cast<double>(N)) *
            std::sqrt(static_cast<double>(W) / static_cast<double>(y.size()));
        if (s > best) best = s;
    }
    return best;
}

// Bestes Phasen-Gesetz per Matched Filter ueber Ordnungen um Mapprox.
// Rueckgabe: 0 = Frank, 1 = P1, 2 = P2. P gewinnt nur, wenn sein Score bei
// derselben Ordnung M klar ueber dem Frank-Score liegt (Verhaeltnis 1.15).
// scoreBest/frankBest liefern die Scores der Best-Ordnung.
int polyLawMf(const std::vector<cd>& y, int Mapprox, double platLen,
              int* Mbest = nullptr, double* scoreBest = nullptr,
              double* frankBest = nullptr, bool fineGrid = true) {
    (void)platLen;  // Chip-Laenge wird aus y.size()/M^2 geschaetzt
    int bestLaw = 0;
    int bestM = Mapprox > 3 ? Mapprox : 3;
    double bestP = 0.0;
    double maxF = 0.0;
    const int lo = Mapprox > 4 ? Mapprox : 4;
    const int hi = 2 * Mapprox + 2 < 20 ? 2 * Mapprox + 2 : 20;
    for (int M = lo; M <= hi; ++M) {
        const std::size_t N = static_cast<std::size_t>(M) * M;
        if (N + 8 > y.size()) break;
        const double chip0 = static_cast<double>(y.size()) / N;
        double scF = 0.0;
        double scP[2] = {0.0, 0.0};
        for (int law = 0; law < 3; ++law) {
            double sc = 0.0;
            if (fineGrid) {
                for (int o = -8; o <= 8; ++o) {
                    double cl = chip0 * (1.0 + 0.01 * o);
                    if (cl < 1.0) cl = 1.0;
                    sc = std::max(sc, mfLawScore(y, M, law, cl, 4.0));
                }
            } else {
                for (int o = -4; o <= 4; ++o) {
                    double cl = chip0 * (1.0 + 0.02 * o);
                    if (cl < 1.0) cl = 1.0;
                    sc = std::max(sc, mfLawScore(y, M, law, cl, 2.0));
                }
            }
            if (law == 0) scF = sc;
            else scP[law - 1] = sc;
        }
        maxF = std::max(maxF, scF);
        const double p = std::max(scP[0], scP[1]);
        if (p > bestP) {
            bestP = p;
            bestM = M;
            bestLaw = scP[0] >= scP[1] ? 1 : 2;
        }
    }
    if (Mbest) *Mbest = bestM;
    if (scoreBest) *scoreBest = bestP;
    if (frankBest) *frankBest = maxF;
    // P gewinnt nur bei klarem Vorsprung des besten P-Scores gegen den
    // besten Frank-Score im ganzen Ordnungsbereich (sonst Frank).
    if (bestLaw != 0 && bestP < 1.15 * maxF) return 0;
    return bestLaw;
}

// --------------------------------------------------------------------------
// Barker-Match direkt auf dem Slice: Symboltakt um die Schaetzung fein suchen
// (die Barker-Periodizitaet stoert die Symbolratenschaetzung), Zeichen an den
// Chip-Mitten (env-gefiltert, auf den Resttraeger derotiert via f.ph), gegen
// alle Rotationen und beide Vorzeichen der Barker-Folgen testen.
// Rueckgabe: Code-Laenge (7/11/13) oder 0; bestReps/bestScore/bestSps optional.
// --------------------------------------------------------------------------
int barkerMatchSlice(const std::vector<cd>& y, const Features& f,
                     const ClassifierConfig& cfg, double spsEst,
                     int* bestReps = nullptr, double* bestScore = nullptr,
                     double* bestSps = nullptr) {
    static const int b13[] = {1, 1, 1, 1, 1, -1, -1, 1, 1, -1, 1, -1, 1};
    static const int b11[] = {1, 1, 1, -1, -1, -1, 1, -1, -1, 1, -1};
    static const int b7[] = {1, 1, 1, -1, -1, 1, -1};
    static const int* seqs[] = {b13, b11, b7};
    static const int lens[] = {13, 11, 7};
    if (spsEst < 2.0 || y.size() < 96) return 0;
    double me = 0.0;
    for (double e : f.env) me += e;
    me /= static_cast<double>(f.env.size());
    const double gate = cfg.histEnvRel * me;
    int bestLen = 0;
    int bestRep = 0;
    double bestSc = 0.0;
    double bestSp = spsEst;
    const double lo = spsEst * 0.65;
    const double hi = spsEst * 1.45;
    for (int t = 0; t < 3; ++t) {
        const int l = lens[t];
        if (l < cfg.tBarkerMinLen) continue;
        for (double sps = lo; sps <= hi; sps += 0.1) {
            const int nsym =
                static_cast<int>(static_cast<double>(y.size()) / sps);
            if (nsym < 2 * l) continue;
            for (double off = 0.0; off < sps; off += sps / 8.0) {
                std::vector<int> sg(static_cast<std::size_t>(nsym), 0);
                int valid = 0;
                for (int k = 0; k < nsym; ++k) {
                    const std::size_t ci = static_cast<std::size_t>(
                        off + (static_cast<double>(k) + 0.5) * sps);
                    if (ci >= y.size() || ci >= f.env.size()) continue;
                    if (f.env[ci] < gate) continue;
                    sg[static_cast<std::size_t>(k)] =
                        std::cos(f.ph[ci]) >= 0.0 ? 1 : -1;
                    ++valid;
                }
                if (valid < 2 * l) continue;
                for (int rot = 0; rot < l; ++rot) {
                    for (int sign = 0; sign < 2; ++sign) {
                        int match = 0;
                        for (int k = 0; k < nsym; ++k) {
                            if (sg[static_cast<std::size_t>(k)] == 0) continue;
                            const int expect = (sign ? -1 : 1) *
                                               seqs[t][(k + rot) % l];
                            if (sg[static_cast<std::size_t>(k)] == expect)
                                ++match;
                        }
                        const double sc = static_cast<double>(match) /
                                          static_cast<double>(valid);
                        if (sc > bestSc) {
                            bestSc = sc;
                            bestLen = l;
                            bestRep = valid / l;
                            bestSp = sps;
                        }
                    }
                }
            }
        }
    }
    if (bestSc >= 0.95 && bestLen >= cfg.tBarkerMinLen) {
        if (bestReps) *bestReps = bestRep;
        if (bestScore) *bestScore = bestSc;
        if (bestSps) *bestSps = bestSp;
        return bestLen;
    }
    return 0;
}

// Wiederholte Barker-Folgen lassen sich bei niedrigem SNR kohaerent
// ueber mehrere Perioden integrieren. Die Periodensuche ist phaseninvariant;
// der Resttraeger wird anschliessend aus der quadrierten IQ-Folge gewonnen.
int barkerCoherentMatch(const std::vector<cd>& y, const ClassifierConfig& cfg,
                        int* repeats, double* spsOut, double* residualOut,
                        double* phaseOut) {
    if (y.size() < 512 || detail::cyclicCoherence(y, 2, 1) < cfg.tCyc2)
        return 0;
    const std::size_t n = y.size();
    const std::size_t nf = detail::pow2ceil(2 * n);
    std::vector<cd> fft(nf, cd{});
    std::vector<double> energy(n + 1, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        fft[i] = y[i];
        energy[i + 1] = energy[i] + std::norm(y[i]);
    }
    detail::fftInPlace(fft, false);
    for (cd& value : fft) value = cd(std::norm(value), 0.0);
    detail::fftInPlace(fft, true);
    const std::size_t lastLag = std::min<std::size_t>(n / 3, 1664);
    std::vector<double> ac(lastLag + 1, 0.0);
    for (std::size_t lag = 1; lag <= lastLag; ++lag) {
        const double denominator = std::sqrt(energy[n - lag] *
                                           (energy[n] - energy[lag]));
        if (denominator > 0.0) ac[lag] = std::abs(fft[lag]) / denominator;
    }
    std::vector<std::size_t> peaks;
    for (std::size_t lag = 14; lag < lastLag; ++lag)
        if (ac[lag] >= 0.5 && ac[lag] >= ac[lag - 1] &&
            ac[lag] > ac[lag + 1]) peaks.push_back(lag);
    std::stable_sort(peaks.begin(), peaks.end(), [&](std::size_t a, std::size_t b) {
        return ac[a] > ac[b];
    });
    if (peaks.empty()) return 0;
    if (peaks.size() > 8) peaks.resize(8);

    // Frequenz & Phase des zweiten Moments (BPSK hat eine eindeutige
    // Linie modulo halber Abtastrate). Band ist bereits Basisband.
    std::fill(fft.begin(), fft.end(), cd{});
    for (std::size_t i = 0; i < n; ++i) fft[i] = y[i] * y[i];
    detail::fftInPlace(fft, false);
    const auto peakIterator = std::max_element(fft.begin(), fft.end(),
        [](const cd& a, const cd& b) { return std::norm(a) < std::norm(b); });
    const auto peak = static_cast<std::size_t>(peakIterator - fft.begin());
    const double a = std::norm(fft[(peak + nf - 1) % nf]);
    const double b = std::norm(fft[peak]);
    const double c = std::norm(fft[(peak + 1) % nf]);
    const double d = a - 2.0 * b + c;
    const double delta = d < 0.0 ? 0.5 * (a - c) / d : 0.0;
    double frequency = (static_cast<double>(peak) + delta) / static_cast<double>(nf);
    if (frequency > 0.5) frequency -= 1.0;
    frequency *= 0.5;
    std::vector<cd> prefix(n + 1, cd{});
    for (std::size_t i = 0; i < n; ++i)
        prefix[i + 1] = prefix[i] + y[i] * std::polar(1.0,
            -2.0 * kPi * frequency * static_cast<double>(i));

    static const int code7[] = {1,1,1,-1,-1,1,-1};
    static const int code11[] = {1,1,1,-1,-1,-1,1,-1,-1,1,-1};
    static const int code13[] = {1,1,1,1,1,-1,-1,1,1,-1,1,-1,1};
    const int* codes[] = {code7, code11, code13};
    const int lengths[] = {7, 11, 13};
    double best = 0.0, bestSps = 0.0, bestPhase = 0.0;
    int bestLen = 0, bestReps = 0;
    for (const std::size_t period : peaks) {
        for (int type = 0; type < 3; ++type) {
            const int length = lengths[type];
            if (length < cfg.tBarkerMinLen) continue;
            const double nominal = static_cast<double>(period) / length;
            if (nominal < 2.0 || nominal > 128.0) continue;
            // Kleine Rateabweichung bei fraktionalem Symboltakt.
            for (double shift : {-0.25, 0.0, 0.25}) {
                const double sps = nominal + shift / length;
                for (int phase = 0; phase < 8; ++phase) {
                    const double offset = sps * static_cast<double>(phase) / 8.0;
                    std::vector<cd> folded(static_cast<std::size_t>(length), cd{});
                    double sum = 0.0;
                    int count = 0;
                    for (double t = offset; t + 0.3 * sps < static_cast<double>(n);
                         t += sps) {
                        if (t < 0.3 * sps) { ++count; continue; }
                        const auto lo = static_cast<std::size_t>(std::ceil(t - 0.3 * sps));
                        const auto hi = static_cast<std::size_t>(std::floor(t + 0.3 * sps)) + 1;
                        if (hi <= lo || hi > n) { ++count; continue; }
                        const cd symbol = (prefix[hi] - prefix[lo]) /
                                          static_cast<double>(hi - lo);
                        folded[static_cast<std::size_t>(count % length)] += symbol;
                        sum += std::abs(symbol);
                        ++count;
                    }
                    if (count < 3 * length || !(sum > 0.0)) continue;
                    for (int rotation = 0; rotation < length; ++rotation) {
                        cd correlation{};
                        for (int chip = 0; chip < length; ++chip)
                            correlation += folded[static_cast<std::size_t>(chip)] *
                                static_cast<double>(codes[type][(chip + rotation) % length]);
                        const double score = std::abs(correlation) / sum;
                        // Barker-13 can match a decimated copy at an
                        // integer multiple of the period. Prefer the
                        // smallest supported chip interval; compare
                        // scores only within the same rate neighborhood.
                        if (score >= 0.85 && (bestLen == 0 ||
                            sps < bestSps * 0.98 ||
                            (sps <= bestSps * 1.02 && score > best))) {
                            best = score;
                            bestLen = length;
                            bestReps = count / length;
                            bestSps = sps;
                            bestPhase = std::arg(correlation);
                        }
                    }
                }
            }
        }
    }
    // Normalisierte kohärente Korrelation: >= 0.85 und mindestens drei
    // Wiederholungen, zusaetzlich zur Perioden- und BPSK-Evidenz.
    if (best < 0.85) return 0;
    if (repeats) *repeats = bestReps;
    if (spsOut) *spsOut = bestSps;
    if (residualOut) *residualOut = frequency;
    if (phaseOut) *phaseOut = bestPhase;
    return bestLen;
}

// --------------------------------------------------------------------------
// Billiger Vorab-Test fuer den P-Code-Fallback: lange Runs einzelner
// f_inst-Level (Stufen-Signatur eines Polyphase-Codes). FSK2 und Chirp
// haben keine langen Runs und sparen so den teuren Matched-Filter.
// --------------------------------------------------------------------------
bool hasLongLevelRuns(const Features& f, const ClassifierConfig& cfg) {
    const std::size_t n = f.n;
    if (n < 128) return false;
    const std::size_t n1 = n - 1;
    double me = 0.0;
    for (double e : f.env) me += e;
    me /= static_cast<double>(n);
    const double gate = cfg.histEnvRel * me;
    const std::size_t W = n1 / 256 > 3 ? n1 / 256 : 3;
    std::vector<double> fm(n1);
    for (std::size_t i = 0; i < n1; ++i) {
        std::vector<double> w;
        w.reserve(2 * W + 1);
        const std::size_t lo = i >= W / 2 ? i - W / 2 : 0;
        const std::size_t hi = std::min(n1 - 1, i + W / 2);
        for (std::size_t j = lo; j <= hi; ++j)
            if (f.env[j] >= gate) w.push_back(f.finst[j]);
        if (w.empty()) {
            fm[i] = f.finst[i];
            continue;
        }
        std::sort(w.begin(), w.end());
        fm[i] = w[w.size() / 2];
    }
    std::vector<double> g;
    for (std::size_t i = 0; i < n1; ++i)
        if (f.env[i] >= gate) g.push_back(fm[i]);
    if (g.size() < 96) return false;
    double fmin = 1e300, fmax = -1e300;
    for (double v : g) {
        fmin = std::min(fmin, v);
        fmax = std::max(fmax, v);
    }
    if (fmax - fmin < 1e-9) return true;  // ein Level = ein langer Run
    const int Q = 16;
    const double scale = Q / (fmax - fmin);
    std::vector<int> bin(n1, -1);
    std::vector<double> h(static_cast<std::size_t>(Q), 0.0);
    std::size_t tot = 0;
    for (std::size_t i = 0; i < n1; ++i) {
        if (f.env[i] < gate) continue;
        int b = static_cast<int>((fm[i] - fmin) * scale);
        if (b >= Q) b = Q - 1;
        bin[i] = b;
        h[static_cast<std::size_t>(b)] += 1.0;
        ++tot;
    }
    std::vector<std::size_t> run(static_cast<std::size_t>(Q), 0);
    std::vector<std::size_t> cur(static_cast<std::size_t>(Q), 0);
    for (std::size_t i = 0; i < n1; ++i) {
        if (bin[i] < 0) {
            std::fill(cur.begin(), cur.end(), 0);
            continue;
        }
        const int b = bin[i];
        ++cur[static_cast<std::size_t>(b)];
        run[static_cast<std::size_t>(b)] =
            std::max(run[static_cast<std::size_t>(b)], cur[static_cast<std::size_t>(b)]);
        for (int k = 0; k < Q; ++k)
            if (k != b) cur[static_cast<std::size_t>(k)] = 0;
    }
    const std::size_t lMin = tot / 32 > 8 ? tot / 32 : 8;
    for (int b = 0; b < Q; ++b)
        if (h[static_cast<std::size_t>(b)] > 0.02 * static_cast<double>(tot) &&
            run[static_cast<std::size_t>(b)] >= lMin)
            return true;
    return false;
}

// --------------------------------------------------------------------------
// Stufe 1
// --------------------------------------------------------------------------
bool stage1(const Features& f, const ClassifierConfig& cfg,
            CoarseClass* out) {
    if (f.snrDb < cfg.minSnrDb) return false;
    // Ton-Test zuerst, unabhaengig von der Bandbreite: starke Toene
    // behalten schmale Baender, doch der Splatter benachbarter Pulse kann
    // den Lauf legitim verbreitern; das darf keinen CW-Puls in die
    // Phasenanalyse schicken.
    std::size_t inside = 0;
    const std::size_t n1 = f.n >= 1 ? f.n - 1 : 0;
    for (double v : f.finst) {
        if (std::abs(v) < cfg.tCwFthr) ++inside;
    }
    const double frac =
        static_cast<double>(inside) /
        static_cast<double>(n1 > 0 ? n1 : 1);
    if (frac > cfg.tCwFrac && f.carrCoh > cfg.tCwCoh) {
        *out = CoarseClass::Tone;
        return true;
    }
    if (f.bandBins <= cfg.tBwCwBins) {
        *out = CoarseClass::FrequencyModulated;
        return true;
    }
    if (detectFrankOrder(f, cfg) >= cfg.tFrankMinModes) {
        *out = CoarseClass::FrequencyModulated;
        return true;
    }
    // Chirp: robust gefittete Gerade (IRLS/Tukey) mit Mindest-Inlieranteil,
    // damit Stoerungen (Phasenspruenge, Einbrueche, Notches) die Entscheidung
    // nicht kippen, ein Zwei-Ton-Signal aber auch nicht als Gerade zaehlt.
    if ((f.chirpR2 > cfg.tChirpR2 && f.chirpInlierFrac >= cfg.tChirpInliers &&
         (f.chirpSweep > cfg.tChirpSweep ||
          f.chirpSweepAbs > cfg.tChirpSweepAbs)) ||
        (f.chirpFoldR2 > cfg.tChirpFoldR2 &&
         f.chirpFoldInlierFrac >= cfg.tChirpInliers &&
         (f.chirpFoldSweep > cfg.tChirpSweep ||
          f.chirpFoldSweepAbs > cfg.tChirpSweepAbs))) {
        *out = CoarseClass::FrequencyModulated;
        return true;
    }
    if (f.nfreqModes >= 2 && f.modeConc > cfg.tModeConc) {
        *out = CoarseClass::FrequencyModulated;
        return true;
    }
    // NoiseLike (OFDM-Verdacht) nur ohne klare 2-PSK-Faltung: BPSK/Barker
    // haben ein Linienspektrum und erhoehten Huellkurven-Spielraum.
    if (f.paprDbCore > cfg.tPaprOfdmDb && f.cvCore > cfg.tCvOfdm &&
        fold2Gated(f, cfg) < cfg.tFold2) {
        *out = CoarseClass::NoiseLike;
        return true;
    }
    *out = CoarseClass::PhaseModulated;
    return true;
}

// --------------------------------------------------------------------------
// QAM-Ordnung
// --------------------------------------------------------------------------
ModulationType qamTypeFromOrder(int m) {
    switch (m) {
        case 16: return ModulationType::QAM16;
        case 64: return ModulationType::QAM64;
        default: return ModulationType::QAM256;
    }
}

std::pair<ModulationType, double> qamOrder(const std::vector<cd>& s,
                                           const ClassifierConfig& cfg,
                                           double snrDb,
                                           bool* imageRejected) {
    const double sig2 = 0.5;
    const double base = 1.0 / 3.0;
    // == IQ-Bildkorrektur (siehe ClassifierConfig::qamImageReject) ==
    // Eine Verstaerkungs-/Phasenabweichung zwischen I und Q ist eine
    // widely-lineare Verzerrung y = x + alpha*conj(x): das Spiegelbild des
    // negativen Frequenzanteils liegt dann im Band. Fuer die
    // ordnungsbestimmende Konstellation (QAM >= 16, rotationssymmetrisch)
    // ist alpha direkt messbar und exakt herausrechenbar:
    //     alpha = E[y^2]/(2*E[|y|^2]),   y' = (y - alpha*conj(y))/(1-|alpha|^2)
    // Der Faktor 2 ist wesentlich: fuer eine zirkulaere Konstellation
    // (E[x^2] = 0) gilt E[y^2] = 2*alpha*E[|x|^2], der naheliegende Schaetzer
    // E[y^2]/E[|y|^2] liefert also den *doppelten* Koeffizienten und die
    // Korrektur fuegt ein Bild ein, statt es zu entfernen (gemessen: QAM16
    // unter IQ-Imbalance fiel dadurch von 4/4 auf 1/4).
    // Der *Stichproben*-Wert von E[y^2] ist allerdings selbst bei ideal
    // zirkulaerem Signal nicht null, sondern streut mit ~1/sqrt(N) (rund
    // 0.05 bei 400 Symbolen). Deshalb erst ab qamImageMinAlpha korrigieren -
    // ohne diese Schwelle verschiebt die Korrektur auch saubere Signale und
    // die Ordnungsentscheidung kippt (gemessen: QAM16 unter IQ-Imbalance
    // 4/4 -> 0/4, sauberes QAM64 4/4 -> 1/4).
    std::vector<cd> sbuf;
    const std::vector<cd>* sp = &s;
    if (cfg.qamImageReject && s.size() >= 16) {
        cd num(0.0, 0.0);
        double den = 0.0;
        for (const cd& v : s) {
            num += v * v;
            den += std::norm(v);
        }
        if (den > 0.0) {
            const cd alpha = num / (2.0 * den);
            const double am = std::abs(alpha);
            if (am > cfg.qamImageMinAlpha && am < 0.8) {
                const double g = 1.0 / std::max(1e-9, 1.0 - am * am);
                sbuf.resize(s.size());
                for (std::size_t i = 0; i < s.size(); ++i)
                    sbuf[i] = (s[i] - alpha * std::conj(s[i])) * g;
                sp = &sbuf;
                if (imageRejected) *imageRejected = true;
            }
        }
    }
    const std::vector<cd>& ss = *sp;
    const int orders[3] = {16, 64, 256};
    double scores[3];
    for (int oi = 0; oi < 3; ++oi) {
        const int m = orders[oi];
        const double l = std::round(std::sqrt(static_cast<double>(m)));
        const double d0 = std::sqrt(3.0 * sig2 / (l * l - 1.0));
        double eb = 0.0;
        bool have = false;
        for (int deg = -45; deg <= 45; deg += 2) {
            const double rot = kPi * static_cast<double>(deg) / 180.0;
            const double cs = std::cos(rot);
            const double sn = std::sin(rot);
            double e = 0.0;
            for (const cd& v : ss) {
                const double p = (v.real() * cs - v.imag() * sn) / d0;
                const double kk = std::nearbyint((p - 1.0) * 0.5);
                const double dx = p - (2.0 * kk + 1.0);
                e += dx * dx;
            }
            e /= static_cast<double>(ss.size());
            if (!have || e < eb) {
                eb = e;
                have = true;
            }
        }
        scores[oi] = base - eb;
    }
    // Python-Seitige Referenz: Sortierung der (Score, Ordnung)-Paare
    // absteigend; bei Score-Gleichheit dominiert die hoehere Ordnung.
    std::vector<std::pair<double, int>> ranked;
    for (int oi = 0; oi < 3; ++oi)
        ranked.emplace_back(scores[oi], orders[oi]);
    std::sort(ranked.begin(), ranked.end(),
              [](const std::pair<double, int>& a,
                 const std::pair<double, int>& b) {
                  if (a.first != b.first) return a.first > b.first;
                  return a.second > b.second;
              });
    const int bestOrder = ranked[0].second;
    const double sc0 = ranked[0].first;
    const double sc1 = ranked[1].first;
    const double lead = sc0 - std::max(sc1, 0.0);
    if (sc0 > cfg.qamScoreStrong && lead > cfg.qamScoreMargin) {
        double conf =
            std::min(0.9, 0.45 + 0.45 * std::sqrt(std::max(0.0, lead)));
        conf = std::max(0.5, conf);
        return {qamTypeFromOrder(bestOrder), conf};
    }
    // keine aufloesbare Levelstruktur: Dichte-Fallback. Die QAM256-Level-
    // Abstaende brauchen jedes dB; unterhalb der Schwelle ist die
    // Konstellation nicht mehr identifizierbar.
    if (snrDb >= cfg.qamDenseSnr)
        return {ModulationType::QAM256, 0.35};
    return {ModulationType::QAM64, 0.4};
}

// --------------------------------------------------------------------------
// Stufe 2
// --------------------------------------------------------------------------
std::pair<ModulationType, double> classifyPhase(const Features& f,
                                                const ClassifierConfig& cfg,
                                                const std::vector<cd>& y,
                                                bool* imageRejected) {
    // OFDM via zyklischem Praefix (starke, orthogonale Evidenz). Nicht bei
    // klarer 2-PSK-Faltung: ein repetitiver Barker-Code hat dieselbe
    // Periodizitaet wie ein zyklischer Praefix.
    if (y.size() >= cfg.minAnalyzeLen && f.bandBins > cfg.ofdmMinBandBins &&
        fold2Gated(f, cfg) < cfg.tFold2) {
        const CpEvidence e = cpAutocorrPeak(y, cfg);
        if (e.rho > cfg.tCpPeak && e.tau >= cfg.tCpMinTau &&
            e.contrast > cfg.tCpContrast && e.clean >= cfg.tCpClean) {
            const bool sure = e.clean >= cfg.tCpCleanSure;
            if (sure || cpHalfConsistency(y, cfg, e.rho, e.tau)) {
                const double conf =
                    std::min(0.97,
                             0.55 + (e.rho - cfg.tCpPeak) * 1.5 +
                                 std::min(0.25, e.clean - cfg.tCpClean));
                return {ModulationType::OFDM, conf};
            }
        }
    }
    // OFDM-Fallback: Hoellkurven-Spielraum + glaettendes Spektrum. Nicht bei
    // klarer 2-PSK-Faltung: BPSK/Barker haben ein Linienspektrum (niedriges
    // flatDb) und duerfen nicht als OFDM fehlgehen. Der CV-Gate ist auch
    // hier noetig: QAM16/64/256 mit RRC-Formung erreicht aehnlich glatte
    // Spektren und (durch die Mehrpegel-Amplitude) PAPR bis ~7.5 dB, bleibt
    // aber unter CV ~0.44, waehrend OFDM bei ~0.5 liegt.
    if (f.paprDbCore > cfg.tPaprOfdmDb && f.cvCore > cfg.tCvOfdm &&
        f.flatDb < cfg.tFlatDb + 1.5 &&
        fold2Gated(f, cfg) < cfg.tFold2) {
        return {ModulationType::OFDM, 0.5};
    }
    const std::vector<std::size_t> idx = estimateSymbolsRobust(f, cfg);
    if (idx.size() < cfg.timingMinSyms) {
        return {ModulationType::Unknown, 0.1};
    }
    std::vector<cd> s0 = mfSymbols(y, idx, cfg);
    if (s0.size() < cfg.timingMinSyms) {
        s0.clear();
        for (std::size_t i : idx) {
            const double a = f.env[i];
            const double p = f.ph[i];
            s0.push_back(cd(a * std::cos(p), a * std::sin(p)));
        }
    }
    const auto fp = carrierFromSymbols(s0);
    const double fres = fp.first;
    double sp = 0.0;
    for (const cd& v : s0) sp += std::norm(v);
    sp /= static_cast<double>(s0.size());
    const double sc = 1.0 / std::sqrt(std::max(sp, 1e-30));
    const std::size_t len = s0.size();
    std::vector<cd> s(len);
    for (std::size_t k = 0; k < len; ++k) {
        const double ph = -2.0 * kPi * fres * static_cast<double>(k);
        s[k] = s0[k] * sc * cd(std::cos(ph), std::sin(ph));
    }
    const double k42 = snrCorrectK42(kappa(s), f.snrDb);
    double am = 0.0;
    {
        double acc = 0.0;
        for (const cd& v : s) acc += std::abs(v);
        am = acc / static_cast<double>(len);
    }
    double vsig = 0.0;
    {
        double acc = 0.0;
        for (const cd& v : s) {
            const double d = std::abs(v) - am;
            acc += d * d;
        }
        acc /= static_cast<double>(len);
        vsig = std::max(0.0, acc - std::pow(10.0, -f.snrDb / 10.0));
    }
    const double cvSym = std::sqrt(vsig) / std::max(am, 1e-9);
    std::vector<double> ph(len);
    for (std::size_t k = 0; k < len; ++k)
        ph[k] = std::atan2(s[k].imag(), s[k].real());
    const double f2 = foldConc(ph, 2);
    const double f4 = foldConc(ph, 4);
    // PSK: starke Phasenfaltung + Kumulantenpositionierung
    const double spsEst = idx.size() >= 2
        ? static_cast<double>(idx.back() - idx.front()) /
              static_cast<double>(idx.size() - 1)
        : 8.0;
    // == Zyklostationaere ZusatzEvidenz (siehe detail::cyclicCoherence) ==
    // Die Phasenfaltung f2/f4 arbeitet auf den *entpackten Phasen* und
    // braucht deshalb einen sauber entfernten Resttraeger sowie intakte
    // Symbolgrenzen. Das zyklische Moment Q_2 = |sum s^2|/sum|s|^2 (ueber den
    // Traeger maximiert, also lageinvariant) misst dagegen direkt die
    // Konstellationssymmetrie und ist gegen Resttraeger, Phasendrehung,
    // Amplitudenskalierung und Taktfehler unempfindlich. Gemessen bei 20 dB:
    // BPSK 0.95, QPSK 0.12, QAM64 0.16, CW 0.99 - Trennung mit grossem
    // Abstand. Q_2 ist damit die *Bestaetigung* fuer BPSK (und die
    // Vorbedingung fuer die Code-Suche), nicht der alleinige Entscheider:
    // entlang der Kette bleibt die Reihenfolge Erhaltung der bisherigen
    // Kriterien, Q_2 oeffnet nur zusaetzliche Faelle.
    //
    // Bedarfsgesteuerte Auswertung: jedes zyklische Moment kostet ein FFT
    // ueber die ganze Pulslaenge (Nullauffuellung auf >= 2*n). Unbedingt
    // berechnet kostete das gemessen 80 % der Gesamtlaufzeit des
    // 2-Mio-Sample-Benchmarks (12 ms -> 21.7 ms). Die Momente koennen die
    // Entscheidung aber nur in bestimmten Faellen beeinflussen; in allen
    // anderen wird das FFT gespart:
    //   * Q_2 wirkt nur im BPSK-Zweig und nur bei k42 > tCycK42Min. Ist der
    //     Zweig schon durch die Faltung f2 entschieden (foldBpsk), ist Q_2
    //     ohne Einfluss.
    //   * Q_4 wirkt nur im QPSK-Zweig (Gate 0.8 < k42 < 1.6). Ist dieser
    //     Zweig schon durch f4 entschieden (foldQpsk) oder entscheidet der
    //     BPSK-Zweig vorher, ist Q_4 ohne Einfluss.
    // Beide Bedingungen sind *exakt* die der Zweige weiter unten - es
    // aendert sich also kein einziges Ergebnis, nur der Aufwand. Damit
    // bezahlen saubere BPSK/QPSK/QAM-Pulse (der Normalfall) gar kein FFT
    // mehr, und nur die Grenzfaelle (k42 im PSK-Bereich, Faltung schwach)
    // zahlen den vollen Preis.
    const bool foldBpsk = f2 > cfg.tFold2 && k42 > 1.5;
    const bool foldQpsk = f4 > cfg.tFold4 && 0.75 < k42 && k42 < 1.35;
    const bool needQ2 = !foldBpsk && k42 > cfg.tCycK42Min;
    const bool needQ4 = !foldBpsk && !foldQpsk && k42 > 0.8 && k42 < 1.6;
    const double q2 = needQ2 ? detail::cyclicCoherence(s, 2, 1) : 0.0;
    const double q4 = needQ4 ? detail::cyclicCoherence(s, 4, 1) : 0.0;
    const bool cycBpsk = q2 > cfg.tCyc2 && k42 > cfg.tCycK42Min;
    // QPSK-Evidenz braucht *beide* Bedingungen: Q_2 klein (kein
    // Rest-Amplitudenmuster) und Q_4 gross (4-Phasen-Symmetrie) - und eine
    // konstante Huellkurve. Ohne das Huellkurven-Gate wurde geclipptes
    // QAM256 (Q_2 = 0.16, Q_4 = 0.29, k42 ~ 1.4) als QPSK gemeldet
    // (gemessen: 4/4 -> 0/4 unter Clip 0 dB und Kompression).
    const bool cycQpsk = q2 < cfg.tCyc2Low && q4 > cfg.tCyc4 &&
                         cvSym < cfg.tCvPskHi && k42 > 0.8 && k42 < 1.6;
    if ((f2 > cfg.tFold2 && k42 > 1.5) || cycBpsk) {
        // Feinklasse: BPSK-Puls mit Barker-Code? Die Code-Suche laeuft
        // *vor* dem BPSK-Fallback - ein Barker-Puls, dessen
        // Phasenfaltung durch Stoerungen knapp unter der Schwelle bleibt,
        // wird so trotzdem als Code erkannt (gemessen: Barker13 unter
        // Stoerungen fiel sonst auf BPSK zurueck).
        const int bl = barkerMatchSlice(y, f, cfg, spsEst);
        if (bl > 0)
            return {ModulationType::BarkerCode,
                    std::min(0.98, 0.65 + 0.02 * bl)};
        return {ModulationType::BPSK,
                std::min(0.98, 0.5 + std::max(f2, q2) * 0.4)};
    }
    if ((f4 > cfg.tFold4 && 0.75 < k42 && k42 < 1.35) || cycQpsk) {
        return {ModulationType::QPSK,
                std::min(0.98, 0.5 + std::max(f4, 1.0 - q2) * 0.4)};
    }
    if (k42 > 1.5 && cvSym < cfg.tCvPskHi) {
        const int bl = barkerMatchSlice(y, f, cfg, spsEst);
        if (bl > 0) return {ModulationType::BarkerCode, 0.8};
        return {ModulationType::BPSK, 0.55};
    }
    if (0.8 < k42 && k42 < 1.35 && cvSym < cfg.tCvPskHi &&
        (f4 > 0.55 || cycQpsk)) {
        return {ModulationType::QPSK, 0.55};
    }
    if (cvSym < cfg.tCvConstMod) {
        // konstanter Modulus ohne erkennbare Faltstruktur
        return {ModulationType::Unknown, 0.2};
    }
    // QAM-Pfad
    auto res = qamOrder(s, cfg, f.snrDb, imageRejected);
    if (res.first == ModulationType::QAM64 ||
        res.first == ModulationType::QAM256) {
        const double d64 = std::abs(k42 - cfg.k42Qam64);
        const double d256 = std::abs(k42 - cfg.k42Qam256);
        if (d64 < d256) {
            res.second = std::min(res.second, 0.5 + d64 * 0.5);
        } else {
            res.second = std::min(res.second, 0.5 + d256 * 0.5);
        }
    }
    return res;
}

std::pair<ModulationType, double> stage2(const Features& f,
                                         const ClassifierConfig& cfg,
                                         CoarseClass coarse,
                                         const std::vector<cd>& y,
                                         bool* imageRejected) {
    if (coarse == CoarseClass::Tone) {
        return {ModulationType::Unmodulated, 0.9};
    }
    if (coarse == CoarseClass::FrequencyModulated) {
        // Frank-Code zuerst: seine Treppe hat zwar eine hohe lineare
        // Komponente, aber die Stufen-Struktur ist spezifischer als der
        // Chirp-Fit.
        // enger Sub-Slice wie beim Fein-Timing (0.25*max): der Matched
        // Filter arbeitet auf dem Puls ohne Rand-Guards.
        std::vector<cd> yt = y;
        {
            double emax = 0.0;
            for (const cd& v : y) emax = std::max(emax, std::abs(v));
            if (emax > 0.0 && y.size() > 2) {
                const double thr = 0.25 * emax;
                std::size_t a0 = 0;
                std::size_t a1 = y.size();
                while (a0 < y.size() && std::abs(y[a0]) <= thr) ++a0;
                while (a1 > a0 && std::abs(y[a1 - 1]) <= thr) --a1;
                if (a1 > a0 && a1 - a0 >= 96)
                    yt.assign(y.begin() + static_cast<std::ptrdiff_t>(a0),
                              y.begin() + static_cast<std::ptrdiff_t>(a1));
            }
        }
        // Vorrang der *linearen* Chirp-Evidenz vor den Polyphase-Codes
        // (Frank/P1/P2): eine robuste Gerade mit R^2 nahe 1 ist die
        // staerkere Aussage, ein Frank-/P-Code erreicht auf dem linearen Fit
        // nur R^2 ~ 0.0-0.4 (Treppe). Ohne diesen Vorrang "gewinnt" der
        // Code-Matched-Filter bei Stoerungen: ein Chirp mit zwei kurzen
        // Aussetzern (Phasensprünge) wurde als FrankCode gemeldet, obwohl
        // der robuste Chirp-Fit R^2 = 1.00 lieferte.
        // Die *gefaltete* Chirp-Erkennung bleibt bewusst dahinter: eine
        // Treppe (Frank) hat ebenfalls Sprünge und würde sonst als
        // Sägezahn-Chirp durchgehen.
        if (f.chirpR2 > cfg.tChirpR2 &&
            f.chirpInlierFrac >= cfg.tChirpInliers &&
            (f.chirpSweep > cfg.tChirpSweep ||
             f.chirpSweepAbs > cfg.tChirpSweepAbs)) {
            return {ModulationType::Chirp,
                    std::min(0.98, 0.5 + 0.45 * f.chirpR2)};
        }
        double frankR2 = 0.0;
        double platLen = 0.0;
        const int frankM = detectFrankOrder(f, cfg, &frankR2, &platLen);
        if (frankM >= cfg.tFrankMinModes) {
            // Frank vs. P1/P2 per Matched Filter der Phasen-Gesetze
            // (robust gegen Impulsformung): 0 = Frank, 1/2 = P1/P2.
            int Mb = frankM;
            double sc = 0.0, fsc = 0.0;
            const int law = polyLawMf(yt, frankM, platLen, &Mb, &sc, &fsc);
            const double conf = std::min(0.95, 0.55 + 0.4 * frankR2);
            if (law != 0) return {ModulationType::PCode, conf};
            return {ModulationType::FrankCode, conf};
        }
        // Gefalteter Chirp (Sägezahn, z. B. P3) erst nach den Codes: dort
        // ist der Sprung Teil der Code-Struktur und nicht der eines Chirps.
        if (f.chirpFoldR2 > cfg.tChirpFoldR2 &&
            f.chirpFoldInlierFrac >= cfg.tChirpInliers &&
            (f.chirpFoldSweep > cfg.tChirpSweep ||
             f.chirpFoldSweepAbs > cfg.tChirpSweepAbs)) {
            return {ModulationType::Chirp,
                    std::min(0.98, 0.5 + 0.45 * f.chirpFoldR2)};
        }
        // P1/P2 kleiner Ordnung: die Stufen sind durch die Impulsformung so
        // verschmiert, dass das Histogramm keine Treppe findet — die
        // Phasen-Gesetze per Matched Filter direkt testen, bevor es FSK2 wird.
        {
            // ohne lange f_inst-Runs (FSK2/Chirp) lohnt der teure
            // Matched-Filter nicht — billiger Vorab-Test first.
            if (hasLongLevelRuns(f, cfg)) {
                int Mb = 0;
                double sc = 0.0, fsc = 0.0;
                const int law = polyLawMf(yt, 8, 0.0, &Mb, &sc, &fsc, false);
                // deutlich staerkeres Kriterium als im Treppen-Pfad: nur bei
                // klarem Score-Vorsprung (echte P-Codes: sc > 0.18,
                // ratio > 2.7; FSK2/PSK-Rauschen: sc < 0.09, ratio < 1.5).
                if (law != 0 && sc > 0.10 && sc > 1.8 * fsc) {
                    return {ModulationType::PCode,
                            std::min(0.9, 0.5 + 2.0 * sc)};
                }
            }
        }
        if (f.nfreqModes >= 2) {
            return {ModulationType::FSK2, 0.8};
        }
        if (f.nfreqModes == 1) {
            return {ModulationType::Unmodulated, 0.6};
        }
        return {ModulationType::Unknown, 0.2};
    }
    if (coarse == CoarseClass::NoiseLike) {
        const double conf = 0.55 +
            std::min(0.4, 0.05 * (f.paprWDb - cfg.tPaprOfdmDb));
        if (f.flatDb < cfg.tFlatDb + 1.5) {
            return {ModulationType::OFDM, std::min(0.97, conf)};
        }
        return {ModulationType::OFDM, std::min(0.8, conf)};
    }
    return classifyPhase(f, cfg, y, imageRejected);
}

// Vollsuche der Symbolratenlinie im zyklischen Spektrum eines reellen
// Signals (z. B. |Delta f_inst| bei FSK, wo die Huellkurve konstant ist):
// K in [12*nft/n, 0.625*nft], also sps in [1.6, n/12].

// Haertung: nicht-endliche Samples eines Slices als Null behandeln.

// Zeitlicher Puls-Support eines Ergebnisses in Original-Samples. Verwendet
// wird die *grobe* Segment-/Crop-Lage (startSample, numSamples), nicht die
// feine Huellkurven-Lage: die feine Lage ist eine Schwelle bei 25 % des
// Crop-Maximums und liegt bei stark gestoerten Pulsen (Einbrueche, Notches)
// um bis zu mehrere hundert Samples neben der groben Lage. Fuer die Frage
// "liegt diese Nebenemission im Einschaltfenster des starken Pulses?" ist die
// grobe Lage robuster und grosszuegiger; eine Nebenemission darf nicht daran
// scheitern, dass die Huellkurve des starken Pulses am Rand eingebrochen ist.
void pulseSupport(const PulseResult& p, std::size_t* a, std::size_t* b) {
    *a = p.startSample;
    *b = p.startSample + p.numSamples;
}

// Entfernt transiente Nebenemissionen aus der Pulsliste (naeheres siehe
// ClassifierConfig::nestedSuppress).
//
// Fachlicher Hintergrund: ein Frequenz-Einbruch im Puls (Phasen-
// ruecklauf, Kerbfilter-Einschwingen, Interferenz-Ausloeschung) erzeugt fuer
// wenige Samples ein Signal auf einer ganz anderen Frequenz. Die
// Banddetektion arbeitet mit Max-Hold ueber Hann-Fenster und sieht dieses
// Signal daher mit vollem Pegel - es wird ein eigenes Band, ein eigener
// Slice und damit ein eigener "Puls". Physikalisch ist es aber ein
// Nebenprodukt des starken Pulses, der zur selben Zeit sendet: es ist
// leiser, viel kuerzer und liegt vollstaendig in dessen Einschaltzeit.
//
// Die drei Bedingungen (Pegel, Laenge, Ueberdeckung) sind bewusst alle noetig:
//   - nur Pegel: ein schwacher, aber eigenstaendiger Sender (Pegel-Familie
//     der Qualitaetsmatrix) wuerde verschwinden,
//   - nur Laenge: ein kurzer, gleich starker Puls (Kurzpuls-Familie) wuerde
//     verschwinden,
//   - nur Ueberdeckung: zeitgleiche Emitter in getrennten Baendern
//     (Frequenzdichte-Familie) wuerden verschwinden.
// Ein echter zweiter Sender, der nur waehrend eines Viertels eines anderen
// Pulses und mindestens 8 dB leiser sendet, ist dagegen nicht mehr von einem
// Splatter zu unterscheiden - diese Grenze ist dokumentiert.
void suppressNestedTransients(std::vector<PulseResult>& results,
                              const ClassifierConfig& cfg) {
    if (!cfg.nestedSuppress || results.size() < 2) return;
    if (!(cfg.nestedSuppressDb > 0.0) || !(cfg.nestedMaxLenFrac > 0.0) ||
        !(cfg.nestedOverlapFrac > 0.0))
        return;
    std::vector<char> drop(results.size(), 0);
    for (std::size_t i = 0; i < results.size(); ++i) {
        std::size_t ai = 0, bi = 0;
        pulseSupport(results[i], &ai, &bi);
        const double lenI = static_cast<double>(bi > ai ? bi - ai : 0);
        if (lenI <= 0.0) continue;
        for (std::size_t j = 0; j < results.size(); ++j) {
            if (i == j) continue;
            // i muss der schwaechere Puls sein.
            if (!(static_cast<double>(results[j].snrDb) -
                      static_cast<double>(results[i].snrDb) >=
                  cfg.nestedSuppressDb))
                continue;
            std::size_t aj = 0, bj = 0;
            pulseSupport(results[j], &aj, &bj);
            const double lenJ = static_cast<double>(bj > aj ? bj - aj : 0);
            if (lenJ <= 0.0) continue;
            // i muss deutlich kuerzer sein als der starke Puls.
            if (!(lenI <= cfg.nestedMaxLenFrac * lenJ)) continue;
            // i muss zeitlich (weitgehend) in j liegen.
            const double ov = std::min<double>(static_cast<double>(bi),
                                               static_cast<double>(bj)) -
                              std::max<double>(static_cast<double>(ai),
                                               static_cast<double>(aj));
            if (!(ov >= cfg.nestedOverlapFrac * lenI)) continue;
            drop[i] = 1;
            break;
        }
    }
    std::size_t k = 0;
    for (std::size_t i = 0; i < results.size(); ++i) {
        if (drop[i]) continue;
        if (k != i) results[k] = std::move(results[i]);
        ++k;
    }
    results.resize(k);
}

// ---- Mehrweg (Echo): Schaetzung und Entzerrung
//
// Ein Echo ist ein zweiter Pfad mit Verzoegerung d und komplexem Pegel c:
//   h(z) = 1 + c*z^-d
// Im Empfaenger ist das eine Intersymbolinterferenz (bei d ~ 1 Symbol) und
// zerstoert die Konstellation - gemessen kippten QPSK/QAM16/QAM64 und Barker
// unter einem Echo von -6 dB bei 8 Samples Verzoegerung in allen Faellen in
// die falsche Klasse.
//
// Schaetzung: Die (normierte) Autokorrelation des komplexen Signals
//   r[k] = |sum_n y[n]*conj(y[n-k])| / sum_n |y[n]|^2
// hat fuer ein bandbegrenztes moduliertes Signal nur innerhalb von etwa einer
// Symbollänge Energie (die Pulsform-Autokorrelation); ein Echo erzeugt
// darueber hinaus einen deutlichen Peak bei k = d mit der Hoehe |c|/(1+|c|^2)
// (bei c = -6 dB, also |c| ~ 0.5, rund 0.4).
//
// Entzerrung: Die exakte Inverse eines Zwei-Pfad-Kanals ist die
// geometrische Reihe
//   1/(1 + c z^-d) = sum_{m=0..K} (-c)^m z^(-m*d)
// die fuer |c| < 1 konvergiert; bei |c| = 0.5 ist nach 6 Gliedern der Rest
// unter 2 %. Das ist eine *nicht iterative*, deterministische FIR-Entzerrung
// (kein LMS/CMA) und damit reproduzierbar - wichtig fuer die Testbarkeit.
//
// Abgrenzung Echo <-> Selbstaehnlichkeit (zwei Tore, siehe auch
// ClassifierConfig::echoMaxRho / echoCoherenceGap):
//
// Ohne diese Tore meldet der Schaetzer auf *sauberen* Signalen ein Echo,
// weil die Modulation selbst autokorreliert ist. Belegt:
//   sps4-FSK2 (400 Symbole, sps 4):  Peak bei k = 3, |rho| = 0.526
//   barker-11 (11 Chips, sps 8, x5): Peak bei k = 3, |rho| = 0.765
//   barker-7  ( 7 Chips, sps 8, x5): Peak bei k = 56, |rho| = 0.766
//                                    (56 = 7 Chips * 8 Samples = Code-Periode)
// Die Entzerrung beschaedigte diese Pulse (QPSK bzw. Barker-Code verloren).
//
//  * echoCoherenceGap entfernt die k = 3-Peaks: sie liegen *innerhalb* der
//    Kohaerenzlaenge 1/B (bei B = 0.156 rund 6.4 Samples) und sind reine
//    Pulsform.
//  * echoMaxRho entfernt den k = 56-Peak: fuer y = x + c*x(t-d) gilt
//    r_y(d) = c*s^2 und E|y|^2 = s^2*(1+|c|^2), also |rho| <= 0.5; ein
//    Peak mit 0.766 ist ein periodischer Code, kein Kanal.
// Ergebnis: der Schaetzer greift nur noch dort, wo ein Zwei-Pfad-Modell
// physikalisch ueberhaupt passen kann (gemessen: saubere Suite 398/398,
// Echo-Achse unveraendert).
struct EchoEstimate {
    bool valid = false;
    long delay = 0;
    cd coef = cd(0.0, 0.0);   // komplexer Koeffizient c
    double rho = 0.0;    // Betrag der normierten Autokorrelation
};

// Kandidatenliste statt Einzelmaximum - und warum das noetig ist:
//
// Der naheliegende Ansatz "nimm den groessten Peak der Autokorrelation" ist
// bei modulierten Signalen *strukturell* falsch. Die Autokorrelation eines
// bandbegrenzten Signals hat ihr Maximum direkt neben dem Nullpunkt (der
// Pulsform-Hauptkeule), und dieser Wert ist typischerweise *groesser* als
// der Echo-Peak: gemessen bei RRC, sps 8, alpha 0.25 ist rho(3) = 0.53
// (Pulsform) gegen rho(8) = 0.40 (Echo -6 dB). Ein Einzelmaximum-Verfahren
// waehlt also immer die Pulsform und verwirft das echte Echo.
//
// Deshalb liefert diese Funktion *alle* plausiblen Kandidaten:
//   * nur Lags ausserhalb der Kohaerenzlaenge (echoCoherenceGap / B),
//   * nur echte lokale Maxima von rho[k] (ein Echo ist ein Peak, kein
//     Plateaus oder monotoner Abfall),
//   * nur rho in [echoMinRho, echoMaxRho] (untere Grenze: Nachweisbarkeit;
//     obere Grenze: Zwei-Pfad-Algebra, siehe ClassifierConfig::echoMaxRho),
//   * sortiert nach rho absteigend, bei Gleichstand kleinerer Lag zuerst
//     (deterministisch), hoechstens cfg.echoCandidates Stueck.
// Die Auswahl *welcher* Kandidat der richtige ist, trifft nicht diese
// Funktion, sondern die Modellwahl in processSlice: es wird der erste
// Kandidat genommen, dessen Entzerrung das Ergebnis messbar verbessert.
std::vector<EchoEstimate> estimateEchoCandidates(const std::vector<cd>& y,
                                                 const ClassifierConfig& cfg,
                                                 double bwFeat) {
    std::vector<EchoEstimate> out;
    const long maxDelay = cfg.echoMaxDelay;
    if (maxDelay < 1 || y.size() < static_cast<std::size_t>(4 * maxDelay))
        return out;
    long cohLag = 0;
    if (bwFeat > 1e-6 && cfg.echoCoherenceGap > 0.0)
        cohLag = static_cast<long>(std::ceil(cfg.echoCoherenceGap / bwFeat));
    const long loDelay = std::max(cfg.echoMinDelay, 1L);
    double den = 0.0;
    for (const cd& v : y) den += std::norm(v);
    if (!(den > 0.0)) return out;
    // rho und Zaehler fuer alle Lags einmal berechnen (O(n * maxDelay), nur
    // auf dem Puls-Crop und nur wenn echoEqualize aktiv ist).
    const long kLo = std::max(0L, loDelay - 1);
    const long kHi = maxDelay + 1;
    std::vector<double> rho(static_cast<std::size_t>(kHi - kLo + 1), 0.0);
    std::vector<cd> nums(static_cast<std::size_t>(kHi - kLo + 1),
                         cd(0.0, 0.0));
    for (long k = kLo; k <= kHi; ++k) {
        cd num(0.0, 0.0);
        for (std::size_t n = static_cast<std::size_t>(k); n < y.size(); ++n)
            num += y[n] * std::conj(y[n - static_cast<std::size_t>(k)]);
        nums[static_cast<std::size_t>(k - kLo)] = num;
        rho[static_cast<std::size_t>(k - kLo)] = std::abs(num) / den;
    }
    for (long k = std::max(loDelay, cohLag); k <= maxDelay; ++k) {
        const double r = rho[static_cast<std::size_t>(k - kLo)];
        const double rPrev = rho[static_cast<std::size_t>(k - 1 - kLo)];
        const double rNext = rho[static_cast<std::size_t>(k + 1 - kLo)];
        if (!(r >= cfg.echoMinRho && r <= cfg.echoMaxRho)) continue;
        if (r < rPrev || r < rNext) continue;   // kein lokales Maximum
        EchoEstimate e;
        e.valid = true;
        e.delay = k;
        e.rho = r;
        e.coef = nums[static_cast<std::size_t>(k - kLo)] / den;
        out.push_back(e);
    }
    std::stable_sort(out.begin(), out.end(),
                     [](const EchoEstimate& a, const EchoEstimate& b) {
                         if (a.rho != b.rho) return a.rho > b.rho;
                         return a.delay < b.delay;
                     });
    const std::size_t cap = cfg.echoCandidates > 0
        ? static_cast<std::size_t>(cfg.echoCandidates) : 0;
    if (out.size() > cap) out.resize(cap);
    return out;
}

std::vector<cd> equalizeEcho(const std::vector<cd>& y, const EchoEstimate& e,
                            int taps) {
    if (!e.valid || e.delay <= 0 || taps < 1) return y;
    const double a = std::abs(e.coef);
    if (a >= 0.95) return y;   // nicht invertierbar
    // Filtergewichte w_m = (-c)^m; komplex, weil c eine Phase traegt (der
    // zweite Pfad kommt mit beliebiger Phasenlage an).
    std::vector<cd> w(static_cast<std::size_t>(taps));
    cd g(1.0, 0.0);
    const cd step = cd(0.0, 0.0) - e.coef;   // -c
    for (int i = 0; i < taps; ++i) {
        w[static_cast<std::size_t>(i)] = g;
        g = g * step;
    }
    std::vector<cd> out(y.size(), cd(0.0, 0.0));
    const std::size_t d = static_cast<std::size_t>(e.delay);
    for (std::size_t i = 0; i < y.size(); ++i) {
        cd acc(0.0, 0.0);
        for (int m = 0; m < taps; ++m) {
            const std::size_t off = static_cast<std::size_t>(m) * d;
            if (off > i) break;
            acc += y[i - off] * w[static_cast<std::size_t>(m)];
        }
        out[i] = acc;
    }
    return out;
}

// Zyklischer Abstand zweier normierter Frequenzen (0..0.5).
double cyclicFreqDist(double a, double b) {
    double d = a - b;
    while (d > 0.5) d -= 1.0;
    while (d < -0.5) d += 1.0;
    return std::abs(d);
}

// Entfernt zeitgleiche Doppeldetektionen (Zwillinge) aus der Pulsliste
// (naeheres siehe ClassifierConfig::twinSuppress).
//
// Fachlicher Hintergrund: die Banddetektion arbeitet auf einem
// Max-Hold-Spektrum und kennt keine Zeit. Ein stark gestoerter Puls
// (Clipping, grobe Quantisierung, kurze Impulsstoerungen, Intermodulation
// mit einem starken Nachbarton) hat im Spektrum mehrere Beulen mit tiefen
// Einbruechen. Der Satelliten-Merge fasst nur Beulen mit kleiner relativer
// Luecke zusammen; zwei schmale, weiter auseinanderliegende Beulen bleiben
// bewusst getrennt, damit zwei dicht benachbarte CW-Toene trennbar bleiben.
// Dann entstehen aus *einem* Puls mehrere Ergebnisse mit identischer
// Zeitlage und ueberlappender Frequenzlage.
//
// Zwei getrennte Emitter koennen denselben (Zeit, Frequenz)-Bereich nicht
// belegen - sie waeren im Spektrum nie als zwei getrennte Laeufe erschienen.
// Ein solches Paar beschreibt also denselben Emitter; das leistungsschwaechere
// Ergebnis (niedrigere Konfidenz) ist ein Splatter-Artefakt.
//
// Die Konfidenzbedingung ist die tragende: echte zeitgleiche Emitter in
// *getrennten* Baendern (QPSK neben CW, Chirp neben CW, QAM16 neben BPSK)
// haben beide hohe Konfidenz und bleiben deshalb erhalten. Nur der eindeutig
// schwaechere Zwilling faellt weg.
void suppressCoTemporalTwins(std::vector<PulseResult>& results,
                             const ClassifierConfig& cfg) {
    if (!cfg.twinSuppress || results.size() < 2) return;
    if (!(cfg.twinOverlapFrac > 0.0) || !(cfg.twinBandOverlapFrac > 0.0) ||
        !(cfg.twinConfGap > 0.0))
        return;
    std::vector<char> drop(results.size(), 0);
    for (std::size_t i = 0; i < results.size(); ++i) {
        if (drop[i]) continue;
        std::size_t ai = 0, bi = 0;
        pulseSupport(results[i], &ai, &bi);
        const double lenI = static_cast<double>(bi > ai ? bi - ai : 0);
        if (lenI <= 0.0) continue;
        for (std::size_t j = 0; j < results.size(); ++j) {
            if (i == j || drop[j]) continue;
            std::size_t aj = 0, bj = 0;
            pulseSupport(results[j], &aj, &bj);
            const double lenJ = static_cast<double>(bj > aj ? bj - aj : 0);
            if (lenJ <= 0.0) continue;
            // Zeitliche Ueberdeckung relativ zur kuerzeren Laenge.
            const double ov = std::min<double>(static_cast<double>(bi),
                                               static_cast<double>(bj)) -
                              std::max<double>(static_cast<double>(ai),
                                               static_cast<double>(aj));
            const double lenMin = lenI < lenJ ? lenI : lenJ;
            if (!(ov >= cfg.twinOverlapFrac * lenMin)) continue;
            // Spektrale Ueberdeckung: halber Mittenabstand gegen die halben
            // gemeldeten Bandbreiten. Gemeldet wird die Bandbreite inklusive
            // Masken-Waechter, also der Bereich, den der Puls tatsaechlich
            // belegt; genau dieser Bereich muss sich ueberlappen, damit zwei
            // Ergebnisse denselben Spektralbereich beanspruchen. Zwei
            // getrennte Emitter liegen nebeneinander (Ueberdeckung <= 0) und
            // bleiben unangetastet.
            const double bwi = static_cast<double>(results[i].bandwidthNorm);
            const double bwj = static_cast<double>(results[j].bandwidthNorm);
            const double ci = static_cast<double>(results[i].centerFreqRefined);
            const double cj = static_cast<double>(results[j].centerFreqRefined);
            const double over = 0.5 * (bwi + bwj) - cyclicFreqDist(ci, cj);
            const double bwMin = bwi < bwj ? bwi : bwj;
            if (!(over >= cfg.twinBandOverlapFrac * bwMin)) continue;
            // i faellt weg, wenn es einen der beiden Zwillings-Befunde
            // erfuellt (Begruendung und Messwerte: ClassifierConfig):
            //   1. Konfidenzabstand - j ist klar besser,
            //   2. Splitter-Signatur - i ist deutlich schmaler als j und
            //      liegt deutlich unter dessen Pegel (Splatter am Bandrand).
            const double ci2 = static_cast<double>(results[i].confidence);
            const double cj2 = static_cast<double>(results[j].confidence);
            const bool confWins = cj2 - ci2 >= cfg.twinConfGap;
            const bool sliver =
                cfg.twinSliverFrac > 0.0 && cfg.twinSliverSnrDb > 0.0 &&
                bwi <= cfg.twinSliverFrac * bwj &&
                static_cast<double>(results[j].snrDb) -
                        static_cast<double>(results[i].snrDb) >=
                    cfg.twinSliverSnrDb;
            if (!(confWins || sliver)) continue;
            drop[i] = 1;
            break;
        }
    }
    std::size_t k = 0;
    for (std::size_t i = 0; i < results.size(); ++i) {
        if (drop[i]) continue;
        if (k != i) results[k] = std::move(results[i]);
        ++k;
    }
    results.resize(k);
}

}  // namespace

// ---- Burst-Fusion (Mehrpuls-Auswertung)
//
// Fachlicher Hintergrund: Ein Radar- oder Burst-Sender strahlt Pulse
// *derselben* Modulationsart ab, getrennt durch Sendepausen. Der Empfaenger
// detektiert sie als einzelne Pulse. Jeder Puls ist eine eigene Beobachtung
// derselben Groesse, belastet mit eigenem Rauschen und eigenen Stoerungen
// (Fading, Impulse, Clipping). Mehrere unabhaengige Beobachtungen zu mitteln
// ist der klassische Diversitaetsgewinn: der Fehler jedes Einzelpulses ist
// bei *rauschgetriebenen* Entscheidungen nahezu unabhaengig, die
// score-gewichtete Mehrheit ist dann zuverlaessiger als jeder Einzelpuls.
//
// Wichtige, gemessene Einschraenkung: Bei *systematischen* Verwechslungen
// hilft die Fusion nicht. Sieht ein verzerrter Frank-Code aus wie ein Chirp,
// dann sieht ihn der Klassifikator bei jedem Puls der Gruppe so - die
// Mehrheit bestaetigt den falschen Befund und die Fusionskonfidenz steigt
// sogar. Genau deshalb ersetzt die Fusion die Einzelentscheidung nicht,
// sondern steht daneben (siehe PulseResult::burstIndex).
//
// Gruppierung: Zwei Pulse gehoeren zur selben Gruppe, wenn sich ihre
// Mittenfrequenz um hoechstens burstFreqTol und ihre Bandbreite relativ um
// hoechstens burstBwTol unterscheiden. Beides ist die physikalische Identitaet
// eines Senders (Oszillatorlage und belegtes Band); die Modulationsart ist
// das, was gemessen werden soll, und darf deshalb *nicht* zum Kriterium
// werden - sonst koennte die Fusion genau die Faelle nicht korrigieren, fuer
// die sie gedacht ist.
//
// Determinismus: Die Pulse liegen bereits in der dokumentierten
// Ausgabereihenfolge (feine Zeitlage, Frequenz, Laenge) vor. Die Gruppen
// werden in dieser Reihenfolge gebildet (jeder Puls gegen den *ersten* Puls
// seiner Gruppe, kein Clustern mit wanderndem Zentrum), und die Auswertung
// summiert in derselben Reihenfolge - das Ergebnis ist damit unabhaengig von
// der Threadanzahl der Kanalisierung.
void fuseBursts(std::vector<PulseResult>& results,
                const ClassifierConfig& cfg) {
    const std::size_t n = results.size();
    if (n == 0) return;
    // Gruppenindex je Puls; Repraesentant ist der jeweils erste Puls.
    std::vector<std::size_t> groupOf(n, 0);
    std::vector<std::size_t> firstOf;   // erster Puls je Gruppe
    for (std::size_t i = 0; i < n; ++i) {
        std::size_t g = firstOf.size();   // vorlaeufig: neue Gruppe
        for (std::size_t k = 0; k < firstOf.size(); ++k) {
            const PulseResult& rep = results[firstOf[k]];
            const double df = cyclicFreqDist(results[i].centerFreqRefined,
                                             rep.centerFreqRefined);
            const double bwRef = static_cast<double>(rep.bandwidthNorm);
            const double bwI = static_cast<double>(results[i].bandwidthNorm);
            const double dbw = std::abs(bwI - bwRef) /
                               std::max(bwRef, 1e-6);
            if (df <= cfg.burstFreqTol && dbw <= cfg.burstBwTol) {
                g = k;
                break;
            }
        }
        if (g == firstOf.size()) firstOf.push_back(i);
        groupOf[i] = g;
    }
    // Evidenz je Gruppe und Klasse aufsummieren (deterministische Ordnung).
    const int nTypes = static_cast<int>(ModulationType::BarkerCode) + 1;
    std::vector<std::vector<std::size_t>> members(firstOf.size());
    for (std::size_t i = 0; i < n; ++i) members[groupOf[i]].push_back(i);
    std::vector<std::vector<double>> votes(firstOf.size());
    std::vector<std::vector<int>> counts(firstOf.size());
    for (std::size_t g = 0; g < firstOf.size(); ++g) {
        votes[g].assign(static_cast<std::size_t>(nTypes), 0.0);
        counts[g].assign(static_cast<std::size_t>(nTypes), 0);
    }
    for (std::size_t i = 0; i < n; ++i) {
        const int t = static_cast<int>(results[i].modulation);
        if (t < 0 || t >= nTypes) continue;
        // Mindestgewicht: eine Entscheidung ohne Score (z. B. Unknown mit
        // 0.0) soll die Gruppe nicht neutralisieren, aber auch nicht
        // dominieren.
        const double w = std::max(0.05, static_cast<double>(results[i].confidence));
        votes[groupOf[i]][static_cast<std::size_t>(t)] += w;
        counts[groupOf[i]][static_cast<std::size_t>(t)] += 1;
    }
    for (std::size_t g = 0; g < firstOf.size(); ++g) {
        double total = 0.0;
        int bestT = -1;
        double bestV = 0.0;
        int bestC = 0;
        for (int t = 0; t < nTypes; ++t) {
            const double v = votes[g][static_cast<std::size_t>(t)];
            total += v;
            const int c = counts[g][static_cast<std::size_t>(t)];
            // Gleichstand: mehr Einzelstimmen gewinnt, danach die groessere
            // Klasse (deterministisch und fuer QAM-Familien sinnvoll, weil
            // die hoehere Ordnung die spezifischere Aussage ist).
            if (v > bestV || (v == bestV && (c > bestC ||
                                             (c == bestC && t > bestT)))) {
                bestV = v;
                bestC = c;
                bestT = t;
            }
        }
        if (bestT < 0 || total <= 0.0) continue;
        const double share = bestV / total;
        const std::size_t cnt = members[g].size();
        for (std::size_t i : members[g]) {
            results[i].burstIndex = g;
            results[i].burstCount = cnt;
            results[i].burstModulation =
                static_cast<ModulationType>(bestT);
            results[i].burstConfidence =
                static_cast<float>(roundTo(share, 2));
            // Widerspricht ein Puls der fusionierten Mehrheit, ist *seine*
            // Entscheidung die unsichere: die unabhaengigen Beobachtungen der
            // Gruppe stuetzen sie nicht. Das ist eine echte
            // Zuverlaessigkeitsaussage und wird deshalb an `ambiguous`
            // weitergereicht.
            if (results[i].modulation != static_cast<ModulationType>(bestT))
                results[i].ambiguous = true;
        }
    }
}

// --------------------------------------------------------------------------
// Gemeinsame Nachbearbeitung beider Pipelines
// --------------------------------------------------------------------------
namespace {

// Dokumentierte Ausgabereihenfolge: feine Zeitlage, dann Frequenz, dann
// Laenge. Sie ist Teil des Vertrags ("deterministische Reihenfolge,
// unabhaengig von der Threadanzahl"), damit ein Anwender Pulse ueber Aufrufe
// hinweg vergleichen kann.
//
// Als benannter Komparator, weil beide Pfade (kanalisiert und Legacy) genau
// diese Ordnung herstellen muessen: zwei Kopien desselben Vergleichs waeren
// zwei Stellen, die irgendwann auseinanderlaufen - und der Vertrag haengt
// daran.
bool pulseOrderLess(const PulseResult& a, const PulseResult& b) {
    if (a.startSampleFine != b.startSampleFine)
        return a.startSampleFine < b.startSampleFine;
    if (a.centerFreqRefined != b.centerFreqRefined)
        return a.centerFreqRefined < b.centerFreqRefined;
    return a.numSamplesFine < b.numSamplesFine;
}

// Nachbearbeitung der Pulsliste, fuer beide Pfade identisch und in dieser
// Reihenfolge zwingend:
//   1. suppressNestedTransients - transiente Nebenemissionen eines starken
//      Pulses entfernen (setzt die vollstaendige Pulsliste voraus),
//   2. suppressCoTemporalTwins  - zeitgleiche Doppeldetektionen desselben
//      Emitters entfernen (setzt die Liste nach Schritt 1 voraus),
//   3. Sortierung in die dokumentierte Ausgabereihenfolge,
//   4. fuseBursts               - Mehrpuls-Auswertung auf der sortierten
//      Liste (die Gruppenbildung haengt an der Reihenfolge, siehe fuseBursts).
void finalizeResults(std::vector<PulseResult>& results,
                     const ClassifierConfig& cfg) {
    suppressNestedTransients(results, cfg);
    suppressCoTemporalTwins(results, cfg);
    std::stable_sort(results.begin(), results.end(), pulseOrderLess);
    if (cfg.burstFuse) fuseBursts(results, cfg);
}

}  // namespace

// --------------------------------------------------------------------------
// Klassifikator-Fassade
// --------------------------------------------------------------------------
std::vector<PulseResult> ModulationClassifier::classify(
    const std::complex<double>* iq, std::size_t n) const {
    // Haertung: leere Eingabe und Nullzeiger sind definiert leer.
    if (iq == nullptr || n == 0) return {};
    // Erster Pipelineschritt: spektrale Kanalisierung (Kanaele um die
    // detektierten Energiebereiche), sofern in der Konfiguration aktiv.
    // Das Upsampling fuer sehr kurze Pulse sitzt nicht hier am Eingang,
    // sondern in processSlice auf dem extrahierten Basisband-Slice (dort
    // verliert der Anti-Image-Filter kein Nutzsignal, weil der Slice schmal
    // ist, und die Banddetektion bleibt ratenunabhaengig).
    auto results = cfg_.channelize ? classifyChannelized(cfg_, iq, n)
                                   : classifyLegacy(cfg_, iq, n);
    if (cfg_.weakSignalSearch) {
        recoverWeakSignals(iq, n, results);
        // Die Nachsuche kann neue Mitglieder einer Burst-Gruppe finden.
        finalizeResults(results, cfg_);
    }
    return results;
}

std::vector<BurstParams> ModulationClassifier::analyzeBursts(
    const std::vector<PulseResult>& pulses) const {
    // Gleiche Gruppenbildung wie in classify, auch wenn burstFuse aus ist.
    auto sorted = pulses;
    sorted.erase(std::remove_if(sorted.begin(), sorted.end(),
        [](const PulseResult& pulse) {
            return pulse.numSamplesFine == 0 || !std::isfinite(pulse.centerFreqRefined) ||
                !std::isfinite(pulse.bandwidthNorm) ||
                pulse.centerFreqRefined < 0.0 || pulse.centerFreqRefined >= 1.0 ||
                pulse.bandwidthNorm < 0.0f || pulse.bandwidthNorm > 1.0f ||
                pulse.numSamplesFine > std::numeric_limits<std::size_t>::max() -
                    pulse.startSampleFine;
        }), sorted.end());
    for (auto& pulse : sorted) {
        pulse.burstIndex = 0;
        if (static_cast<unsigned>(pulse.modulation) >
            static_cast<unsigned>(ModulationType::BarkerCode))
            pulse.modulation = ModulationType::Unknown;
        if (!std::isfinite(pulse.confidence)) pulse.confidence = 0.0f;
    }
    std::stable_sort(sorted.begin(), sorted.end(), pulseOrderLess);
    fuseBursts(sorted, cfg_);
    std::vector<std::vector<const PulseResult*>> groups;
    for (const auto& pulse : sorted) {
        if (pulse.burstIndex >= groups.size()) groups.resize(pulse.burstIndex + 1);
        groups[pulse.burstIndex].push_back(&pulse);
    }
    std::vector<BurstParams> output;
    for (std::size_t index = 0; index < groups.size(); ++index) {
        const auto& group = groups[index];
        if (group.empty()) continue;
        BurstParams burst;
        burst.burstIndex = index;
        burst.pulseCount = group.size();
        burst.firstSample = group.front()->startSampleFine;
        std::size_t unionEnd = burst.firstSample;
        std::size_t previousStart = burst.firstSample;
        double occupied = 0.0, sumWidth = 0.0, sumPri = 0.0;
        bool disjoint = true;
        for (const auto* pulse : group) {
            const auto start = pulse->startSampleFine;
            const auto end = start + pulse->numSamplesFine;
            if (pulse != group.front()) {
                burst.priSamples.push_back(start - previousStart);
                sumPri += static_cast<double>(start - previousStart);
                if (start < unionEnd) disjoint = false;
            }
            if (end > unionEnd) {
                occupied += static_cast<double>(end - std::max(start, unionEnd));
                unionEnd = end;
            }
            sumWidth += static_cast<double>(pulse->numSamplesFine);
            previousStart = start;
            burst.incomplete = burst.incomplete || pulse->truncated;
        }
        burst.lastSampleExclusive = unionEnd;
        burst.meanWidthSamples = sumWidth / static_cast<double>(group.size());
        burst.dutyCycle = occupied / static_cast<double>(unionEnd - burst.firstSample);
        burst.priValid = !burst.incomplete && disjoint && !burst.priSamples.empty();
        if (burst.priValid) {
            burst.meanPriSamples = sumPri / static_cast<double>(burst.priSamples.size());
            burst.prfNorm = 1.0 / burst.meanPriSamples;
            std::vector<double> intervals;
            double squared = 0.0;
            for (std::size_t interval : burst.priSamples) {
                const double value = static_cast<double>(interval);
                intervals.push_back(value);
                const double delta = value - burst.meanPriSamples;
                squared += delta * delta;
            }
            burst.medianPriSamples = detail::medianOf(intervals);
            burst.minPriSamples = *std::min_element(intervals.begin(), intervals.end());
            burst.maxPriSamples = *std::max_element(intervals.begin(), intervals.end());
            burst.priJitterSamples = std::sqrt(squared / static_cast<double>(intervals.size()));
        }
        output.push_back(std::move(burst));
    }
    return output;
}

// Suche ueber das gesamte zyklische Spektrum: 4 unabhaengige Hann-FFTs
// pro Zeitkachel, Integration ueber acht benachbarte Bins. Anders als
// Max-Hold unterdrueckt die Mittelung einzelne Rauschspitzen. Zwei
// aufeinanderfolgende Kacheln sind Pflicht (Falschalarm-Schutz).
void ModulationClassifier::recoverWeakSignals(
    const cd* iq, std::size_t n, std::vector<PulseResult>& results) const {
    constexpr std::size_t fftSize = 256;
    constexpr std::size_t frames = 4;
    constexpr std::size_t tileSize = fftSize * frames;
    constexpr long integrationBins = 8;
    constexpr double threshold = 2.8;
    if (n < 2 * tileSize) return;

    struct Track {
        std::size_t start, end, tiles;
        Band band;
        std::vector<double> power;
    };
    std::vector<Track> tracks;
    std::vector<double> backgroundPower(fftSize, 0.0);
    std::vector<double> hann(fftSize);
    for (std::size_t i = 0; i < fftSize; ++i)
        hann[i] = 0.5 - 0.5 * std::cos(2.0 * kPi *
                       static_cast<double>(i) / static_cast<double>(fftSize));
    const BandExtractor extractor(cfg_);
    const auto overlap = [](const Band& a, const Band& b) {
        for (long shift : {-256L, 0L, 256L})
            if (std::min(a.hi, b.hi + shift) >
                std::max(a.lo, b.lo + shift)) return true;
        return false;
    };
    const auto finish = [&](const Track& track) {
        if (track.tiles < 2 || track.end - track.start < cfg_.minPulseLen)
            return;
        // Bestehende Detektionen haben feinere spektrale und zeitliche
        // Aufloesung. Nicht erneut klassifizieren, aber getrennte Baender
        // im selben Zeitfenster weiterhin zulassen.
        const double center = wrap01(0.5 * static_cast<double>(
            track.band.lo + track.band.hi) / static_cast<double>(fftSize));
        const double width = static_cast<double>(track.band.width()) /
                             static_cast<double>(fftSize);
        for (const PulseResult& existing : results) {
            if (existing.startSample < track.end &&
                track.start < existing.startSample + existing.numSamples &&
                cyclicFreqDist(center, existing.centerFreqRefined) <
                    0.5 * std::max(width, static_cast<double>(
                                                    existing.bandwidthNorm)))
                return;
        }
        std::vector<double> psd(fftSize);
        for (std::size_t i = 0; i < fftSize; ++i)
            psd[i] = detail::db10(track.power[i] /
                                  static_cast<double>(track.tiles));
        double snr = 0.0, flatness = 0.0;
        estimateSnrFlat(psd, track.band, cfg_, {track.band}, &snr, &flatness);
        auto slice = extractor.extract(iq, track.start, track.end,
                                        track.band, fftSize);
        sanitizeSlice(slice.y);
        double maximum = 0.0;
        for (const cd& value : slice.y) maximum = std::max(maximum, std::abs(value));
        if (maximum > 1e100)
            for (cd& value : slice.y) value /= maximum;
        // Ein schmaler Traeger konzentriert seine Leistung ueber die
        // gesamte Beobachtung in wenigen FFT-Bins. Auf dem groben 256er-
        // Raster kann er wie BPSK aussehen, weil dessen Maske viel
        // Rauschen einschliesst. Nur eine spektral isolierte Linie mit
        // mindestens 80 % des Rauschboden-bereinigten Bandinhalts gilt
        // hier als CW-Evidenz; keine Ableitung aus einer Einzelspitze.
        std::vector<PulseResult> candidates;
        const std::size_t length = track.end - track.start;
        const std::size_t fineFft = detail::pow2ceil(length);
        std::vector<cd> spectrum(fineFft, cd{});
        for (std::size_t i = 0; i < length; ++i) {
            const cd value = slice.y[i];
            if (std::isfinite(value.real()) && std::isfinite(value.imag()) &&
                std::abs(value) < 1e100)
                spectrum[i] = value * (0.5 - 0.5 * std::cos(
                    2.0 * kPi * static_cast<double>(i) / static_cast<double>(length)));
        }
        detail::fftInPlace(spectrum, false);
        const std::size_t halfBand = std::min(fineFft / 2 - 1,
            static_cast<std::size_t>(0.5 * width * static_cast<double>(fineFft)));
        std::vector<double> inBand;
        std::size_t peak = 0;
        double peakPower = 0.0, sumPower = 0.0;
        const long fineN = static_cast<long>(fineFft);
        for (long j = -static_cast<long>(halfBand); j <= static_cast<long>(halfBand); ++j) {
            const auto bin = static_cast<std::size_t>((j + fineN) % fineN);
            const double p = std::norm(spectrum[bin]);
            inBand.push_back(p);
            sumPower += p;
            if (p > peakPower) { peakPower = p; peak = bin; }
        }
        const double binNoise = detail::medianOf(inBand) / std::log(2.0);
        const double excess = sumPower - binNoise * static_cast<double>(inBand.size());
        double linePower = 0.0;
        for (long j = -3; j <= 3; ++j) {
            const auto bin = static_cast<std::size_t>(
                (static_cast<long>(peak) + j + fineN) % fineN);
            linePower += std::max(0.0, std::norm(spectrum[bin]) - binNoise);
        }
        const bool coherentTone = excess > 0.0 && peakPower > 50.0 * binNoise &&
            linePower / excess >= 0.80;
        if (coherentTone) {
            PulseResult tone;
            tone.startSample = tone.startSampleFine = track.start;
            tone.numSamples = tone.numSamplesFine = length;
            // Parabolischer Sub-Bin-Fit auf der logarithmischen PSD.
            const double a = std::log(std::max(1e-300, std::norm(spectrum[(peak + fineFft - 1) % fineFft])));
            const double b = std::log(std::max(1e-300, peakPower));
            const double c = std::log(std::max(1e-300, std::norm(spectrum[(peak + 1) % fineFft])));
            const double denom = a - 2.0 * b + c;
            const double offset = denom < 0.0 ? std::max(-0.5, std::min(0.5,
                0.5 * (a - c) / denom)) : 0.0;
            tone.centerFreqRefined = wrap01(slice.fc +
                (static_cast<double>(peak) + offset) / static_cast<double>(fineFft));
            tone.centerFreqNorm = static_cast<float>(tone.centerFreqRefined);
            // Bandbreite der Suchmaske statt unrealistisch kleiner
            // Bandbreitenschaetzung aus einem einzigen FFT-Bin.
            tone.bandwidthNorm = static_cast<float>(std::min(1.0, slice.bw));
            tone.snrDb = static_cast<float>(snr);
            tone.coarse = CoarseClass::Tone;
            tone.modulation = ModulationType::Unmodulated;
            tone.confidence = tone.confidenceRaw = 0.9f;
            tone.bandBins = static_cast<std::size_t>(track.band.width());
            candidates.push_back(tone);
        }
        if (!coherentTone)
            processSlice(cfg_, slice.y, track.start, slice.fc, slice.bw,
                     static_cast<std::size_t>(track.band.width()), snr,
                     flatness, psd, track.band, fftSize, 1, candidates);
        if (candidates.empty()) {
            PulseResult unknown;
            unknown.startSample = unknown.startSampleFine = track.start;
            unknown.numSamples = unknown.numSamplesFine = track.end - track.start;
            unknown.centerFreqRefined = center;
            unknown.centerFreqNorm = static_cast<float>(center);
            unknown.bandwidthNorm = static_cast<float>(std::min(1.0, slice.bw));
            unknown.snrDb = static_cast<float>(snr);
            unknown.bandBins = static_cast<std::size_t>(track.band.width());
            candidates.push_back(unknown);
        }
        // Zweite zyklische Ordnung ueber lange, rauscharme Basisband-
        // Slices: BPSK/Barker bleibt auch dann nichtzirkulaer, wenn die
        // Huellkurvenstatistik wegen Rauschen OFDM suggeriert. Zwei
        // unabhaengige Halbfenster muessen die Evidenz bestaetigen.
        bool phaseEvidence = false;
        if (!coherentTone && slice.y.size() >= 2048) {
            const double whole = detail::cyclicCoherence(slice.y, 2, 1);
            if (whole >= cfg_.tCyc2) {
                const auto middle = slice.y.begin() +
                    static_cast<std::ptrdiff_t>(slice.y.size() / 2);
                const std::vector<cd> left(slice.y.begin(), middle);
                const std::vector<cd> right(middle, slice.y.end());
                phaseEvidence = detail::cyclicCoherence(left, 2, 1) >= 0.45 &&
                    detail::cyclicCoherence(right, 2, 1) >= 0.45;
                if (phaseEvidence) {
                    // Eine starke Linie im Quadrat muss zur Pulsmitte
                    // gehoeren, nicht zum Rand/ausserbandigen DC-Stoerer.
                    std::vector<cd> squared(fineFft, cd{});
                    for (std::size_t k = 0; k < slice.y.size(); ++k)
                        squared[k] = slice.y[k] * slice.y[k];
                    detail::fftInPlace(squared, false);
                    const auto peakIt = std::max_element(squared.begin(), squared.end(),
                        [](const cd& a, const cd& b) { return std::norm(a) < std::norm(b); });
                    const double frequency = static_cast<double>(peakIt - squared.begin()) /
                                             static_cast<double>(fineFft);
                    const double residual = 0.5 * (frequency > 0.5 ? frequency - 1.0 : frequency);
                    phaseEvidence = std::abs(residual) < 0.25 * width;
                }
            }
        }
        // Sub-Bin-Schwerpunkt aus dem Leistungsueberschuss statt aus
        // dem stationaeren Untergrund (insbesondere DC und farbiges
        // Rauschen ziehen sonst die Mittenfrequenz zum Stoerer).
        double excessMass = 0.0, moment = 0.0;
        for (long bin = track.band.lo; bin < track.band.hi; ++bin) {
            const auto wrapped = static_cast<std::size_t>(bin % static_cast<long>(fftSize));
            const double excessPower = std::max(0.0, track.power[wrapped] /
                static_cast<double>(track.tiles) - backgroundPower[wrapped]);
            moment += static_cast<double>(bin - track.band.lo) * excessPower;
            excessMass += excessPower;
        }
        for (auto& pulse : candidates) {
            if (!coherentTone && excessMass > 0.0)
                pulse.centerFreqRefined = wrap01((static_cast<double>(track.band.lo) +
                    moment / excessMass) / static_cast<double>(fftSize));
            // FSK benoetigt messbar getrennte Toene, nicht bloss mehrere
            // Moden der verrauschten Momentanfrequenz. Ein QPSK-Puls mit
            // DC-Stoerer hatte hier nur 2.43 dB Trennschaerfe.
            if (pulse.modulation == ModulationType::FSK2) {
                const auto params = analyzeParameters(iq, n, pulse);
                if (!params.fsk.valid || params.fsk.separationDb < 6.0) {
                    pulse.modulation = ModulationType::Unknown;
                    pulse.coarse = CoarseClass::Unknown;
                    pulse.confidence = 0.0f;
                }
            }
            // Der empfindliche Suchpfad liefert keine CW-Klasse allein
            // aufgrund kurzer, verrauschter Momentanfrequenz-Laeufe.
            if ((!coherentTone && pulse.modulation == ModulationType::Unmodulated) ||
                (!phaseEvidence && pulse.modulation == ModulationType::BPSK)) {
                pulse.modulation = ModulationType::Unknown;
                pulse.coarse = CoarseClass::Unknown;
                pulse.confidence = 0.0f;
            }
            if (phaseEvidence && pulse.modulation != ModulationType::BarkerCode) {
                pulse.modulation = ModulationType::BPSK;
                pulse.coarse = CoarseClass::PhaseModulated;
                // Defensiver ordinaler Score, kein Wahrscheinlichkeitswert.
                pulse.confidence = 0.6f;
                const auto barker = analyzeBarker(iq, n, [&] {
                    auto candidate = pulse;
                    candidate.modulation = ModulationType::BarkerCode;
                    return candidate;
                }());
                if (barker.valid) pulse.modulation = ModulationType::BarkerCode;
            }
            pulse.weakSignalDetection = true;
            pulse.truncated = track.start == 0 || n - track.end < tileSize;
            pulse.ambiguous = true; // unabhaengig vom ordinalen Klassenscore
            results.push_back(std::move(pulse));
        }
    };
    std::vector<cd> fft(fftSize);
    const std::size_t tileCount = n / tileSize;
    // Zeitlicher Referenzpegel je Frequenzband: stationaeres farbiges
    // Rauschen und Dauerstoerer sollen nicht als Pulse erscheinen. Der
    // Speicheraufwand betraegt 256 Doubles pro 1024 Eingangssamples.
    std::vector<std::vector<double>> tilePower(tileCount,
                                               std::vector<double>(fftSize));
    for (std::size_t tile = 0; tile < tileCount; ++tile) {
        const auto start = tile * tileSize;
        auto& power = tilePower[tile];
        for (std::size_t frame = 0; frame < frames; ++frame) {
            for (std::size_t i = 0; i < fftSize; ++i) {
                const cd sample = iq[start + frame * fftSize + i];
                fft[i] = std::isfinite(sample.real()) &&
                         std::isfinite(sample.imag()) &&
                         std::abs(sample) < 1e100 ? sample * hann[i] : cd{};
            }
            detail::fftInPlace(fft, false);
            for (std::size_t i = 0; i < fftSize; ++i)
                power[i] += std::norm(fft[i]) / static_cast<double>(frames);
        }
    }
    std::vector<double> localFloor(fftSize / 4, 0.0);
    if (tileCount >= 4) {
        std::vector<double> history(tileCount);
        for (std::size_t bin = 0; bin < fftSize; ++bin) {
            for (std::size_t tile = 0; tile < tileCount; ++tile)
                history[tile] = tilePower[tile][bin];
            const auto quantile = history.begin() +
                static_cast<std::ptrdiff_t>(tileCount / 5);
            std::nth_element(history.begin(), quantile, history.end());
            backgroundPower[bin] = *quantile / 0.58;
        }
        for (std::size_t bin = 0; bin < fftSize; bin += 4) {
            for (std::size_t tile = 0; tile < tileCount; ++tile) {
                double sum = 0.0;
                for (std::size_t k = 0; k < static_cast<std::size_t>(integrationBins); ++k)
                    sum += tilePower[tile][(bin + k) % fftSize];
                history[tile] = sum / static_cast<double>(integrationBins);
            }
            const auto quantile = history.begin() +
                static_cast<std::ptrdiff_t>(tileCount / 5);
            std::nth_element(history.begin(), quantile, history.end());
            localFloor[bin / 4] = *quantile / 0.8;
        }
    }
    std::vector<double> prefix(2 * fftSize + 1);
    for (std::size_t tile = 0; tile < tileCount; ++tile) {
        const auto start = tile * tileSize;
        const auto& power = tilePower[tile];
        // Median der Gamma(4)-verteilten Welch-Binleistung / 0.918:
        // robust gegen schmale starke Fremdsignale. Nur deutlich ueber
        // dem Breitbandboden liegende lokale Referenzen verwenden,
        // damit AWGN-Suchschwellen nicht durch Quantilstreuung schwanken.
        const double noise = detail::medianOf(power) / 0.918;
        std::vector<bool> active(fftSize, false);
        if (noise > 1e-30 && std::isfinite(noise)) {
            prefix[0] = 0.0;
            for (std::size_t i = 0; i < 2 * fftSize; ++i)
                prefix[i + 1] = prefix[i] + power[i % fftSize];
            for (std::size_t i = 0; i < fftSize; i += 4) {
                const auto end = i + static_cast<std::size_t>(integrationBins);
                const double reference = localFloor[i / 4] > 1.5 * noise ?
                                         localFloor[i / 4] : noise;
                if (prefix[end] - prefix[i] >
                    threshold * reference * static_cast<double>(integrationBins))
                    for (std::size_t j = i; j < end; ++j)
                        active[j % fftSize] = true;
            }
        }
        // Laeufe am stillen Bin beginnen: auch ein ueber DC / Nyquist
        // laufendes Band wird als ein zyklisches Intervall behandelt.
        std::vector<Band> bands;
        const auto quiet = std::find(active.begin(), active.end(), false);
        if (quiet != active.end()) {
            const long base = static_cast<long>(quiet - active.begin());
            for (long i = base; i < base + static_cast<long>(fftSize);) {
                if (!active[static_cast<std::size_t>(i) % fftSize]) {
                    ++i;
                    continue;
                }
                const long lo = i++;
                while (i < base + static_cast<long>(fftSize) &&
                       active[static_cast<std::size_t>(i) % fftSize]) ++i;
                const long shift = lo >= static_cast<long>(fftSize) ?
                    static_cast<long>(fftSize) : 0;
                bands.push_back({lo - shift, i - shift});
            }
        }
        std::vector<Track> next;
        for (Band band : bands) {
            auto match = std::find_if(tracks.begin(), tracks.end(),
                [&](const Track& t) { return overlap(t.band, band); });
            if (match == tracks.end()) {
                next.push_back({start, start + tileSize, 1, band, power});
                continue;
            }
            // Beide Intervalle in dieselbe zyklische Darstellung bringen.
            const long delta = (match->band.lo + match->band.hi -
                                band.lo - band.hi) / 2;
            if (delta > 128) { band.lo += 256; band.hi += 256; }
            if (delta < -128) { band.lo -= 256; band.hi -= 256; }
            match->band.lo = std::min(match->band.lo, band.lo);
            match->band.hi = std::max(match->band.hi, band.hi);
            if (match->band.width() > static_cast<long>(fftSize))
                match->band.hi = match->band.lo + static_cast<long>(fftSize);
            while (match->band.lo < 0) {
                match->band.lo += 256; match->band.hi += 256;
            }
            while (match->band.lo >= 256) {
                match->band.lo -= 256; match->band.hi -= 256;
            }
            match->end = start + tileSize;
            ++match->tiles;
            for (std::size_t i = 0; i < fftSize; ++i)
                match->power[i] += power[i];
            next.push_back(std::move(*match));
            tracks.erase(match);
        }
        for (const Track& track : tracks) finish(track);
        tracks = std::move(next);
    }
    for (const Track& track : tracks) finish(track);
}

std::vector<PulseResult> ModulationClassifier::classifyChannelized(
    const ClassifierConfig& cfg, const std::complex<double>* iq,
    std::size_t n) const {
    std::vector<PulseResult> results;
    // Haertung: leere Eingabe und Nullzeiger sind definiert leer.
    if (iq == nullptr || n == 0) return results;
    const BandExtractor bxs(cfg);
    // Rauschboden des Puffers: Bezugsgroesse fuer das Energie-Gate der
    // Banddetektion und fuer den Impuls-Begrenzer. Einmal berechnet und
    // weitergereicht - der Wert ist deterministisch, und die
    // Minimum-Statistik laeuft ueber alle Blockgruppen des Puffers; ein
    // zweiter Aufruf waere reine Rechenzeit auf demselben Ergebnis.
    const double nf = PulseSegmenter::noiseFloor(iq, n, cfg);
    // Zeitsegmente global ueber die Gesamtenergie des Puffers. Die
    // Banddetektion laeuft je Segment (nicht auf dem ganzen Puffer): nur so
    // wird ein Puls, der ein Segment nicht ausfuellt, mit dem Rauschboden
    // *seines* Ausschnitts verglichen - ein Band, das den ganzen Puffer
    // umfasst, ist als Bezugsgroesse fuer kurze Pulse unbrauchbar.
    //
    // Eine Banddetektion auf dem ganzen Puffer stand hier frueher zusaetzlich
    // und diente allein der Zuordnung Segment-Band -> Kanal. Seit der
    // Parallelisierung der Kanalverarbeitung (63221fe) wurde diese Zuordnung
    // nicht mehr gelesen; die Detektion war damit toter, aber teurer Code (ein
    // kompletter FFT-Durchlauf ueber den Puffer).
    const PulseSegmenter seg(cfg);
    const std::vector<std::pair<std::size_t, std::size_t>> segs =
        seg.detect(iq, n);
    // Pro Segment: Detektion mit dem Rauschboden des *Originals* (der
    // Impuls-Begrenzer veraendert die Kopie, nicht die Referenz).
    //
    // Eine Zuordnung Segment-Band -> Kanal wird bewusst nicht gefuehrt: jedes
    // (Segment, Band)-Paar traegt seine Mittenfrequenz und Bandbreite selbst im
    // extrahierten Slice und braucht keinen Kanalindex. Die frueher
    // mitgerechnete Owner-Tabelle war toter Zustand - samt der Division, die
    // ein Kanalraster auf das Segmentraster abbildete.
    struct SegDet {
        std::size_t a = 0;
        std::size_t b = 0;
        // Begrenzte Kopie des Segments (Impuls-Begrenzer, siehe
        // ClassifierConfig::despike). Banddetektion und Extraktion arbeiten
        // auf dieser Kopie; alle Zeitangaben bleiben absolut (a, b).
        std::vector<std::complex<double>> seg;
        BandExtractor::BandDetection det;
        std::vector<Band> bands;
    };
    // Ab dieser Pufferlaenge lohnt sich die Parallelverarbeitung der
    // Segmente/Kanaele; darunter dominiert der Thread-Start. Die Schwelle ist
    // konfigurierbar (ClassifierConfig::parallelMinSamples), weil sie von der
    // Maschine abhaengt: auf einem Kern oder in einem Container mit
    // CPU-Quota bremst Parallelitaet mehr, als sie einbringt.
    const unsigned thr =
        n >= cfg.parallelMinSamples ? detail::effectiveThreads(cfg.threads) : 1u;
    std::vector<SegDet> sd(segs.size());
    // Pro Segment: Kopie, Impuls-Begrenzer, Banddetektion. Segmente sind
    // unabhaengig -> parallelisierbar.
    detail::parallelFor(
        segs.size(), thr,
        [&](std::size_t i) {
            sd[i].a = segs[i].first;
            sd[i].b = segs[i].second;
            sd[i].seg.assign(iq + sd[i].a, iq + sd[i].b);
            if (cfg.despike) {
                // Ein Inf-Dropout wuerde sonst den gesamten Begrenzer
                // deaktivieren. Die Stoerimpulsreparatur muss bei NaN/Inf
                // genauso arbeiten wie bei Null-Samples.
                sanitizeSlice(sd[i].seg);
                detail::despike(sd[i].seg, cfg.despikeWin, cfg.despikeRatio,
                                cfg.despikeMaxRun,
                                nf > 0.0 ? std::sqrt(nf) : 0.0,
                                cfg.despikeFloorDb);
            }
            sd[i].det = bxs.bands(sd[i].seg.data(), 0, sd[i].seg.size(), nf);
            sd[i].bands = sd[i].det.bands;
            if (sd[i].bands.empty())
                sd[i].bands.push_back(
                    Band{0, static_cast<long>(sd[i].det.nft)});
        });
    // Folgestufen je Kanal: Baender des Kanals werden pro Zeitsegment
    // extrahiert (Bandpass), auf die Bandmitte gemischt und optional
    // resamplet (Dezimierung mit Anti-Alias-Filter); danach Crops,
    // Merkmale und Stufe 1/2 auf dem Kanal-Basisband. Jedes (Segment, Band)
    // ist unabhaengig -> parallelisierbar.
    const std::size_t Dreq =
        cfg.channelDecimate < 1
            ? 1
            : static_cast<std::size_t>(cfg.channelDecimate);
    struct Work {
        std::size_t seg;
        std::size_t band;
    };
    std::vector<Work> items;
    for (std::size_t si = 0; si < sd.size(); ++si)
        for (std::size_t bi = 0; bi < sd[si].bands.size(); ++bi)
            items.push_back(Work{si, bi});
    // Ein Ergebnisvektor je Arbeitsschritt (nicht je Thread): damit haengt die
    // Reihenfolge der Pulse nicht mehr an der Threadanzahl und nicht am
    // Zeitverhalten der Threads, sondern nur an der Reihenfolge der
    // Arbeitsschritte. Die frueheren threadspezifischen Buckets waren nur
    // durch die anschliessende Sortierung wieder geradezuziehen - und selbst
    // dann blieb die Reihenfolge gleichwertiger Pulse (gleiche Zeitlage,
    // gleiche Frequenz, gleiche Laenge) vom Thread-Zeitverhalten abhaengig.
    std::vector<std::vector<PulseResult>> perItem(items.size());
    detail::parallelFor(items.size(), thr, [&](std::size_t k) {
        const Work& w = items[k];
        const SegDet& s = sd[w.seg];
        const Band& bS = s.bands[w.band];
        double snrDb = 0.0;
        double flatDb = 0.0;
        estimateSnrFlat(s.det.psdDb, bS, cfg, s.bands, &snrDb, &flatDb);
        BandExtractor::Slice slice =
            bxs.extract(s.seg.data(), 0, s.seg.size(), bS, s.det.nft);
        // Resample-Faktor des Kanals (Nyquist der Bandbreite).
        std::size_t D = 1;
        if (Dreq > 1 && slice.bw > 0.0) {
            const double maxD = std::floor(1.0 / slice.bw);
            D = maxD >= 1.0 ? static_cast<std::size_t>(maxD) : 1;
            if (D > Dreq) D = Dreq;
        }
        std::vector<cd> y = slice.y;
        if (D > 1) y = Channelizer::resample(y, D);
        const ClassifierConfig c2 = scaleForDecimation(cfg, D);
        processSlice(c2, y, s.a, slice.fc,
                     slice.bw * static_cast<double>(D),
                     static_cast<std::size_t>(bS.width()), snrDb, flatDb,
                     s.det.psdDb, bS, s.det.nft, D, perItem[k]);
    });
    for (auto& v : perItem)
        for (auto& r : v) results.push_back(std::move(r));
    // Nachbearbeitung und dokumentierte Ausgabereihenfolge: identisch zum
    // Legacy-Pfad, siehe finalizeResults.
    finalizeResults(results, cfg);
    return results;
}

void ModulationClassifier::processSlice(
    const ClassifierConfig& cfg, const std::vector<cd>& sliceY,
    std::size_t segA, double fcGlobal, double bwLocal, std::size_t bandBins,
    double snrDb, double flatDb, const std::vector<double>& psdDb,
    const Band& band, std::size_t detNft, std::size_t timeMul,
    std::vector<PulseResult>& results) const {
    // Upsampling des Basisband-Slices fuer sehr kurze Pulse (z. B. ~180
    // Samples Puffer mit 13 BPSK-Bit bei sps=8): automatisch, wenn der Slice
    // kuerzer als 1024 Samples ist (U = clamp(ceil(1024/len),1,8)), sonst
    // gemaess cfg.upsample (1 = aus, >1 = fester Faktor). Hier (und nicht am
    // Puffer-Eingang) ist der Anti-Image-Filter unkritisch, weil der Slice
    // schmalbandig ist, und die Banddetektion bleibt in der Originalrate.
    // Sample-basierte Schwellwerte werden mit U skaliert; die normierte
    // Bandbreite in Slice-Rate wird /U gerechnet, Bin-Groessen xU, und die
    // Ergebniszeiten am Ende /U auf die Originalrate zurueckgerechnet.
    std::size_t U = 1;
    if (cfg.upsample > 1) {
        U = static_cast<std::size_t>(cfg.upsample);
    } else if (cfg.upsample == 0 && sliceY.size() < 1024) {
        const double need = 1024.0 / static_cast<double>(sliceY.size());
        const double u = std::ceil(need);
        U = u < 1.0 ? 1 : (u > 8.0 ? 8 : static_cast<std::size_t>(u));
    }
    ClassifierConfig cfgLoc = cfg;
    std::vector<cd> up;
    if (U > 1) {
        cfgLoc = scaleForUpsample(cfg, U);
        up = Channelizer::upsample(sliceY, U);
    }
    const ClassifierConfig& cfgA = cfgLoc;
    const std::vector<cd>& yAll = U > 1 ? up : sliceY;
    const double bwFeat = bwLocal / static_cast<double>(U);
    const std::size_t bandBinsFeat = bandBins * U;
    const double tScale = static_cast<double>(timeMul) / static_cast<double>(U);
    for (const auto& crop : timeCrops(yAll, cfgA)) {
        const std::size_t c0 = crop.first;
        const std::size_t c1 = crop.second;
        const std::size_t len = c1 - c0;
        if (len < cfgA.minPulseLen) continue;
        std::vector<cd> ys(yAll.begin() + static_cast<std::ptrdiff_t>(c0),
                           yAll.begin() + static_cast<std::ptrdiff_t>(c1));
        // Haertung: nicht-endliche Samples als Null behandeln.
        // NaN/Inf duerfen weder Statistiken vergiften noch in
        // Indexumrechnungen einfliessen; ein Dropout verhaelt
        // sich damit wie Stille. (Konsistent mit dem Oracle.)
        double amax = 0.0;
        for (cd& v : ys) {
            if (!std::isfinite(v.real()) || !std::isfinite(v.imag())) {
                v = cd(0.0, 0.0);
            } else {
                const double a = std::abs(v);
                if (a > amax) amax = a;
            }
        }
        // Haertung: Extremamplituden normalisieren (Klassifikation ist
        // skaleninvariant; sonst wuerden Betragsquadrate/-potenzen in den
        // Statistiken ueberlaufen).
        if (amax > 1e100)
            for (cd& v : ys) v /= amax;
        Features f =
            extractFeatures(ys, 0.0, bwFeat, bandBinsFeat, snrDb, flatDb, cfgA);
        CoarseClass coarse = CoarseClass::Unknown;
        if (!stage1(f, cfgA, &coarse)) continue;
        // Protokoll der Empfaenger-Korrekturen (siehe PulseResult): jede
        // Stufe setzt ihr Flag nur, wenn sie das Signal tatsaechlich
        // ersetzt hat. `imgRej` gilt pro Aufruf von stage2 und wird bei jeder
        // Neuberechnung zurueckgesetzt, damit kein Flag "kleben" bleibt.
        bool imgRej = false;
        std::pair<ModulationType, double> res =
            stage2(f, cfgA, coarse, ys, &imgRej);
        const double confRaw = res.second;
        bool corrDrift = false;
        bool corrEcho = false;
        bool corrImage = imgRej;
        bool corrFading = false;
        // Rueckfall Autofokus (siehe ClassifierConfig::driftEqualize):
        // Ein Traeger mit linearer Frequenzrampe (Oszillatoreinschwingen,
        // Doppler-Rate) bricht die PSK-Entscheidung, weil der Empfaenger
        // einen konstanten Traeger annimmt. Der kohaerente Suchlauf findet
        // die Chirprate ueber die zyklische Kohaerenz und entfernt sie; die
        // Merkmale werden danach neu berechnet. Nur wenn das Ergebnis
        // unbefriedigend ist und der Suchlauf die Kohaerenz messbar
        // verbessert, wird das Ergebnis ersetzt.
        if (cfgA.driftEqualize && len >= 64 &&
            (res.first == ModulationType::Unknown ||
             res.second < cfgA.autofocusMinConf)) {
            const double n2 = static_cast<double>(len) * static_cast<double>(len);
            double range = cfgA.driftMaxSweep / static_cast<double>(len);
            const double cap = 40.0 / n2;
            if (range > cap) range = cap;
            if (range > 0.0) {
                // Die zyklische Kohaerenz ist gegen eine *konstante*
                // Phasendrehung invariant, nicht gegen einen Resttraeger:
                // bei m = 4 loescht ein Resttraeger von 1e-4 ueber 3700
                // Samples bereits 1.5 Umlaeufe des Terms y^4 aus. Deshalb
                // wird fuer den Suchlauf derselbe Resttraeger entfernt, den
                // die Merkmalsextraktion ohnehin bestimmt (f.residF), und
                // die gefundene Chirprate anschliessend auf das
                // unveraenderte Signal angewendet.
                std::vector<cd> yc(ys.size());
                {
                    const double ang =
                        -2.0 * kPi * static_cast<double>(f.residF);
                    const cd q0(std::cos(ang), std::sin(ang));
                    cd rot(1.0, 0.0);
                    for (std::size_t k = 0; k < ys.size(); ++k) {
                        if (k) rot = rot * q0;
                        yc[k] = ys[k] * rot;
                    }
                }
                double q = 0.0;
                int evals = 0;
                const double a =
                    detail::autofocusChirpRate(yc, f.chirpSlope, range, &q,
                                               &evals);
                const double sweep = std::abs(a) * static_cast<double>(len);
                if (a != 0.0 && sweep >= cfgA.driftMinSweep &&
                    sweep <= cfgA.driftMaxBwFrac * bwFeat &&
                    q >= cfgA.autofocusGain) {
                    std::vector<cd> fixed(ys.size());
                    for (std::size_t k = 0; k < ys.size(); ++k) {
                        const double t = static_cast<double>(k);
                        fixed[k] = ys[k] * cd(std::cos(-kPi * a * t * t),
                                              std::sin(-kPi * a * t * t));
                    }
                    Features f2 = extractFeatures(fixed, 0.0, bwFeat,
                                                  bandBinsFeat, snrDb, flatDb,
                                                  cfgA);
                    CoarseClass coarse2 = CoarseClass::Unknown;
                    if (stage1(f2, cfgA, &coarse2)) {
                        bool imgRej2 = false;
                        const auto res2 =
                            stage2(f2, cfgA, coarse2, fixed, &imgRej2);
                        const bool better =
                            res2.first != ModulationType::Unknown &&
                            (res.first == ModulationType::Unknown ||
                             res2.second > res.second);
                        if (better) {
                            ys.swap(fixed);
                            f = f2;
                            res = res2;
                            coarse = coarse2;
                            corrDrift = true;
                            corrImage = imgRej2;
                        }
                    }
                }
            }
        }
        // Rueckfall Mehrweg-Entzerrung (siehe estimateEchoCandidates/
        // equalizeEcho): Ein Echo zerstoert die Konstellation und wird oft
        // *mit hoher Konfidenz* falsch entschieden, deshalb haengt der
        // Rueckfall nicht an der Konfidenz, sondern am Nachweis eines Echos in
        // der Autokorrelation. Wie beim Autofokus wird das Ergebnis nur
        // ersetzt, wenn die Entzerrung ein besseres liefert.
        //
        // Modellwahl statt Einzelmaximum: Es werden bis zu
        // cfg.echoCandidates Kandidaten-Lags der Reihe nach durchprobiert
        // (nach rho absteigend, deterministisch) und der *erste* genommen,
        // der das Ergebnis verbessert. Der Grund steht bei
        // estimateEchoCandidates: der Pulsform-Peak ist typisch groesser als
        // der Echo-Peak, ein Einzelmaximum-Verfahren waehlt deshalb immer
        // die Pulsform. Da die Kandidatenliste klein ist (Standard 3), bleibt
        // der Aufwand auf wenige zusaetzliche Merkmalsextraktionen begrenzt -
        // und nur bei Pulsen, bei denen ueberhaupt ein Echo-Peak existiert.
        if (cfgA.echoEqualize &&
            len >= 4 * static_cast<std::size_t>(cfgA.echoMaxDelay)) {
            const std::vector<EchoEstimate> cands =
                estimateEchoCandidates(ys, cfgA, bwFeat);
            for (const EchoEstimate& ec : cands) {
                if (!ec.valid) continue;
                std::vector<cd> eq = equalizeEcho(ys, ec, cfgA.echoTaps);
                const Features f2 =
                    extractFeatures(eq, 0.0, bwFeat, bandBinsFeat, snrDb,
                                    flatDb, cfgA);
                CoarseClass coarse2 = CoarseClass::Unknown;
                if (stage1(f2, cfgA, &coarse2)) {
                    bool imgRej2 = false;
                    const auto res2 =
                        stage2(f2, cfgA, coarse2, eq, &imgRej2);
                    const bool better =
                        res2.first != ModulationType::Unknown &&
                        (res.first == ModulationType::Unknown ||
                         res2.second > res.second);
                    if (better) {
                        ys.swap(eq);
                        f = f2;
                        res = res2;
                        coarse = coarse2;
                        corrEcho = true;
                        corrImage = imgRej2;
                        break;
                    }
                }
            }
        }
        // Optionaler langsamer AGC-Rueckfall. Lokale Leistung ueber
        // mehrere Symbole mitteln, tiefe Nullstellen nicht beliebig
        // verstaerken. Nur bestaetigte zyklische PSK-Evidenz und ein
        // messbarer Rueckgang der Huellkurven-CV rechtfertigen den Eingriff.
        if (cfgA.adaptiveFading && len >= 1024 &&
            (res.first == ModulationType::Unknown ||
             res.first == ModulationType::OFDM ||
             res.first == ModulationType::QAM16 ||
             res.first == ModulationType::QAM64 ||
             res.first == ModulationType::QAM256)) {
            const auto cp = detail::cpAutocorrPeak(ys, cfgA);
            if (!detail::cpHalfConsistency(ys, cfgA, cp.rho, cp.tau)) {
                std::vector<double> prefix(len + 1, 0.0);
                for (std::size_t k = 0; k < len; ++k)
                    prefix[k + 1] = prefix[k] + std::norm(ys[k]);
                const double mean = prefix.back() / static_cast<double>(len);
                const std::size_t half = std::max<std::size_t>(32, len / 48);
                std::vector<cd> equalized(len);
                for (std::size_t k = 0; k < len; ++k) {
                    const auto lo = k > half ? k - half : 0;
                    const auto hi = k + std::min(half + 1, len - k);
                    const double local = (prefix[hi] - prefix[lo]) /
                                         static_cast<double>(hi - lo);
                    equalized[k] = ys[k] / std::sqrt(std::max(
                        1e-30, std::max(mean * 0.2, local)));
                }
                const double oldQ2 = detail::cyclicCoherence(ys, 2, 1);
                const double oldQ4 = detail::cyclicCoherence(ys, 4, 1);
                const double newQ2 = detail::cyclicCoherence(equalized, 2, 1);
                const double newQ4 = detail::cyclicCoherence(equalized, 4, 1);
                const bool bpskEvidence = newQ2 >= cfgA.tCyc2 &&
                    oldQ2 >= cfgA.tCyc2;
                const bool qpskEvidence = newQ4 >= cfgA.tCyc4 &&
                    oldQ4 >= cfgA.tCyc4 && newQ2 < cfgA.tCyc2Low;
                if (bpskEvidence || qpskEvidence) {
                    Features fixed = extractFeatures(equalized, 0.0, bwFeat,
                        bandBinsFeat, snrDb, flatDb, cfgA);
                    bool rejected = false;
                    const auto estimate = classifyPhase(fixed, cfgA, equalized, &rejected);
                    const bool classVerified =
                        (bpskEvidence && (estimate.first == ModulationType::BPSK ||
                                         estimate.first == ModulationType::BarkerCode)) ||
                        (qpskEvidence && estimate.first == ModulationType::QPSK);
                    if (classVerified && fixed.cvCore + 0.1 < f.cvCore) {
                        // Der AGC ist nur ein Entscheidungspfad. Timing
                        // weiter am urspruenglichen Signal bestimmen.
                        f = std::move(fixed);
                        res = estimate;
                        coarse = CoarseClass::PhaseModulated;
                        corrFading = true;
                        corrImage = rejected;
                    }
                }
            }
        }
        // Feine Zeitlage (samplegenau): Huellkurven-Schwelle im
        // Crop, relativ zum Crop-Maximum. Die Raender des Crops
        // (Sicherheitsrand, Blockraster) fallen darunter weg.
        std::size_t i0 = 0;
        std::size_t i1 = ys.size();
        {
            double emax = 0.0;
            for (const cd& v : ys) emax = std::max(emax, std::abs(v));
            if (emax > 0.0 && ys.size() > 2) {
                const double thr = 0.25 * emax;
                std::size_t a0 = 0;
                while (a0 < ys.size() && std::abs(ys[a0]) <= thr) ++a0;
                std::size_t a1 = ys.size();
                while (a1 > a0 && std::abs(ys[a1 - 1]) <= thr) --a1;
                if (a1 > a0) {
                    i0 = a0;
                    i1 = a1;
                }
            }
        }
        // Sub-Bin-Mittenfrequenz: leistungsgewichteter Schwerpunkt des
        // In-Band-PSD (zyklische Bins ab band.lo), globale Koordinaten.
        double fcRef = wrap01(fcGlobal);
        {
            const long nftL = static_cast<long>(detNft);
            if (nftL > 0 && !psdDb.empty() && band.width() > 0) {
                double num = 0.0;
                double den = 0.0;
                for (long k = band.lo; k < band.hi; ++k) {
                    const long kk = ((k % nftL) + nftL) % nftL;
                    const double p = std::pow(
                        10.0, psdDb[static_cast<std::size_t>(kk)] / 10.0);
                    num += static_cast<double>(k - band.lo) * p;
                    den += p;
                }
                if (den > 0.0) {
                    fcRef = wrap01((static_cast<double>(band.lo) + num / den) /
                                   static_cast<double>(detNft));
                }
            }
        }
        PulseResult r;
        // segA ist bereits ein absoluter Index auf der Originalrate.
        // Nur lokale Indizes werden skaliert: ein Dezimierungsraster
        // beginnt bei segA und nicht beim vorherigen Vielfachen von D.
        const double base = static_cast<double>(segA);
        r.startSample = static_cast<std::size_t>(
            std::lround(base + static_cast<double>(c0) * tScale));
        r.numSamples = static_cast<std::size_t>(std::lround(len * tScale));
        r.startSampleFine = static_cast<std::size_t>(
            std::lround(base + static_cast<double>(c0 + i0) * tScale));
        r.numSamplesFine =
            static_cast<std::size_t>(std::lround((i1 - i0) * tScale));
        // Physikalische Grenze: eine belegte Bandbreite kann die
        // Abtastrate nicht ueberschreiten. Bei niedrigem SNR (<~2 dB)
        // verschmilzt die Low-SNR-Bruecke des Banddetektors alle Laeufe zu
        // einem Band ueber das ganze Spektrum; ohne Klemmung entstuende eine
        // unmoegliche Bandbreite > 1 (z. B. 1.17) und daran anknuepfend
        // falsche Masken in extractPulse.
        const double bwOut = std::min(
            1.0, bwLocal / static_cast<double>(timeMul));
        r.centerFreqRefined = fcRef;
        r.centerFreqNorm =
            static_cast<float>(roundTo(wrap01(fcGlobal), 5));
        r.bandwidthNorm = static_cast<float>(roundTo(bwOut, 5));
        r.snrDb = static_cast<float>(roundTo(f.snrDb, 1));
        r.coarse = coarse;
        r.modulation = res.first;
        r.confidence = static_cast<float>(roundTo(res.second, 2));
        // Der Roh-Score ist der Score des *ersten* Durchlaufs, also vor den
        // Empfaenger-Korrekturen. Er wird nur dann von `confidence`
        // abweichen, wenn Drift- oder Echo-Rueckfall das Ergebnis ersetzt
        // hat - und ist damit die ehrliche Bewertung des unveraenderten
        // Signals.
        r.confidenceRaw = static_cast<float>(roundTo(confRaw, 2));
        r.correctionDrift = corrDrift;
        r.correctionEcho = corrEcho;
        r.correctionImageReject = corrImage;
        r.correctionFading = corrFading;
        r.ambiguous = (r.confidence < static_cast<float>(cfgA.ambiguousMinConf)) ||
                      corrDrift || corrEcho || corrImage || corrFading;
        r.envelopeCv = static_cast<float>(roundTo(f.cv, 3));
        r.paprWindowedDb = static_cast<float>(roundTo(f.paprWDb, 1));
        r.envelopeCvCore = static_cast<float>(roundTo(f.cvCore, 3));
        r.paprCoreDb = static_cast<float>(roundTo(f.paprDbCore, 1));
        r.paprWindowedCoreDb = static_cast<float>(roundTo(f.paprWDbCore, 1));
        r.chirpR2 = static_cast<float>(roundTo(f.chirpR2, 2));
        r.chirpInliers = static_cast<float>(roundTo(f.chirpInlierFrac, 2));
        r.chirpSweep = static_cast<float>(f.chirpSweep);
        r.dwellFraction = static_cast<float>(roundTo(f.dwell, 2));
        r.freqModes = f.nfreqModes;
        r.spectralFlatnessDb = static_cast<float>(roundTo(f.flatDb, 2));
        r.bandBins = bandBins / timeMul;
        results.push_back(r);
    }
}

std::vector<PulseResult> ModulationClassifier::classifyLegacy(
    const ClassifierConfig& cfg, const std::complex<double>* iq,
    std::size_t n) const {
    std::vector<PulseResult> results;
    // Haertung: leere Eingabe und Nullzeiger sind definiert leer.
    if (iq == nullptr || n == 0) return results;
    const PulseSegmenter seg(cfg);
    const BandExtractor bxs(cfg);
    const double nf = PulseSegmenter::noiseFloor(iq, n, cfg);
    for (const auto& ab : seg.detect(iq, n)) {
        const std::size_t a = ab.first;
        const std::size_t b = ab.second;
        // Wie im kanalisierten Pfad: Impuls-Begrenzer auf einer Kopie des
        // Segments, danach Banddetektion und Extraktion darauf.
        std::vector<std::complex<double>> segBuf(iq + a, iq + b);
        if (cfg.despike) {
            // Dieselbe Dropout-Semantik wie im kanalisierten Pfad.
            sanitizeSlice(segBuf);
            detail::despike(segBuf, cfg.despikeWin, cfg.despikeRatio,
                            cfg.despikeMaxRun,
                            nf > 0.0 ? std::sqrt(nf) : 0.0,
                            cfg.despikeFloorDb);
        }
        BandExtractor::BandDetection det =
            bxs.bands(segBuf.data(), 0, segBuf.size(), nf);
        std::vector<Band> bands = det.bands;
        if (bands.empty()) {
            bands.push_back(Band{0, static_cast<long>(det.nft)});
        }
        for (const Band& band : bands) {
            const BandExtractor::Slice slice =
                bxs.extract(segBuf.data(), 0, segBuf.size(), band, det.nft);
            double snrDb = 0.0;
            double flatDb = 0.0;
            estimateSnrFlat(det.psdDb, band, cfg, bands, &snrDb, &flatDb);
            processSlice(cfg, slice.y, a, slice.fc, slice.bw,
                         static_cast<std::size_t>(band.width()), snrDb, flatDb,
                         det.psdDb, band, det.nft, 1, results);
        }
    }
    // Nachbearbeitung und Ausgabereihenfolge: bewusst dieselbe Funktion wie im
    // kanalisierten Pfad. Ohne die gemeinsame Stelle lieferten die beiden
    // Pfade bei mehreren Baendern im selben Segment dieselben Pulse in
    // unterschiedlicher Reihenfolge - der dokumentierte Vertrag
    // ("deterministische Reihenfolge") gilt fuer beide Pfade.
    finalizeResults(results, cfg);
    return results;
}

std::vector<PulseResult> ModulationClassifier::classifyF(
    const std::complex<float>* iq, std::size_t n) const {
    // Haertung: Nullzeiger und Laenge 0 sind definiert leer (wie classify).
    if (iq == nullptr || n == 0) return {};
    std::vector<std::complex<double>> buf(n);
    for (std::size_t i = 0; i < n; ++i) {
        buf[i] = std::complex<double>(static_cast<double>(iq[i].real()),
                                      static_cast<double>(iq[i].imag()));
    }
    return classify(buf.data(), buf.size());
}

std::vector<std::complex<double>> ModulationClassifier::extractPulse(
    const std::complex<double>* iq, std::size_t n,
    const PulseResult& pulse) const {
    std::vector<std::complex<double>> out;
    // Haertung: Nullzeiger/leere Eingabe sind definiert leer.
    if (iq == nullptr || n == 0) return out;
    std::size_t s = pulse.startSampleFine;
    std::size_t len = pulse.numSamplesFine;
    if (len == 0 || s >= n) {
        // Fallback auf das grobe Fenster, falls das feine fehlt.
        s = pulse.startSample;
        len = pulse.numSamples;
    }
    if (len == 0 || s >= n) return out;
    len = std::min(len, n - s);
    std::size_t nft = detail::pow2ceil(len);
    if (nft < 16) nft = 16;
    double fc = std::fmod(pulse.centerFreqRefined, 1.0);
    if (fc < 0.0) fc += 1.0;
    double bw = static_cast<double>(pulse.bandwidthNorm);
    if (!(bw > 0.0)) bw = 1.0 / static_cast<double>(nft);
    // Bandmaske um die feine Mittenfrequenz (zyklische Bin-Koordinaten,
    // BandExtractor::extract fuegt den Waechter selbst hinzu).
    const long lo = std::lround((fc - 0.5 * bw) * static_cast<double>(nft));
    long hi = std::lround((fc + 0.5 * bw) * static_cast<double>(nft));
    if (hi - lo < 1) hi = lo + 1;
    const BandExtractor bxs(cfg_);
    BandExtractor::Slice slice =
        bxs.extract(iq, s, s + len, Band{lo, hi}, nft);
    // Die FFT-Maske braucht ganzzahlige Bin-Grenzen, die Frequenzreferenz
    // der Analyse-API dagegen die exakte Sub-Bin-Mitte. Entferne den
    // Rundungsrest der von extract() tatsaechlich verwendeten Mischfrequenz.
    const double residual = std::remainder(slice.fc - fc, 1.0);
    if (residual != 0.0) {
        const double phaseStep = 2.0 * kPi * residual;
        for (std::size_t i = 0; i < slice.y.size(); ++i) {
            const double phase = phaseStep * static_cast<double>(i);
            slice.y[i] *= cd(std::cos(phase), std::sin(phase));
        }
    }
    return std::move(slice.y);
}

std::vector<std::complex<float>> ModulationClassifier::extractPulseF(
    const std::complex<float>* iq, std::size_t n,
    const PulseResult& pulse) const {
    std::vector<std::complex<float>> out;
    if (iq == nullptr || n == 0) return out;
    std::vector<std::complex<double>> buf(n);
    for (std::size_t i = 0; i < n; ++i) {
        buf[i] = std::complex<double>(static_cast<double>(iq[i].real()),
                                      static_cast<double>(iq[i].imag()));
    }
    const std::vector<std::complex<double>> s =
        extractPulse(buf.data(), buf.size(), pulse);
    out.reserve(s.size());
    for (const auto& v : s) {
        out.push_back(std::complex<float>(static_cast<float>(v.real()),
                                          static_cast<float>(v.imag())));
    }
    return out;
}

// ---------------------------------------------------------------------------
// PSK-Synchronisation (batchweise, ohne Einschwingvorgang)
// ---------------------------------------------------------------------------
PskSync ModulationClassifier::synchronizePsk(const std::complex<double>* iq,
                                             std::size_t n,
                                             const PulseResult& pulse) const {
    PskSync r;
    if (iq == nullptr || n == 0) return r;
    if (pulse.modulation != ModulationType::BPSK &&
        pulse.modulation != ModulationType::QPSK)
        return r;
    std::vector<cd> y = extractPulse(iq, n, pulse);
    sanitizeSlice(y);
    if (y.size() < cfg_.minAnalyzeLen) return r;
    {   // Haertung: Extremamplituden normalisieren (skaleninvariant).
        double amax = 0.0;
        for (const cd& v : y) amax = std::max(amax, std::abs(v));
        if (amax > 1e100)
            for (cd& v : y) v /= amax;
    }
    const Features f =
        extractFeatures(y, pulse.centerFreqRefined, pulse.bandwidthNorm,
                        pulse.bandBins, pulse.snrDb, pulse.spectralFlatnessDb,
                        cfg_);
    const std::vector<std::size_t> idx = estimateSymbolsRobust(f, cfg_);
    if (idx.size() < cfg_.timingMinSyms) return r;
    std::vector<cd> s0 = mfSymbols(y, idx, cfg_);
    if (s0.size() < cfg_.timingMinSyms) {
        s0.clear();
        for (std::size_t i : idx)
            s0.push_back(cd(f.env[i] * std::cos(f.ph[i]),
                            f.env[i] * std::sin(f.ph[i])));
    }
    // Resttraeger pro Symbol aus dem z^M-Spektrum (batchweise).
    const auto fp = carrierFromSymbols(s0);
    const double fresSym = fp.first;
    // Symboltakt + Auge: batchweise ueber die zyklische Leistungslinie.
    std::vector<double> env2(f.n);
    for (std::size_t i = 0; i < f.n; ++i) env2[i] = f.env[i] * f.env[i];
    const auto rp = rsFromCyclic(env2, f.n, f.bw, 0, cfg_.rsBwDivLo, cfg_.rsBwDivHi, cfg_.tRsProm);
    if (rp.first <= 0.0) return r;
    const double sps = 1.0 / rp.first;
    const double off = eyeOffset(f.env, f.n, sps);
    // Symbole derotieren und normieren.
    double sp = 0.0;
    for (const cd& v : s0) sp += std::norm(v);
    sp /= static_cast<double>(s0.size());
    const double sc = 1.0 / std::sqrt(std::max(sp, 1e-30));
    const std::size_t len = s0.size();
    std::vector<cd> s(len);
    for (std::size_t k = 0; k < len; ++k) {
        const double ph = -2.0 * kPi * fresSym * static_cast<double>(k);
        s[k] = s0[k] * sc * cd(std::cos(ph), std::sin(ph));
    }
    // M-PSK-Restambiguität 2pi/M aufloesen: Kandidat mit minimaler Distanz
    // der Konstellation zum festen Gitter {2*pi*j/M}.
    const int M = (pulse.modulation == ModulationType::BPSK) ? 2 : 4;
    cd acc(0.0, 0.0);
    for (const cd& v : s) {
        cd p = v;
        for (int i = 1; i < M; ++i) p *= v;
        acc += p;
    }
    const double psi = std::atan2(acc.imag(), acc.real());
    double bestScore = -1e300;
    double phiC = 0.0;
    for (int q = 0; q < M; ++q) {
        const double phc = (psi + 2.0 * kPi * q / M) / M;
        double score = 0.0;
        for (const cd& v : s) {
            double a = std::atan2(v.imag(), v.real()) - phc;
            a = std::fmod(a, 2.0 * kPi);
            if (a < 0.0) a += 2.0 * kPi;
            if (a >= kPi) a -= 2.0 * kPi;
            double d = 1e300;
            for (int j = 0; j < M; ++j)
                d = std::min(d, std::abs(a - 2.0 * kPi * j / M));
            if (d > kPi) d = 2.0 * kPi - d;
            score -= d;
        }
        if (score > bestScore) {
            bestScore = score;
            phiC = phc;
        }
    }
    for (cd& v : s) v *= cd(std::cos(-phiC), std::sin(-phiC));
    // Traeger pro Sample und absolute Traegerfrequenz; Phase am Pulsanfang:
    // y[0] (Slice-Index 0 == startSampleFine) traegt phiC + 2*pi*fRes*off.
    const double fRes = fresSym / sps;
    r.valid = true;
    r.sps = sps;
    r.timingOffset = off;
    r.carrierFreqNorm = wrap01(pulse.centerFreqRefined + fRes);
    double phiStart = phiC - 2.0 * kPi * fRes * off;
    phiStart = std::fmod(phiStart, 2.0 * kPi);
    if (phiStart > kPi) phiStart -= 2.0 * kPi;
    if (phiStart < -kPi) phiStart += 2.0 * kPi;
    r.carrierPhaseAtStart = phiStart;
    r.snrDb = pulse.snrDb;
    r.symbols = std::move(s);
    return r;
}

PskSync ModulationClassifier::synchronizePskF(const std::complex<float>* iq,
                                              std::size_t n,
                                              const PulseResult& pulse) const {
    if (iq == nullptr || n == 0) return PskSync{};
    std::vector<std::complex<double>> buf(n);
    for (std::size_t i = 0; i < n; ++i)
        buf[i] = std::complex<double>(static_cast<double>(iq[i].real()),
                                      static_cast<double>(iq[i].imag()));
    return synchronizePsk(buf.data(), buf.size(), pulse);
}

// ---------------------------------------------------------------------------
// Chirp-Parameter
// ---------------------------------------------------------------------------
ChirpParams ModulationClassifier::analyzeChirp(
    const std::complex<double>* iq, std::size_t n,
    const PulseResult& pulse) const {
    ChirpParams r;
    if (iq == nullptr || n == 0) return r;
    if (pulse.modulation != ModulationType::Chirp) return r;
    std::vector<cd> y = extractPulse(iq, n, pulse);
    sanitizeSlice(y);
    if (y.size() < cfg_.minAnalyzeLen) return r;
    {   // Haertung: Extremamplituden normalisieren (skaleninvariant).
        double amax = 0.0;
        for (const cd& v : y) amax = std::max(amax, std::abs(v));
        if (amax > 1e100)
            for (cd& v : y) v /= amax;
    }
    const Features f =
        extractFeatures(y, pulse.centerFreqRefined, pulse.bandwidthNorm,
                        pulse.bandBins, pulse.snrDb, pulse.spectralFlatnessDb,
                        cfg_);
    // Gewichtete Regression auf f_inst (Resttraeger eingerechnet, da der
    // Achsenabschnitt die absolute Frequenz am Pulsanfang liefern soll),
    // mittlere 80 % des Pulses - analog zum Chirp-Fit in extractFeatures.
    const std::size_t n1 = f.n >= 1 ? f.n - 1 : 0;
    const std::size_t iLo = n1 / 10;
    const std::size_t iHi = n1 - n1 / 10;
    const std::size_t iHiEff = std::min(iHi, n1);
    double sw = 0.0, xm = 0.0, ym = 0.0;
    for (std::size_t i = iLo; i < iHiEff; ++i) {
        const double w = f.env[i] * f.env[i];
        sw += w;
        xm += w * static_cast<double>(i);
        ym += w * (f.finst[i] + f.residF);
    }
    xm /= sw > 1e-30 ? sw : 1e-30;
    ym /= sw > 1e-30 ? sw : 1e-30;
    double num = 0.0, den = 0.0;
    for (std::size_t i = iLo; i < iHiEff; ++i) {
        const double w = f.env[i] * f.env[i];
        const double dx = static_cast<double>(i) - xm;
        num += w * dx * (f.finst[i] + f.residF - ym);
        den += w * dx * dx;
    }
    const double slope = num / (den > 1e-30 ? den : 1e-30);
    const double intercept = ym - slope * xm;  // f_inst am Slice-Anfang
    const double fStartRel = intercept;
    const double fEndRel = intercept + slope * static_cast<double>(n1 - 1);
    r.valid = f.chirpR2 > cfg_.tChirpR2;
    r.startSample = pulse.startSampleFine;
    r.numSamples = pulse.numSamplesFine;
    r.fStartNorm = wrap01(pulse.centerFreqRefined + fStartRel);
    r.fEndNorm = wrap01(pulse.centerFreqRefined + fEndRel);
    r.centerFreqNorm = pulse.centerFreqRefined;
    // Hub kann die Abtastrate nicht ueberschreiten (zyklisches Spektrum).
    r.bandwidthNorm = std::min(1.0, std::abs(fEndRel - fStartRel));
    r.slopeNorm = slope;
    r.snrDb = pulse.snrDb;
    r.r2 = f.chirpR2;
    r.up = slope > 0.0;
    return r;
}

ChirpParams ModulationClassifier::analyzeChirpF(
    const std::complex<float>* iq, std::size_t n,
    const PulseResult& pulse) const {
    if (iq == nullptr || n == 0) return ChirpParams{};
    std::vector<std::complex<double>> buf(n);
    for (std::size_t i = 0; i < n; ++i)
        buf[i] = std::complex<double>(static_cast<double>(iq[i].real()),
                                      static_cast<double>(iq[i].imag()));
    return analyzeChirp(buf.data(), buf.size(), pulse);
}

FrankParams ModulationClassifier::analyzeFrank(
    const std::complex<double>* iq, std::size_t n,
    const PulseResult& pulse) const {
    FrankParams r;
    if (iq == nullptr || n == 0) return r;
    if (pulse.modulation != ModulationType::FrankCode) return r;
    std::vector<cd> y = extractPulse(iq, n, pulse);
    sanitizeSlice(y);
    if (y.size() < cfg_.minAnalyzeLen) return r;
    {   // Haertung: Extremamplituden normalisieren (skaleninvariant).
        double amax = 0.0;
        for (const cd& v : y) amax = std::max(amax, std::abs(v));
        if (amax > 1e100)
            for (cd& v : y) v /= amax;
    }
    // gleiches Slice-Upsampling wie in processSlice (kurze Pulse)
    std::size_t U = 1;
    if (cfg_.upsample > 1) {
        U = static_cast<std::size_t>(cfg_.upsample);
    } else if (cfg_.upsample == 0 && y.size() < 1024) {
        const double need = 1024.0 / static_cast<double>(y.size());
        const double u = std::ceil(need);
        U = u < 1.0 ? 1 : (u > 8.0 ? 8 : static_cast<std::size_t>(u));
    }
    ClassifierConfig cfgA = cfg_;
    if (U > 1) {
        cfgA = scaleForUpsample(cfg_, U);
        y = Channelizer::upsample(y, U);
    }
    const double bwFeat =
        static_cast<double>(pulse.bandwidthNorm) / static_cast<double>(U);
    const Features f =
        extractFeatures(y, pulse.centerFreqRefined, bwFeat,
                        pulse.bandBins * U, pulse.snrDb, pulse.spectralFlatnessDb,
                        cfgA);
    double r2 = 0.0;
    const int M = detectFrankOrder(f, cfgA, &r2);
    if (M < cfg_.tFrankMinModes) return r;
    r.valid = true;
    r.order = M;
    r.codeLength = static_cast<std::size_t>(M) * M;
    r.startSample = pulse.startSampleFine;
    r.numSamples = pulse.numSamplesFine;
    r.centerFreqNorm = pulse.centerFreqRefined;
    r.bandwidthNorm = pulse.bandwidthNorm;
    r.snrDb = pulse.snrDb;
    r.r2 = r2;
    // Chip-Rate aus der Pulslaenge: N = M^2 Chips im Slice (Originalrate).
    const double chipLen = static_cast<double>(y.size()) /
                           static_cast<double>(r.codeLength) /
                           static_cast<double>(U);
    r.chipRateNorm = chipLen > 1e-9 ? 1.0 / chipLen : 0.0;
    // Code-Phasen an den Chip-Mitten abtasten (auf den Resttraeger
    // f.residF derotiert, zyklisch [0, 2pi)).
    r.codePhases.resize(r.codeLength);
    const double phStep = 2.0 * kPi * f.residF;
    const double chipLenUp = chipLen * static_cast<double>(U);
    for (std::size_t k = 0; k < r.codeLength; ++k) {
        const double c = (static_cast<double>(k) + 0.5) * chipLenUp;
        const std::size_t ci = static_cast<std::size_t>(c);
        if (ci >= y.size()) {
            r.codePhases[k] = 0.0;
            continue;
        }
        const double ph = std::atan2(y[ci].imag(), y[ci].real()) -
                          phStep * static_cast<double>(ci);
        double w = std::fmod(ph, 2.0 * kPi);
        if (w < 0.0) w += 2.0 * kPi;
        r.codePhases[k] = w;
    }
    return r;
}

FrankParams ModulationClassifier::analyzeFrankF(
    const std::complex<float>* iq, std::size_t n,
    const PulseResult& pulse) const {
    if (iq == nullptr || n == 0) return FrankParams{};
    std::vector<std::complex<double>> buf(n);
    for (std::size_t i = 0; i < n; ++i)
        buf[i] = std::complex<double>(static_cast<double>(iq[i].real()),
                                      static_cast<double>(iq[i].imag()));
    return analyzeFrank(buf.data(), buf.size(), pulse);
}


// ---------------------------------------------------------------------------
// P-Codes (P1..P4, polyphase Radar-Codes anknuepfend an Frank)
// ---------------------------------------------------------------------------
// P1/P2 haben M x M Chips mit den Phasen-Gesetzen in polyLawPhase (ihre
// f_inst-Treppe ist symmetrisch und faellt im entfalteten Frame); P3/P4
// sind lineare Chirps der Laenge M (werden als Chirp klassifiziert).
PcodeParams ModulationClassifier::analyzePcode(
    const std::complex<double>* iq, std::size_t n,
    const PulseResult& pulse) const {
    PcodeParams r;
    if (iq == nullptr || n == 0) return r;
    if (pulse.modulation != ModulationType::PCode) return r;
    std::vector<cd> y = extractPulse(iq, n, pulse);
    sanitizeSlice(y);
    if (y.size() < cfg_.minAnalyzeLen) return r;
    {
        double amax = 0.0;
        for (const cd& v : y) amax = std::max(amax, std::abs(v));
        if (amax > 1e100)
            for (cd& v : y) v /= amax;
    }
    // gleiches Slice-Upsampling wie in processSlice
    std::size_t U = 1;
    if (cfg_.upsample > 1) {
        U = static_cast<std::size_t>(cfg_.upsample);
    } else if (cfg_.upsample == 0 && y.size() < 1024) {
        const double need = 1024.0 / static_cast<double>(y.size());
        const double u = std::ceil(need);
        U = u < 1.0 ? 1 : (u > 8.0 ? 8 : static_cast<std::size_t>(u));
    }
    ClassifierConfig cfgA = cfg_;
    if (U > 1) {
        cfgA = scaleForUpsample(cfg_, U);
        y = Channelizer::upsample(y, U);
    }
    const double bwFeat =
        static_cast<double>(pulse.bandwidthNorm) / static_cast<double>(U);
    const Features f =
        extractFeatures(y, pulse.centerFreqRefined, bwFeat,
                        pulse.bandBins * U, pulse.snrDb, pulse.spectralFlatnessDb,
                        cfgA);
    double r2 = 0.0;
    double platLen = 0.0;
    const int M0 = detectFrankOrder(f, cfgA, &r2, &platLen);
    int Mb = M0 > 0 ? M0 : 8;
    double sc = 0.0, fsc = 0.0;
    const int law = polyLawMf(y, Mb, platLen, &Mb, &sc, &fsc);
    if (law == 0 || Mb < cfg_.tFrankMinModes) return r;  // ist Frank, nicht P
    int MbL = Mb;
    double lerr = 0.0;
    polyLawMatch(y, f, Mb, platLen, &MbL, &lerr);
    r.valid = true;
    r.subtype = law;  // 1 = P1, 2 = P2
    r.order = Mb;
    r.codeLength = static_cast<std::size_t>(Mb) * Mb;
    r.startSample = pulse.startSampleFine;
    r.numSamples = pulse.numSamplesFine;
    r.centerFreqNorm = pulse.centerFreqRefined;
    r.bandwidthNorm = pulse.bandwidthNorm;
    r.snrDb = pulse.snrDb;
    r.r2 = r2;
    r.lawErr = lerr;
    const double chipLen = static_cast<double>(y.size()) /
                           static_cast<double>(r.codeLength) /
                           static_cast<double>(U);
    r.chipRateNorm = chipLen > 1e-9 ? 1.0 / chipLen : 0.0;
    // Code-Phasen an den Chip-Mitten (Resttraeger derotiert)
    r.codePhases.resize(r.codeLength);
    const double phStep = 2.0 * kPi * f.residF;
    const double chipLenUp = chipLen * static_cast<double>(U);
    for (std::size_t k = 0; k < r.codeLength; ++k) {
        const std::size_t ci = static_cast<std::size_t>(
            (static_cast<double>(k) + 0.5) * chipLenUp);
        if (ci >= y.size()) {
            r.codePhases[k] = 0.0;
            continue;
        }
        double w = std::atan2(y[ci].imag(), y[ci].real()) -
                   phStep * static_cast<double>(ci);
        w = std::fmod(w, 2.0 * kPi);
        if (w < 0.0) w += 2.0 * kPi;
        r.codePhases[k] = w;
    }
    return r;
}

PcodeParams ModulationClassifier::analyzePcodeF(
    const std::complex<float>* iq, std::size_t n,
    const PulseResult& pulse) const {
    if (iq == nullptr || n == 0) return PcodeParams{};
    std::vector<std::complex<double>> buf(n);
    for (std::size_t i = 0; i < n; ++i)
        buf[i] = std::complex<double>(static_cast<double>(iq[i].real()),
                                      static_cast<double>(iq[i].imag()));
    return analyzePcode(buf.data(), buf.size(), pulse);
}

// ---------------------------------------------------------------------------
// Barker-Code (BPSK-Puls mit Barker-Folge)
// ---------------------------------------------------------------------------
BarkerParams ModulationClassifier::analyzeBarker(
    const std::complex<double>* iq, std::size_t n,
    const PulseResult& pulse) const {
    BarkerParams r;
    if (iq == nullptr || n == 0) return r;
    if (pulse.modulation != ModulationType::BarkerCode) return r;
    std::vector<cd> y = extractPulse(iq, n, pulse);
    sanitizeSlice(y);
    if (y.size() < cfg_.minAnalyzeLen) return r;
    {
        double amax = 0.0;
        for (const cd& v : y) amax = std::max(amax, std::abs(v));
        if (amax > 1e100)
            for (cd& v : y) v /= amax;
    }
    // gleiches Slice-Upsampling wie in processSlice
    std::size_t U = 1;
    if (cfg_.upsample > 1) {
        U = static_cast<std::size_t>(cfg_.upsample);
    } else if (cfg_.upsample == 0 && y.size() < 1024) {
        const double need = 1024.0 / static_cast<double>(y.size());
        const double u = std::ceil(need);
        U = u < 1.0 ? 1 : (u > 8.0 ? 8 : static_cast<std::size_t>(u));
    }
    ClassifierConfig cfgA = cfg_;
    if (U > 1) {
        cfgA = scaleForUpsample(cfg_, U);
        y = Channelizer::upsample(y, U);
    }
    const double bwFeat =
        static_cast<double>(pulse.bandwidthNorm) / static_cast<double>(U);
    const Features f =
        extractFeatures(y, pulse.centerFreqRefined, bwFeat,
                        pulse.bandBins * U, pulse.snrDb, pulse.spectralFlatnessDb,
                        cfgA);
    const std::vector<std::size_t> idx = estimateSymbolsRobust(f, cfgA);
    const double spsEst = idx.size() >= 2
        ? static_cast<double>(idx.back() - idx.front()) /
              static_cast<double>(idx.size() - 1)
        : 8.0;
    int reps = 0;
    double sc = 0.0, spsB = spsEst;
    int bl = barkerMatchSlice(y, f, cfgA, spsEst, &reps, &sc, &spsB);
    double residual = 0.0, phase = 0.0;
    if (bl <= 0 && cfg_.weakSignalSearch)
        bl = barkerCoherentMatch(y, cfgA, &reps, &spsB, &residual, &phase);
    if (bl <= 0) return r;
    static const int b13[] = {1, 1, 1, 1, 1, -1, -1, 1, 1, -1, 1, -1, 1};
    static const int b11[] = {1, 1, 1, -1, -1, -1, 1, -1, -1, 1, -1};
    static const int b7[] = {1, 1, 1, -1, -1, 1, -1};
    const int* seq = bl == 13 ? b13 : (bl == 11 ? b11 : b7);
    r.valid = true;
    r.length = bl;
    r.code.assign(seq, seq + bl);
    r.repeats = reps;
    r.sps = spsB / static_cast<double>(U);
    r.carrierFreqNorm = wrap01(pulse.centerFreqRefined + residual / static_cast<double>(U));
    r.carrierPhaseAtStart = phase;
    r.snrDb = pulse.snrDb;
    return r;
}

BarkerParams ModulationClassifier::analyzeBarkerF(
    const std::complex<float>* iq, std::size_t n,
    const PulseResult& pulse) const {
    if (iq == nullptr || n == 0) return BarkerParams{};
    std::vector<std::complex<double>> buf(n);
    for (std::size_t i = 0; i < n; ++i)
        buf[i] = std::complex<double>(static_cast<double>(iq[i].real()),
                                      static_cast<double>(iq[i].imag()));
    return analyzeBarker(buf.data(), buf.size(), pulse);
}

// ---------------------------------------------------------------------------
// Symbol-Schnittstelle (PSK + FSK)
// ---------------------------------------------------------------------------
SymbolStream ModulationClassifier::extractSymbols(
    const std::complex<double>* iq, std::size_t n,
    const PulseResult& pulse) const {
    SymbolStream r;
    if (iq == nullptr || n == 0) return r;
    if (pulse.modulation == ModulationType::BPSK ||
        pulse.modulation == ModulationType::QPSK ||
        pulse.modulation == ModulationType::BarkerCode) {
        // Barker ist eine BPSK-Chipfolge. Die oeffentliche PSK-Methode
        // bleibt bewusst auf BPSK/QPSK beschraenkt; der Symbol-Wrapper
        // behaelt den Barker-Typ fuer den Aufrufer bei.
        PulseResult pskPulse = pulse;
        if (pskPulse.modulation == ModulationType::BarkerCode)
            pskPulse.modulation = ModulationType::BPSK;
        PskSync s = synchronizePsk(iq, n, pskPulse);
        if (!s.valid) return r;
        r.valid = true;
        r.type = pulse.modulation;
        r.sps = s.sps;
        r.timingOffset = s.timingOffset;
        r.carrierFreqNorm = s.carrierFreqNorm;
        r.carrierPhaseAtStart = s.carrierPhaseAtStart;
        r.symbols = std::move(s.symbols);
        return r;
    }
    if (pulse.modulation == ModulationType::FSK2) {
        // Demodulation und Parameteranalyse benutzen denselben FSK-
        // Synchronisator. Insbesondere liegt die Tonschwelle zwischen den
        // gemessenen Zentren, nicht bei Null (ungleiche Tonbelegung).
        const DemodResult demod = demodulate(iq, n, pulse);
        if (!demod.valid) return r;
        r.valid = true;
        r.type = pulse.modulation;
        r.sps = demod.sps;
        r.timingOffset = demod.timingOffset;
        r.carrierFreqNorm = demod.carrierFreqNorm;
        r.carrierPhaseAtStart = demod.carrierPhaseAtStart;
        r.symbolFreqs = demod.symbolFreqs;
        r.fskTone = demod.fskTone;
    }
    return r;
}

SymbolStream ModulationClassifier::extractSymbolsF(
    const std::complex<float>* iq, std::size_t n,
    const PulseResult& pulse) const {
    if (iq == nullptr || n == 0) return SymbolStream{};
    std::vector<std::complex<double>> buf(n);
    for (std::size_t i = 0; i < n; ++i)
        buf[i] = std::complex<double>(static_cast<double>(iq[i].real()),
                                      static_cast<double>(iq[i].imag()));
    return extractSymbols(buf.data(), buf.size(), pulse);
}

}  // namespace iqclassify
