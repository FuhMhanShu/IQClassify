// IQClassify - Implementierung der Testsignale.

#include "SignalGenerator.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <map>
#include <string>

#include "iqclassify/Dsp.hpp"

namespace iqtest {

namespace {

unsigned g_realization = 0;

// splitmix64-Finalizer: eine Bijektion auf 64 Bit. Damit laesst sich eine
// Realisierungsnummer in eine Ziehung mischen, ohne die Gleichverteilung zu
// zerstoeren (jede 64-Bit-Zahl wird genau einmal getroffen).
std::uint64_t mix64(std::uint64_t x) {
    x += 0x9E3779B97F4A7C15ULL;
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
    return x ^ (x >> 31);
}

// 53 Bit aus zwei mt19937-Ausgaben: (27 Bit << 26) | 26 Bit. Das ist exakt
// darstellbar in double (2^53 Schritte) und benutzt nur standardisierte
// Ausgaben des Generators.
double uniform53(std::mt19937& rng) {
    // std::mt19937::result_type ist uint_fast32_t (auf 64-Bit-Plattformen
    // bereits std::uint64_t), die Verschiebung liefert direkt den 64-Bit-Wert.
    // Deshalb ohne zusaetzlichen Cast - sonst meldet -Wuseless-cast.
    const std::uint64_t hi = rng() >> 5u;
    const std::uint64_t lo = rng() >> 6u;
    std::uint64_t v = (hi << 26u) | lo;
    if (g_realization != 0u) {
        v = mix64(v + 0xD1B54A32D192ED03ULL * g_realization) &
            0x1FFFFFFFFFFFFFULL;
    }
    return static_cast<double>(v) * (1.0 / 9007199254740992.0);
}

const double kTwoPi = 6.283185307179586476925286766559;

}  // namespace

void setRealization(unsigned realization) { g_realization = realization; }

unsigned realization() { return g_realization; }

unsigned applyRealizationFromArgs(int argc, char** argv) {
    const std::string prefix = "--realization=";
    for (int i = 1; i < argc; ++i) {
        const std::string arg(argv[i]);
        if (arg == "--realization" && i + 1 < argc) {
            g_realization = static_cast<unsigned>(std::atoi(argv[i + 1]));
        } else if (arg.compare(0, prefix.size(), prefix) == 0) {
            g_realization = static_cast<unsigned>(
                std::atoi(arg.c_str() + prefix.size()));
        }
    }
    return g_realization;
}

double uniform01(std::mt19937& rng) { return uniform53(rng); }

double uniformRange(std::mt19937& rng, double a, double b) {
    return a + (b - a) * uniform53(rng);
}

int uniformInt(std::mt19937& rng, int lo, int hi) {
    if (hi <= lo) return lo;
    const std::uint64_t span = static_cast<std::uint64_t>(hi - lo) + 1;
    std::uint64_t v = g_realization == 0u
                          ? rng()
                          : mix64(rng() + 0xD1B54A32D192ED03ULL * g_realization);
    // Modulo-Bias ist hier ohne Bedeutung (kleine Spannen, Testdaten);
    // wichtig ist, dass das Ergebnis nicht von der Bibliotheksversion abhaengt.
    return lo + static_cast<int>(v % span);
}

double normalSample(std::mt19937& rng) {
    // Box-Muller. u1 in (0,1], damit log(u1) definiert ist; cos/sqrt/log sind
    // libm-Funktionen und damit auf derselben Plattform identisch.
    const double u1 = 1.0 - uniform53(rng);
    const double u2 = uniform53(rng);
    return std::sqrt(-2.0 * std::log(u1)) * std::cos(kTwoPi * u2);
}

namespace {

const double kPi = 3.14159265358979323846;

// Kausale Faltungsfilterung (wie die Referenz: y[i] = sum x[i-k] taps[k]).
std::vector<cd> fir(const std::vector<cd>& x,
                    const std::vector<double>& taps) {
    const std::size_t nt = taps.size();
    std::vector<cd> y(x.size(), cd(0.0, 0.0));
    for (std::size_t i = 0; i < x.size(); ++i) {
        cd acc(0.0, 0.0);
        const std::size_t hi = std::min(nt, i + 1);
        for (std::size_t k = 0; k < hi; ++k)
            acc += x[i - k] * taps[k];
        y[i] = acc;
    }
    return y;
}

double meanPower(const std::vector<cd>& v) {
    double p = 0.0;
    for (const cd& s : v) p += std::norm(s);
    return p / static_cast<double>(v.size());
}

// Startpositionen von `count` Stoerfenstern der Breite `width` in einem
// Signal der Laenge n. Jedes Fenster bekommt ein eigenes Zeitfenster
// (einen Slot) und liegt darin zufaellig; zwischen zwei Fenstern bleibt
// mindestens die Breite `width` ungestoertes Signal.
//
// Warum nicht einfach `count` Zufallspositionen? Weil sich die Fenster dann
// ueberlappen oder direkt aneinanderstossen koennen und aus "sechs Notches à
// 160 Samples" eine einzige Ausloeschung von 500 Samples wird. Das ist ein
// voellig anderer Fall (die Aussetzer-Bruecke deckt 256 Samples ab) und
// macht das Szenario nicht mehr reproduzierbar beschreibbar. Mit der
// Rasterplatzierung gilt garantiert: jedes Fenster ist genau `width` breit,
// zwei Fenster sind durch mindestens `width` Signal getrennt, und die
// Gesamtlaenge der Stoerung ist count*width. Passen nicht alle Fenster mit
// diesem Abstand in das Signal, werden die ueberzaehligen verworfen
// (Rueckgabewert kann kuerzer als count sein).
std::vector<std::size_t> spreadStarts(std::mt19937& rng, std::size_t n,
                                     std::size_t count, std::size_t width) {
    std::vector<std::size_t> pos;
    if (n == 0 || count == 0) return pos;
    if (width == 0) width = 1;
    const std::size_t stride = 2 * width;  // Fenster + Mindestabstand
    if (n < stride) return pos;
    if (count > n / stride) count = n / stride;
    const std::size_t span = n - width;
    const std::size_t slot = span / count;
    // Jitter nur im Bereich, der den Mindestabstand zum Nachbarfenster
    // erhaelt: ein Fenster belegt `width` des Slots, ein weiteres `width`
    // bleibt als Abstand zum naechsten Slot. Nur der Rest ist Jitter.
    // (Ohne die zweite Breite koennen zwei Fenster direkt aneinanderstossen
    // und zu einer doppelt so langen Ausloeschung verschmelzen - genau der
    // Fall, den das Szenario ausschliessen will.)
    const std::size_t room = slot > 2 * width ? slot - 2 * width : 1;
    for (std::size_t k = 0; k < count; ++k) {
        const std::size_t base = k * slot;
        const std::size_t jit = room > 1
            ? static_cast<std::size_t>(uniform01(rng) * static_cast<double>(room))
            : 0;
        std::size_t p = base + jit;
        if (p > span) p = span;
        pos.push_back(p);
    }
    return pos;
}

}  // namespace

namespace {

// Gemeinsamer Kern von genPsk/genPskSymbols. idxOut (optional) erhaelt den
// gesendeten Konstellationsindex.
std::vector<cd> pskCore(std::mt19937& rng, int m, std::size_t nsym, int sps,
                        double alpha, std::vector<int>* idxOut) {
    const std::size_t guard = static_cast<std::size_t>(8 * sps);
    std::vector<cd> up(nsym * static_cast<std::size_t>(sps) + guard,
                       cd(0.0, 0.0));
    if (idxOut) idxOut->clear();
    for (std::size_t i = 0; i < nsym; ++i) {
        const int k = uniformInt(rng, 0, m - 1);
        if (idxOut) idxOut->push_back(k);
        const double a = 2.0 * kPi * k / m;
        up[i * static_cast<std::size_t>(sps) +
           static_cast<std::size_t>(4 * sps)] = cd(std::cos(a), std::sin(a));
    }
    const std::vector<double> taps =
        iqclassify::detail::rrcTaps(sps, alpha, 8);
    std::vector<cd> y = fir(up, taps);
    y.assign(y.begin() + static_cast<std::ptrdiff_t>(4 * sps),
             y.begin() + static_cast<std::ptrdiff_t>(4 * sps) +
                 static_cast<std::ptrdiff_t>(nsym * sps));
    const double p = meanPower(y);
    const double sc = 1.0 / std::sqrt(p > 1e-30 ? p : 1e-30);
    for (cd& v : y) v *= sc;
    return y;
}

// Gemeinsamer Kern von genQam/genQamSymbols.
std::vector<cd> qamCore(std::mt19937& rng, int m, std::size_t nsym, int sps,
                        double alpha, std::vector<int>* idxOut) {
    const int L = static_cast<int>(std::lround(std::sqrt(static_cast<double>(m))));
    std::vector<int> lv(static_cast<std::size_t>(L));
    for (int i = 0; i < L; ++i) lv[static_cast<std::size_t>(i)] = 2 * i - (L - 1);
    std::vector<cd> syms(nsym);
    if (idxOut) idxOut->clear();
    for (std::size_t i = 0; i < nsym; ++i) {
        const int iI = uniformInt(rng, 0, L - 1);
        const int iQ = uniformInt(rng, 0, L - 1);
        if (idxOut) idxOut->push_back(iI * L + iQ);
        const double re = lv[static_cast<std::size_t>(iI)];
        const double im = lv[static_cast<std::size_t>(iQ)];
        syms[i] = cd(re, im);
    }
    const double p = meanPower(syms);
    const double sc = 1.0 / std::sqrt(p > 1e-30 ? p : 1e-30);
    for (cd& s : syms) s *= sc;
    const std::size_t guard = static_cast<std::size_t>(8 * sps);
    std::vector<cd> up(nsym * static_cast<std::size_t>(sps) + guard,
                       cd(0.0, 0.0));
    for (std::size_t i = 0; i < nsym; ++i) {
        up[i * static_cast<std::size_t>(sps) +
           static_cast<std::size_t>(4 * sps)] = syms[i];
    }
    const std::vector<double> taps =
        iqclassify::detail::rrcTaps(sps, alpha, 8);
    std::vector<cd> y = fir(up, taps);
    y.assign(y.begin() + static_cast<std::ptrdiff_t>(4 * sps),
             y.begin() + static_cast<std::ptrdiff_t>(4 * sps) +
                 static_cast<std::ptrdiff_t>(nsym * sps));
    const double p2 = meanPower(y);
    const double sc2 = 1.0 / std::sqrt(p2 > 1e-30 ? p2 : 1e-30);
    for (cd& v : y) v *= sc2;
    return y;
}

}  // namespace

std::vector<cd> genPsk(std::mt19937& rng, int m, std::size_t nsym, int sps,
                       double alpha) {
    return pskCore(rng, m, nsym, sps, alpha, nullptr);
}

std::vector<cd> genPskSymbols(std::mt19937& rng, int m, std::size_t nsym,
                              int sps, std::vector<int>& indexOut,
                              double alpha) {
    return pskCore(rng, m, nsym, sps, alpha, &indexOut);
}

std::vector<cd> genQam(std::mt19937& rng, int m, std::size_t nsym, int sps,
                       double alpha) {
    return qamCore(rng, m, nsym, sps, alpha, nullptr);
}

std::vector<cd> genQamSymbols(std::mt19937& rng, int m, std::size_t nsym,
                              int sps, std::vector<int>& indexOut,
                              double alpha) {
    return qamCore(rng, m, nsym, sps, alpha, &indexOut);
}

namespace {

std::vector<cd> fskCore(std::mt19937& rng, std::size_t nsym, int sps,
                        double sep, std::vector<int>* bitsOut) {
    double ph = uniform01(rng) * 2.0 * kPi;
    const double d = sep / 2.0;
    if (bitsOut) bitsOut->clear();
    std::vector<cd> out;
    out.reserve(nsym * static_cast<std::size_t>(sps));
    for (std::size_t i = 0; i < nsym; ++i) {
        const bool up = uniform01(rng) < 0.5;
        if (bitsOut) bitsOut->push_back(up ? 1 : 0);
        const double f = up ? d : -d;
        for (int k = 0; k < sps; ++k) {
            out.push_back(cd(std::cos(ph), std::sin(ph)));
            ph += 2.0 * kPi * f;
        }
    }
    return out;
}

}  // namespace

std::vector<cd> genFsk2(std::mt19937& rng, std::size_t nsym, int sps,
                        double sep) {
    return fskCore(rng, nsym, sps, sep, nullptr);
}

std::vector<cd> genFsk2Bits(std::mt19937& rng, std::size_t nsym, int sps,
                            std::vector<int>& bitsOut, double sep) {
    return fskCore(rng, nsym, sps, sep, &bitsOut);
}

std::vector<cd> genFrank(std::mt19937& rng, int m, int sps, double alpha) {
    const std::size_t nsym = static_cast<std::size_t>(m) * m;
    const std::size_t guard = static_cast<std::size_t>(8 * sps);
    std::vector<cd> up(nsym * static_cast<std::size_t>(sps) + guard,
                       cd(0.0, 0.0));
    const double ph0 = uniform01(rng) * 2.0 * kPi;
    for (int i = 0; i < m; ++i) {
        for (int j = 0; j < m; ++j) {
            const double a = ph0 + 2.0 * kPi * i * j / m;
            up[(static_cast<std::size_t>(i) * m + j) *
                   static_cast<std::size_t>(sps) +
               static_cast<std::size_t>(4 * sps)] =
                cd(std::cos(a), std::sin(a));
        }
    }
    const std::vector<double> taps =
        iqclassify::detail::rrcTaps(sps, alpha, 8);
    std::vector<cd> y = fir(up, taps);
    y.assign(y.begin() + static_cast<std::ptrdiff_t>(4 * sps),
             y.begin() + static_cast<std::ptrdiff_t>(4 * sps) +
                 static_cast<std::ptrdiff_t>(nsym * sps));
    const double p = meanPower(y);
    const double sc = 1.0 / std::sqrt(p > 1e-30 ? p : 1e-30);
    for (cd& v : y) v *= sc;
    return y;
}

const std::vector<int>& barkerSeq(int len) {
    static const std::map<int, std::vector<int>> kBarker = {
        {2, {1, 1}},
        {3, {1, 1, -1}},
        {4, {1, 1, -1, 1}},
        {5, {1, 1, 1, -1, 1}},
        {7, {1, 1, 1, -1, -1, 1, -1}},
        {11, {1, 1, 1, -1, -1, -1, 1, -1, -1, 1, -1}},
        {13, {1, 1, 1, 1, 1, -1, -1, 1, 1, -1, 1, -1, 1}},
    };
    static const std::vector<int> kEmpty;
    const auto it = kBarker.find(len);
    return it != kBarker.end() ? it->second : kEmpty;
}

// Generischer polyphase/2-PSK-Code-Generator: chips als Phasenliste.
static std::vector<cd> genCodeChips(std::mt19937& rng,
                                    const std::vector<double>& chipPhases,
                                    int sps, double alpha) {
    const std::size_t nsym = chipPhases.size();
    const std::size_t guard = static_cast<std::size_t>(8 * sps);
    std::vector<cd> up(nsym * static_cast<std::size_t>(sps) + guard,
                       cd(0.0, 0.0));
    const double ph0 = uniform01(rng) * 2.0 * kPi;
    for (std::size_t i = 0; i < nsym; ++i) {
        const double a = ph0 + chipPhases[i];
        up[i * static_cast<std::size_t>(sps) +
           static_cast<std::size_t>(4 * sps)] = cd(std::cos(a), std::sin(a));
    }
    const std::vector<double> taps =
        iqclassify::detail::rrcTaps(sps, alpha, 8);
    std::vector<cd> y = fir(up, taps);
    y.assign(y.begin() + static_cast<std::ptrdiff_t>(4 * sps),
             y.begin() + static_cast<std::ptrdiff_t>(4 * sps) +
                 static_cast<std::ptrdiff_t>(nsym * sps));
    const double p = meanPower(y);
    const double sc = 1.0 / std::sqrt(p > 1e-30 ? p : 1e-30);
    for (cd& v : y) v *= sc;
    return y;
}

std::vector<cd> genPcode(std::mt19937& rng, int p, int m, int sps,
                         double alpha) {
    std::vector<double> phases;
    if (p == 1 || p == 2) {
        phases.reserve(static_cast<std::size_t>(m) * m);
        for (int i = 0; i < m; ++i)
            for (int j = 0; j < m; ++j) {
                const double a =
                    p == 1 ? -(kPi / m) * (m - 2 * i) * (m - 2 * j)
                           : -(kPi / m) * (m - 2 * i) * (m - 2 * j - 1);
                phases.push_back(a);
            }
    } else if (p == 3 || p == 4) {
        phases.reserve(static_cast<std::size_t>(m));
        for (int i = 0; i < m; ++i) {
            const double a = (kPi / m) * i * i - (p == 4 ? kPi * i : 0.0);
            phases.push_back(a);
        }
    }
    return genCodeChips(rng, phases, sps, alpha);
}

std::vector<cd> genBarker(std::mt19937& rng, int len, int sps, int repeats,
                          double alpha) {
    const std::vector<int>& b = barkerSeq(len);
    std::vector<double> phases;
    phases.reserve(b.size() * static_cast<std::size_t>(repeats));
    for (int r = 0; r < repeats; ++r)
        for (int v : b) phases.push_back(v > 0 ? 0.0 : kPi);
    return genCodeChips(rng, phases, sps, alpha);
}

std::vector<cd> genChirp(std::size_t nsamp, double bw, bool up) {
    const double rate =
        bw / static_cast<double>(nsamp) * (up ? 1.0 : -1.0);
    std::vector<cd> out(nsamp);
    for (std::size_t i = 0; i < nsamp; ++i) {
        const double t = static_cast<double>(i) -
                          static_cast<double>(nsamp) / 2.0;
        const double ph = kPi * rate * t * t;
        out[i] = cd(std::cos(ph), std::sin(ph));
    }
    const double p = meanPower(out);
    const double sc = 1.0 / std::sqrt(p > 1e-30 ? p : 1e-30);
    for (cd& v : out) v *= sc;
    return out;
}

std::vector<cd> genCw(std::mt19937& rng, std::size_t nsamp) {
    const double ph = uniform01(rng) * 2.0 * kPi;
    std::vector<cd> out(nsamp, cd(std::cos(ph), std::sin(ph)));
    return out;
}

std::vector<cd> applyEnv(const std::vector<cd>& sig, int mode, double depth,
                         std::mt19937& rng) {
    const std::size_t n = sig.size();
    std::vector<cd> out(n);
    for (std::size_t i = 0; i < n; ++i) {
        double e;
        if (mode == 0) {
            e = 1.0 - depth * uniform01(rng);
        } else if (mode == 1) {
            e = (1.0 - depth) +
                depth * 0.5 * (1.0 + std::sin(2.0 * kPi * i /
                                               static_cast<double>(n)));
        } else {
            const double x = static_cast<double>(i) / static_cast<double>(n);
            e = 1.0 - depth * std::exp(-std::pow((x - 0.5) * 8.0, 2.0));
        }
        out[i] = sig[i] * e;
    }
    const double p = meanPower(out);
    const double sc = 1.0 / std::sqrt(p > 1e-30 ? p : 1e-30);
    for (cd& v : out) v *= sc;
    return out;
}

std::vector<cd> genOfdm(std::mt19937& rng, int nfft, int cp, int nsym,
                        double load) {
    int nact = std::max(16, static_cast<int>(nfft * load));
    if (nact % 2) ++nact;
    const int half = nact / 2;
    std::vector<cd> acc;
    acc.reserve(static_cast<std::size_t>(nsym * (nfft + cp)));
    for (int s = 0; s < nsym; ++s) {
        std::vector<cd> x(static_cast<std::size_t>(nfft), cd(0.0, 0.0));
        for (int k = -half; k <= half; ++k) {
            if (k == 0) continue;
            const double a = kPi / 4.0 +
                             kPi / 2.0 * uniformInt(rng, 0, 3);
            const int kk = ((k % nfft) + nfft) % nfft;
            x[static_cast<std::size_t>(kk)] =
                cd(std::cos(a), std::sin(a));
        }
        // inverse FFT: Zeitsymbol (PocketFFT, 1/n-Skalierung wie die FFT
        // der Referenz)
        iqclassify::detail::fftInPlace(x, true);
        const double p = meanPower(x);
        const double sc = 1.0 / std::sqrt(p > 1e-30 ? p : 1e-30);
        for (cd& v : x) v *= sc;
        acc.insert(acc.end(), x.begin(), x.end());
        acc.insert(acc.end(), x.begin(),
                   x.begin() + static_cast<std::ptrdiff_t>(cp));
    }
    return acc;
}

std::vector<cd> genOfdmOrder(std::mt19937& rng, int nfft, int cp, int nsym,
                             double load, int order,
                             std::vector<cd>& outPoints,
                             std::vector<int>* outBins) {
    outPoints.clear();
    if (outBins) outBins->clear();
    int nact = std::max(16, static_cast<int>(nfft * load));
    if (nact % 2) ++nact;
    const int half = nact / 2;
    const int side =
        order >= 16
            ? static_cast<int>(std::lround(std::sqrt(static_cast<double>(order))))
            : 0;
    const double scale =
        side >= 4
            ? std::sqrt(3.0 / (2.0 * (static_cast<double>(side * side) - 1.0)))
            : 1.0;
    std::vector<int> bins;
    for (int k = -half; k <= half; ++k)
        if (k != 0) bins.push_back(k);
    if (outBins) *outBins = bins;
    std::vector<cd> acc;
    acc.reserve(static_cast<std::size_t>(nsym * (nfft + cp)));
    for (int s = 0; s < nsym; ++s) {
        std::vector<cd> x(static_cast<std::size_t>(nfft), cd(0.0, 0.0));
        for (const int k : bins) {
            cd point(1.0, 0.0);
            if (order <= 4) {
                const int idx = uniformInt(rng, 0, 3);
                const double a =
                    kPi / 4.0 + kPi / 2.0 * static_cast<double>(idx);
                point = cd(std::cos(a), std::sin(a));
            } else {
                const int iI = uniformInt(rng, 0, side > 0 ? side - 1 : 0);
                const int iQ = uniformInt(rng, 0, side > 0 ? side - 1 : 0);
                point = cd(static_cast<double>(2 * iI - (side - 1)) * scale,
                           static_cast<double>(2 * iQ - (side - 1)) * scale);
            }
            outPoints.push_back(point);
            const int kk = ((k % nfft) + nfft) % nfft;
            x[static_cast<std::size_t>(kk)] = point;
        }
        iqclassify::detail::fftInPlace(x, true);
        const double p = meanPower(x);
        const double sc = 1.0 / std::sqrt(p > 1e-30 ? p : 1e-30);
        for (cd& v : x) v *= sc;
        acc.insert(acc.end(), x.begin(), x.end());
        acc.insert(acc.end(), x.begin(),
                   x.begin() + static_cast<std::ptrdiff_t>(cp));
    }
    return acc;
}

std::vector<cd> applyTransient(const std::vector<cd>& sig, int sps,
                               int settleSymbols, double depth,
                               double fSettleNorm, double tauSymbols) {
    std::vector<cd> out = sig;
    if (out.empty() || sps <= 0) return out;
    const double tSettle = static_cast<double>(settleSymbols) * sps;
    const double tau = (tauSymbols > 0.0 ? tauSymbols : 1.0) *
                       static_cast<double>(sps);
    double phase = 0.0;
    for (std::size_t i = 0; i < out.size(); ++i) {
        const double t = static_cast<double>(i);
        double amp = 1.0;
        if (tSettle > 0.0 && t < tSettle) {
            const double ramp = 1.0 - depth * (1.0 - t / tSettle);
            amp = ramp;
        }
        if (fSettleNorm != 0.0) {
            // abklingender Resttraeger: Frequenz f0*exp(-t/tau), integriert
            phase += 2.0 * kPi * fSettleNorm * std::exp(-t / tau);
            out[i] = out[i] * cd(std::cos(phase), std::sin(phase)) * amp;
        } else {
            out[i] = out[i] * amp;
        }
    }
    return out;
}

std::vector<cd> addPhaseSlips(std::mt19937& rng, const std::vector<cd>& sig,
                              int count) {
    std::vector<cd> out = sig;
    if (out.size() < 4 || count <= 0) return out;
    const std::vector<std::size_t> pos = spreadStarts(
        rng, out.size(), static_cast<std::size_t>(count), 1);
    for (const std::size_t p : pos) {
        const double a = uniformRange(rng, 1.1, 1.9) * kPi * (uniformInt(rng, 0, 1) ? 1.0 : -1.0);
        for (std::size_t i = p; i < out.size(); ++i)
            out[i] *= cd(std::cos(a), std::sin(a));
    }
    return out;
}

std::vector<cd> applyNotches(std::mt19937& rng, const std::vector<cd>& sig,
                             int count, double depth, int width) {
    std::vector<cd> out = sig;
    if (width <= 0 || count <= 0) return out;
    const std::vector<std::size_t> pos = spreadStarts(
        rng, out.size(), static_cast<std::size_t>(count),
        static_cast<std::size_t>(width));
    for (const std::size_t p : pos)
        for (int i = 0; i < width; ++i)
            out[p + static_cast<std::size_t>(i)] *= depth;
    return out;
}

std::vector<cd> addHoles(std::mt19937& rng, const std::vector<cd>& sig,
                         int count, int width) {
    std::vector<cd> out = sig;
    if (width <= 0 || count <= 0) return out;
    const std::vector<std::size_t> pos = spreadStarts(
        rng, out.size(), static_cast<std::size_t>(count),
        static_cast<std::size_t>(width));
    for (const std::size_t p : pos)
        for (int i = 0; i < width; ++i)
            out[p + static_cast<std::size_t>(i)] = cd(0.0, 0.0);
    return out;
}

std::vector<cd> addFreqDips(std::mt19937& rng, const std::vector<cd>& sig,
                            int count, double dip, int width) {
    if (width <= 0 || count <= 0) return sig;
    std::vector<double> extra(sig.size(), 0.0);
    const std::vector<std::size_t> pos = spreadStarts(
        rng, sig.size(), static_cast<std::size_t>(count),
        static_cast<std::size_t>(width));
    for (const std::size_t p : pos)
        for (int i = 0; i < width; ++i)
            extra[p + static_cast<std::size_t>(i)] -= dip;
    std::vector<cd> out(sig.size());
    double acc = 0.0;
    for (std::size_t i = 0; i < sig.size(); ++i) {
        acc += 2.0 * kPi * extra[i];
        out[i] = sig[i] * cd(std::cos(acc), std::sin(acc));
    }
    return out;
}

std::vector<cd> addPhaseNoise(std::mt19937& rng, const std::vector<cd>& sig,
                              double sigma) {
    // std::normal_distribution verlangt sigma > 0 (libstdc++-Vorbedingung,
    // mit _GLIBCXX_ASSERTIONS bzw. in Debug-Builds eine harte Assertion und
    // damit ein Programmabbruch). sigma == 0 heisst "keine Stoerung" und wird
    // deshalb als Identitaet behandelt.
    if (!(sigma > 0.0)) return sig;
    std::vector<cd> out(sig.size());
    double acc = 0.0;
    for (std::size_t i = 0; i < sig.size(); ++i) {
        acc += (sigma) * normalSample(rng);
        out[i] = sig[i] * cd(std::cos(acc), std::sin(acc));
    }
    return out;
}

namespace {

// Mittlere Leistung auf 1 normieren (die Stoerungen unten veraendern sie).
void normalizePower(std::vector<cd>& v) {
    if (v.empty()) return;
    double p = 0.0;
    for (const cd& s : v) p += std::norm(s);
    p /= static_cast<double>(v.size());
    if (!(p > 1e-30)) return;
    const double sc = 1.0 / std::sqrt(p);
    for (cd& s : v) s *= sc;
}

}  // namespace

std::vector<cd> clipPulse(const std::vector<cd>& sig, double crest) {
    std::vector<cd> out = sig;
    if (out.empty()) return out;
    double p = 0.0;
    for (const cd& s : out) p += std::norm(s);
    p /= static_cast<double>(out.size());
    if (!(p > 1e-30)) return out;
    const double rms = std::sqrt(p);
    const double lim = (crest > 0.0 ? crest : 0.1) * rms;
    for (cd& s : out) {
        const double a = std::abs(s);
        if (a > lim) s *= lim / a;
    }
    normalizePower(out);
    return out;
}

std::vector<cd> compressPulse(const std::vector<cd>& sig, double drive) {
    std::vector<cd> out = sig;
    if (out.empty()) return out;
    const double g = drive > 0.0 ? drive : 1.0;
    for (cd& s : out) {
        const double a = std::abs(s);
        if (!(a > 0.0)) continue;
        // AM/AM-Kennlinie: bei kleiner Aussteuerung linear, ab rSat = 1
        // setzt die Kompression ein (2:1-Rundung fuer eine harte Kante).
        const double x = g * a;
        const double ax = x / std::sqrt(1.0 + x * x / 4.0);
        s *= ax / x;
    }
    normalizePower(out);
    return out;
}

std::vector<cd> addImpulses(std::mt19937& rng, const std::vector<cd>& sig,
                            int count, double amp, int width) {
    std::vector<cd> out = sig;
    if (out.empty() || count <= 0 || width <= 0) return out;
    const std::vector<std::size_t> pos = spreadStarts(
        rng, out.size(), static_cast<std::size_t>(count),
        static_cast<std::size_t>(width));
    for (const std::size_t p : pos) {
        // Impulsrichtung zufaellig, Betrag konstant (Stoerimpuls, kein
        // Rauschmuster); als komplexer Zeiger, damit kein bevorzugter
        // I/Q-Kanal entsteht.
        const double ang = (uniformInt(rng, 0, 1) ? 1.0 : -1.0) * kPi / 4.0;
        const cd sp(amp * std::cos(ang), amp * std::sin(ang));
        for (int i = 0; i < width; ++i)
            out[p + static_cast<std::size_t>(i)] += sp;
    }
    return out;
}

std::vector<cd> addToneInterferer(const std::vector<cd>& sig, double fc,
                                  double relDb, std::mt19937& rng) {
    std::vector<cd> out = sig;
    if (out.empty()) return out;
    double p = 0.0;
    for (const cd& s : out) p += std::norm(s);
    p /= static_cast<double>(out.size());
    p = p > 1e-30 ? p : 1e-30;
    const double amp = std::sqrt(p * std::pow(10.0, relDb / 10.0));
    const double ph0 = 2.0 * kPi * uniform01(rng);
    for (std::size_t i = 0; i < out.size(); ++i) {
        const double ph = ph0 + 2.0 * kPi * fc * static_cast<double>(i);
        out[i] += cd(amp * std::cos(ph), amp * std::sin(ph));
    }
    return out;
}

std::vector<cd> applyIqImbalance(const std::vector<cd>& sig, double gainDb,
                                 double phaseRad) {
    std::vector<cd> out(sig.size());
    const double g = std::pow(10.0, gainDb / 20.0);
    const double c = std::cos(phaseRad);
    const double s = std::sin(phaseRad);
    for (std::size_t i = 0; i < sig.size(); ++i) {
        const double re = sig[i].real();
        const double im = sig[i].imag();
        // Q-Zweig mit Amplitudenfehler g und Quadraturfehler phi:
        // Q' = g * (im*cos(phi) + re*sin(phi)).
        out[i] = cd(re, g * (im * c + re * s));
    }
    return out;
}

std::vector<cd> quantizePulse(const std::vector<cd>& sig, int bits) {
    std::vector<cd> out = sig;
    if (out.empty() || bits < 1) return out;
    double p = 0.0;
    for (const cd& s : out) p += std::norm(s);
    p /= static_cast<double>(out.size());
    if (!(p > 1e-30)) return out;
    const double rms = std::sqrt(p);
    // Vollaussteuerung bei +-1.5 rms (ueblicher ADC-Arbeitspunkt).
    const int levels = (1 << bits) - 1;
    const double step = 3.0 * rms / static_cast<double>(levels);
    auto q = [&](double v) {
        double k = std::round(v / step);
        const double lim = 0.5 * static_cast<double>(levels);
        if (k > lim) k = lim;
        if (k < -lim) k = -lim;
        return k * step;
    };
    for (cd& s : out) s = cd(q(s.real()), q(s.imag()));
    return out;
}

std::vector<cd> addMultipath(const std::vector<cd>& sig, int delay,
                             double relDb) {
    if (delay <= 0) return sig;
    std::vector<cd> out = sig;
    const double g = std::pow(10.0, relDb / 20.0);
    const std::size_t d = static_cast<std::size_t>(delay);
    for (std::size_t i = d; i < sig.size(); ++i)
        out[i] += g * sig[i - d];
    return out;
}

std::vector<cd> applyFreqDrift(const std::vector<cd>& sig, double drift) {
    std::vector<cd> out(sig.size());
    if (sig.empty()) return out;
    const double n = static_cast<double>(sig.size());
    // Phase = pi*drift*t^2/n  ->  Momentanfrequenz drift*t/n, also ein
    // linearer Hub von 0 bis `drift` ueber den Puls.
    double ph = 0.0;
    for (std::size_t i = 0; i < sig.size(); ++i) {
        const double t = static_cast<double>(i);
        ph += 2.0 * kPi * drift * t / n;
        out[i] = sig[i] * cd(std::cos(ph), std::sin(ph));
    }
    return out;
}

std::vector<cd> mix(const std::vector<cd>& sig, double fc) {
    std::vector<cd> out(sig.size());
    for (std::size_t i = 0; i < sig.size(); ++i) {
        const double ph = 2.0 * kPi * fc * static_cast<double>(i);
        out[i] = sig[i] * cd(std::cos(ph), std::sin(ph));
    }
    return out;
}

std::vector<cd> noised(std::mt19937& rng, const std::vector<cd>& sig,
                       double snrDb) {
    const double npow = std::pow(10.0, -snrDb / 10.0);
    const double sigP = meanPower(sig);
    const double sigma = std::sqrt(npow * sigP / 2.0);
    // Zwei entartete Faelle, in denen die SNR-Angabe bedeutungslos ist und
    // sigma zu 0 wird:
    //   - das Signal hat keine Leistung (leer, digital still, oder eine
    //     Amplitude, deren Quadrat in double unterlaeuft - der Haertungstest
    //     mit 1e-300 ist genau dieser Fall: (1e-300)^2 == 0),
    //   - die SNR-Angabe ist unendlich.
    // In beiden Faellen bleibt das Signal unveraendert; ein
    // std::normal_distribution mit sigma == 0 waere eine verletzte
    // Vorbedingung (libstdc++ bricht mit Assertion ab, siehe addPhaseNoise).
    if (!(sigma > 0.0)) return sig;
    std::vector<cd> out(sig.size());
    for (std::size_t i = 0; i < sig.size(); ++i) {
        // I- und Q-Anteil nacheinander ziehen: die Auswertungsreihenfolge
        // von Funktionsargumenten ist in C++ nicht festgelegt, zwei Aufrufe
        // im selben Ausdruck bekaemen sonst je nach Compiler verschiedene
        // Ziehungen (genau das zeigte der CI-Job compiler-parity).
        const double nI = (sigma) * normalSample(rng);
        const double nQ = (sigma) * normalSample(rng);
        out[i] = sig[i] + cd(nI, nQ);
    }
    return out;
}

void Recorder::silence(std::size_t nsamp) {
    std::mt19937 rng(static_cast<unsigned>(1234 + silenceCount_) +
                     1000003u * seedBase_);
    ++silenceCount_;
    // sigma_ == 0 bedeutet "exakte Stille" (z. B. fuer Tests, die den
    // Rauschboden selbst setzen); dann werden echte Nullen geschrieben statt
    // eine Normalverteilung mit sigma 0 zu erzeugen (verletzte Vorbedingung).
    if (!(sigma_ > 0.0)) {
        buf_.insert(buf_.end(), nsamp, cd(0.0, 0.0));
        return;
    }
    for (std::size_t i = 0; i < nsamp; ++i) {
        const double nI = (sigma_) * normalSample(rng);
        const double nQ = (sigma_) * normalSample(rng);
        buf_.push_back(cd(nI, nQ));
    }
}

void Recorder::add(const std::vector<cd>& sig, double fc, double snrDb,
                   std::size_t at) {
    std::size_t pos = at;
    if (pos == kAtEnd) {
        pos = buf_.size();
    }
    while (buf_.size() < pos + sig.size())
        buf_.push_back(cd(0.0, 0.0));
    std::mt19937 rng(static_cast<unsigned>(999 + pulseCount_) +
                     1000003u * seedBase_);
    ++pulseCount_;
    std::vector<cd> y = noised(rng, mix(sig, fc), snrDb);
    for (std::size_t i = 0; i < y.size(); ++i) {
        buf_[pos + i] += y[i];
    }
}

}  // namespace iqtest
