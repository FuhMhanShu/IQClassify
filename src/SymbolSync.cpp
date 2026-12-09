// IQClassify - interne Symbol-Synchronisation (Implementierung).
//
// Reine Batch-Schaetzer ohne Regelschleife: Symbolrate aus dem zyklischen
// Spektrum der Huellkurvenleistung, Abtastphase aus der Augenoeffnung,
// Resttraeger aus dem z^4-Spektrum, CP-Laenge aus der zyklischen
// Autokorrelation. Siehe include/iqclassify/SymbolSync.hpp und
// docs/METHODOLOGY.md.

#include "iqclassify/SymbolSync.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <utility>
#include <vector>

namespace iqclassify {
namespace detail {

namespace {

const double kPi = 3.14159265358979323846;

}  // namespace

CpEvidence cpAutocorrPeak(const std::vector<cd>& y,
                          const ClassifierConfig& cfg) {
    const std::size_t n = y.size();
    CpEvidence e;
    if (n < cfg.minAnalyzeLen) return e;
    const std::size_t nft = protoPad(n);
    std::vector<cd> buf = y;
    buf.resize(nft, cd(0.0, 0.0));
    fftInPlace(buf, false);
    for (auto& v : buf) {
        const double r = v.real();
        const double im = v.imag();
        v = cd(r * r + im * im, 0.0);
    }
    fftInPlace(buf, true);
    const double r0 = buf[0].real();
    if (r0 <= 0.0) return e;
    auto rv = [&](long t) {
        const double denom =
            r0 * (1.0 - static_cast<double>(t) / static_cast<double>(n));
        // Komplexer Betrag: die Autokorrelation bei Lag t traegt die Phase
        // des Resttraegers (e^{-j*2pi*f_res*t}); nur der Realteil wuerde
        // bei sub-Bin-Restoffset den CP-Peak zufaellig ausloeschen.
        return std::abs(buf[static_cast<std::size_t>(t)]) /
               (denom > 1e-30 ? denom : 1e-30);
    };
    const long tauMax =
        std::min<long>(static_cast<long>(n / 4), cfg.ofdmTauMax);
    const long tauMin = cfg.ofdmTauMin;
    double best = 0.0;
    double second = 0.0;
    long bt = 0;
    const long tauEnd = std::min<long>(tauMax, static_cast<long>(n) - 1);
    for (long tau = tauMin; tau < tauEnd; ++tau) {
        const double v = rv(tau);
        if (v > best) {
            if (std::abs(tau - bt) > cfg.cpIsolation) second = best;
            best = v;
            bt = tau;
        } else if (v > second) {
            if (std::abs(tau - bt) > cfg.cpIsolation) second = v;
        }
    }
    if (bt == 0) return e;
    const long lo = std::max(tauMin, bt - 64);
    const long hi = std::min(tauMax - 1, bt + 64);
    double s = 0.0;
    long c = 0;
    for (long t = lo; t <= hi; ++t) {
        if (std::abs(t - bt) > 3) {
            s += rv(t);
            ++c;
        }
    }
    const double mean = s / static_cast<double>(c > 0 ? c : 1);
    const double contrast = best / std::max(mean, 1e-9);
    const double sing =
        second > 0.0 ? best / std::max(second, 1e-9) : 99.0;
    const long W = cfg.cpCleanWin;
    long deep = 0;
    long tot = 0;
    const long clo = std::max(tauMin, bt - W);
    const long chi = std::min(tauMax - 1, bt + W);
    for (long t = clo; t <= chi; ++t) {
        if (std::abs(t - bt) <= 3) continue;
        ++tot;
        if (rv(t) < cfg.tCpDeepFrac * best) ++deep;
    }
    const double clean = static_cast<double>(deep) /
                         static_cast<double>(tot > 0 ? tot : 1);
    // CP-Laenge: Breite des Plateaus auf halber Hoehe. Die zyklische
    // Autokorrelation eines CP-OFDM-Signals ist ein Dreieck mit der Basis
    // 2*G (G = CP-Laenge); auf halber Hoehe ist es G Samples breit.
    long up = 0;
    for (long t = bt + 1; t < tauEnd; ++t) {
        if (rv(t) < 0.5 * best) break;
        ++up;
    }
    long down = 0;
    for (long t = bt - 1; t >= tauMin; --t) {
        if (rv(t) < 0.5 * best) break;
        ++down;
    }
    e.plateau = static_cast<double>(up + down);
    e.rho = best;
    e.tau = bt;
    e.contrast = contrast;
    e.singularity = sing;
    e.clean = clean;
    return e;
}

bool cpHalfConsistency(const std::vector<cd>& y, const ClassifierConfig& cfg,
                       double rho, long /*tau*/) {
    const std::size_t n = y.size();
    std::pair<long, double> res[2];
    for (int h = 0; h < 2; ++h) {
        const std::size_t lo = h == 0 ? 0 : n / 2;
        const std::size_t hi = h == 0 ? n / 2 : n;
        const std::size_t m = hi - lo;
        if (m < cfg.minAnalyzeLen) return false;
        const std::size_t nft = protoPad(m);
        std::vector<cd> buf(y.begin() + static_cast<std::ptrdiff_t>(lo),
                            y.begin() + static_cast<std::ptrdiff_t>(hi));
        buf.resize(nft, cd(0.0, 0.0));
        fftInPlace(buf, false);
        for (auto& v : buf) {
            const double r = v.real();
            const double im = v.imag();
            v = cd(r * r + im * im, 0.0);
        }
        fftInPlace(buf, true);
        const double r0 = buf[0].real();
        if (r0 <= 0.0) return false;
        const long tmax =
            std::min<long>(static_cast<long>(m / 4), cfg.ofdmTauMax);
        double best = 0.0;
        long bt = 0;
        for (long t = cfg.ofdmTauMin; t < tmax; ++t) {
            const double num =
                std::abs(buf[static_cast<std::size_t>(t)]);
            if (num <= 0.0) continue;
            const double v = num / (r0 * (1.0 - static_cast<double>(t) /
                                                static_cast<double>(m)));
            if (v > best) {
                best = v;
                bt = t;
            }
        }
        res[h] = {bt, best};
    }
    if (res[0].first == 0 || res[1].first == 0) return false;
    if (std::abs(res[0].first - res[1].first) > cfg.cpHalfTol) return false;
    if (std::min(res[0].second, res[1].second) < cfg.cpHalfRhoRel * rho)
        return false;
    return true;
}

std::pair<double, double> rsFromCyclic(const std::vector<double>& env2,
                                       std::size_t n, double bw,
                                       std::size_t nftOverride,
                                       double bwDivLo,
                                       double bwDivHi,
                                       double promGate) {
    const std::size_t nft =
        nftOverride > 0 ? nftOverride : pow2ceil(2 * n);
    double mean = 0.0;
    for (double v : env2) mean += v;
    mean /= static_cast<double>(n);
    std::vector<cd> buf(nft, cd(0.0, 0.0));
    for (std::size_t i = 0; i < n; ++i)
        buf[i] = cd(env2[i] - mean, 0.0);
    // Zeitsignal vor der Transformation sichern: Die sub-Bin-Verfeinerung
    // maximiert die zyklische Kohaerenz UEBER DEM ZEITSIGNAL; buf selbst
    // wird durch die in-place-FFT zum Spektrum.
    const std::vector<cd> tsig = buf;
    fftInPlace(buf, false);
    const long kLo = std::max(1L, static_cast<long>(
                                     std::floor(bw / bwDivLo *
                                                static_cast<double>(nft))));
    const long kHi = std::min<long>(
        static_cast<long>(nft / 4),
        static_cast<long>(std::ceil(bw / bwDivHi * static_cast<double>(nft))));
    if (kHi <= kLo + 2) return {0.0, 0.0};
    // Betragsquadrate ueber einen gegenueber dem Suchbereich erweiterten
    // K-Bereich; die Nachbarschafts-Median der Linien-Auswahl braucht auch
    // am Rand des Suchbereichs echte Nachbarn.
    const long kLoW = kLo / 2 > 1 ? kLo / 2 : 1;
    const long kHiW = std::min<long>(static_cast<long>(nft / 4),
                                     kHi + (kHi - kLo) / 2);
    std::vector<double> magsW;
    magsW.reserve(static_cast<std::size_t>(kHiW - kLoW));
    for (long k = kLoW; k < kHiW; ++k) {
        const cd& f = buf[static_cast<std::size_t>(k)];
        magsW.push_back(f.real() * f.real() + f.imag() * f.imag());
    }
    const auto magW = [&](long k) -> double {
        return magsW[static_cast<std::size_t>(k - kLoW)];
    };
    // Iteratordifferenz direkt aus den Lag-Indizes; die Umrechnung nach
    // ptrdiff_t nimmt der Iterator selbst vor (der frueher explizit
    // hingeschriebene Cast war ein No-op).
    std::vector<double> mags(magsW.begin() + (kLo - kLoW),
                             magsW.begin() + (kHi - kLoW));
    std::sort(mags.begin(), mags.end());
    const double med = !mags.empty() ? mags[mags.size() / 2] : 0.0;
    // Linien-Auswahl: Bei kurzen Pulsen (wenige Symbole) liegt unter der
    // Symbolratenlinie ein breiter Buckel der Pulsflanken; die eigentliche
    // Ratenlinie ist dagegen schmal (1-2 Bins). Ist ein Prominenz-Gate
    // gesetzt, wird unter den Kandidaten oberhalb des Gates die schmalste
    // Linie (Staerke zur lokalen Nachbarschafts-Median) gewaehlt, nicht der
    // Buckel. Ohne Gate bleibt es beim reinen Maximum.
    const long win = (kHi - kLo) / 6 > 4 ? (kHi - kLo) / 6 : 4;
    long bestK = 0;
    double bestV = -1.0;
    double bestProm = -1.0;
    {
        long maxK = 0;
        double maxV = -1.0;
        for (long k = kLo; k < kHi; ++k) {
            const double v = magW(k);
            if (v > maxV) {
                maxV = v;
                maxK = k;
            }
        }
        bestK = maxK;
        bestV = maxV;
        bestProm = maxV / std::max(med, 1e-30);
    }
    if (promGate > 0.0 && med > 0.0 && bestK > kLo && bestK < kHi - 1) {
        // Tie-Breaker: Das reine Maximum kann bei kurzen Pulsen auf dem
        // breiten Flanken-Buckel liegen (wenige Symbole -> schwache Linie).
        // Gibt es ein deutlich schaerferes lokales Maximum (lokale Prominenz
        // >= Gate und >= 3x die des Maximums), wird auf dieses gewechselt.
        auto localScore = [&](long k) {
            std::vector<double> nb;
            nb.reserve(static_cast<std::size_t>(2 * win));
            // Das Nachbarschaftsfenster muss im erweiterten K-Bereich
            // [kLoW, kHiW) bleiben: sonst liest magW(j) unterhalb von kLoW
            // (Indexunterlauf, mit ASan reproduzierbar bei kurzen Pulsen, wo
            // win bis zu (kHi-kLo)/6 und kLoW nur kLo/2 ist) bzw. oberhalb
            // von kHiW. Beide Grenzen sind reine Fensterraender; das Fenster
            // wird dort verkuerzt, nicht aufgefuellt.
            const long jLo = std::max(k - win, kLoW);
            const long jHi = std::min(k + win, kHiW - 1);
            for (long j = jLo; j <= jHi; ++j) {
                if (std::abs(j - k) <= 1) continue;
                nb.push_back(magW(j));
            }
            if (nb.empty()) return 0.0;
            std::sort(nb.begin(), nb.end());
            return magW(k) / std::max(nb[nb.size() / 2], 1e-30);
        };
        const double s0 = localScore(bestK);
        double s1 = -1.0;
        long k1 = bestK;
        for (long k = kLo + 1; k < kHi - 1; ++k) {
            const double v = magW(k);
            if (v <= magW(k - 1) || v <= magW(k + 1)) continue;
            const double sc = localScore(k);
            if (sc >= promGate && sc > s1) {
                s1 = sc;
                k1 = k;
            }
        }
        if (s1 >= 3.0 * s0) {
            bestK = k1;
            bestV = magW(k1);
            bestProm = s1;
        }
    }
    const double prom = bestProm > 0.0 ? bestProm : bestV / std::max(med, 1e-30);
    if (bestK <= 0 || bestK >= static_cast<long>(nft) - 1)
        return {0.0, prom};
    // parabolische Peakinterpolation
    const double a0 = std::norm(buf[static_cast<std::size_t>(bestK - 1)]);
    const double a1 = std::norm(buf[static_cast<std::size_t>(bestK)]);
    const double a2 = std::norm(buf[static_cast<std::size_t>(bestK + 1)]);
    const double den = a0 - 2.0 * a1 + a2;
    double delta = 0.0;
    if (std::abs(den) > 1e-30) {
        delta = 0.5 * (a0 - a2) / den;
        if (std::abs(delta) > 1.0) delta = 0.0;
    }
    double fr = (static_cast<double>(bestK) + delta) /
                static_cast<double>(nft);
    // Sub-Bin-Verfeinerung: Maximum der zyklischen Kohaerenz
    // |sum env2[i] exp(-i 2 pi fr i)|. Der parabolische Fit des
    // geleakten Dirichlet-Nebenzipfels ist um bis zu einen Bin
    // vorgeneigt; ein Symbolratenfehler von 1e-4/Sample driftet ueber
    // einige tausend Symbole um ein volles Sample.
    // Schnelle zyklische Kohaerenz: Drehung als inkrementelle Rekurrenz
    // (4 Mults pro Sample statt sin/cos — bei der Sub-Bin-Suche der
    // dominierende Kostenblock). Rotation m <- m * e^{-j*2pi*f}.
    auto coh = [&](double f) {
        cd acc(0.0, 0.0);
        const double cs = std::cos(2.0 * kPi * f);
        const double sn = -std::sin(2.0 * kPi * f);
        double cr = 1.0;
        double ci = 0.0;
        for (const cd& v : tsig) {
            acc += v * cd(cr, ci);
            const double nr = cr * cs - ci * sn;
            ci = cr * sn + ci * cs;
            cr = nr;
        }
        return std::abs(acc);
    };
    {
        const double fr0 = fr;
        const double lim = 1.5 / static_cast<double>(nft);
        double d = 3.0 / static_cast<double>(nft);
        while (d > 1e-7) {
            const double flo = fr - d;
            const double fhi = fr + d;
            fr = coh(flo) > coh(fhi) ? flo : fhi;
            if (fr < fr0 - lim) fr = fr0 - lim;
            if (fr > fr0 + lim) fr = fr0 + lim;
            d *= 0.5;
        }
    }
    return {fr, prom};
}

double eyeOffset(const std::vector<double>& env, std::size_t n, double sps) {
    const double step = 0.125;
    std::vector<double> prof;
    double off = 0.0;
    while (off < sps) {
        double acc = 0.0;
        long c = 0;
        long k = 0;
        while (off + static_cast<double>(k) * sps <
               static_cast<double>(n) - 1.0) {
            const double p = off + static_cast<double>(k) * sps;
            const std::size_t i = static_cast<std::size_t>(p);
            const double frac = p - static_cast<double>(i);
            if (i + 1 >= n) break;
            const double v =
                env[i] * (1.0 - frac) + env[i + 1] * frac;
            acc += v * v;
            ++c;
            ++k;
        }
        prof.push_back(acc / static_cast<double>(c > 0 ? c : 1));
        off += step;
    }
    std::size_t imax = 0;
    for (std::size_t i = 1; i < prof.size(); ++i) {
        if (prof[i] > prof[imax]) imax = i;
    }
    double d = 0.0;
    if (imax > 0 && imax + 1 < prof.size()) {
        const double den = prof[imax - 1] - 2.0 * prof[imax] +
                           prof[imax + 1];
        if (den < -1e-30) {
            d = 0.5 * (prof[imax - 1] - prof[imax + 1]) / den;
        }
    }
    const double res = (static_cast<double>(imax) + d) * step;
    return res > 0.0 ? res : 0.0;
}

// Anzahl der Gitterpositionen eines Kandidatengitters (identisch zur
// Positionserzeugung in estimateSymbolsRobust: Positionen ab Sample 1 bis
// n-2, gerundet auf ganze Samples).
std::size_t gridCount(double off, double sps, std::size_t n) {
    std::size_t c = 0;
    long k = 0;
    while (off + static_cast<double>(k) * sps < static_cast<double>(n) - 2.0) {
        const long ip = std::lround(off + static_cast<double>(k) * sps);
        if (ip >= 1) ++c;
        ++k;
    }
    return c;
}

SymbolGrid estimateSymbolGrid(const Features& f, const ClassifierConfig& cfg) {
    SymbolGrid g;
    const std::size_t n = f.n;
    if (n < cfg.minAnalyzeLen) return g;
    std::vector<double> env2(n);
    for (std::size_t i = 0; i < n; ++i) env2[i] = f.env[i] * f.env[i];
    // Kurzpulse (< minAnalyzeLen): feineres Zero-Padding fuer eine scharfere
    // Ratenlinie (wenige Symbole -> grobes K-Raster sonst).
    const std::size_t nftOv =
        cfg.minAnalyzeLen < 256 && n < 512 ? pow2ceil(8 * n) : 0;
    const auto rp = rsFromCyclic(env2, n, f.bw, nftOv, cfg.rsBwDivLo,
                                 cfg.rsBwDivHi, cfg.tRsProm);
    if (rp.first <= 0.0 || rp.second < cfg.tRsProm) return g;
    const double spsMax = std::max(2.0, static_cast<double>(n) / 12.0);
    const auto plausible = [&](double s) { return s >= 1.6 && s <= spsMax; };
    // Symbolrate als fraktionaler Wert: die Sub-Bin-Verfeinerung der
    // zyklischen Linie ist deutlich feiner als ein Sample; das Runden auf
    // ganze Samples wuerde ueber hunderte Symbole eine Phasendrift
    // erzeugen (die Klassifikation braucht das nicht, die Demodulation
    // schon).
    double sps = 1.0 / rp.first;
    double off = 0.0;
    std::size_t count = 0;
    if (plausible(sps)) {
        off = eyeOffset(f.env, n, sps);
        count = gridCount(off, sps, n);
    }
    if (count < cfg.timingMinSyms && f.bw > 0.0) {
        // Fallback fuer sehr kurze Pulse (wenige Symbole): die zyklische
        // Linie ist dann im breiten Flanken-Buckel vergraben. Die Bandbreite
        // eines PSK-Pulses ist ~1.2-1.5x die Symbolrate -> sps ~ 1.25/bw.
        const double spsNom = 1.25 / f.bw;
        if (plausible(spsNom)) {
            const double off2 = eyeOffset(f.env, n, spsNom);
            const std::size_t count2 = gridCount(off2, spsNom, n);
            if (count2 > count) {
                sps = spsNom;
                off = off2;
                count = count2;
            }
        }
    }
    if (count < cfg.timingMinSyms) return g;
    g.valid = true;
    g.sps = sps;
    g.off = off;
    return g;
}

std::vector<std::size_t> estimateSymbolsRobust(const Features& f,
                                               const ClassifierConfig& cfg) {
    const SymbolGrid g = estimateSymbolGrid(f, cfg);
    std::vector<std::size_t> pos;
    if (!g.valid) return pos;
    long k = 0;
    while (g.off + static_cast<double>(k) * g.sps <
           static_cast<double>(f.n) - 2.0) {
        const long ip = std::lround(g.off + static_cast<double>(k) * g.sps);
        if (ip >= 1) pos.push_back(static_cast<std::size_t>(ip));
        ++k;
    }
    return pos;
}

std::pair<double, double> carrierFromSymbols(const std::vector<cd>& s) {
    const std::size_t len = s.size();
    // Auch kurze Pulse (ab 8 Symbolen) bekommen eine Traeger-Schaetzung;
    // ohne sie bleibt ein Resttraeger und die Phasenfaltung kollabiert.
    if (len < 8) return {0.0, 1.0};
    std::vector<cd> z4(len);
    for (std::size_t i = 0; i < len; ++i) {
        const cd s2 = s[i] * s[i];
        z4[i] = s2 * s2;
    }
    const std::size_t n = pow2ceil(4 * len);
    std::vector<cd> buf = z4;
    buf.resize(n, cd(0.0, 0.0));
    fftInPlace(buf, false);
    std::size_t k = 0;
    double bv = -1.0;
    for (std::size_t i = 0; i < n; ++i) {
        const double v = std::abs(buf[i]);
        if (v > bv) {
            bv = v;
            k = i;
        }
    }
    const double a = std::abs(buf[(k + n - 1) % n]);
    const double b = std::abs(buf[k]);
    const double c = std::abs(buf[(k + 1) % n]);
    const double den = a - 2.0 * b + c;
    double kf = static_cast<double>(k) +
               (std::abs(den) > 1e-30 ? 0.5 * (a - c) / den : 0.0);
    if (kf > static_cast<double>(n) / 2.0) kf -= static_cast<double>(n);
    const double f0 = kf / (4.0 * static_cast<double>(n));
    // Kohaerenz-Verfeinerung |sum z4[k] exp(-i 8 pi f k)|
    auto coh = [&](double f) {
        cd acc(0.0, 0.0);
        for (std::size_t kk = 0; kk < z4.size(); ++kk) {
            const double ph = -8.0 * kPi * f * static_cast<double>(kk);
            acc += z4[kk] * cd(std::cos(ph), std::sin(ph));
        }
        return std::abs(acc);
    };
    double fr = f0;
    double d = 0.5 / (2.0 * static_cast<double>(n));
    while (d > 1e-7) {
        const double c1 = fr - d;
        const double c2 = fr + d;
        fr = coh(c1) > coh(c2) ? c1 : c2;
        d *= 0.5;
    }
    double sAbs = 0.0;
    for (const cd& v : z4) sAbs += std::abs(v);
    const double prom = coh(fr) / std::max(sAbs, 1e-30);
    return {fr, prom};
}

std::vector<cd> mfSymbols(const std::vector<cd>& y,
                          const std::vector<std::size_t>& idx,
                          const ClassifierConfig& cfg) {
    std::vector<cd> out;
    const std::size_t n = y.size();
    if (idx.size() < 2) return out;
    std::vector<long> ds;
    for (std::size_t i = 0; i + 1 < idx.size(); ++i)
        ds.push_back(static_cast<long>(idx[i + 1]) -
                     static_cast<long>(idx[i]));
    std::sort(ds.begin(), ds.end());
    const long sps = ds[ds.size() / 2];
    if (sps < 2) return out;
    std::vector<double> taps =
        rrcTaps(sps, cfg.mfAlpha, static_cast<long>(cfg.mfSpan));
    double e = 0.0;
    for (double t : taps) e += t * t;
    e = std::sqrt(e);
    if (e <= 1e-12) return out;
    for (double& t : taps) t /= e;
    const std::size_t m = taps.size();
    const std::size_t half = (m - 1) / 2;
    const std::size_t tail = m - half;
    for (std::size_t i : idx) {
        if (i < half) continue;
        if (i + tail >= n) continue;
        const std::size_t base = i - half;
        cd acc(0.0, 0.0);
        for (std::size_t j = 0; j < m; ++j)
            acc += y[base + j] * taps[j];
        out.push_back(acc);
    }
    // Rampe am Crop-Rand: nahezu verschwindende Pseudosymbole
    // verfaelschen jede Konstellationsstatistik.
    if (out.size() >= 8) {
        std::vector<double> am;
        am.reserve(out.size());
        for (const cd& v : out) am.push_back(std::abs(v));
        std::sort(am.begin(), am.end());
        const double gate = cfg.mfMinRel * am[am.size() / 2];
        std::vector<cd> kept;
        kept.reserve(out.size());
        for (const cd& v : out) {
            if (std::abs(v) > gate) kept.push_back(v);
        }
        out.swap(kept);
    }
    return out;
}

std::pair<double, double> rsLineFull(const std::vector<double>& v) {
    const std::size_t n = v.size();
    if (n < 8) return {0.0, 0.0};
    const std::size_t nft = pow2ceil(2 * n);
    double mean = 0.0;
    for (double x : v) mean += x;
    mean /= static_cast<double>(n);
    std::vector<cd> buf(nft, cd(0.0, 0.0));
    for (std::size_t i = 0; i < n; ++i) buf[i] = cd(v[i] - mean, 0.0);
    const std::vector<cd> tsig = buf;
    fftInPlace(buf, false);
    const long kLo = std::max(1L, static_cast<long>(12.0 * static_cast<double>(nft) /
                                                   static_cast<double>(n)));
    const long kHi = std::min<long>(static_cast<long>(0.625 * static_cast<double>(nft)),
                                    static_cast<long>(nft) - 2);
    if (kHi <= kLo + 2) return {0.0, 0.0};
    std::vector<double> mags;
    mags.reserve(static_cast<std::size_t>(kHi - kLo));
    long bestK = 0;
    double bestV = -1.0;
    for (long k = kLo; k < kHi; ++k) {
        const cd& f = buf[static_cast<std::size_t>(k)];
        const double vv = f.real() * f.real() + f.imag() * f.imag();
        mags.push_back(vv);
        if (vv > bestV) {
            bestV = vv;
            bestK = k;
        }
    }
    std::sort(mags.begin(), mags.end());
    const double med = mags[mags.size() / 2];
    const double prom = bestV / std::max(med, 1e-30);
    if (bestK <= kLo || bestK >= kHi - 1) return {0.0, prom};
    const double a0 = std::norm(buf[static_cast<std::size_t>(bestK - 1)]);
    const double a1 = std::norm(buf[static_cast<std::size_t>(bestK)]);
    const double a2 = std::norm(buf[static_cast<std::size_t>(bestK + 1)]);
    const double den = a0 - 2.0 * a1 + a2;
    double delta = 0.0;
    if (std::abs(den) > 1e-30) {
        delta = 0.5 * (a0 - a2) / den;
        if (std::abs(delta) > 1.0) delta = 0.0;
    }
    double fr = (static_cast<double>(bestK) + delta) / static_cast<double>(nft);
    // Schnelle zyklische Kohaerenz via inkrementeller Drehung (s. o.).
    auto coh = [&](double f) {
        cd acc(0.0, 0.0);
        const double cs = std::cos(2.0 * kPi * f);
        const double sn = -std::sin(2.0 * kPi * f);
        double cr = 1.0;
        double ci = 0.0;
        for (const cd& vv : tsig) {
            acc += vv * cd(cr, ci);
            const double nr = cr * cs - ci * sn;
            ci = cr * sn + ci * cs;
            cr = nr;
        }
        return std::abs(acc);
    };
    double d = 3.0 / static_cast<double>(nft);
    while (d > 1e-7) {
        const double flo = fr - d;
        const double fhi = fr + d;
        fr = coh(flo) > coh(fhi) ? flo : fhi;
        d *= 0.5;
    }
    return {fr, prom};
}

void sanitizeSlice(std::vector<cd>& y) {
    for (cd& v : y) {
        if (!std::isfinite(v.real()) || !std::isfinite(v.imag()))
            v = cd(0.0, 0.0);
    }
}

}  // namespace detail
}  // namespace iqclassify
