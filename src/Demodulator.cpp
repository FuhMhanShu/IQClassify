// IQClassify - Modulationsparameter und robuste Demodulation erkannter Pulse.
//
// Aufbau dieses Moduls
// --------------------
// Die Datei enthaelt zwei Auswertungen, die beide auf einem bereits
// klassifizierten Puls (PulseResult) arbeiten:
//
//   ModulationClassifier::analyzeParameters()  -> ModulationParams
//   ModulationClassifier::demodulate()         -> DemodResult
//
// Beide benutzen dieselbe Kette:
//
//   1. Slice extrahieren (Bandmaske um centerFreqRefined, extractPulse) und
//      haerten (NaN/Inf -> 0).
//   2. Merkmale berechnen (extractFeatures): Huellkurve, Phase, Momentan-
//      frequenz, Resttraeger (Median der f_inst).
//   3. Symboltakt batchweise schaetzen (detail::estimateSymbolsRobust:
//      Ratenlinie im zyklischen Spektrum der Huellkurvenleistung +
//      Augenoeffnung). Kein PLL, kein Clock-Synchronizer -> kein
//      Einschwingvorgang, die Symbole am Pulsanfang sind sofort gueltig.
//   4. Symbole mit einem Empfangs-Root-Raised-Cosine abtasten.
//   5. Resttraeger aus dem z^4-Spektrum grob schaetzen und entfernen.
//   6. Phasenambiguitaet der Konstellation durch Ausprobieren der
//      Symmetriegruppe (pi bei BPSK, pi/2 bei QPSK/QAM) aufloesen:
//      der Kandidat mit dem kleinsten mittleren Fehlerquadrat gewinnt.
//   7. Robuste, entscheidungsrueckgekoppelte Nachregelung: Entscheidungen,
//      komplexe Verstaerkung (Least Squares), Phasenfehler je Symbol,
//      robuster linearer Fit von Restphase + Restfrequenz (Ausreisser-
//      ausschluss ueber die Median-Absolutabweichung), Korrektur,
//      Wiederholung bis zur Konvergenz.
//   8. Bits ueber die Gray-Zuordnung der Konstellation, Qualitaetsmasse
//      EVM/MER aus den entschiedenen Symbolen.
//
// Robustheit (was die Kette leistet, siehe docs/DEMODULATION.md)
// -------------------------------------------------------------
//   * Amplitudenskalierung ist beliebig (Normierung auf mittlere Leistung,
//     Verstaerkung wird je Puls neu als komplexer Least-Squares-Faktor
//     geschaetzt). Kein AGC-Zustand, keine Einschwingzeit.
//   * Resttraeger bis in die Groessenordnung eines Bruchteils der
//     Symbolrate wird entfernt (z^4-Grobschaetzung + Nachregelung).
//   * Beliebige konstante Phase (Ambiguitaet wird berichtet, nicht
//     versteckt).
//   * Symboltakt und Abtastphase werden aus dem Signal selbst geschaetzt,
//     exakte Kenntnis von sps/Phase ist nicht erforderlich.
//   * Ausreisser (Rauschspitzen, Dropouts, Fading-Einbrueche) verfaelschen
//     die Phasen-/Frequenzschaetzung nicht (robuste Regression).
//   * IQ-Verstaerkungs-/Quadraturfehler und DC-Offset werden als Diagnose
//     gemeldet; sie werden nicht kompensiert (die Entscheidungen sind
//     gegen kleine Fehler unempfindlich).
//
// Grenzen (bewusst, dokumentiert)
// -------------------------------
//   * Die absolute Phase ist bei allen unterstuetzten Konstellationen
//     symmetrisch: BPSK pi, QPSK/QAM pi/2. Ohne Piloten/ bekannte
//     Praeambel ist sie nicht aus den Daten bestimmbar; DemodOptions::
//     ambiguityIndex waehlt den Kandidaten.
//   * OFDM wird parametriert (FFT-Laenge, CP-Laenge), aber nicht bitweise
//     demoduliert: die Beladung der Subtraeger ist aus dem Puls allein
//     nicht bestimmbar.
//   * CW, Chirp sowie Frank-, P- und Barker-Codes liefern Parameter,
//     aber keine Bits (Barker wird als BPSK-Chipfolge demoduliert).
//   * Ein Chirp hat keinen Symboltakt; Symbolrate/Timing bleiben 0.

#include "iqclassify/Classifier.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <string>
#include <utility>
#include <vector>

#include "iqclassify/FeatureExtractor.hpp"
#include "iqclassify/ModulationParams.hpp"
#include "iqclassify/SymbolSync.hpp"

namespace iqclassify {
namespace {

using cd = detail::cd;

const double kPi = 3.14159265358979323846;

// Zyklische Normierung einer fraktionalen Frequenz nach [0, 1).
double wrap01(double f) {
    f = std::fmod(f, 1.0);
    if (f < 0.0) f += 1.0;
    return f;
}

// Winkel auf (-pi, pi] normieren.
double wrapPi(double a) {
    a = std::fmod(a, 2.0 * kPi);
    if (a > kPi) a -= 2.0 * kPi;
    if (a <= -kPi) a += 2.0 * kPi;
    return a;
}

double clamp01(double v) {
    if (v < 0.0) return 0.0;
    if (v > 1.0) return 1.0;
    return v;
}

// Binomialreflektierter Gray-Code eines Levelindex (Standard-Konvention
// fuer quadratische QAM: benachbarte Pegel unterscheiden sich in genau
// einem Bit).
int grayCode(int i) { return i ^ (i >> 1); }

// ---------------------------------------------------------------------------
// Konstellationen
// ---------------------------------------------------------------------------
// Eine Konstellation wird als Punktliste in Gray-Reihenfolge abgelegt:
// points[index] ist der ideale Punkt zum Konstellationsindex index, die
// Bitfolge zu index liefert bitsOf(). Alle Punkte sind auf mittlere
// Leistung 1 normiert; die Entscheidung ist damit skaleninvariant.
//
//   BPSK            zwei Punkte +1/-1 auf der reellen Achse, 1 Bit,
//                   Index = Bit (0 = +1).
//   QPSK            vier Punkte auf dem Phasenraster 0/90/180/270 Grad,
//                   Index in Gray-Reihenfolge (0=+1, 1=+j, 2=-1, 3=-j).
//   QAM16/64/256    quadratisches Gitter mit side = sqrt(M) Pegeln je
//                   Zweig; Index = iI*side + iQ mit Gray-codierten
//                   Zweigindizes, Bits MSB zuerst (I-Bits vor Q-Bits).
//
struct Constellation {
    bool valid = false;
    bool psk = false;     // Punktkonstellation auf dem Phasenraster
    int order = 0;        // M
    int bits = 0;         // log2(M)
    int side = 0;         // sqrt(M) bei quadratischer QAM, 0 bei PSK
    int branchBits = 0;   // log2(side) (QAM) bzw. = bits (PSK)
    double scale = 1.0;   // Pegel -> Einheitsleistung
    std::vector<cd> points;

    // Nachster Konstellationspunkt (Maximum-Likelihood bei weissem
    // Gaussrauschen: bei QAM je Zweig der nachste Pegel, bei PSK der
    // nachste Phasenwinkel).
    int nearest(const cd& s) const {
        if (!valid) return -1;
        if (psk) {
            if (!(std::abs(s) > 0.0)) return 0;
            const double step = 2.0 * kPi / static_cast<double>(order);
            long k = std::lround(std::atan2(s.imag(), s.real()) / step);
            k %= order;
            if (k < 0) k += order;
            return static_cast<int>(k);
        }
        return levelIndex(s.real()) * side + levelIndex(s.imag());
    }

    int levelIndex(double v) const {
        const double x = v / scale;
        int i = static_cast<int>(
            std::lround((x + static_cast<double>(side - 1)) / 2.0));
        if (i < 0) i = 0;
        if (i > side - 1) i = side - 1;
        return i;
    }

    // Bits eines Konstellationsindex (MSB zuerst).
    void bitsOf(int index, std::uint8_t* out) const {
        if (psk) {
            const int g = grayCode(index);
            for (int b = 0; b < bits; ++b)
                out[b] = static_cast<std::uint8_t>((g >> (bits - 1 - b)) & 1);
            return;
        }
        const int iI = index / side;
        const int iQ = index % side;
        const int gI = grayCode(iI);
        const int gQ = grayCode(iQ);
        for (int b = 0; b < branchBits; ++b) {
            out[b] = static_cast<std::uint8_t>(
                (gI >> (branchBits - 1 - b)) & 1);
            out[branchBits + b] = static_cast<std::uint8_t>(
                (gQ >> (branchBits - 1 - b)) & 1);
        }
    }

    // Symmetriegruppe der Konstellation: M-PSK ist um 2*pi/M rotations-
    // invariant (BPSK pi, QPSK pi/2), quadratische QAM um pi/2.
    int ambiguityCandidates() const { return psk ? order : 4; }
    double ambiguityStep() const {
        return psk ? 2.0 * kPi / static_cast<double>(order) : kPi / 2.0;
    }
};

Constellation makeConstellation(ModulationType t) {
    Constellation c;
    int m = 0;
    switch (t) {
        case ModulationType::BPSK:
        case ModulationType::BarkerCode: m = 2; break;
        case ModulationType::QPSK: m = 4; break;
        case ModulationType::QAM16: m = 16; break;
        case ModulationType::QAM64: m = 64; break;
        case ModulationType::QAM256: m = 256; break;
        default: return c;
    }
    if (m == 2 || m == 4) {
        // Phasenraster 2*pi*k/M. Die Punkte liegen bei 0/180 Grad (BPSK)
        // bzw. 0/90/180/270 Grad (QPSK) - also auf den Achsen. Das ist die
        // Ausrichtung, die das Potenzgesetz in coarsePhase() herstellt:
        // es entfernt die absolute Phase, nicht die Konventionswahl des
        // Senders. Gray-Reihenfolge: Index 0 -> 00, 1 -> 01, 2 -> 11,
        // 3 -> 10.
        c.valid = true;
        c.psk = true;
        c.order = m;
        c.bits = m == 2 ? 1 : 2;
        c.side = 0;
        c.branchBits = c.bits;
        c.scale = 1.0;
        for (int k = 0; k < m; ++k) {
            const double a = 2.0 * kPi * static_cast<double>(k) /
                             static_cast<double>(m);
            c.points.push_back(cd(std::cos(a), std::sin(a)));
        }
        return c;
    }
    const int side = static_cast<int>(std::lround(std::sqrt(
        static_cast<double>(m))));
    if (side < 4 || side * side != m) return c;
    int branchBits = 0;
    while ((1 << branchBits) < side) ++branchBits;
    c.valid = true;
    c.psk = false;
    c.order = m;
    c.side = side;
    c.branchBits = branchBits;
    c.bits = 2 * branchBits;
    // Mittlere Leistung je Zweig ist (side^2-1)/3; beide Zweige zusammen
    // ergeben 2*(side^2-1)/3. Skalierung auf 1.
    c.scale = std::sqrt(3.0 / (2.0 * (static_cast<double>(side) * side - 1.0)));
    c.points.reserve(static_cast<std::size_t>(m));
    for (int iI = 0; iI < side; ++iI) {
        for (int iQ = 0; iQ < side; ++iQ) {
            const double re = static_cast<double>(2 * iI - (side - 1));
            const double im = static_cast<double>(2 * iQ - (side - 1));
            c.points.push_back(cd(re, im) * c.scale);
        }
    }
    return c;
}

// Mittlerer quadratischer Abstand der Symbole zur Konstellation (kleiner
// ist besser), nach Normierung auf Einheitsleistung. Dient der Auswahl des
// Rotationskandidaten aus der Symmetriegruppe.
double gridFitScore(const std::vector<cd>& s, const Constellation& con) {
    double se = 0.0;
    double sp = 0.0;
    for (const cd& v : s) {
        const cd d = con.points[static_cast<std::size_t>(con.nearest(v))];
        se += std::norm(v - d);
        sp += std::norm(d);
    }
    return sp > 1e-30 ? -se / sp : -1e300;
}

// Grobphase der Konstellation aus einem Potenzgesetz: bei M-PSK traegt die
// M-te Potenz die M-fache Phase (E[x^M] = 1, also positiver Zeiger), bei
// quadratischer QAM die 4. Potenz die vierfache. Fuer QAM ist E[x^4]
// zusaetzlich negativ reell (2*E[a^4] - 6*E[a^2]^2 < 0, z. B. -68 fuer
// 16-QAM), der Zeiger zeigt also 45 Grad neben der Gitterausrichtung - das
// wird hier korrigiert. QPSK ist davon nicht betroffen (E[x^4] = +1, weil
// die Punkte auf 0/90/180/270 Grad liegen).
double coarsePhase(const std::vector<cd>& s, const Constellation& con) {
    // M-PSK: E[x^M] = 1, also traegt die M-te Potenz die M-fache Phase.
    // QAM: 4. Potenz mit dem Bias -pi/4 (siehe unten).
    const int p = con.psk ? con.order : 4;
    cd acc(0.0, 0.0);
    for (const cd& v : s) {
        cd t = v;
        for (int i = 1; i < p; ++i) t *= v;
        acc += t;
    }
    if (std::norm(acc) <= 0.0) return 0.0;
    double th = std::atan2(acc.imag(), acc.real()) / static_cast<double>(p);
    if (!con.psk) th -= kPi / 4.0;
    return wrapPi(th);
}

// Gitterscore nach Entfernen der Grobphase (ohne diese waere der Score fuer
// QAM bei 45 Grad Fehlausrichtung bedeutungslos).
double alignedFitScore(const std::vector<cd>& s, const Constellation& con,
                       double* phaseOut) {
    const double th = coarsePhase(s, con);
    std::vector<cd> rot(s.size());
    const cd e(std::cos(-th), std::sin(-th));
    for (std::size_t k = 0; k < s.size(); ++k) rot[k] = s[k] * e;
    if (phaseOut) *phaseOut = th;
    return gridFitScore(rot, con);
}

// Komplexe Verstaerkung (Amplitude + Phase) fuer gegebene Entscheidungen:
// a = sum(s*conj(d)) / sum|d|^2.
cd leastSquaresGain(const std::vector<cd>& s, const std::vector<int>& idx,
                    const Constellation& con) {
    cd num(0.0, 0.0);
    double den = 0.0;
    for (std::size_t k = 0; k < s.size(); ++k) {
        const cd d = con.points[static_cast<std::size_t>(idx[k])];
        num += s[k] * std::conj(d);
        den += std::norm(d);
    }
    if (den <= 1e-30) return cd(1.0, 0.0);
    return num / den;
}

// Robuster linearer Fit der Phasenfehler e_k = phi0 + 2*pi*df*k.
// Gewichtung mit der Symbolleistung, Ausreisserausschluss ueber die
// Median-Absolutabweichung (MAD): Spitzen (Dropouts, Fading-Einbrueche,
// Fehlentscheidungen) verschieben die Schaetzung nicht. Zwei Durchlaeufe.
void fitPhaseRamp(const std::vector<double>& e, const std::vector<double>& w,
                  double outlierRad, double* phi0Out, double* dfOut) {
    const std::size_t n = e.size();
    *phi0Out = 0.0;
    *dfOut = 0.0;
    if (n < 2) {
        if (n == 1) *phi0Out = e[0];
        return;
    }
    std::vector<char> keep(n, 1);
    double phi0 = 0.0;
    double df = 0.0;
    for (int pass = 0; pass < 2; ++pass) {
        double sw = 0.0, sx = 0.0, sy = 0.0;
        for (std::size_t k = 0; k < n; ++k) {
            if (!keep[k]) continue;
            const double wk = w[k];
            sw += wk;
            sx += wk * static_cast<double>(k);
            sy += wk * e[k];
        }
        if (sw <= 1e-30) return;
        const double xm = sx / sw;
        const double ym = sy / sw;
        double num = 0.0, den = 0.0;
        for (std::size_t k = 0; k < n; ++k) {
            if (!keep[k]) continue;
            const double dx = static_cast<double>(k) - xm;
            num += w[k] * dx * (e[k] - ym);
            den += w[k] * dx * dx;
        }
        const double slope = den > 1e-30 ? num / den : 0.0;
        phi0 = ym - slope * xm;
        df = slope / (2.0 * kPi);
        if (pass == 1) break;
        // Ausreisser aussortieren.
        std::vector<double> res;
        res.reserve(n);
        for (std::size_t k = 0; k < n; ++k)
            res.push_back(std::fabs(e[k] -
                                    (phi0 + 2.0 * kPi * df *
                                                static_cast<double>(k))));
        std::vector<double> sorted = res;
        std::sort(sorted.begin(), sorted.end());
        const double mad = sorted[sorted.size() / 2];
        const double thr = std::max(4.0 * 1.4826 * mad, 0.25);
        long kept = 0;
        for (std::size_t k = 0; k < n; ++k) {
            keep[k] = res[k] <= std::max(thr, outlierRad) ? 1 : 0;
            if (keep[k]) ++kept;
        }
        if (kept < 2) {
            std::fill(keep.begin(), keep.end(), 1);
            break;
        }
    }
    *phi0Out = phi0;
    *dfOut = df;
}

// Root-Raised-Cosine-Impulsantwort (Sende-/Empfangsfilter) an der
// (fraktionalen) Sampleposition t, Symboldauer sps Samples, Rolloff alpha.
// Identisch zur analytischen Form in Dsp.cpp (dort an ganzzahligen
// Stuetzstellen ausgewertet), hier stetig - damit ist eine Abtastphase
// zwischen zwei Samples darstellbar (Untersample-Timing).
double rrcAt(double t, double sps, double alpha) {
    const double x = t / sps;
    if (std::abs(x) < 1e-9) return 1.0 - alpha + 4.0 * alpha / kPi;
    const double sing = 1.0 / (4.0 * alpha);
    if (std::abs(std::abs(x) - sing) < 1e-6) {
        return (alpha / std::sqrt(2.0)) *
               ((1.0 + 2.0 / kPi) * std::sin(kPi / (4.0 * alpha)) -
                (1.0 - 2.0 / kPi) * std::cos(kPi / (4.0 * alpha)));
    }
    const double num = std::sin(kPi * x * (1.0 - alpha)) +
                       4.0 * alpha * x * std::cos(kPi * x * (1.0 + alpha));
    const double den =
        kPi * x * (1.0 - (4.0 * alpha * x) * (4.0 * alpha * x));
    if (std::abs(den) < 1e-12) return 0.0;
    return num / den;
}

// Empfangs-Matched-Filter an einer fraktionalen Sampleposition p; ausserhalb
// des Slices wird mit Nullen fortgesetzt (der Puls ist dort physikalisch
// nicht vorhanden).
cd matchedAt(const std::vector<cd>& y, double p, double sps, double alpha,
             long span) {
    const long half = static_cast<long>(std::ceil(0.5 * span * sps)) + 1;
    const long c = static_cast<long>(std::floor(p));
    cd acc(0.0, 0.0);
    const long n = static_cast<long>(y.size());
    for (long i = c - half; i <= c + half; ++i) {
        if (i < 0 || i >= n) continue;
        acc += y[static_cast<std::size_t>(i)] *
               rrcAt(p - static_cast<double>(i), sps, alpha);
    }
    return acc;
}

// Symbole auf dem fraktionalen Gitter p_k = off + k*sps.
std::vector<cd> matchedSymbolsGrid(const std::vector<cd>& y, double sps,
                                   double off, double alpha, long span) {
    std::vector<cd> out;
    if (!(sps >= 1.5)) return out;
    const double n = static_cast<double>(y.size());
    const std::size_t maxSym = static_cast<std::size_t>(n / sps) + 1;
    out.reserve(maxSym);
    for (double p = off; p < n - 0.5; p += sps)
        out.push_back(matchedAt(y, p, sps, alpha, span));
    return out;
}

// ---------------------------------------------------------------------------
// Lineare Synchronisation (PSK/QAM/Barker)
// ---------------------------------------------------------------------------
// Ergebnis der batchweisen Synchronisation und Entscheidung. Alle
// Frequenzangaben sind pro Symbol (nicht pro Sample), damit sie unabhaengig
// von der Symbolrate lesbar bleiben.
struct LinearSync {
    bool valid = false;
    Constellation con;
    double sps = 0.0;
    double off = 0.0;             // Abtastphase in [0, sps)
    double rms = 0.0;             // RMS-Amplitude des Slices
    double fResSymbol = 0.0;      // Resttraeger (Grobschaetzung, pro Symbol)
    double fDriftSymbol = 0.0;    // zusaetzliche Drift (Nachregelung)
    double phaseConst = 0.0;      // konstante Phasenkorrektur (rad)
    int ambiguityIndex = 0;       // verwendeter Kandidat
    int ambiguityCandidates = 1;
    double ambiguityStep = 0.0;
    std::vector<cd> symbols;      // entzerrt (Leistung 1, Phase ausgerichtet)
    std::vector<cd> decisions;
    std::vector<int> index;
    double evm = 0.0;             // EVM als Verhaeltnis (0.1 = 10 %)
    double merDb = 0.0;
    double confidence = 0.0;
    double betaMag = 0.0;         // |beta| der IQ-Imbalance
    double betaAngle = 0.0;       // arg(beta)
    double gainImbalanceDb = 0.0; // 2*Re(beta) in dB
    double quadratureErrorRad = 0.0;  // 2*Im(beta)
    bool iqValid = false;
};

LinearSync linearSync(const std::vector<cd>& y, const Features& f,
                      const ClassifierConfig& cfg, ModulationType type,
                      const DemodOptions& opts) {
    LinearSync r;
    r.con = makeConstellation(type);
    if (!r.con.valid) return r;
    const std::size_t n = y.size();
    if (n < 64) return r;

    // ---- Symbolgitter (fraktionale Rate) und Feinsuche der Abtastphase
    const detail::SymbolGrid grid = detail::estimateSymbolGrid(f, cfg);
    if (!grid.valid) return r;
    r.sps = grid.sps;
    // Die Augenoeffnung (eyeOffset) ist auf 1/8 Sample quantisiert und
    // arbeitet auf der Huellkurve; fuer hohe QAM-Ordnungen ist das zu grob
    // (ein halbes Sample Timingfehler kostet mehrere Prozent EVM). Deshalb
    // Feinsuche der Abtastphase ueber den Gitterscore mit fraktionaler
    // Abtastung und parabolischer Interpolation des Maximums.
    // Die Symbolrate selbst wird NICHT ueber den Gitterscore nachgezogen:
    // bei kurzen Pulsen (wenige Symbole) ist der Score zu unscharf, um eine
    // Rate zuverlaessig zu korrigieren (er bevorzugt dann zufaellig groessere
    // sps, weil weniger Symbole gemittelt werden). Die fraktionale Rate aus
    // der zyklischen Linie (detail::estimateSymbolGrid) ist auch bei kurzen
    // Pulsen besser als 1 %.
    const int kSteps = 32;
    const auto scoreGrid = [&](double sps, double offBase, double* deltaOut,
                               double scores[kSteps]) -> double {
        double best = -1e300;
        int bestI = 0;
        for (int i = 0; i < kSteps; ++i) {
            const double d = -0.5 + (static_cast<double>(i) + 0.5) /
                                        static_cast<double>(kSteps);
            double sc = -1e300;
            const std::vector<cd> cand =
                matchedSymbolsGrid(y, sps, offBase + d, cfg.mfAlpha,
                                   static_cast<long>(cfg.mfSpan));
            if (cand.size() < 4) {
                sc = -1e300;
            } else {
                double pw = 0.0;
                for (const cd& v : cand) pw += std::norm(v);
                if (!(pw > 1e-30)) {
                    sc = -1e300;
                } else {
                    const double nrm =
                        1.0 / std::sqrt(pw / static_cast<double>(cand.size()));
                    std::vector<cd> t(cand.size());
                    for (std::size_t k = 0; k < cand.size(); ++k)
                        t[k] = cand[k] * nrm;
                    sc = alignedFitScore(t, r.con, nullptr);
                }
            }
            scores[i] = sc;
            if (sc > best) {
                best = sc;
                bestI = i;
            }
        }
        double delta = -0.5 + (static_cast<double>(bestI) + 0.5) /
                                  static_cast<double>(kSteps);
        if (bestI > 0 && bestI + 1 < kSteps && scores[bestI - 1] > -1e299 &&
            scores[bestI + 1] > -1e299) {
            const double den =
                scores[bestI - 1] - 2.0 * scores[bestI] + scores[bestI + 1];
            if (den < -1e-30) {
                const double step = 1.0 / static_cast<double>(kSteps);
                const double dd =
                    0.5 * (scores[bestI - 1] - scores[bestI + 1]) / den * step;
                if (std::abs(dd) <= step) delta += dd;
            }
        }
        if (deltaOut) *deltaOut = delta;
        return best;
    };

    double scores[kSteps];
    double delta = 0.0;
    const double bestFit = scoreGrid(r.sps, grid.off, &delta, scores);
    if (!(bestFit > -1e299)) return r;
    r.off = grid.off + delta;
    // Abtastphase in [0, sps) zurueckfuehren (das Gitter verschiebt sich
    // dadurch nur um ganze Symbole, die Bitfolge bleibt dieselbe Folge).
    while (r.off < 0.0) r.off += r.sps;
    while (r.off >= r.sps) r.off -= r.sps;

    std::vector<cd> s = matchedSymbolsGrid(y, r.sps, r.off, cfg.mfAlpha,
                                           static_cast<long>(cfg.mfSpan));
    if (s.size() < 4) return r;
    {
        double pw = 0.0;
        for (const cd& v : s) pw += std::norm(v);
        pw /= static_cast<double>(s.size());
        if (!(pw > 1e-30) || !std::isfinite(pw)) return r;
        r.rms = std::sqrt(pw);
        const double nrm = 1.0 / r.rms;
        for (cd& v : s) v *= nrm;
    }
    // ---- Grobschaetzung des Resttraegers aus dem z^4-Spektrum
    const auto cp4 = detail::carrierFromSymbols(s);
    double fres = cp4.first;
    if (!std::isfinite(fres)) fres = 0.0;
    r.fResSymbol = fres;
    if (fres != 0.0) {
        for (std::size_t k = 0; k < s.size(); ++k) {
            const double ph = -2.0 * kPi * fres * static_cast<double>(k);
            s[k] *= cd(std::cos(ph), std::sin(ph));
        }
    }

    // ---- Kohaerente Grobphase (Potenzgesetz)
    {
        const double th = coarsePhase(s, r.con);
        const cd e(std::cos(-th), std::sin(-th));
        for (cd& v : s) v *= e;
        r.phaseConst += th;
    }

    // ---- Ambiguitaet der Konstellation: Kandidat mit kleinstem Fehler
    const int cand = r.con.ambiguityCandidates();
    const double step = r.con.ambiguityStep();
    r.ambiguityCandidates = cand;
    r.ambiguityStep = step;
    int bestC = 0;
    double bestScore = -1e300;
    for (int c = 0; c < cand; ++c) {
        const double ang = -static_cast<double>(c) * step;
        std::vector<cd> rot(s.size());
        for (std::size_t k = 0; k < s.size(); ++k)
            rot[k] = s[k] * cd(std::cos(ang), std::sin(ang));
        const double sc = gridFitScore(rot, r.con);
        if (sc > bestScore) {
            bestScore = sc;
            bestC = c;
        }
    }
    if (bestC != 0) {
        const double ang = -static_cast<double>(bestC) * step;
        for (cd& v : s) v *= cd(std::cos(ang), std::sin(ang));
    }
    // Gewaehlte Grundausrichtung plus vom Anwender gewaehlter Kandidat.
    const int ambIdx = ((opts.ambiguityIndex % cand) + cand) % cand;
    r.ambiguityIndex = ambIdx;
    r.phaseConst = static_cast<double>(bestC) * step -
                   static_cast<double>(ambIdx) * step;
    if (ambIdx != 0) {
        const double ang = static_cast<double>(ambIdx) * step;
        for (cd& v : s) v *= cd(std::cos(ang), std::sin(ang));
    }

    // ---- Entscheidungsrueckgekoppelte Nachregelung
    std::vector<int> idx(s.size(), 0);
    for (std::size_t k = 0; k < s.size(); ++k) idx[k] = r.con.nearest(s[k]);
    if (opts.decisionDirected) {
        const int maxIt = std::max(0, opts.maxIterations);
        std::vector<double> e(s.size());
        std::vector<double> w(s.size());
        for (int it = 0; it < maxIt; ++it) {
            const cd a = leastSquaresGain(s, idx, r.con);
            const double am = std::abs(a);
            if (!(am > 1e-12)) break;
            for (std::size_t k = 0; k < s.size(); ++k) {
                const cd d = r.con.points[static_cast<std::size_t>(idx[k])];
                const cd u = s[k] / a;
                e[k] = std::atan2((u * std::conj(d)).imag(),
                                  (u * std::conj(d)).real());
                w[k] = std::norm(d);
            }
            double phi0 = 0.0, df = 0.0;
            fitPhaseRamp(e, w, opts.outlierRad, &phi0, &df);
            if (!std::isfinite(phi0) || !std::isfinite(df)) break;
            if (std::fabs(phi0) < 1e-6 && std::fabs(df) < 1e-9) break;
            for (std::size_t k = 0; k < s.size(); ++k) {
                const double ph = phi0 + 2.0 * kPi * df *
                                             static_cast<double>(k);
                s[k] *= cd(std::cos(-ph), std::sin(-ph));
            }
            r.phaseConst += phi0;
            r.fDriftSymbol += df;
            for (std::size_t k = 0; k < s.size(); ++k)
                idx[k] = r.con.nearest(s[k]);
        }
    }

    // ---- Endgueltige Verstaerkung, EVM/MER
    const cd a = leastSquaresGain(s, idx, r.con);
    if (!(std::abs(a) > 1e-12)) return r;
    r.symbols.resize(s.size());
    r.decisions.resize(s.size());
    r.index = idx;
    double se = 0.0;
    double sp = 0.0;
    for (std::size_t k = 0; k < s.size(); ++k) {
        const cd d = r.con.points[static_cast<std::size_t>(idx[k])];
        const cd u = s[k] / a;
        r.symbols[k] = u;
        r.decisions[k] = d;
        se += std::norm(u - d);
        sp += std::norm(d);
    }
    r.evm = sp > 1e-30 ? std::sqrt(se / sp) : 0.0;
    r.merDb = r.evm > 1e-12 ? -20.0 * std::log10(r.evm) : 200.0;
    r.confidence = clamp01(1.0 - r.evm);

    // ---- IQ-Imbalance (nur fuer eigentliche Konstellationen)
    // Modell y = alpha*x + beta*conj(x). Fuer ein "proper" Signal
    // (QPSK/QAM) gilt E[y^2] = 2*alpha*beta*E|x|^2 und
    // E[|y|^2] = (|alpha|^2+|beta|^2)*E|x|^2, also mit alpha = 1
    //   rho = sum(s^2)/sum(|s|^2) = 2*beta/(1+|beta|^2)
    // -> |beta| = (1-sqrt(1-|rho|^2))/|rho|, arg(beta) = arg(rho).
    // Kleine Fehler: beta ~ eps/2 + j*phi/2 (eps = Verstaerkungs-,
    // phi = Quadraturfehler), also eps = 2*Re(beta), phi = 2*Im(beta).
    //
    // Wichtig: rho wird auf den ENTZERRTEN, aber NICHT auf Leistung
    // normierten Symbolen gemessen - die Division durch die komplexe
    // Verstaerkung wuerde die Phase von rho um -2*arg(a) drehen und damit
    // den Quadraturfehler beliebig verschieben. Die verbleibende
    // Phasenambiguitaet der Konstellation (k*pi/2) dreht arg(rho) um k*pi,
    // d. h. sie kehrt das Vorzeichen von beta und damit die Richtung des
    // Quadraturfehlers um (dokumentiert in docs/DEMODULATION.md).
    // Bei BPSK ist das Signal nicht proper (E[x^2] != 0); dort ist die
    // Groesse nicht bestimmbar und bleibt ungueltig.
    if (!(r.con.psk && r.con.order == 2) && s.size() >= 64) {
        cd s2(0.0, 0.0);
        double pw = 0.0;
        for (const cd& v : s) {
            s2 += v * v;
            pw += std::norm(v);
        }
        if (pw > 1e-30) {
            const cd rho = s2 / pw;
            const double u = std::min(std::abs(rho), 0.999);
            if (u > 1e-9) {
                const double bm = (1.0 - std::sqrt(1.0 - u * u)) / u;
                const double bang = std::atan2(rho.imag(), rho.real());
                const cd beta = std::polar(bm, bang);
                const double eps = 2.0 * beta.real();
                const double phi = 2.0 * beta.imag();
                r.betaMag = bm;
                r.betaAngle = bang;
                r.gainImbalanceDb =
                    20.0 * std::log10((1.0 + 0.5 * eps) / (1.0 - 0.5 * eps));
                r.quadratureErrorRad = phi;
                r.iqValid = true;
            }
        }
    }

    r.valid = true;
    return r;
}

// ---------------------------------------------------------------------------
// FSK-Synchronisation (FSK2)
// ---------------------------------------------------------------------------
struct FskSync {
    bool valid = false;
    double sps = 0.0;
    double off = 0.0;
    std::vector<double> freqs;   // Frequenz je Symbol (relativ zur Pulsmitte)
    std::vector<int> tone;       // 0 = unterer Ton, 1 = oberer Ton
    double toneLow = 0.0;
    double toneHigh = 0.0;
    double deviation = 0.0;      // (high - low)/2
    double sigma = 0.0;          // RMS-Abweichung je Ton
    double separationDb = 0.0;
    double center = 0.0;         // Mitte zwischen den Tonen
};

// FSK2: die Huellkurve ist konstant, die Information steckt in der
// Momentanfrequenz. Symboltakt aus dem zyklischen Spektrum von
// |Delta f_inst| (Sprungstellen), Abtastphase aus der maximalen mittleren
// |f_inst| an den Symbolmitten, Tonfrequenzen aus einem robusten
// 2-Means auf den Symbolfrequenzen (statt nur ueber das Vorzeichen: das
// ist unabhaengig von einem Resttraeger und von ungleichen Tonabstaenden).
FskSync fskSync(const Features& f, const ClassifierConfig& cfg) {
    FskSync r;
    const std::size_t n = f.n;
    if (n < 64 || f.finst.size() < 32) return r;
    const std::size_t n1 = f.finst.size();
    std::vector<double> tr(n1 > 0 ? n1 - 1 : 0);
    for (std::size_t i = 0; i + 1 < n1; ++i)
        tr[i] = std::abs(f.finst[i + 1] - f.finst[i]);
    if (tr.size() < 32) return r;
    const auto rp = detail::rsLineFull(tr);
    if (rp.first <= 0.0 || rp.second < cfg.tRsProm) return r;
    const double sps = 1.0 / rp.first;
    const double spsMax = std::max(2.0, static_cast<double>(n) / 12.0);
    if (sps < 1.6 || sps > spsMax) return r;
    r.sps = sps;

    // Abtastphase: Maximum der mittleren |f_inst| an den Symbolmitten
    // (die Uebergaenge zwischen zwei Tonen ziehen |f_inst| nach unten).
    double bestOff = 0.0;
    double bestScore = -1.0;
    for (int s = 0; s < 32; ++s) {
        const double off = sps * static_cast<double>(s) / 32.0;
        double acc = 0.0;
        long c = 0;
        for (double t = off + 0.5 * sps; t < static_cast<double>(n1) - 1.0;
             t += sps) {
            const std::size_t i = static_cast<std::size_t>(std::lround(t));
            if (i < n1) {
                acc += std::abs(f.finst[i]);
                ++c;
            }
        }
        if (c > 0 && acc / static_cast<double>(c) > bestScore) {
            bestScore = acc / static_cast<double>(c);
            bestOff = off;
        }
    }
    r.off = bestOff;

    // Symbolfrequenzen: Median ueber +-1 Sample um die Symbolmitte (robust
    // gegen die Umschaltflanken).
    for (double t = bestOff + 0.5 * sps; t < static_cast<double>(n1) - 1.0;
         t += sps) {
        const std::size_t c = static_cast<std::size_t>(std::lround(t));
        double w[3];
        int cw = 0;
        for (int d = -1; d <= 1; ++d) {
            const long i = static_cast<long>(c) + d;
            if (i < 0 || i >= static_cast<long>(n1)) continue;
            w[cw++] = f.finst[static_cast<std::size_t>(i)];
        }
        if (cw == 0) continue;
        for (int a = 1; a < cw; ++a) {
            const double key = w[a];
            int b = a - 1;
            while (b >= 0 && w[b] > key) {
                w[b + 1] = w[b];
                --b;
            }
            w[b + 1] = key;
        }
        r.freqs.push_back(w[cw / 2]);
    }
    if (r.freqs.size() < 4) return r;

    // Robustes 2-Means: Start bei +-Median(|f|), dann Zentren neu bilden.
    std::vector<double> mag;
    mag.reserve(r.freqs.size());
    for (double v : r.freqs) mag.push_back(std::abs(v));
    std::sort(mag.begin(), mag.end());
    double sep0 = mag[mag.size() / 2];
    if (!(sep0 > 1e-9)) return r;
    double c0 = -sep0;
    double c1 = sep0;
    std::vector<int> asg(r.freqs.size(), 0);
    for (int it = 0; it < 8; ++it) {
        for (std::size_t k = 0; k < r.freqs.size(); ++k)
            asg[k] = std::abs(r.freqs[k] - c0) <= std::abs(r.freqs[k] - c1) ? 0 : 1;
        double s0 = 0.0, s1 = 0.0;
        long n0 = 0, n1c = 0;
        for (std::size_t k = 0; k < r.freqs.size(); ++k) {
            if (asg[k] == 0) {
                s0 += r.freqs[k];
                ++n0;
            } else {
                s1 += r.freqs[k];
                ++n1c;
            }
        }
        if (n0 == 0 || n1c == 0) return r;
        const double nc0 = s0 / static_cast<double>(n0);
        const double nc1 = s1 / static_cast<double>(n1c);
        if (std::fabs(nc0 - c0) < 1e-12 && std::fabs(nc1 - c1) < 1e-12) {
            c0 = nc0;
            c1 = nc1;
            break;
        }
        c0 = nc0;
        c1 = nc1;
    }
    if (c0 > c1) {
        std::swap(c0, c1);
        for (int& v : asg) v = v == 0 ? 1 : 0;
    }
    r.toneLow = c0;
    r.toneHigh = c1;
    r.deviation = 0.5 * (c1 - c0);
    r.center = 0.5 * (c0 + c1);
    // Streuung je Ton
    double se = 0.0;
    for (std::size_t k = 0; k < r.freqs.size(); ++k) {
        const double c = r.freqs[k] > r.center ? c1 : c0;
        se += (r.freqs[k] - c) * (r.freqs[k] - c);
        r.tone.push_back(r.freqs[k] > r.center ? 1 : 0);
        asg[k] = r.tone.back();
    }
    r.sigma = std::sqrt(se / static_cast<double>(r.freqs.size()));
    r.separationDb = r.sigma > 1e-12
                         ? 20.0 * std::log10(r.deviation / r.sigma)
                         : 200.0;
    r.valid = r.deviation > 0.0;
    return r;
}

// ---------------------------------------------------------------------------
// OFDM-Parameter
// ---------------------------------------------------------------------------
// Die zyklische Praefix-Korrelation liefert die Nutzteillaenge (Lag des
// Peaks) und daraus die CP-Laenge. Die Autokorrelation bei Lag N ist fuer
// CP-OFDM ein einzelner scharfer Peak (die Daten selbst sind unkorreliert;
// nur die Kopie im Praefix traegt bei), kein Plateau. Der normierte Wert
// betraegt dann
//     rho ~= G / (N + G)
// (G Produkte je OFDM-Symbol, n/(N+G) Symbole, bezogen auf die Summe der
// Leistungen) - also G = N * rho / (1 - rho). Der Wert ist damit direkt ein
// CP-Verhaeltnis und bis auf wenige Samples genau.
bool ofdmParams(const std::vector<cd>& y, const ClassifierConfig& cfg,
                OfdmParams* out) {
    const detail::CpEvidence e = detail::cpAutocorrPeak(y, cfg);
    if (e.tau <= 0 || !(e.rho > 0.0) || e.rho >= 0.95) return false;
    out->valid = true;
    out->fftSize = static_cast<std::size_t>(e.tau);
    const double n = static_cast<double>(out->fftSize);
    out->cpLen = static_cast<std::size_t>(
        std::lround(n * e.rho / (1.0 - e.rho)));
    out->symbolPeriod = out->fftSize + out->cpLen;
    out->subcarrierSpacingNorm = 1.0 / n;
    out->cpRatio = out->fftSize > 0
                       ? static_cast<double>(out->cpLen) / n
                       : 0.0;
    out->numSymbols = static_cast<double>(y.size()) /
                      static_cast<double>(out->symbolPeriod > 0
                                              ? out->symbolPeriod
                                              : 1);
    out->cpPeak = e.rho;
    return true;
}

// Traegerphase eines tonartigen Slices am Slice-Anfang: Winkel des
// kohaerenten Mittelwerts nach Entfernung des Resttraegers.
double tonePhaseAtStart(const std::vector<cd>& y, double fResid) {
    cd acc(0.0, 0.0);
    for (std::size_t i = 0; i < y.size(); ++i) {
        const double ph = -2.0 * kPi * fResid * static_cast<double>(i);
        acc += y[i] * cd(std::cos(ph), std::sin(ph));
    }
    return wrapPi(std::atan2(acc.imag(), acc.real()));
}

// Pegel und DC-Anteil eines Pulsfensters. Der DC-Anteil wird bewusst auf
// dem ROHEN IQ-Fenster gemessen (nicht auf dem bandgefilterten Slice):
// extractPulse mischt den Puls auf 0 Hz, der Puls selbst liegt also im
// Slice-Mittelwert. Ein Geraete-DC-Offset erscheint im rohen Fenster als
// Gleichanteil; der Puls traegt dort nur bei, wenn er selbst bei 0 Hz
// liegt (dann ist die Diagnose ohnehin nicht trennbar).
void windowLevel(const std::complex<double>* iq, std::size_t n,
                 std::size_t start, std::size_t len, double* ampRms,
                 double* dcNorm) {
    *ampRms = 0.0;
    *dcNorm = 0.0;
    if (iq == nullptr || len == 0) return;
    if (start >= n) return;
    len = std::min(len, n - start);
    if (len == 0) return;
    cd m(0.0, 0.0);
    double p = 0.0;
    for (std::size_t i = 0; i < len; ++i) {
        const cd v = iq[start + i];
        m += v;
        p += std::norm(v);
    }
    const double dn = static_cast<double>(len);
    m /= dn;
    const double rms = std::sqrt(p / dn);
    *ampRms = rms;
    *dcNorm = rms > 1e-30 ? std::abs(m) / rms : 0.0;
}

}  // namespace

// ---------------------------------------------------------------------------
// Parameter eines erkannten Pulses
// ---------------------------------------------------------------------------
ModulationParams ModulationClassifier::analyzeParameters(
    const std::complex<double>* iq, std::size_t n,
    const PulseResult& pulse) const {
    ModulationParams r;
    r.type = pulse.modulation;
    r.startSample = pulse.startSampleFine;
    r.numSamples = pulse.numSamplesFine;
    r.carrierFreqNorm = wrap01(pulse.centerFreqRefined);
    r.bandwidthNorm = pulse.bandwidthNorm;
    r.snrDb = pulse.snrDb;
    if (iq == nullptr || n == 0) return r;
    if (pulse.modulation == ModulationType::Unknown) return r;
    std::vector<cd> y = extractPulse(iq, n, pulse);
    detail::sanitizeSlice(y);
    if (y.size() < 16) return r;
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
    double ampRms = 0.0, dcNorm = 0.0;
    windowLevel(iq, n, pulse.startSampleFine, pulse.numSamplesFine, &ampRms,
                &dcNorm);
    r.amplitudeRms = ampRms;
    r.powerDb = ampRms > 1e-30 ? 20.0 * std::log10(ampRms) : -300.0;
    r.dcOffsetNorm = dcNorm;
    r.snrSymbolDb = pulse.snrDb;

    const DemodOptions def;

    switch (pulse.modulation) {
        case ModulationType::Unmodulated: {
            // Unmodulierter Traeger: Frequenz aus dem Median der
            // Momentanfrequenz (Resttraeger), Phase aus dem kohaerenten
            // Mittelwert nach Entfernen dieses Resttraegers.
            r.carrierFreqNorm =
                wrap01(pulse.centerFreqRefined + f.residF);
            r.carrierPhaseAtStart = tonePhaseAtStart(y, f.residF);
            r.freqOffsetNorm = f.residF;
            r.order = 1;
            r.bitsPerSymbol = 0;
            r.valid = true;
            break;
        }
        case ModulationType::Chirp: {
            r.chirp = analyzeChirp(iq, n, pulse);
            if (r.chirp.valid) {
                r.carrierFreqNorm = wrap01(r.chirp.centerFreqNorm);
                // Ein Chirp hat keine konstante Traegerphase; gemeldet wird
                // die Mittenfrequenz und die Verschiebung gegen die
                // Bandmitte.
                r.freqOffsetNorm =
                    r.chirp.centerFreqNorm - pulse.centerFreqRefined;
                r.bandwidthNorm = static_cast<float>(r.chirp.bandwidthNorm);
            }
            r.valid = r.chirp.valid;
            break;
        }
        case ModulationType::OFDM: {
            ofdmParams(y, cfg_, &r.ofdm);
            // Eine OFDM-Belegung hat keinen einzelnen Traeger; gemeldet wird
            // die Bandmitte. (Der Median der Momentanfrequenz ist bei einem
            // flaechigen Signal bedeutungslos.)
            r.carrierFreqNorm = wrap01(pulse.centerFreqRefined);
            r.freqOffsetNorm = 0.0;
            r.valid = r.ofdm.valid;
            break;
        }
        case ModulationType::FrankCode: {
            r.frank = analyzeFrank(iq, n, pulse);
            if (r.frank.valid) {
                r.order = r.frank.order;
                r.bitsPerSymbol = 0;
                r.sps = r.frank.chipRateNorm > 0.0
                            ? 1.0 / r.frank.chipRateNorm
                            : 0.0;
                r.symbolRateNorm = r.frank.chipRateNorm;
                r.numSymbols = r.frank.codeLength;
                r.carrierFreqNorm = wrap01(r.frank.centerFreqNorm);
                r.freqOffsetNorm =
                    r.frank.centerFreqNorm - pulse.centerFreqRefined;
                r.bandwidthNorm = static_cast<float>(r.frank.bandwidthNorm);
            }
            r.valid = r.frank.valid;
            break;
        }
        case ModulationType::PCode: {
            r.pcode = analyzePcode(iq, n, pulse);
            if (r.pcode.valid) {
                r.order = r.pcode.order;
                r.bitsPerSymbol = 0;
                r.sps = r.pcode.chipRateNorm > 0.0
                            ? 1.0 / r.pcode.chipRateNorm
                            : 0.0;
                r.symbolRateNorm = r.pcode.chipRateNorm;
                r.numSymbols = r.pcode.codeLength;
                r.carrierFreqNorm = wrap01(r.pcode.centerFreqNorm);
                r.freqOffsetNorm =
                    r.pcode.centerFreqNorm - pulse.centerFreqRefined;
                r.bandwidthNorm = static_cast<float>(r.pcode.bandwidthNorm);
            }
            r.valid = r.pcode.valid;
            break;
        }
        case ModulationType::FSK2: {
            const FskSync s = fskSync(f, cfg_);
            if (s.valid) {
                r.fsk.valid = true;
                r.fsk.sps = s.sps;
                r.fsk.symbolRateNorm = 1.0 / s.sps;
                r.fsk.timingOffset = s.off;
                r.fsk.numSymbols = s.freqs.size();
                r.fsk.toneLowNorm = s.toneLow;
                r.fsk.toneHighNorm = s.toneHigh;
                r.fsk.deviationNorm = s.deviation;
                r.fsk.toneSpacingNorm = 2.0 * s.deviation;
                r.fsk.separationDb = s.separationDb;
                r.sps = s.sps;
                r.symbolRateNorm = 1.0 / s.sps;
                r.timingOffset = s.off;
                r.numSymbols = s.freqs.size();
                r.order = 2;
                r.bitsPerSymbol = 1;
                r.carrierFreqNorm =
                    wrap01(pulse.centerFreqRefined + f.residF + s.center);
                r.freqOffsetNorm = f.residF + s.center;
                r.carrierPhaseAtStart = tonePhaseAtStart(y, f.residF);
                r.merDb = s.separationDb;
                r.snrSymbolDb = s.separationDb;
                r.valid = true;
            }
            break;
        }
        case ModulationType::BarkerCode:
        case ModulationType::BPSK:
        case ModulationType::QPSK:
        case ModulationType::QAM16:
        case ModulationType::QAM64:
        case ModulationType::QAM256: {
            const LinearSync s =
                linearSync(y, f, cfg_, pulse.modulation, def);
            if (s.valid) {
                const double fSym = s.fResSymbol + s.fDriftSymbol;
                const double fPerSample = fSym / s.sps;
                r.sps = s.sps;
                r.symbolRateNorm = 1.0 / s.sps;
                r.timingOffset = s.off;
                r.numSymbols = s.symbols.size();
                r.order = s.con.order;
                r.bitsPerSymbol = s.con.bits;
                r.carrierFreqNorm =
                    wrap01(pulse.centerFreqRefined + fPerSample);
                r.freqOffsetNorm =
                    (pulse.centerFreqRefined + fPerSample) -
                    pulse.centerFreqRefined;
                r.carrierPhaseAtStart =
                    wrapPi(s.phaseConst - 2.0 * kPi * fPerSample * s.off);
                r.evmRmsPercent = 100.0 * s.evm;
                r.merDb = s.merDb;
                r.snrSymbolDb = s.merDb;
                r.iqImbalanceValid = s.iqValid;
                if (s.iqValid) {
                    r.iqGainImbalanceDb = s.gainImbalanceDb;
                    r.iqQuadratureErrorDeg =
                        s.quadratureErrorRad * 180.0 / kPi;
                }
                r.valid = true;
            }
            break;
        }
        default:
            break;
    }

    // Rolloff-Obergrenze aus Bandbreite und Symbolrate: ein RRC-Signal
    // belegt (1+alpha)*Rs, also ist alpha_eff <= bw/Rs - 1 (untere Schranke
    // 0). Nur fuer die linear geformten Konstellationen sinnvoll - FSK,
    // OFDM, Chirp und Radar-Codes haben keinen Rolloff im Sinne der
    // RRC-Formung.
    if ((r.type == ModulationType::BPSK || r.type == ModulationType::QPSK ||
         r.type == ModulationType::QAM16 || r.type == ModulationType::QAM64 ||
         r.type == ModulationType::QAM256 ||
         r.type == ModulationType::BarkerCode) &&
        r.symbolRateNorm > 0.0) {
        r.excessBandwidth = std::max(0.0, static_cast<double>(r.bandwidthNorm) /
                                              r.symbolRateNorm -
                                          1.0);
    }
    return r;
}

ModulationParams ModulationClassifier::analyzeParametersF(
    const std::complex<float>* iq, std::size_t n,
    const PulseResult& pulse) const {
    if (iq == nullptr || n == 0) return ModulationParams{};
    std::vector<std::complex<double>> buf(n);
    for (std::size_t i = 0; i < n; ++i)
        buf[i] = std::complex<double>(static_cast<double>(iq[i].real()),
                                      static_cast<double>(iq[i].imag()));
    return analyzeParameters(buf.data(), buf.size(), pulse);
}

std::vector<ModulationParams> ModulationClassifier::analyzeAll(
    const std::complex<double>* iq, std::size_t n,
    const std::vector<PulseResult>& pulses) const {
    std::vector<ModulationParams> out;
    out.reserve(pulses.size());
    for (const PulseResult& p : pulses)
        out.push_back(analyzeParameters(iq, n, p));
    return out;
}

std::vector<ModulationParams> ModulationClassifier::analyzeAllF(
    const std::complex<float>* iq, std::size_t n,
    const std::vector<PulseResult>& pulses) const {
    std::vector<ModulationParams> out;
    out.reserve(pulses.size());
    for (const PulseResult& p : pulses)
        out.push_back(analyzeParametersF(iq, n, p));
    return out;
}

// ---------------------------------------------------------------------------
// Demodulation
// ---------------------------------------------------------------------------
DemodResult ModulationClassifier::demodulate(const std::complex<double>* iq,
                                             std::size_t n,
                                             const PulseResult& pulse,
                                             const DemodOptions& opts) const {
    DemodResult r;
    r.type = pulse.modulation;
    r.startSample = pulse.startSampleFine;
    r.numSamples = pulse.numSamplesFine;
    r.carrierFreqNorm = wrap01(pulse.centerFreqRefined);
    if (iq == nullptr || n == 0) return r;
    switch (pulse.modulation) {
        case ModulationType::BPSK:
        case ModulationType::QPSK:
        case ModulationType::QAM16:
        case ModulationType::QAM64:
        case ModulationType::QAM256:
        case ModulationType::BarkerCode:
        case ModulationType::FSK2:
            break;
        default:
            return r;
    }
    std::vector<cd> y = extractPulse(iq, n, pulse);
    detail::sanitizeSlice(y);
    if (y.size() < 64) return r;
    {
        double amax = 0.0;
        for (const cd& v : y) amax = std::max(amax, std::abs(v));
        if (amax > 1e100)
            for (cd& v : y) v /= amax;
    }
    const Features f =
        extractFeatures(y, pulse.centerFreqRefined, pulse.bandwidthNorm,
                        pulse.bandBins, pulse.snrDb, pulse.spectralFlatnessDb,
                        cfg_);

    if (pulse.modulation == ModulationType::FSK2) {
        const FskSync s = fskSync(f, cfg_);
        if (!s.valid) return r;
        r.valid = true;
        r.sps = s.sps;
        r.symbolRateNorm = 1.0 / s.sps;
        r.timingOffset = s.off;
        r.order = 2;
        r.bitsPerSymbol = 1;
        r.ambiguityCandidates = 1;
        r.ambiguityStepRad = 0.0;
        r.carrierFreqNorm =
            wrap01(pulse.centerFreqRefined + f.residF + s.center);
        r.carrierPhaseAtStart = tonePhaseAtStart(y, f.residF);
        r.symbolFreqs = s.freqs;
        r.fskTone = s.tone;
        r.symbols.reserve(s.freqs.size());
        for (std::size_t k = 0; k < s.freqs.size(); ++k) {
            const double t = s.tone[k] == 1 ? s.toneHigh : s.toneLow;
            r.symbols.push_back(cd(s.freqs[k] - t, 0.0));
            r.decisions.push_back(cd(0.0, 0.0));
            r.bits.push_back(static_cast<std::uint8_t>(s.tone[k]));
            r.symbolIndex.push_back(s.tone[k]);
        }
        r.merDb = s.separationDb;
        r.snrEstDb = s.separationDb;
        r.evmRmsPercent = 0.0;
        r.confidence = clamp01(1.0 -
                               (s.deviation > 1e-12 ? s.sigma / s.deviation
                                                    : 1.0));
        return r;
    }

    const LinearSync s = linearSync(y, f, cfg_, pulse.modulation, opts);
    if (!s.valid) return r;
    const double fSym = s.fResSymbol + s.fDriftSymbol;
    const double fPerSample = fSym / s.sps;
    r.valid = true;
    r.sps = s.sps;
    r.symbolRateNorm = 1.0 / s.sps;
    r.timingOffset = s.off;
    r.order = s.con.order;
    r.bitsPerSymbol = s.con.bits;
    r.ambiguityCandidates = s.ambiguityCandidates;
    r.ambiguityStepRad = s.ambiguityStep;
    r.ambiguityIndex = s.ambiguityIndex;
    r.carrierFreqNorm = wrap01(pulse.centerFreqRefined + fPerSample);
    r.carrierPhaseAtStart =
        wrapPi(s.phaseConst - 2.0 * kPi * fPerSample * s.off);
    r.symbols = s.symbols;
    r.decisions = s.decisions;
    r.symbolIndex = s.index;
    r.bits.resize(s.index.size() * static_cast<std::size_t>(s.con.bits));
    for (std::size_t k = 0; k < s.index.size(); ++k) {
        s.con.bitsOf(s.index[k],
                     r.bits.data() + k * static_cast<std::size_t>(s.con.bits));
    }
    r.evmRmsPercent = 100.0 * s.evm;
    r.merDb = s.merDb;
    r.snrEstDb = s.merDb;
    r.confidence = s.confidence;
    return r;
}

DemodResult ModulationClassifier::demodulateF(
    const std::complex<float>* iq, std::size_t n, const PulseResult& pulse,
    const DemodOptions& opts) const {
    if (iq == nullptr || n == 0) return DemodResult{};
    std::vector<std::complex<double>> buf(n);
    for (std::size_t i = 0; i < n; ++i)
        buf[i] = std::complex<double>(static_cast<double>(iq[i].real()),
                                      static_cast<double>(iq[i].imag()));
    return demodulate(buf.data(), buf.size(), pulse, opts);
}

// ---------------------------------------------------------------------------
// Textform (Logging, Tutorials)
// ---------------------------------------------------------------------------
std::string toString(const ModulationParams& p) {
    char buf[1024];
    std::snprintf(
        buf, sizeof(buf),
        "%s valid=%d t=[%zu,+%zu) fc=%.6f ph0=%+.3f dF=%+.2e "
        "sps=%.3f Rs=%.6f tau=%.2f M=%d bits/sym=%d sym=%zu "
        "amp=%.4g (%.1f dB) bw=%.4f alpha=%.2f snr=%.1f dB "
        "evm=%.1f %% mer=%.1f dB dc=%.3f iq=%s%.2f dB/%.2f deg",
        toString(p.type), p.valid ? 1 : 0, p.startSample, p.numSamples,
        p.carrierFreqNorm, p.carrierPhaseAtStart, p.freqOffsetNorm, p.sps,
        p.symbolRateNorm, p.timingOffset, p.order, p.bitsPerSymbol,
        p.numSymbols, p.amplitudeRms, p.powerDb,
        static_cast<double>(p.bandwidthNorm), p.excessBandwidth, p.snrDb,
        p.evmRmsPercent, p.merDb, p.dcOffsetNorm,
        p.iqImbalanceValid ? "" : "n/a ", p.iqGainImbalanceDb,
        p.iqQuadratureErrorDeg);
    return std::string(buf);
}

std::string toString(const DemodResult& d) {
    char buf[768];
    std::snprintf(
        buf, sizeof(buf),
        "%s valid=%d sps=%.3f Rs=%.6f tau=%.2f M=%d bits=%zu "
        "bits/sym=%d amb=%d/%d (%.3f rad) fc=%.6f ph0=%+.3f "
        "evm=%.1f %% mer=%.1f dB conf=%.2f",
        toString(d.type), d.valid ? 1 : 0, d.sps, d.symbolRateNorm,
        d.timingOffset, d.order, d.bits.size(), d.bitsPerSymbol,
        d.ambiguityIndex, d.ambiguityCandidates, d.ambiguityStepRad,
        d.carrierFreqNorm, d.carrierPhaseAtStart, d.evmRmsPercent, d.merDb,
        d.confidence);
    return std::string(buf);
}

}  // namespace iqclassify
