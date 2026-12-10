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
//      Augenoeffnung). Kein PLL, kein Clock-Synchronizer -> die Schaetzung
//      hat keinen eigenen Einschwingvorgang, die Symbole am Pulsanfang sind
//      sofort gueltig. Die Einschwingphase des SIGNALS (AGC, Filtergruppe,
//      Synthesizer) wird am Pulsanfang erkannt und verworfen
//      (transientSymbols, siehe Abschnitt "Einschwingphase" unten).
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
//   * OFDM wird vollstaendig demoduliert (CP-Sync, FFT je Symbol, blinde
//     Untertraeger-Entzerrung, Ordnungsschaetzung, Gray-Bits). Die
//     Beladung ist aus dem Puls allein nicht eindeutig bestimmbar; die
//     Kette berichtet deshalb zwei Ambiguitaeten (Drehlage und Orientierung
//     der Frequenzachse) und braucht je Traeger genug OFDM-Symbole fuer die
//     Statistik (siehe ofdmSync und docs/DEMODULATION.md, 4.2).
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
    // Drehlage des Phasenrasters in rad. Bei der linearen Demodulation 0
    // (Punkte auf den Achsen); fuer OFDM-Untertraeger pi/4, weil dort die
    // uebliche QPSK-Konvention die Diagonale ist und das Potenzgesetz die
    // Phase ohnehin nur modulo 2*pi/M liefert.
    double rot = 0.0;
    std::vector<cd> points;

    // Nachster Konstellationspunkt (Maximum-Likelihood bei weissem
    // Gaussrauschen: bei QAM je Zweig der nachste Pegel, bei PSK der
    // nachste Phasenwinkel).
    int nearest(const cd& s) const {
        if (!valid) return -1;
        if (psk) {
            if (!(std::abs(s) > 0.0)) return 0;
            const double step = 2.0 * kPi / static_cast<double>(order);
            long k = std::lround((std::atan2(s.imag(), s.real()) - rot) /
                                 step);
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

// Konstellation fuer eine Ordnung M mit Rasterausrichtung rot (rad). Die
// OFDM-Untertraeger brauchen dieselbe Ordnung wie die linearen Arten, aber
// eine andere Drehlage (pi/4 statt 0), deshalb ist die Ordnung hier der
// Parameter und die Modulationsart nur eine Zuordnung.
Constellation makeOrderConstellation(int m, double rot) {
    Constellation c;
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
        c.rot = rot;
        for (int k = 0; k < m; ++k) {
            const double a = rot + 2.0 * kPi * static_cast<double>(k) /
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

// Konstellation einer Modulationsart (lineare Demodulation, Raster auf den
// Achsen, also rot = 0).
Constellation makeConstellation(ModulationType t) {
    switch (t) {
        case ModulationType::BPSK:
        case ModulationType::BarkerCode: return makeOrderConstellation(2, 0.0);
        case ModulationType::QPSK: return makeOrderConstellation(4, 0.0);
        case ModulationType::QAM16: return makeOrderConstellation(16, 0.0);
        case ModulationType::QAM64: return makeOrderConstellation(64, 0.0);
        case ModulationType::QAM256: return makeOrderConstellation(256, 0.0);
        default: return Constellation{};
    }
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
// Robuste gewichtete Gerade durch (x, e) mit einem Ausreisserausschluss
// ueber die Median-Absolutabweichung. Anders als fitPhaseRamp() ist die
// Stuetzstellenachse frei waehlbar - bei OFDM sind die belegten Untertraeger
// zwei getrennte Bloecke (z. B. -102..-1 und 1..102), und eine Phasenrampe
// ueber der Frequenz ist nur in der Frequenz linear, nicht in der laufenden
// Positionsnummer.
void fitPhaseLine(const std::vector<double>& x, const std::vector<double>& e,
                  const std::vector<double>& w, double outlierRad,
                  double* aOut, double* bOut) {
    const std::size_t n = e.size();
    *aOut = 0.0;
    *bOut = 0.0;
    if (n == 0) return;
    if (n == 1) {
        *aOut = e[0];
        return;
    }
    std::vector<char> keep(n, 1);
    double a = 0.0;
    double b = 0.0;
    for (int pass = 0; pass < 2; ++pass) {
        double sw = 0.0;
        double sx = 0.0;
        double sy = 0.0;
        for (std::size_t k = 0; k < n; ++k) {
            if (!keep[k]) continue;
            sw += w[k];
            sx += w[k] * x[k];
            sy += w[k] * e[k];
        }
        if (sw <= 1e-30) break;
        const double xm = sx / sw;
        const double ym = sy / sw;
        double num = 0.0;
        double den = 0.0;
        for (std::size_t k = 0; k < n; ++k) {
            if (!keep[k]) continue;
            const double dx = x[k] - xm;
            num += w[k] * dx * (e[k] - ym);
            den += w[k] * dx * dx;
        }
        const double slope = den > 1e-30 ? num / den : 0.0;
        a = ym - slope * xm;
        b = slope;
        if (pass == 1) break;
        std::vector<double> res(n, 0.0);
        for (std::size_t k = 0; k < n; ++k)
            res[k] = std::fabs(e[k] - (a + b * x[k]));
        std::vector<double> sorted = res;
        std::sort(sorted.begin(), sorted.end());
        const double mad = sorted[sorted.size() / 2];
        const double thr = std::max(4.0 * 1.4826 * mad, 0.25);
        long kept = 0;
        for (std::size_t k = 0; k < n; ++k) {
            keep[k] = res[k] <= std::max(thr, outlierRad) ? 1 : 0;
            if (keep[k]) ++kept;
        }
        if (kept < 2) break;
    }
    *aOut = a;
    *bOut = b;
}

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
        for (double t = off; t < static_cast<double>(n1) - 1.0;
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
    r.off = bestOff + 0.5;
    // f_inst[i] is the phase increment between samples i and i+1.
    // Report the physical symbol center, not the transition grid.
    if (r.off >= sps) r.off -= sps;

    // Symbolfrequenzen: Median ueber +-1 Sample um die Symbolmitte (robust
    // gegen die Umschaltflanken).
    for (double t = r.off - 0.5; t < static_cast<double>(n1) - 1.0;
         t += sps) {
        const long c = std::lround(t);
        double w[3];
        int cw = 0;
        for (int d = -1; d <= 1; ++d) {
            const long i = c + d;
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

// ---------------------------------------------------------------------------
// OFDM: Feinsynchronisation, Spektrum, blinde Untertraeger-Entzerrung
// ---------------------------------------------------------------------------
// Ein OFDM-Puls traegt keine Symbole im Sinne der Einkanal-Demodulation,
// sondern ein zweidimensionales Raster: je OFDM-Symbol (Zeit) und
// Untertraeger (Frequenz) ein Konstellationspunkt. Die Empfangskette ist
// hier batchweise gerechnet - dieselbe Philosophie wie bei den linearen
// Arten (kein PLL, kein Einschwingvorgang der Schaetzung):
//
//   1. Slice. Fuer OFDM wird der Puls UNGEFILTERT ausgeschnitten
//      (rawPulseSlice). Die Bandmaske von extractPulse ist eine
//      Fensterung im Frequenzbereich und damit eine Faltung im Zeitbereich;
//      sie verletzt die Orthogonalitaet der Traeger an den Bandraendern und
//      verschmiert die CP-Selbstaehnlichkeit (Messung: EVM 16 % mit Maske
//      gegen 0.9 % ohne). OFDM braucht keine Vorauswahl des Bandes - die
//      FFT trennt die Traeger selbst.
//   2. Symboltakt. Die CP-Autokorrelation liefert die Nutzlaenge N exakt,
//      die CP-Laenge G nur auf wenige Samples. Ein daraus fortgeschriebenes
//      Raster laeuft um ein Sample je Symbol weg und verdreht die oberen
//      Traeger um bis zu pi (EVM 31 %). Die Symboldauer wird deshalb
//      GESUCHT: Bewertungsmass ist der Median der normierten
//      CP-Korrelation ueber alle Symbole (siehe ofdmSymbolOffsets).
//   3. Belegung. Welche Traeger belegt sind, ist eine Zweiklassenfrage;
//      entschieden wird sie mit einer Otsu-Schwelle auf den Logarithmen der
//      Bin-Leistungen (unabhaengig von Belegungsdichte und Pegel). Der
//      Bin 0 (DC der Slice-Mitte) bleibt aussen vor.
//   4. Phasenbezug je Traeger aus dem Potenzgesetz: E[Y^4] traegt die
//      vierfache Phase, bei quadratischen Gittern mit einem -pi/4-Bias
//      (E[a^4] ist negativ reell). Die Phase ist damit nur modulo pi/2
//      bekannt; die Entfaltung ueber die Frequenz und ein robuster
//      Geradenfit (Stuetzstellen = vorzeichenbehaftete Traegernummer)
//      reduzieren das auf EINE gemeinsame Drehlage. Genau dieser Schritt
//      macht aus "jeder Traeger einzeln" eine zusammenhaengende Bitfolge.
//   5. Amplitude je Traeger aus der mittleren Leistung (Normierung auf
//      mittlere Leistung 1, passend zur Konstellation).
//   6. Ordnung der Traeger: ohne Piloten nicht eindeutig, weil die Gitter
//      quadratischer QAM ineinander verschachtelt sind. Es gilt das Prinzip
//      der kleinsten erklaerenden Ordnung (4 -> 16 -> 64) mit einer Toleranz,
//      die sich am gemessenen Rauschabstand orientiert.
//   7. Entscheidungsrueckgekoppelte Entzerrung: komplexe Verstaerkung je
//      Traeger (flacher Kanal je Bin) und zusaetzlich eine Phasenrampe JE
//      OFDM-SYMBOL. Der zweite Teil faengt Restzeitfehler im Bereich von
//      Bruchteilen eines Samples ab - im Frequenzbereich ist das eine
//      Rampe, die sich mit dem Traegerindex multipliziert.
//
// Grenzen (bewusst, dokumentiert in docs/DEMODULATION.md):
//   * Die absolute Phasenlage bleibt um k*pi/2 unsicher (BPSK: k*pi); sie
//     wird wie bei den linearen Arten ueber DemodOptions::ambiguityIndex
//     gewaehlt.
//   * Weniger als zwei OFDM-Symbole oder weniger als vier belegte Traeger
//     liefern kein Ergebnis.
//   * Einzelne Traeger unter dem Rauschboden gelten als nicht belegt; sie
//     fehlen dann in der Bitfolge (subcarrierIndex nennt den Traeger).
//   * 64- und 256-QAM sind ohne Piloten nicht unterscheidbar; 256 wird
//     deshalb nur ueber die Option gewaehlt.

// Ungefilterter Puls-Slice (nur Ausschnitt, keine Bandmaske).
std::vector<cd> rawPulseSlice(const std::complex<double>* iq, std::size_t n,
                              const PulseResult& pulse) {
    std::vector<cd> out;
    if (iq == nullptr || n == 0) return out;
    std::size_t s = pulse.startSampleFine;
    std::size_t len = pulse.numSamplesFine;
    if (len == 0 || s >= n) {
        s = pulse.startSample;
        len = pulse.numSamples;
    }
    if (len == 0 || s >= n) return out;
    len = std::min(len, n - s);
    out.assign(iq + s, iq + s + len);
    return out;
}

// Belegte Untertraeger ueber eine Otsu-Schwelle auf den Logarithmen der
// Bin-Leistungen. Ein fester Faktor auf den Median scheitert bei hoher
// Belegung (dann ist der Median selbst Signalpegel und die Schwelle liegt
// ueber dem Maximum). noiseOut erhaelt das Leistungsverhaeltnis
// unbelegte/belegte Traeger - daraus folgt die Rausch-EVM, an der sich die
// Ordnungssuche orientiert.
std::vector<std::size_t> ofdmActiveBins(const std::vector<double>& pw,
                                       std::size_t N, double* noiseOut) {
    if (noiseOut) *noiseOut = 0.0;
    std::vector<std::size_t> act;
    if (N < 3) return act;
    double lo = 1e300;
    double hi = -1e300;
    double maxPw = 0.0;
    for (std::size_t i = 1; i < N; ++i) {
        const double v = std::log10(pw[i] + 1e-30);
        lo = std::min(lo, v);
        hi = std::max(hi, v);
        maxPw = std::max(maxPw, pw[i]);
    }
    double thr = 0.25 * maxPw;
    if (hi - lo > 0.5) {
        const int kBins = 64;
        const double scale = static_cast<double>(kBins - 1) / (hi - lo);
        std::vector<double> hist(static_cast<std::size_t>(kBins), 0.0);
        for (std::size_t i = 1; i < N; ++i) {
            const double v = std::log10(pw[i] + 1e-30);
            int b = static_cast<int>((v - lo) * scale);
            if (b < 0) b = 0;
            if (b >= kBins) b = kBins - 1;
            hist[static_cast<std::size_t>(b)] += 1.0;
        }
        const double total = static_cast<double>(N - 1);
        double sum = 0.0;
        for (int b = 0; b < kBins; ++b)
            sum += static_cast<double>(b) * hist[static_cast<std::size_t>(b)];
        double wB = 0.0;
        double sumB = 0.0;
        double bestVar = -1.0;
        int bestB = -1;
        for (int b = 0; b < kBins; ++b) {
            const double hb = hist[static_cast<std::size_t>(b)];
            wB += hb;
            if (wB <= 0.0) continue;
            const double wF = total - wB;
            if (wF <= 0.0) break;
            sumB += static_cast<double>(b) * hb;
            const double mB = sumB / wB;
            const double mF = (sum - sumB) / wF;
            const double var = wB * wF * (mB - mF) * (mB - mF);
            if (var > bestVar) {
                bestVar = var;
                bestB = b;
            }
        }
        if (bestB >= 0) {
            const double tLog = lo + (static_cast<double>(bestB) + 0.5) / scale;
            thr = std::pow(10.0, tLog);
            for (std::size_t i = 1; i < N; ++i)
                if (std::log10(pw[i] + 1e-30) > tLog) act.push_back(i);
            if (act.size() < 4 || act.size() > (N - 1) * 95 / 100) {
                act.clear();
                thr = 0.25 * maxPw;
            }
        }
    }
    if (act.empty()) {
        for (std::size_t i = 1; i < N; ++i)
            if (pw[i] > thr) act.push_back(i);
    }
    if (noiseOut && !act.empty()) {
        double pn = 0.0;
        double ps = 0.0;
        std::size_t nn = 0;
        std::size_t ns = 0;
        for (std::size_t i = 1; i < N; ++i) {
            if (pw[i] > thr) {
                ps += pw[i];
                ++ns;
            } else {
                pn += pw[i];
                ++nn;
            }
        }
        if (ns > 0 && nn > 0 && ps > 1e-30) {
            const double noiseMean = pn / static_cast<double>(nn);
            const double sigMean = ps / static_cast<double>(ns);
            if (sigMean > 1e-30) *noiseOut = std::sqrt(noiseMean / sigMean);
        }
    }
    return act;
}

// Symbolanfaenge (Slice-Samples) der OFDM-Symbole.
//
// N ist exakt (Autokorrelations-Lag), G nur auf wenige Samples genau. Statt
// P = N + G zu uebernehmen, wird P gesucht:
//
//   * Fuer jeden Kandidaten P wird der Rasteranfang aus dem ERSTEN Symbol
//     bestimmt (Maximum der normierten CP-Korrelation ueber alle Versaetze).
//   * Bewertet wird der MEDIAN der normierten CP-Korrelation ueber alle
//     Symbole: ein falsches Raster trifft die ersten Symbole noch und
//     verliert dann mit jedem Symbol - der Median bricht bei jedem Fehler
//     ein, waehrend eine Summe oder ein Einzelwert ihn nicht sieht.
//   * Nur die wahre, ganzzahlige Symboldauer haelt alle Symbole gleichzeitig
//     im Raster. Sie ist ganzzahlig, weil N und G Sample-Zahlen sind.
//
// Rueckgabe: Anfangssample je Symbol (aequidistant), Symbole ohne Leistung
// (Stille am Slice-Rand) entfallen.
std::vector<std::size_t> ofdmSymbolOffsets(const std::vector<cd>& y,
                                          std::size_t N, std::size_t G,
                                          std::size_t P) {
    std::vector<std::size_t> out;
    if (P <= N || y.size() < 2 * N + G) return out;
    const std::size_t last = y.size() - N - G;

    // Normierte CP-Korrelation eines Fensters.
    const auto cpNorm = [&](std::size_t b, std::size_t g) {
        cd c(0.0, 0.0);
        double pw = 0.0;
        for (std::size_t i = 0; i < g; ++i) {
            c += y[b + i] * std::conj(y[b + i + N]);
            pw += std::norm(y[b + i]);
        }
        return pw > 1e-30 ? std::abs(c) / pw : 0.0;
    };

    const std::size_t pLo = N + 4;
    const std::size_t pHi = std::min(N + G + 16, y.size() / 2);
    std::size_t bestP = 0;
    std::size_t bestStart = 0;
    double bestScore = -1.0;
    for (std::size_t p = pLo; p <= pHi; ++p) {
        const std::size_t g = std::min(p > N ? p - N : G, G + 16);
        if (g == 0) continue;
        if (p + N + g > y.size()) break;
        // Rasteranfang aus dem ersten Symbol
        std::size_t o = 0;
        double oBest = -1.0;
        for (std::size_t oc = 0; oc < p; ++oc) {
            if (oc + N + g > y.size()) break;
            const double v = cpNorm(oc, g);
            if (v > oBest) {
                oBest = v;
                o = oc;
            }
        }
        if (!(oBest > 0.0)) continue;
        // Median der normierten Korrelation ueber alle Symbole
        std::vector<double> vals;
        for (std::size_t b = o; b + N + g <= y.size(); b += p) {
            double pw = 0.0;
            for (std::size_t i = 0; i < N; ++i) pw += std::norm(y[b + i]);
            pw /= static_cast<double>(N);
            if (pw <= 1e-30) continue;
            vals.push_back(cpNorm(b, g));
        }
        if (vals.size() < 2) continue;
        std::sort(vals.begin(), vals.end());
        const double med = vals[vals.size() / 2];
        if (med > bestScore) {
            bestScore = med;
            bestP = p;
            bestStart = o;
        }
    }
    if (bestP == 0 || !(bestScore > 0.0)) return out;
    const std::size_t g = bestP > N ? bestP - N : G;

    // Raster, Symbole ohne Leistung verwerfen (Stille/Teilfenster).
    std::vector<std::size_t> cand;
    std::vector<double> power;
    for (std::size_t s = 0;; ++s) {
        const std::size_t b = bestStart + s * bestP;
        if (b > last) break;
        double pw = 0.0;
        for (std::size_t i = 0; i < N; ++i) pw += std::norm(y[b + i]);
        cand.push_back(b);
        power.push_back(pw / static_cast<double>(N));
    }
    if (cand.size() < 2) return out;
    std::vector<double> sorted = power;
    std::sort(sorted.begin(), sorted.end());
    const double med = sorted[sorted.size() / 2];
    if (!(med > 1e-30)) return out;
    for (std::size_t s = 0; s < cand.size(); ++s)
        if (power[s] > 0.25 * med) out.push_back(cand[s]);
    (void)g;
    return out;
}

// Ein entschiedenes OFDM-Raster (symbolweise, Traeger aufsteigend).
struct OfdmGrid {
    std::vector<cd> sym;
    std::vector<int> idx;
    double evm = 0.0;
};

// Entscheidung mit entscheidungsrueckgekoppelter Entzerrung:
//   (1) komplexe Verstaerkung je Untertraeger (flacher Kanal je Bin),
//   (2) Phasenrampe je OFDM-Symbol ueber der Frequenz (Restzeitfehler),
//   (3) neue Entscheidungen.
// xBins sind die vorzeichenbehafteten Traegernummern (Stuetzstellen).
OfdmGrid ofdmDecide(const std::vector<cd>& z, std::size_t S, std::size_t m,
                    const Constellation& con, int iters,
                    const std::vector<double>& xBins,
                    const std::vector<double>& bootScale) {
    OfdmGrid g;
    g.sym = z;
    if (!bootScale.empty()) {
        // Erste Entscheidung mit dem GLOBALEN Amplitudenmassstab: der
        // traegerweise RMS-Wert schwankt bei wenigen Symbolen je Traeger um
        // einige Prozent (64-QAM: ~5 %), und ein QAM-Gitter ist nicht
        // skalierungsinvariant - die inneren Punkte springen dann eine Stufe
        // weiter (gemessen: 70 % Fehlentscheidungen bei EVM 12 %). Der
        // Median ueber alle Traeger ist dagegen auf ~1 % genau.
        for (std::size_t s = 0; s < S; ++s)
            for (std::size_t b = 0; b < m; ++b)
                g.sym[s * m + b] *= bootScale[b];
    }
    g.idx.assign(z.size(), 0);
    for (std::size_t k = 0; k < g.sym.size(); ++k)
        g.idx[k] = con.nearest(g.sym[k]);
    std::vector<cd> col;
    std::vector<int> colIdx;
    col.reserve(S);
    colIdx.reserve(S);
    std::vector<double> e(m, 0.0);
    std::vector<double> w(m, 0.0);
    for (int it = 0; it < iters; ++it) {
        for (std::size_t b = 0; b < m; ++b) {
            col.clear();
            colIdx.clear();
            for (std::size_t s = 0; s < S; ++s) {
                col.push_back(g.sym[s * m + b]);
                colIdx.push_back(g.idx[s * m + b]);
            }
            const cd a = leastSquaresGain(col, colIdx, con);
            const double am = std::abs(a);
            if (!(am > 1e-12)) continue;
            for (std::size_t s = 0; s < S; ++s) g.sym[s * m + b] /= a;
        }
        for (std::size_t s = 0; s < S; ++s) {
            // (2a) Verstaerkung je OFDM-Symbol (reell, Least Squares ueber
            //      alle Traeger): faengt eine symbolweise Pegelschwankung ab
            //      (AGC-Nachfuehrung bzw. per-Symbol-Normierung im Sender).
            //      Ohne diesen Schritt bleibt bei 64-QAM ein Pegelfehler von
            //      wenigen Prozent stehen, und ein QAM-Gitter ist nicht
            //      skalierungsinvariant (Messung: 68 % Fehlentscheidungen bei
            //      nur 12 % EVM).
            double num = 0.0;
            double den = 0.0;
            for (std::size_t b = 0; b < m; ++b) {
                const cd d = con.points[static_cast<std::size_t>(
                    g.idx[s * m + b])];
                const cd u = g.sym[s * m + b] * std::conj(d);
                num += u.real();
                den += std::norm(d);
            }
            if (den > 1e-30) {
                const double gain = num / den;
                if (gain > 1e-12) {
                    const double k = 1.0 / gain;
                    for (std::size_t b = 0; b < m; ++b) g.sym[s * m + b] *= k;
                }
            }
            // (2b) Restphase und Rest-Timing je Symbol: beides ist eine
            //      Gerade ueber der Frequenz (konstante Phase + Zeitversatz),
            //      also wird je Symbol eine Phasenrampe robust gefittet.
            for (std::size_t b = 0; b < m; ++b) {
                const cd d = con.points[static_cast<std::size_t>(
                    g.idx[s * m + b])];
                const cd u = g.sym[s * m + b] * std::conj(d);
                e[b] = std::atan2(u.imag(), u.real());
                w[b] = std::norm(d);
            }
            double phi0 = 0.0;
            double slope = 0.0;
            fitPhaseLine(xBins, e, w, 0.6, &phi0, &slope);
            if (!std::isfinite(phi0) || !std::isfinite(slope)) continue;
            if (std::fabs(phi0) < 1e-7 && std::fabs(slope) < 1e-12) continue;
            for (std::size_t b = 0; b < m; ++b) {
                const double ph = phi0 + slope * xBins[b];
                g.sym[s * m + b] *= cd(std::cos(-ph), std::sin(-ph));
            }
        }
        bool changed = false;
        for (std::size_t k = 0; k < g.sym.size(); ++k) {
            const int i = con.nearest(g.sym[k]);
            if (i != g.idx[k]) changed = true;
            g.idx[k] = i;
        }
        if (!changed && it > 0) break;
    }
    double se = 0.0;
    double sp = 0.0;
    for (std::size_t k = 0; k < g.sym.size(); ++k) {
        const cd d = con.points[static_cast<std::size_t>(g.idx[k])];
        se += std::norm(g.sym[k] - d);
        sp += std::norm(d);
    }
    g.evm = sp > 1e-30 ? std::sqrt(se / sp) : 0.0;
    return g;
}

// Einschwingphase (Settling): Implementierung im Abschnitt "Einschwingphase
// (Settling) am Pulsanfang" weiter unten - hier nur die Vorausdeklaration,
// weil ofdmSync die Zeilen bereits am Anfang verwerfen muss.
std::size_t settleSymbolCount(const std::vector<double>& pw);
std::vector<double> ofdmRowPowers(const std::vector<cd>& y,
                                  const std::vector<std::size_t>& starts,
                                  std::size_t nfft);

// Ergebnis der OFDM-Demodulation.
struct OfdmSync {
    bool valid = false;
    Constellation con;
    std::size_t fftSize = 0;
    std::size_t cpLen = 0;
    std::size_t period = 0;
    std::size_t off = 0;
    std::size_t numSymbols = 0;
    // Verworfene Einschwingzeilen am Anfang (ganze OFDM-Symbole).
    std::size_t transientRows = 0;
    std::vector<int> bins;
    std::vector<int> binOf;
    std::vector<cd> symbols;
    std::vector<cd> decisions;
    std::vector<int> index;
    double phaseOffset = 0.0;
    double phasePerBin = 0.0;
    double noiseEvm = 0.0;
    double evm = 0.0;
    double merDb = 0.0;
    double confidence = 0.0;
    int ambiguityCandidates = 1;
    int ambiguityIndex = 0;
    double ambiguityStep = 0.0;
};

// Toleranz der Ordnungssuche, wenn der Rauschabstand keine groessere
// zulaesst (13 % EVM entsprechen ~17.7 dB SNR).
const double kOfdmOrderTol = 0.13;

OfdmSync ofdmSync(const std::vector<cd>& y, const ClassifierConfig& cfg,
                  const DemodOptions& opts) {
    OfdmSync r;
    OfdmParams of;
    if (!ofdmParams(y, cfg, &of)) return r;
    const std::size_t N = of.fftSize;
    const std::size_t G = of.cpLen;
    if (N < 32 || G == 0 || G >= N) return r;
    const std::size_t P = N + G;
    if (y.size() < 2 * N) return r;

    std::vector<std::size_t> starts = ofdmSymbolOffsets(y, N, G, P);
    std::size_t S = starts.size();
    if (S < 2) return r;

    // ---- Einschwingphase am Pulsanfang
    //
    // Ein realer Puls schwingt ein (AGC, Filtergruppe, Synthesizer), bevor er
    // Nutzdaten traegt. Bei OFDM schalten alle Untertraeger gemeinsam, die
    // Einschwingphase ist deshalb eine ganze Zahl von OFDM-Symbolen ("Zeilen")
    // - verworfen wird zeilenweise. Gemessen wird die Energie des Nutzteils
    // im Zeitbereich (ofdmRowPowers), also VOR jeder Entzerrung: ofdmDecide
    // regelt die Verstaerkung je Zeile nach und wuerde den Einbruch sonst
    // herausrechnen. Wichtig ist das auch fuer die Ordnungssuche weiter unten -
    // eine mitverrechnete Einschwingphase hebt die EVM so weit an, dass QPSK
    // als 16-QAM "erklaert" wird (gemessen: eine Rampe ueber vier Zeilen bei
    // 25 dB ergab Ordnung 16 statt 4 und damit lauter falsche Bits).
    if (opts.detectTransient) {
        const std::size_t k0 =
            settleSymbolCount(ofdmRowPowers(y, starts, N));
        if (k0 > 0 && k0 < S) {
            starts.erase(starts.begin(),
                         starts.begin() + static_cast<std::ptrdiff_t>(k0));
            S = starts.size();
            r.transientRows = k0;
            if (S < 2) return r;
        }
    }

    // ---- Spektren der OFDM-Symbole (CP entfernt)
    std::vector<cd> Y(S * N);
    {
        std::vector<cd> buf(N);
        for (std::size_t s = 0; s < S; ++s) {
            for (std::size_t i = 0; i < N; ++i) buf[i] = y[starts[s] + i];
            detail::fftInPlace(buf, false);
            for (std::size_t i = 0; i < N; ++i) Y[s * N + i] = buf[i];
        }
    }

    // ---- Belegte Untertraeger
    std::vector<double> pw(N, 0.0);
    for (std::size_t i = 0; i < N; ++i) {
        double acc = 0.0;
        for (std::size_t s = 0; s < S; ++s) acc += std::norm(Y[s * N + i]);
        pw[i] = acc / static_cast<double>(S);
    }
    double noiseEvm = 0.0;
    const std::vector<std::size_t> act = ofdmActiveBins(pw, N, &noiseEvm);
    if (act.size() < 4) return r;
    r.noiseEvm = noiseEvm;

    // Belegung in Frequenzreihenfolge (vorzeichenbehaftet) sortieren: die
    // Phasenrampe und die Entfaltung laufen ueber die Frequenz, nicht ueber
    // den unsignierten Bin-Index.
    std::vector<std::size_t> ord(act.size());
    for (std::size_t j = 0; j < ord.size(); ++j) ord[j] = j;
    const auto signedBin = [N](std::size_t i) {
        return i * 2 > N ? static_cast<double>(i) - static_cast<double>(N)
                         : static_cast<double>(i);
    };
    std::sort(ord.begin(), ord.end(), [&](std::size_t a, std::size_t b) {
        return signedBin(act[a]) < signedBin(act[b]);
    });
    std::vector<double> xBins(act.size());
    for (std::size_t j = 0; j < ord.size(); ++j)
        xBins[j] = signedBin(act[ord[j]]);

    // ---- Phasenbezug je Traeger (Potenzgesetz) + Entfaltung + Geradenfit
    const int wanted = (opts.ofdmSubcarrierOrder == 4 ||
                        opts.ofdmSubcarrierOrder == 16 ||
                        opts.ofdmSubcarrierOrder == 64)
                           ? opts.ofdmSubcarrierOrder
                           : 0;
    std::vector<double> ph(act.size(), 0.0);
    std::vector<double> amp(act.size(), 0.0);
    std::vector<double> wgt(act.size(), 0.0);
    for (std::size_t j = 0; j < act.size(); ++j) {
        const std::size_t i = act[ord[j]];
        cd acc(0.0, 0.0);
        for (std::size_t s = 0; s < S; ++s) {
            const cd t = Y[s * N + i];
            acc += (t * t) * (t * t);
        }
        amp[j] = std::sqrt(pw[i]);
        ph[j] = wrapPi(std::atan2(acc.imag(), acc.real()) / 4.0 - kPi / 4.0);
        wgt[j] = pw[i];
    }
    const double step = kPi / 2.0;
    for (std::size_t j = 1; j < ph.size(); ++j) {
        const double d = ph[j] - ph[j - 1];
        ph[j] -= std::lround(d / step) * step;
    }
    double phi0 = 0.0;
    double slope = 0.0;
    fitPhaseLine(xBins, ph, wgt, opts.outlierRad, &phi0, &slope);
    if (!std::isfinite(phi0) || !std::isfinite(slope)) return r;

    // ---- Entzerrung
    std::vector<cd> z(S * act.size());
    for (std::size_t s = 0; s < S; ++s) {
        for (std::size_t j = 0; j < act.size(); ++j) {
            const double pj = phi0 + slope * xBins[j];
            const cd e(std::cos(-pj), std::sin(-pj));
            const double a = amp[j] > 1e-30 ? amp[j] : 1.0;
            z[s * act.size() + j] = Y[s * N + act[ord[j]]] * e / a;
        }
    }

    // Globaler Amplitudenmassstab fuer die ersten Entscheidungen: Median der
    // traegerweisen Amplituden (robust gegen Traeger mit Einbruechen).
    std::vector<double> bootScale(act.size(), 1.0);
    {
        std::vector<double> sortedAmp = amp;
        std::sort(sortedAmp.begin(), sortedAmp.end());
        const double medAmp = sortedAmp[sortedAmp.size() / 2];
        if (medAmp > 1e-30)
            for (std::size_t j = 0; j < amp.size(); ++j)
                bootScale[j] = amp[j] / medAmp;
    }

    // ---- Ordnung: kleinste erklaerende Ordnung, Toleranz aus dem Rauschen
    // Drehlage: OFDM-QPSK liegt auf der Diagonale (pi/4), quadratische QAM
    // auf den Achsen (0). Das Potenzgesetz liefert die Phase in beiden
    // Faellen modulo pi/2 mit demselben -pi/4-Bias (E[a^4] ist negativ
    // reell); nur das Gitter selbst sitzt anders.
    const auto makeCon = [](int m) {
        return makeOrderConstellation(m, m == 4 ? kPi / 4.0 : 0.0);
    };
    int order = wanted;
    if (order == 0) {
        const double tol = std::max(kOfdmOrderTol, 2.5 * noiseEvm);
        int chosen = 0;
        double bestEvm = 1e300;
        for (int m : {4, 16, 64}) {
            const OfdmGrid g = ofdmDecide(z, S, act.size(), makeCon(m), 3, xBins, bootScale);
            if (g.evm <= tol) {
                chosen = m;
                break;
            }
            if (g.evm < bestEvm) {
                bestEvm = g.evm;
                chosen = m;
            }
        }
        order = chosen;
    }
    if (order == 0) return r;
    r.con = makeCon(order);
    if (!r.con.valid) return r;

    // ---- Ambiguitaet: Drehlage der Konstellation UND Orientierung der
    // Frequenzachse.
    //
    // Die Phasenlage ist um k*pi/2 unsicher (Symmetrie des Gitters) - das
    // kennt man von den linearen Arten. Bei OFDM kommt eine zweite,
    // strukturelle Ambiguitaet hinzu: die blinde Entzerrung kann "Signal"
    // und "gespiegeltes Spektrum" (konjugiert komplex) nicht unterscheiden,
    // weil beide dieselbe Statistik haben (das Gitter ist
    // konjugationssymmetrisch, die CP-Korrelation ebenfalls). Ein Sender
    // loest das mit Piloten oder einer Praeambel; hier wird die
    // Orientierung deshalb BERICHETET und ueber ambiguityIndex gewaehlt -
    // Kandidaten 0..rot-1 ohne, rot..2*rot-1 mit Konjugation.
    {
        const int rotCand = r.con.ambiguityCandidates();
        const int cand = 2 * rotCand;
        r.ambiguityCandidates = cand;
        r.ambiguityStep = r.con.ambiguityStep();
        std::vector<cd> rot(z.size());
        int bestC = 0;
        double bestScore = -1e300;
        for (int c = 0; c < rotCand; ++c) {
            const double ang = -static_cast<double>(c) * r.ambiguityStep;
            const cd e(std::cos(ang), std::sin(ang));
            for (std::size_t k = 0; k < z.size(); ++k) rot[k] = z[k] * e;
            const double sc = gridFitScore(rot, r.con);
            if (sc > bestScore) {
                bestScore = sc;
                bestC = c;
            }
        }
        const int ambIdx = ((opts.ambiguityIndex % cand) + cand) % cand;
        r.ambiguityIndex = ambIdx;
        const bool mirror = ambIdx >= rotCand;
        const int rotIdx = ambIdx % rotCand;
        if (mirror)
            for (cd& v : z) v = std::conj(v);
        const double ang =
            (static_cast<double>(rotIdx) - static_cast<double>(bestC)) *
            r.ambiguityStep;
        if (ang != 0.0) {
            const cd e(std::cos(ang), std::sin(ang));
            for (cd& v : z) v *= e;
        }
    }

    // ---- Endentscheidung
    const OfdmGrid g = ofdmDecide(z, S, act.size(), r.con, 4, xBins, bootScale);
    r.symbols = g.sym;
    r.index = g.idx;
    r.decisions.resize(g.idx.size());
    r.binOf.reserve(g.idx.size());
    r.bins.clear();
    r.bins.reserve(act.size());
    for (std::size_t j = 0; j < ord.size(); ++j)
        r.bins.push_back(static_cast<int>(signedBin(act[ord[j]])));
    for (std::size_t k = 0; k < g.idx.size(); ++k) {
        r.decisions[k] = r.con.points[static_cast<std::size_t>(g.idx[k])];
        r.binOf.push_back(r.bins[k % r.bins.size()]);
    }
    r.evm = g.evm;
    r.merDb = r.evm > 1e-12 ? -20.0 * std::log10(r.evm) : 200.0;
    r.confidence = clamp01(1.0 - r.evm);
    r.fftSize = N;
    r.cpLen = P > N ? P - N : G;
    r.period = P > N && S > 1 ? starts[1] - starts[0] : P;
    r.off = starts.front();
    r.numSymbols = S;
    r.phaseOffset = wrapPi(phi0);
    r.phasePerBin = slope;
    r.valid = true;
    return r;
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

// ---------------------------------------------------------------------------
// Einschwingphase (Settling) am Pulsanfang
// ---------------------------------------------------------------------------
// Ein realer Puls beginnt nicht mit Nutzdaten: AGC, Filtergruppe und
// Synthesizer/PLL schwingen ein. In dieser Zeit ist die Huellkurve kleiner
// (AGC-Regelung), die Frequenz laeuft noch (abklingender Resttraeger), und
// die ersten Symbole sind nicht entscheidbar. Diese Annahme ist die
// Voreinstellung des Demodulators: die Einschwingphase gehoert zum Puls,
// aber nicht zum Nutzsignal. Die betroffenen Symbole werden deshalb nicht
// geliefert, sondern in DemodResult::transientSymbols gezaehlt; die
// gelieferten Symbole/Bits beginnen am ersten eingeschwungenen Symbol.
// Es ist dieselbe Aussage in ModulationParams::transientSymbols, damit
// Parameter und Demodulation nie widersprechen.
//
// Gemessen wird die mittlere Leistung je Symbolintervall des Slices, also die
// Huellkurve - nicht etwa die entschiedenen Symbole. Das ist Absicht: eine
// Entscheidung setzt einen korrekten Pegel schon voraus, und bei QAM haengt
// die Symbolleistung vom gesendeten Punkt ab (16-QAM: innen 0.2, aussen 1.8).
// Beides macht den Symbolbereich als Pegelmass unbrauchbar (gemessen: bei
// 16-QAM mit einer Rampe ueber 14 Symbole lieferte die Verstaerkung gegen die
// eigene Entscheidung am Anfang Werte von 0.6 bis 1.8, weil ein zu klein
// empfangenes Symbol auf einen inneren Punkt entschieden wird).
//
// Die Huellkurve EINER linear geformten Konstellation schwankt je Symbol um
// bis zu 50 % (die RRC-Form hat innerhalb eines Symbols Nulldurchgaenge, und
// die Symbolgrenzen fallen nicht mit ihren Extrema zusammen). Deshalb wird
// ueber drei Symbole geglaettet und die Entscheidung zusaetzlich gegen die
// gemessene Schwankung abgesichert (siehe settleSymbolCount).
//
// Erster Schritt: mittlere Leistung je Symbolintervall (Gitter aus
// Abtastphase und Symboltakt). Intervalle ausserhalb des Slices zaehlen nicht.
std::vector<double> sliceRowPowers(const std::vector<cd>& y, double off,
                                   double sps, std::size_t count) {
    std::vector<double> pw(count, 0.0);
    if (!(sps > 0.5)) return pw;
    const double n = static_cast<double>(y.size());
    for (std::size_t k = 0; k < count; ++k) {
        const double p0 = off + static_cast<double>(k) * sps;
        const double p1 = p0 + sps;
        double acc = 0.0;
        std::size_t cnt = 0;
        for (double p = p0; p < p1; p += 1.0) {
            const double ip = std::floor(p + 0.5);
            if (ip < 0.0 || ip >= n) continue;
            acc += std::norm(y[static_cast<std::size_t>(ip)]);
            ++cnt;
        }
        pw[k] = cnt ? acc / static_cast<double>(cnt) : 0.0;
    }
    return pw;
}

// Mittlere Leistung je OFDM-Symbol im ZEITBEREICH (Nutzteil ohne CP).
//
// Fuer OFDM ist die Zeile das Analogon zum Symbol: alle Untertraeger eines
// OFDM-Symbols schalten gemeinsam ein und aus. Wegen der vielen belegten
// Untertraeger ist dieses Mass von selbst glatt (Schwankung im
// Prozentbereich), anders als bei einer einzelnen linear geformten
// Konstellation - die Glaettung in settleSymbolCount schadet hier nicht.
std::vector<double> ofdmRowPowers(const std::vector<cd>& y,
                                  const std::vector<std::size_t>& starts,
                                  std::size_t nfft) {
    std::vector<double> pw(starts.size(), 0.0);
    if (nfft == 0) return pw;
    for (std::size_t s = 0; s < starts.size(); ++s) {
        const std::size_t p0 = starts[s];
        if (p0 >= y.size()) break;
        const std::size_t len = std::min(nfft, y.size() - p0);
        double acc = 0.0;
        for (std::size_t i = 0; i < len; ++i) acc += std::norm(y[p0 + i]);
        pw[s] = len ? acc / static_cast<double>(len) : 0.0;
    }
    return pw;
}

// Entscheidet anhand der Leistungsfolge, wie viele Symbole am Pulsanfang zur
// Einschwingphase gehoeren. Drei Bedingungen:
//
//  1. Glaettung ueber drei Symbole (gleitendes Mittel): nimmt die
//     Datenabhaengigkeit der Huellkurve heraus, ohne die Flanke zu verwischen.
//  2. Es muss ein Einbruch vorliegen, der GROESSER ist als die Schwankung des
//     eingeschwungenen Teils: das Mittel der ersten m Symbole muss um mehr als
//     max(25 % der Referenz, 3 sigma/sqrt(m)) unter der Referenz liegen
//     (sigma = 1.4826*MAD der mittleren Haelfte, m = count/20, mindestens 2).
//     Ein Puls, der auf vollem Pegel beginnt, wird damit NIE beschnitten.
//     Ohne diesen Rauschbezug waere die Entscheidung bei einer einzelnen
//     linearen Konstellation reines Wuerfeln (gemessen: ein fehlerfreier
//     BPSK-Puls verlor mit einer festen Schwelle drei Symbole).
//  3. Ab dem ersten Symbolpaar mit mindestens 90 % der Referenzleistung
//     (-0.5 dB) gilt der Puls als eingeschwungen. Bewusst deutlich ueber
//     "gerade eben entscheidbar" (das waeren ca. 50 %): ein Symbol knapp
//     unter Vollpegel ist meist noch entscheidbar, aber bei hohen
//     QAM-Ordnungen ruecken die Entscheidergrenzen sichtbar naeher, und die
//     Einschwingphase soll gar nicht erst in die Bitfolge geraten.
//
// Referenz ist der Median der mittleren Haelfte (robust gegen Rand und gegen
// die Einschwingphase selbst). Verworfen wird hoechstens ein Viertel des
// Pulses: ein zu grosser Schnitt waere schlimmer als ein unsauberes erstes
// Symbol, deshalb lieber gar nichts verwerfen.
std::size_t settleSymbolCount(const std::vector<double>& pwIn) {
    const std::size_t count = pwIn.size();
    if (count < 6) return 0;
    std::vector<double> pw(count, 0.0);
    for (std::size_t k = 0; k < count; ++k) {
        const std::size_t a = k > 0 ? k - 1 : 0;
        const std::size_t b = k + 1 < count ? k + 1 : count - 1;
        pw[k] = (pwIn[a] + pwIn[k] + pwIn[b]) / 3.0;
    }
    std::vector<double> mid;
    const std::size_t lo = count / 4;
    const std::size_t hi = count - count / 4;
    for (std::size_t k = lo; k < hi; ++k) mid.push_back(pw[k]);
    if (mid.size() < 3) return 0;
    std::sort(mid.begin(), mid.end());
    const double ref = mid[mid.size() / 2];
    if (!(ref > 1e-30) || !std::isfinite(ref)) return 0;
    // Bedingung 2: Einbruch gross genug?
    const std::size_t m0 = count / 20;
    const std::size_t m = std::max<std::size_t>(2, std::min<std::size_t>(8, m0));
    double begin = 0.0;
    for (std::size_t k = 0; k < m; ++k) begin += pw[k];
    begin /= static_cast<double>(m);
    std::vector<double> dev(mid.size());
    for (std::size_t k = 0; k < mid.size(); ++k) dev[k] = std::fabs(mid[k] - ref);
    std::sort(dev.begin(), dev.end());
    const double sigma = 1.4826 * dev[dev.size() / 2];
    const double margin =
        std::max(0.25 * ref, 3.0 * sigma / std::sqrt(static_cast<double>(m)));
    if (!(ref - begin > margin)) return 0;
    // Bedingung 3: erstes Symbolpaar auf Einschwingpegel
    const double thr = 0.9 * ref;
    std::size_t k0 = 0;
    for (std::size_t k = 0; k + 1 < count; ++k) {
        if (pw[k] >= thr && pw[k + 1] >= thr) {
            k0 = k;
            break;
        }
    }
    if (k0 > count / 4) return 0;
    return k0;
}

// Verwirft die Einschwingphase aus einem Demodulationsergebnis und setzt die
// Meldefelder. Die Qualitaetsmasse werden dabei auf den NUTZDATEN neu
// berechnet (die Einschwingphase soll die EVM nicht verfaelschen).
void trimTransient(DemodResult& r, std::size_t k) {
    if (k == 0) return;
    if (k >= r.symbols.size()) return;
    r.transientSymbols = k;
    r.transientSamples = static_cast<std::size_t>(
        std::lround(static_cast<double>(k) * (r.sps > 0.0 ? r.sps : 0.0)));
    r.symbols.erase(r.symbols.begin(),
                    r.symbols.begin() + static_cast<std::ptrdiff_t>(k));
    if (r.decisions.size() >= k)
        r.decisions.erase(r.decisions.begin(),
                          r.decisions.begin() + static_cast<std::ptrdiff_t>(k));
    if (r.symbolIndex.size() >= k)
        r.symbolIndex.erase(r.symbolIndex.begin(),
                            r.symbolIndex.begin() + static_cast<std::ptrdiff_t>(k));
    const std::size_t bs = static_cast<std::size_t>(
        r.bitsPerSymbol > 0 ? r.bitsPerSymbol : 0);
    if (bs > 0 && r.bits.size() >= k * bs)
        r.bits.erase(r.bits.begin(),
                     r.bits.begin() + static_cast<std::ptrdiff_t>(k * bs));
    // EVM/MER auf den Nutzdaten neu rechnen (die Einschwingphase soll die
    // Qualitaetsmasse nicht verfaelschen).
    if (!r.symbols.empty() && r.decisions.size() == r.symbols.size()) {
        double se = 0.0;
        double sp = 0.0;
        for (std::size_t i = 0; i < r.symbols.size(); ++i) {
            se += std::norm(r.symbols[i] - r.decisions[i]);
            sp += std::norm(r.decisions[i]);
        }
        const double evm = sp > 1e-30 ? std::sqrt(se / sp) : 0.0;
        r.evmRmsPercent = 100.0 * evm;
        r.merDb = evm > 1e-12 ? -20.0 * std::log10(evm) : 200.0;
        r.snrEstDb = r.merDb;
        r.confidence = clamp01(1.0 - evm);
    }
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
    // OFDM arbeitet auf dem ungefilterten Slice (die Bandmaske von
    // extractPulse ist eine Frequenz-Fensterung und verschmiert die
    // Orthogonalitaet der Untertraeger), alle anderen Arten auf dem
    // bandmaskierten Slice (Rauschunterdrueckung ausserhalb des Bandes).
    std::vector<cd> y = pulse.modulation == ModulationType::OFDM
                            ? rawPulseSlice(iq, n, pulse)
                            : extractPulse(iq, n, pulse);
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
    // Einschwingphase (Settling) am Pulsanfang: Anzahl der Symbole, die vor
    // dem ersten Nutz-Symbol liegen. Wird in den Zweigen gesetzt, die ein
    // Amplitudenmass besitzen (Konstellationen und OFDM), und unten gemeldet.
    std::size_t transSyms = 0;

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
            // Untertraeger-Analyse mit demselben Estimator wie demodulate(),
            // damit Parameter und Demodulation nie widersprechende Ordnungen
            // melden.
            if (r.ofdm.valid) {
                const OfdmSync s = ofdmSync(y, cfg_, def);
                if (s.valid) {
                    r.ofdm.ofdmSymbols = s.numSymbols;
                    r.ofdm.activeSubcarriers = s.bins.size();
                    r.ofdm.subcarrierOrder = s.con.order;
                    r.order = s.con.order;
                    r.bitsPerSymbol = s.con.bits;
                    r.numSymbols = s.numSymbols;
                    r.sps = static_cast<double>(s.period);
                    r.symbolRateNorm = 1.0 / static_cast<double>(s.period);
                    r.timingOffset = static_cast<double>(s.off);
                    r.evmRmsPercent = 100.0 * s.evm;
                    r.merDb = s.merDb;
                    r.snrSymbolDb = s.merDb;
                    transSyms = s.transientRows;
                }
            }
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
                r.fsk.toneLowNorm = s.toneLow + f.residF;
                r.fsk.toneHighNorm = s.toneHigh + f.residF;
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
                transSyms = settleSymbolCount(
                    sliceRowPowers(y, r.timingOffset, r.sps, r.numSymbols));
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
    // Einschwingphase: derselbe Detektor wie in demodulate(), damit
    // Parameter und Demodulation dieselbe Aussage machen.
    if (r.valid && transSyms > 0 && r.sps > 0.0) {
        r.transientSymbols = transSyms;
        r.transientSamples = static_cast<std::size_t>(
            std::lround(static_cast<double>(transSyms) * r.sps));
    }
    return r;
}

ModulationParams ModulationClassifier::analyzeParametersF(
    const std::complex<float>* iq, std::size_t n,
    const PulseResult& pulse) const {
    if (iq == nullptr || n == 0) return analyzeParameters(nullptr, n, pulse);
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
        case ModulationType::OFDM:
            break;
        default:
            return r;
    }
    // OFDM arbeitet auf dem ungefilterten Slice (die Bandmaske von
    // extractPulse ist eine Frequenz-Fensterung und verschmiert die
    // Orthogonalitaet der Untertraeger), alle anderen Arten auf dem
    // bandmaskierten Slice (Rauschunterdrueckung ausserhalb des Bandes).
    std::vector<cd> y = pulse.modulation == ModulationType::OFDM
                            ? rawPulseSlice(iq, n, pulse)
                            : extractPulse(iq, n, pulse);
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

    if (pulse.modulation == ModulationType::OFDM) {
        const OfdmSync s = ofdmSync(y, cfg_, opts);
        if (!s.valid) return r;
        r.valid = true;
        r.sps = static_cast<double>(s.period);
        r.symbolRateNorm = 1.0 / static_cast<double>(s.period);
        r.timingOffset = static_cast<double>(s.off);
        r.order = s.con.order;
        r.bitsPerSymbol = s.con.bits;
        r.ambiguityCandidates = s.ambiguityCandidates;
        r.ambiguityStepRad = s.ambiguityStep;
        r.ambiguityIndex = s.ambiguityIndex;
        r.carrierFreqNorm = wrap01(pulse.centerFreqRefined);
        r.carrierPhaseAtStart = s.phaseOffset;
        r.fftSize = s.fftSize;
        r.cpLen = s.cpLen;
        r.numSubcarriers = s.bins.size();
        r.numOfdmSymbols = s.numSymbols;
        r.transientSymbols = s.transientRows;
        r.transientSamples = static_cast<std::size_t>(
            std::lround(static_cast<double>(s.transientRows) * r.sps));
        r.symbols = s.symbols;
        r.decisions = s.decisions;
        r.symbolIndex = s.index;
        r.subcarrierIndex = s.binOf;
        r.bits.resize(s.index.size() * static_cast<std::size_t>(s.con.bits));
        for (std::size_t k = 0; k < s.index.size(); ++k) {
            s.con.bitsOf(
                s.index[k],
                r.bits.data() + k * static_cast<std::size_t>(s.con.bits));
        }
        r.evmRmsPercent = 100.0 * s.evm;
        r.merDb = s.merDb;
        r.snrEstDb = s.merDb;
        r.confidence = s.confidence;
        // Die Einschwingphase hat ofdmSync bereits zeilenweise verworfen
        // (siehe dort): die gelieferten Zeilen sind die eingeschwungenen.
        return r;
    }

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
        for (double& frequency : r.symbolFreqs) frequency += f.residF;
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
        // FSK2 hat eine konstante Huellkurve: eine Amplituden-Einschwingphase
        // ist dort nicht messbar (die Information steckt in der Frequenz).
        // Deshalb wird hier nichts verworfen - siehe docs/DEMODULATION.md.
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
    if (opts.detectTransient)
        trimTransient(
            r, settleSymbolCount(sliceRowPowers(y, r.timingOffset, r.sps,
                                                r.symbols.size())));
    return r;
}

DemodResult ModulationClassifier::demodulateF(
    const std::complex<float>* iq, std::size_t n, const PulseResult& pulse,
    const DemodOptions& opts) const {
    if (iq == nullptr || n == 0) return demodulate(nullptr, n, pulse, opts);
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
        "sps=%.3f Rs=%.6f tau=%.2f M=%d bits/sym=%d sym=%zu settle=%zu "
        "amp=%.4g (%.1f dB) bw=%.4f alpha=%.2f snr=%.1f dB "
        "evm=%.1f %% mer=%.1f dB dc=%.3f iq=%s%.2f dB/%.2f deg",
        toString(p.type), p.valid ? 1 : 0, p.startSample, p.numSamples,
        p.carrierFreqNorm, p.carrierPhaseAtStart, p.freqOffsetNorm, p.sps,
        p.symbolRateNorm, p.timingOffset, p.order, p.bitsPerSymbol,
        p.numSymbols, p.transientSymbols, p.amplitudeRms, p.powerDb,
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
        "%s valid=%d sps=%.3f Rs=%.6f tau=%.2f M=%d symsettle=%zu bits=%zu "
        "bits/sym=%d amb=%d/%d (%.3f rad) fc=%.6f ph0=%+.3f "
        "evm=%.1f %% mer=%.1f dB conf=%.2f",
        toString(d.type), d.valid ? 1 : 0, d.sps, d.symbolRateNorm,
        d.timingOffset, d.order, d.transientSymbols, d.bits.size(),
        d.bitsPerSymbol,
        d.ambiguityIndex, d.ambiguityCandidates, d.ambiguityStepRad,
        d.carrierFreqNorm, d.carrierPhaseAtStart, d.evmRmsPercent, d.merDb,
        d.confidence);
    return std::string(buf);
}

}  // namespace iqclassify
