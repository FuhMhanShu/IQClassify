// IQClassify - DSP-Basisfunktionen (FFT via pocketfft, Statistik).

#include "iqclassify/Dsp.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

#include "pocketfft_hdronly.h"

namespace iqclassify {
namespace detail {

std::size_t pow2ceil(std::size_t x) {
    std::size_t n = 1;
    while (n < x) n <<= 1;
    return n;
}

void fftInPlace(std::vector<cd>& a, bool invert) {
    const std::size_t n = a.size();
    if (n == 0) return;
    // pocketfft unterstuetzt beliebige Laengen; die Aufrufer nutzen
    // Zweierpotenzen (Leistungstransformation der Praefixplaene).
    // shape/stride/axes werden thread-lokal gecacht: assign() allokiert nach
    // dem ersten Aufruf nicht mehr (bei vielen FFT-Aufrufen merklich).
    thread_local pocketfft::shape_t shape;
    thread_local pocketfft::stride_t stride;
    thread_local pocketfft::shape_t axes;
    shape.assign(1, n);
    // stride_t ist ein Vektor je Dimension: ein einzelnes Element mit dem
    // Byte-Abstand der Samples (std::complex<double> ist dicht gepackt).
    stride.assign(1, static_cast<ptrdiff_t>(sizeof(cd)));
    axes.assign(1, 0);
    const double fct = invert ? 1.0 / static_cast<double>(n) : 1.0;
    // cd ist std::complex<double>; pocketfft erwartet Zeiger auf genau diesen
    // Typ. Ein reinterpret_cast waere hier nur Rauschen (und auf Systemen mit
    // anderem Layout von std::complex gefaehrlich).
    pocketfft::c2c<double>(shape, stride, stride, axes, !invert,
                           a.data(), a.data(), fct, 1);
}

std::vector<cd> fftPadded(const cd* x, std::size_t len, std::size_t n,
                          bool invert) {
    if (n < len) n = len;
    std::vector<cd> buf(x, x + len);
    buf.resize(n, cd(0.0, 0.0));
    fftInPlace(buf, invert);
    return buf;
}

double db10(double v) {
    // Haertung: NaN/0/negativ -> -300 dB; Extremwerte (inf durch riesige
    // Amplituden) werden auf +300 dB begrenzt, damit keine inf/NaN in die
    // PSD-Werte und Schwellen eindringen.
    if (!(v > 1e-30)) return -300.0;
    double r = 10.0 * std::log10(v);
    if (r > 300.0) r = 300.0;
    if (r < -300.0) r = -300.0;
    return r;
}

double median(std::vector<double>& v) {
    // Haertung: nicht-endliche Werte aussortieren. std::sort mit NaN
    // verletzt die strikte schwache Ordnung und waere undefiniertes
    // Verhalten (bis hin zu Abstuerzen). Endliche Stichproben bleiben
    // unberuehrt.
    std::size_t w = 0;
    for (std::size_t i = 0; i < v.size(); ++i) {
        if (std::isfinite(v[i])) {
            if (w != i) v[w] = v[i];
            ++w;
        }
    }
    v.resize(w);
    if (v.empty()) return 0.0;
    std::sort(v.begin(), v.end());
    const std::size_t m = v.size();
    if (m % 2) return v[m / 2];
    return 0.5 * (v[m / 2 - 1] + v[m / 2]);
}

double medianOf(const std::vector<double>& v) {
    std::vector<double> w = v;
    return median(w);
}

std::size_t protoPad(std::size_t n) { return pow2ceil(2 * n); }

std::size_t despike(std::vector<cd>& y, std::size_t win, double ratio,
                    std::size_t maxRun, double floorAmp, double floorDb) {
    const std::size_t n = y.size();
    if (n < 3 || !(ratio > 1.0)) return 0;
    // Amplitudenschwelle fuer "in Signal eingebettet": der Nachbarwert
    // ausserhalb des Laufs muss diesen Pegel ueberschreiten.
    const double sigMinAmp =
        floorAmp > 0.0
            ? floorAmp * std::pow(10.0, (floorDb > 0.0 ? floorDb : 0.0) / 20.0)
            : 0.0;
    // Zulaessiges Verhaeltnis der beiden Schultern eines Impulses (-12 dB).
    // Gemessen: bei -6 dB brachen die Impulsstoerungen von 36/36 auf 18/36
    // ein (Impulse auf Fading-Einbruechen haben auf einer Seite wenig Pegel);
    // bei -12 dB bleiben sie vollstaendig erhalten, waehrend eine Pulsflanke
    // (Schultern ~30 dB auseinander) weiterhin unangetastet bleibt.
    const double shoulderMin = 0.25;
    if (win < 1) win = 1;
    if (win > 8) win = 8;      // Fenster <= 17 Samples reicht fuer Stoerimpulse
    if (maxRun < 1) maxRun = 1;
    // 1) Betrag und gleitender Median des Betrags.
    std::vector<double> env(n, 0.0);
    double emax = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        const double a = std::abs(y[i]);
        env[i] = a;
        if (a > emax) emax = a;
    }
    if (!(emax > 0.0) || !std::isfinite(emax)) return 0;
    std::vector<double> med(n, 0.0);
    std::vector<double> buf;
    buf.reserve(2 * win + 1);
    for (std::size_t i = 0; i < n; ++i) {
        const std::size_t a = i > win ? i - win : 0;
        const std::size_t b = std::min(n, i + win + 1);
        buf.assign(env.begin() + static_cast<std::ptrdiff_t>(a),
                   env.begin() + static_cast<std::ptrdiff_t>(b));
        med[i] = median(buf);
    }
    // 2) Kandidaten markieren (Ausreisser gegen den lokalen Median).
    std::vector<char> flag(n, 0);
    std::size_t cand = 0;
    for (std::size_t i = 0; i < n; ++i) {
        // Digitale Stille (Median exakt 0) ist kein Impuls, sondern ein
        // Ausfall; den behandeln die Stufen davor/danach.
        if (!(med[i] > 0.0)) continue;
        if (env[i] > ratio * med[i]) {
            flag[i] = 1;
            ++cand;
        }
    }
    if (cand == 0) return 0;
    // 3) Laeufe auswerten: nur kurze Laeufe sind Impulse. Lange Laeufe
    //    werden vollstaendig zurueckgenommen (breites Signal, kein Impuls).
    std::size_t fixed = 0;
    std::size_t i = 0;
    while (i < n) {
        if (!flag[i]) {
            ++i;
            continue;
        }
        std::size_t j = i;
        while (j < n && flag[j]) ++j;
        const std::size_t run = j - i;
        // Plateau-Abgrenzung: Ein geclippter Signalverlauf (ADC-Saettigung)
        // erzeugt ebenfalls Laeufe oberhalb von ratio*Median - aber die
        // Nachbarn *ausserhalb* des Laufs liegen auf demselben hohen Niveau
        // (die Huellkurve ist dort flach). Ein Impuls dagegen steht als
        // einzelne Spitze ueber seinen Nachbarn. Nur Spitzen werden
        // korrigiert; Plateaus bleiben unangetastet.
        double runMax = 0.0;
        for (std::size_t k = i; k < j; ++k) runMax = std::max(runMax, env[k]);
        double nbMax = 0.0;
        if (i > 0) nbMax = std::max(nbMax, env[i - 1]);
        if (j < n) nbMax = std::max(nbMax, env[j]);
        const bool spike = !(nbMax > 0.0) || runMax > ratio * nbMax;
        // Symmetrie der Schultern: Ein Stoerimpuls steht *mitten* in einer
        // Umgebung, seine beiden Schultern liegen daher auf demselben Niveau.
        // Eine Pulsflanke sieht fuer das Median-Kriterium genauso aus wie ein
        // Ausreisser gegen den lokalen Median (die Fensterhaelfte ausserhalb
        // des Pulses zieht den Median nach unten), hat aber zwei voellig
        // ungleiche Schultern: Signal davor, Rauschen danach. Daran scheiterte
        // die erste Fassung: bei einem 280-Sample-Barker-7 wurde die fallende
        // Flanke "repariert" (Interpolation vom letzten Puls- auf das erste
        // Rauschsample) und der Code dadurch zerstoert (BarkerCode -> BPSK).
        //
        // Gemessen wird die Schulter als *Maximum* ueber je `win` Samples vor
        // und hinter dem Lauf, nicht als einzelner Nachbarwert. Zwei Gruende:
        //   - ein einzelner Nachbar kann selbst Teil des Impulses oder ein
        //     Fading-Einbruch sein und wuerde echte Impulse ausschliessen
        //     (gemessen mit Einzelwert-Schultern: Impulsstoerungen brachen von
        //     36/36 auf 18/36 ein),
        //   - fuer die Frage "beginnt/endet hier der Puls?" ist das
        //     Fenstermaximum die richtige Statistik.
        // Beide Schultern duerfen leise sein (Impuls im Zwischenraum, der
        // sonst einen Phantompuls erzeugt) - sie muessen nur *gleich* leise
        // sein, deshalb der Vergleich der beiden Maxima miteinander.
        double beforeMax = 0.0;
        double afterMax = 0.0;
        const std::size_t lo = i > win ? i - win : 0;
        for (std::size_t k = lo; k < i; ++k)
            beforeMax = std::max(beforeMax, env[k]);
        const std::size_t hi = std::min(n, j + win);
        for (std::size_t k = j; k < hi; ++k)
            afterMax = std::max(afterMax, env[k]);
        const bool shouldersEven =
            i == 0 || j >= n ||
            std::min(beforeMax, afterMax) >=
                shoulderMin * std::max(beforeMax, afterMax);
        // Nur in Signal eingebettete Spitzen reparieren (siehe Dsp.hpp):
        // eine Spitze, deren Umgebung auf dem Rauschboden liegt, ist ein
        // Rauschausreisser und kein Stoerimpuls auf einem Puls.
        const bool inSignal = sigMinAmp <= 0.0 || nbMax >= sigMinAmp;
        if (run <= maxRun && spike && shouldersEven && inSignal) {
            // Rekonstruktion: Das Signal ist ueberabgetastet (sps >= 4), ein
            // Impuls von wenigen Samples liegt also *innerhalb* der
            // Bandbreite des Nutzsignals. Die richtige Rekonstruktion ist
            // daher die Interpolation zwischen dem letzten Sample vor und dem
            // ersten nach dem Impuls (I/Q linear) - so machen es
            // Empfaenger-Blanker. Sie erhaelt Betrag *und* Phase; ein blosses
            // Herunterziehen des Betrags laesst die (vom Impuls bestimmte)
            // Phase stehen und zerstoert bei PSK/QAM genau die Information.
            // Am Pufferrand fehlt ein Nachbar; dort wird auf das
            // Herunterziehen auf den lokalen Median zurueckgefallen.
            const bool canInterp = i > 0 && j < n;
            for (std::size_t k = i; k < j; ++k) {
                const double a = env[k];
                if (!(a > med[k])) continue;
                if (canInterp) {
                    const double t = static_cast<double>(k - (i - 1)) /
                                     static_cast<double>(j - (i - 1));
                    y[k] = y[i - 1] * (1.0 - t) + y[j] * t;
                } else if (a > 0.0) {
                    y[k] *= med[k] / a;
                }
                ++fixed;
            }
        }
        i = j;
    }
    return fixed;
}

namespace {

// Zyklisches Moment der Ordnung m, **maximiert ueber den Traeger**.
//
// Q_m = max_Delta |sum_i y[i]^m e^{-j2*pi*Delta*i}| / sum_i |y[i]|^m
//
// Das Maximum ueber Delta ist genau der groesste Wert des Leistungsspektrums
// des Potenzsignals z = y^m. Physikalisch ist das die Amplitude der
// zyklischen Spektrallinie an der *besten* zyklischen Frequenz; der Traeger
// wird damit zum freien Parameter und die Statistik ist gegen die
// Traegerlage invariant.
//
// == Warum das Maximum und nicht ein einzelner geschaetzter Traeger ==
// Eine Ein-Schaetzung (z. B. Phaseninkrement bei Lag 1) ist nie exakt. Ein
// Restfehler df kostet Kohaerenz ueber die Pulslaenge: bei einem Fehler von
// 8e-5 cycles/sample und 3200 Samples sind das 0.26 Umlaeufe, also bereits
// ~10 % Amplitudenverlust - gemessen brach Q_2 eines BPSK-Pulses bei 20 dB
// von 0.90 auf 0.48 ein, sobald der Traeger nach dem Dechirpen neu geschaetzt
// werden musste. Das Maximum ueber alle Delta macht den Schaetzer exakt
// (bis auf die FFT-Rasterbreite) und damit die Statistik unabhaengig von
// der Traegerlage.
//
// Rueckgabe in [0, 1] fuer m = 2 und m = 4.
double cyclicMoment(const cd* y, std::size_t n, std::size_t stride, int m) {
    if (n == 0) return 0.0;
    double den = 0.0;
    std::size_t nd = 0;
    for (std::size_t i = 0; i < n; i += stride) ++nd;
    if (nd == 0) return 0.0;
    std::size_t nf = 1;
    while (nf < 2 * nd) nf <<= 1;   // Nullauffuellung: feineres Frequenzraster
    std::vector<cd> z(nf, cd(0.0, 0.0));
    std::size_t k = 0;
    for (std::size_t i = 0; i < n; i += stride, ++k) {
        const cd v = y[i];
        const cd v2 = v * v;
        z[k] = (m == 2) ? v2 : (v2 * v2);
        const double a2 = std::norm(v);
        den += (m == 2) ? a2 : a2 * a2;
    }
    if (!(den > 0.0)) return 0.0;
    fftInPlace(z, false);
    double peak = 0.0;
    for (std::size_t i = 0; i < nf; ++i) {
        const double p = std::norm(z[i]);
        if (p > peak) peak = p;
    }
    const double q = std::sqrt(peak) / den;
    return q > 1.0 ? 1.0 : q;
}

// Guetemass des Autofokus: das groessere der zyklischen Momente 2. und 4.
// Ordnung. BPSK wird ueber Q_2 scharf, QPSK/QAM ueber Q_4; das Maximum
// beider deckt alle konstantmodulierten und amplitudenmodulierten Faelle ab
// und ist genau dann maximal, wenn Resttraeger und Chirprate entfernt sind.
double focusMetric(const cd* y, std::size_t n, std::size_t stride) {
    const double q2 = cyclicMoment(y, n, stride, 2);
    const double q4 = cyclicMoment(y, n, stride, 4);
    return q2 > q4 ? q2 : q4;
}

// Dechirp eines Ausschnitts in einen Puffer, rekursiv (2 komplexe
// Multiplikationen je Sample, keine Transzendenten im inneren Kreis).
// Phase = -pi*a*t^2. Die Rekursion nutzt
//   rot(t+1)/rot(t) = s(t),  s(t+1)/s(t) = exp(-j*2*pi*a) = const.
// Der Rundungsfehler waechst mit n*eps (~4e-13 bei 3700 Samples) und ist
// damit weit unter der geforderten Phasengenauigkeit von 0.1 rad.
void dechirpInto(const cd* y, std::size_t n, double a, cd* out) {
    const double ang = -2.0 * 3.14159265358979323846 * a;
    const cd q(std::cos(ang), std::sin(ang));
    cd s(1.0, 0.0);
    cd rot(1.0, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        if (i > 0) {
            s = s * q;
            rot = rot * s;
        }
        out[i] = y[i] * rot;
    }
}

// Dezimierter Ausschnitt fuer die Autofokus-Auswertung. Dezimieren ist hier
// zulaessig, weil die zyklische Kohaerenz ein *Verhaeltnis* von Summen ist:
// jedes Sample traegt unabhaengig bei, die Statistik bleibt unverzerrt
// (nur die Streuung waechst). Bei langen Pulsen spart das den Faktor
// n/512 der Laufzeit.
std::vector<cd> decimate(const std::vector<cd>& y, std::size_t stride) {
    if (stride <= 1) return y;
    std::vector<cd> out;
    out.reserve(y.size() / stride + 1);
    for (std::size_t i = 0; i < y.size(); i += stride) out.push_back(y[i]);
    return out;
}

}  // namespace

double cyclicCoherence(const std::vector<cd>& y, int m, std::size_t stride) {
    if (y.empty() || (m != 2 && m != 4)) return 0.0;
    if (stride < 1) stride = 1;
    return cyclicMoment(y.data(), y.size(), stride, m);
}

double autofocusChirpRate(const std::vector<cd>& y, double a0, double range,
                          double* bestQ, int* evals) {
    if (bestQ) *bestQ = 0.0;
    if (evals) *evals = 0;
    const std::size_t n = y.size();
    if (n < 64 || !(range > 0.0) || !std::isfinite(range)) return 0.0;
    // Dezimierung: hoechstens ~512 Punkte je Auswertung.
    const std::size_t stride = n / 256 > 1 ? n / 256 : 1;
    const std::vector<cd> ys = decimate(y, stride);
    const std::size_t ns = ys.size();
    std::vector<cd> buf(ns);
    int cnt = 0;
    // Achtung Skalierung: die Chirprate `a` gilt in der *Originalrate*. Im
    // dezimierten Ausschnitt (Index k entspricht t = k*stride) ist die Phase
    // -pi*a*t^2 = -pi*(a*stride^2)*k^2 - der Faktor stride^2 muss deshalb in
    // das Dechirp-Modell. Ohne ihn sucht der Autofokus an der falschen Stelle
    // (gemessen: gefundene Rate 1.5-fach daneben, Kohaerenz nur 0.52 statt
    // 0.99).
    const double aScale = static_cast<double>(stride) *
                          static_cast<double>(stride);
    auto metric = [&](double a) {
        dechirpInto(ys.data(), ns, a * aScale, buf.data());
        ++cnt;
        return focusMetric(buf.data(), ns, 1);
    };
    // Referenz: keine Korrektur. Ohne Verbesserung wird nichts angefasst.
    const double q0 = metric(0.0);
    // == Raster ==
    // Die Hauptkeule des Guetemasses in `a` ist nur etwa 1/n^2 breit: ein
    // Fehler von 1/n^2 in der Rate erzeugt pi*df*n^2 = pi Restphase, also
    // einen Nulldurchgang. Das Raster muss deshalb *feiner* als 1/n^2 sein,
    // sonst wird die Keule zwischen zwei Stuetzstellen verpasst (gemessen:
    // mit Schrittweite 1/n^2 blieb die Haelfte der gedaempften BPSK-Pulse
    // unentzerrt, Kohaerenz 0.35..0.64 statt 0.99).
    //
    // Der Startwert a0 (Kleinste-Quadrate-Schaetzer) wird bewusst NICHT als
    // Fenstermitte verwendet: er streut selbst um mehrere 1e-6 (gemessen bis
    // 4.6e-6), ein schmales Fenster um ihn herum verfehlt die wahre Rate
    // dann vollstaendig. Gesucht wird deshalb immer um 0 herum (keine
    // Korrektur ist der Referenzfall), und `range` deckt den physikalisch
    // erlaubten Bereich ab.
    const double step0 = 1.0 / (static_cast<double>(n) * static_cast<double>(n));
    int k = static_cast<int>(range / (0.5 * step0)) + 1;
    if (k < 1) k = 1;
    if (k > 48) k = 48;
    const double step = range / static_cast<double>(k);
    (void)a0;
    double best = 0.0;
    double bestQv = q0;
    for (int i = -k; i <= k; ++i) {
        const double a = static_cast<double>(i) * step;
        const double q = metric(a);
        if (q > bestQv) {
            bestQv = q;
            best = a;
        }
    }
    // Verfeinerung: Schrittweite halbieren, Nachbarn vergleichen.
    double st = step;
    for (int it = 0; it < 12; ++it) {
        if (best == 0.0) break;
        st *= 0.5;
        bool moved = false;
        for (int sg = -1; sg <= 1; sg += 2) {
            const double a = best + static_cast<double>(sg) * st;
            const double q = metric(a);
            if (q > bestQv) {
                bestQv = q;
                best = a;
                moved = true;
                break;
            }
        }
        if (!moved) break;
    }
    if (evals) *evals = cnt;
    if (bestQ) *bestQ = bestQv;
    return best;
}

RobustLine robustLineFit(const double* x, const double* y, const double* w,
                         std::size_t n) {
    RobustLine r;
    if (x == nullptr || y == nullptr || w == nullptr || n < 3) return r;
    // Startloesung: gewichtete Kleinste Quadrate.
    double sw = 0.0, sx = 0.0, sy = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        if (!std::isfinite(x[i]) || !std::isfinite(y[i]) || !(w[i] > 0.0))
            continue;
        sw += w[i];
        sx += w[i] * x[i];
        sy += w[i] * y[i];
    }
    if (!(sw > 0.0)) return r;
    const double xm = sx / sw;
    const double ym = sy / sw;
    double num = 0.0, den = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        if (!std::isfinite(x[i]) || !std::isfinite(y[i]) || !(w[i] > 0.0))
            continue;
        num += w[i] * (x[i] - xm) * (y[i] - ym);
        den += w[i] * (x[i] - xm) * (x[i] - xm);
    }
    double slope = num / (den > 1e-300 ? den : 1e-300);
    double intercept = ym - slope * xm;
    // IRLS mit Tukey-Biweight. Die Skala ist 1.4826*MAD der Residuen
    // (ausreisserfest); bei (nahezu) exakter Gerade wird sie ueber den
    // Maschinenepsilon-Boden abgefangen, damit die Gewichte nicht in 0/0
    // laufen.
    std::vector<double> res(n, 0.0);
    for (int it = 0; it < 12; ++it) {
        std::vector<double> absr;
        absr.reserve(n);
        for (std::size_t i = 0; i < n; ++i) {
            if (!std::isfinite(x[i]) || !std::isfinite(y[i])) {
                res[i] = 0.0;
                continue;
            }
            res[i] = y[i] - (slope * x[i] + intercept);
            absr.push_back(std::abs(res[i]));
        }
        const double medAbs = median(absr);
        double sigma = 1.4826 * medAbs;
        const double floorSig =
            1e-12 * (std::abs(ym) > 1.0 ? std::abs(ym) : 1.0);
        if (sigma < floorSig) sigma = floorSig;
        r.sigma = sigma;
        const double c = 4.685;
        double sw2 = 0.0, sx2 = 0.0, sy2 = 0.0;
        std::vector<double> wt(n, 0.0);
        for (std::size_t i = 0; i < n; ++i) {
            if (!std::isfinite(x[i]) || !std::isfinite(y[i]) || !(w[i] > 0.0))
                continue;
            const double u = res[i] / (c * sigma);
            double tb = 0.0;
            if (std::abs(u) < 1.0) {
                const double a = 1.0 - u * u;
                tb = a * a;
            }
            wt[i] = w[i] * tb;
            sw2 += wt[i];
            sx2 += wt[i] * x[i];
            sy2 += wt[i] * y[i];
        }
        if (!(sw2 > 0.0)) break;
        const double xm2 = sx2 / sw2;
        const double ym2 = sy2 / sw2;
        double num2 = 0.0, den2 = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            if (!(wt[i] > 0.0)) continue;
            num2 += wt[i] * (x[i] - xm2) * (y[i] - ym2);
            den2 += wt[i] * (x[i] - xm2) * (x[i] - xm2);
        }
        const double sl = num2 / (den2 > 1e-300 ? den2 : 1e-300);
        const double ic = ym2 - sl * xm2;
        const double delta =
            std::abs(sl - slope) * (std::abs(xm) + 1.0) + std::abs(ic - intercept);
        slope = sl;
        intercept = ic;
        if (delta < 1e-14 * (std::abs(ym) + 1.0)) break;
    }
    r.slope = slope;
    r.intercept = intercept;
    // Guete auf den Inliern (|Residuum| <= 3*sigma) und Inlier-Anteil.
    double swIn = 0.0, swAll = 0.0, syIn = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        if (!std::isfinite(x[i]) || !std::isfinite(y[i]) || !(w[i] > 0.0))
            continue;
        swAll += w[i];
        if (std::abs(res[i]) <= 3.0 * r.sigma) {
            swIn += w[i];
            syIn += w[i] * y[i];
        }
    }
    r.inlierFrac = swAll > 0.0 ? swIn / swAll : 0.0;
    if (!(swIn > 0.0)) return r;
    const double ymIn = syIn / swIn;
    double ssRes = 0.0, ssTot = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        if (!std::isfinite(x[i]) || !std::isfinite(y[i]) || !(w[i] > 0.0))
            continue;
        if (std::abs(res[i]) > 3.0 * r.sigma) continue;
        const double rr = y[i] - (slope * x[i] + intercept);
        ssRes += w[i] * rr * rr;
        ssTot += w[i] * (y[i] - ymIn) * (y[i] - ymIn);
    }
    r.r2 = ssTot > 1e-300 ? 1.0 - ssRes / ssTot : 0.0;
    return r;
}

unsigned effectiveThreads(int requested) {
    unsigned hw = std::thread::hardware_concurrency();
    if (hw == 0) hw = 1;
    if (hw > 8) hw = 8;
    if (requested <= 0) return hw;  // automatisch
    unsigned r = static_cast<unsigned>(requested);
    return r < hw ? r : hw;
}

std::vector<double> unwrapPhase(const std::vector<cd>& y) {
    const std::size_t n = y.size();
    std::vector<double> up(n, 0.0);
    if (n == 0) return up;
    const double pi = 3.14159265358979323846;
    double acc = 0.0;
    double prev = std::atan2(y[0].imag(), y[0].real());
    up[0] = prev;
    for (std::size_t i = 1; i < n; ++i) {
        const double p = std::atan2(y[i].imag(), y[i].real());
        double d = p - prev;
        if (d > pi) d -= 2.0 * pi;
        else if (d < -pi) d += 2.0 * pi;
        acc += d;
        prev = p;
        up[i] = acc;
    }
    return up;
}

std::vector<double> rrcTaps(long sps, double alpha, long span) {
    const double pi = 3.14159265358979323846;
    const long ntaps = span * sps + 1;
    std::vector<double> taps(static_cast<std::size_t>(ntaps), 0.0);
    const double fsps = static_cast<double>(sps);
    for (long i = 0; i < ntaps; ++i) {
        const double t =
            (static_cast<double>(i) - (ntaps - 1) / 2.0) / fsps;
        double v;
        if (std::abs(t) < 1e-9) {
            v = 1.0 - alpha + 4.0 * alpha / pi;
        } else if (std::abs(std::abs(t) - 1.0 / (4.0 * alpha)) < 1e-9) {
            v = (alpha / std::sqrt(2.0)) *
                ((1.0 + 2.0 / pi) * std::sin(pi / (4.0 * alpha)) -
                 (1.0 - 2.0 / pi) * std::cos(pi / (4.0 * alpha)));
        } else {
            const double num = std::sin(pi * t * (1.0 - alpha)) +
                4.0 * alpha * t * std::cos(pi * t * (1.0 + alpha));
            const double den = pi * t * (1.0 - (4.0 * alpha * t) * (4.0 * alpha * t));
            v = num / den;
        }
        taps[static_cast<std::size_t>(i)] = v;
    }
    double s = 0.0;
    for (double v : taps) s += v;
    if (std::abs(s) > 1e-30) {
        for (double& v : taps) v /= s;
    }
    return taps;
}

}  // namespace detail
}  // namespace iqclassify
