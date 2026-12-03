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
    pocketfft::c2c<double>(shape, stride, stride, axes, !invert,
                          reinterpret_cast<const std::complex<double>*>(a.data()),
                          reinterpret_cast<std::complex<double>*>(a.data()), fct,
                          1);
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
