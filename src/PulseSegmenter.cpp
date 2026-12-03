// IQClassify - Stufe 0: Pulssegmentierung.

#include "iqclassify/PulseSegmenter.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace iqclassify {

double PulseSegmenter::noiseFloor(const std::complex<double>* x,
                                  std::size_t n,
                                  const ClassifierConfig& cfg) {
    if (x == nullptr || n == 0) return 0.0;
    const std::size_t w = cfg.segWin;
    const std::size_t nb = n / w < 1 ? 1 : n / w;
    std::vector<double> energy(nb, 0.0);
    for (std::size_t i = 0; i < nb; ++i) {
        double s = 0.0;
        const std::size_t lo = i * w;
        const std::size_t hi = std::min(n, lo + w);
        for (std::size_t k = lo; k < hi; ++k) {
            s += x[k].real() * x[k].real() + x[k].imag() * x[k].imag();
        }
        energy[i] = s / static_cast<double>(w);
    }
    // Rauschboden: Minimum-Statistik ueber Gruppen von Bloecken.
    // Gruppen mit exakter digitaler Stille (Median <= 1e-20) werden
    // uebersprungen; sie wuerden den Boden auf null druecken und jede
    // physikalische Rauschgruppe als Puls erscheinen lassen.
    // Bei sehr kurzen Puffern (wenige Bloecke) ist die Gruppen-Statistik zu
    // sprunghaft (eine Gruppe kann Stille und Puls mischen); dort wird statt-
    // dessen das 10%-Perzentil der Blockenergien genommen.
    if (nb < 32) {
        std::vector<double> se = energy;
        std::sort(se.begin(), se.end());
        const std::size_t idx = se.size() / 10;
        const double p20 = se[idx];
        if (p20 > 1e-20) return p20 < 1e-30 ? 1e-30 : p20;
    }
    const std::size_t g = cfg.segFloorGroup;
    const std::size_t ng = (nb + g - 1) / g;
    bool haveFloor = false;
    double floor = 0.0;
    for (std::size_t gi = 0; gi < ng; ++gi) {
        const std::size_t lo = gi * g;
        const std::size_t hi = std::min(nb, lo + g);
        std::vector<double> blk(energy.begin() + lo, energy.begin() + hi);
        if (blk.empty()) continue;
        const double m = detail::median(blk);
        if (m <= 1e-20) continue;
        if (!haveFloor || m < floor) {
            floor = m;
            haveFloor = true;
        }
    }
    if (!haveFloor) return 0.0;
    return floor < 1e-30 ? 1e-30 : floor;
}

std::vector<std::pair<std::size_t, std::size_t>> PulseSegmenter::detect(
    const std::complex<double>* x, std::size_t n) const {
    const ClassifierConfig& cfg = cfg_;
    const std::size_t w = cfg.segWin;
    const std::size_t nb = n / w < 1 ? 1 : n / w;
    std::vector<double> energy(nb, 0.0);
    for (std::size_t i = 0; i < nb; ++i) {
        double s = 0.0;
        const std::size_t lo = i * w;
        const std::size_t hi = std::min(n, lo + w);
        for (std::size_t k = lo; k < hi; ++k) {
            s += x[k].real() * x[k].real() + x[k].imag() * x[k].imag();
        }
        energy[i] = s / static_cast<double>(w);
    }
    double floor = noiseFloor(x, n, cfg);
    std::vector<std::pair<std::size_t, std::size_t>> segs;
    if (floor <= 0.0) return segs;
    if (floor < 1e-30) floor = 1e-30;
    const double onThr = std::pow(10.0, cfg.segOnDb / 10.0);
    const double offThr = std::pow(10.0, cfg.segOffDb / 10.0);
    // Detektion zunaechst als Blocklauf [startBlock, endBlock) auf dem
    // Blockraster. Die Umrechnung in Samples inklusive Sicherheitsrand
    // (segMargin) passiert erst *nach* dem Verschmelzen. Nur so ist die
    // Luecke zwischen zwei Laeufen exakt in Samples bekannt: auf dem
    // Blockraster ist sie (startBlock - endBlock) * segWin, unabhaengig
    // davon, ob ein Sicherheitsrand am Pufferanfang abgeschnitten wurde.
    std::vector<std::pair<std::size_t, std::size_t>> runs;
    bool inPulse = false;
    std::size_t start = 0;
    for (std::size_t i = 0; i < nb; ++i) {
        const double r = energy[i] / floor;
        if (!inPulse) {
            if (r > onThr) {
                start = i;
                inPulse = true;
            }
        } else if (r < offThr) {
            runs.emplace_back(start, i + 1);
            inPulse = false;
        }
    }
    if (inPulse) runs.emplace_back(start, nb);

    // Laeufe mit kurzer Luecke verschmelzen (Flacker-Schutz plus
    // Aussetzer-Bruecke): Ein Einbruch der Huellkurve bis auf den Rauschboden
    // - Interferenz-Blanking, Fading-Notch, Dropout - ist kein Pulsende.
    // Bleibt er ungebrueckt, entstehen aus einem Puls mehrere Fragmente, die
    // einzeln klassifiziert werden und dann falsche Klassen liefern (gemessen:
    // ein 150-Sample-Loch in einem 4000-Sample-Chirp ergab QAM256/Unknown/
    // Chirp statt eines Chirps). Die Bruecke ist auf segBridgeSamples
    // begrenzt, damit echte Pulsfolgen (PRI deutlich groesser) getrennt
    // bleiben.
    //
    // Die Luecke ist die physikalische Signalspanne ohne Sicherheitsrand und
    // exakt dieselbe Groesse, die timeCrops fuer die Crops verwendet. Waeren
    // beide Bruecken unterschiedlich definiert, zerfiele ein Puls in der
    // Stufe mit der kuerzeren Bruecke: gemessen brach ein 4000-Sample-Chirp
    // mit sechs 160-Sample-Notches trotz "gleicher" 256 Samples in zwei
    // Pulse (FrankCode/QAM256), weil die Segmentgrenzen den Rand bereits
    // enthalten, die Crop-Grenzen aber nicht.
    //
    // Angrenzende Laeufe (Luecke 0, z. B. bei blockweisem Flackern) werden
    // immer verschmolzen; das ist das alte Verhalten (gap < segWin).
    const std::size_t bridge = cfg.segBridgeSamples;
    for (std::size_t i = 1; i < runs.size();) {
        const std::size_t gapBlocks =
            runs[i].first > runs[i - 1].second
                ? runs[i].first - runs[i - 1].second
                : 0;
        const std::size_t gapSamples = gapBlocks * w;
        if (gapBlocks == 0 || (bridge > 0 && gapSamples <= bridge)) {
            runs[i - 1].second = runs[i].second;
            runs.erase(runs.begin() + static_cast<std::ptrdiff_t>(i));
        } else {
            ++i;
        }
    }

    // Blocklaeufe in Sample-Segmente mit Sicherheitsrand umrechnen und die
    // Mindestlaenge pruefen (wie bisher: die Laenge inklusive Rand zaehlt).
    for (const auto& r : runs) {
        const std::size_t runStart = r.first * w;
        const std::size_t runEnd = std::min(n, r.second * w);
        const std::size_t a =
            runStart > cfg.segMargin ? runStart - cfg.segMargin : 0;
        const std::size_t bEnd = std::min(n, runEnd + cfg.segMargin);
        if (bEnd - a >= cfg.minPulseLen) segs.emplace_back(a, bEnd);
    }
    return segs;
}

}  // namespace iqclassify
