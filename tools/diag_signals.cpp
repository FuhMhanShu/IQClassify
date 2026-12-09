// IQClassify - Diagnose: Compiler-Abhaengigkeit sichtbar machen.
//
//   ./iqclassify_diag_signals            # eine Zeile je Fall
//   ./iqclassify_diag_signals --verbose  # zusaetzlich alle Merkmale
//
// Zweck: Wenn zwei Compiler (GCC, Clang) fuer dieselbe Eingabe verschiedene
// Klassifikationen liefern, muss man wissen, *wo* die Abweichung entsteht:
// schon in den erzeugten Signalen (dann ist es der Generator bzw. die
// Numerik der Testdaten) oder erst in der Bibliothek (dann ist es die
// Auswertung der Merkmale/Entscheidungen).
//
// Das Werkzeug erzeugt die Signale der Faelle, die in der Testsuite
// compilerabhaengig waren (BPSK unter Clipping, QPSK bei niedrigem SNR,
// Frank-8, Barker-13, QPSK mit Phasenrauschen), und gibt aus:
//
//   1. je Signal eine Pruefsumme der erzeugten Samples (FNV-1a ueber die
//      Bitmuster) - gleiche Pruefsumme = gleiche Eingabe,
//   2. die Entscheidung der Bibliothek mit voller Praezision (%.17g),
//   3. optional die Merkmale, auf denen die Entscheidung beruht.
//
// Damit ist die Frage "Compiler oder Algorithmus?" in einem Lauf
// beantwortbar. Die Ausgabe ist bewusst stabil formatiert, damit sie sich
// zwischen zwei Laeufen diffen laesst.

#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <random>
#include <string>
#include <vector>

#include "SignalGenerator.hpp"
#include "iqclassify/iqclassify.hpp"

namespace {

using iqtest::cd;

// FNV-1a ueber die rohen Bitmuster: erkennt jede Aenderung eines Samples,
// unabhaengig von der Formatierung.
std::uint64_t hashSamples(const std::vector<cd>& v) {
    std::uint64_t h = 1469598103934665603ULL;
    for (const cd& s : v) {
        const double re = s.real();
        const double im = s.imag();
        unsigned char buf[sizeof(double)];
        std::memcpy(buf, &re, sizeof(double));
        for (std::size_t i = 0; i < sizeof(double); ++i) {
            h ^= buf[i];
            h *= 1099511628211ULL;
        }
        std::memcpy(buf, &im, sizeof(double));
        for (std::size_t i = 0; i < sizeof(double); ++i) {
            h ^= buf[i];
            h *= 1099511628211ULL;
        }
    }
    return h;
}

struct Case {
    std::string name;
    std::vector<cd> signal;
};

void report(const Case& c, bool verbose) {
    iqtest::Recorder rec;
    rec.silence(2000);
    rec.add(c.signal, 0.0, 20.0);
    rec.silence(2000);
    const std::vector<cd>& buf = rec.buffer();

    iqclassify::ClassifierConfig cfg;
    iqclassify::ModulationClassifier clf(cfg);
    const std::vector<iqclassify::PulseResult> res =
        clf.classify(buf.data(), buf.size());

    std::printf("%-22s sig=%016llx n=%zu pulses=%zu", c.name.c_str(),
                static_cast<unsigned long long>(hashSamples(c.signal)),
                c.signal.size(), res.size());
    for (const auto& p : res)
        std::printf(" | %s t=%zu fc=%.17g bw=%.17g snr=%.17g conf=%.17g"
                    " cvCore=%.17g papr=%.17g chirpR2=%.17g modes=%d"
                    " bandBins=%zu amb=%d",
                    iqclassify::toString(p.modulation), p.startSampleFine,
                    p.centerFreqRefined, static_cast<double>(p.bandwidthNorm),
                    static_cast<double>(p.snrDb),
                    static_cast<double>(p.confidence),
                    static_cast<double>(p.envelopeCvCore),
                    static_cast<double>(p.paprCoreDb),
                    static_cast<double>(p.chirpR2), p.freqModes, p.bandBins,
                    static_cast<int>(p.ambiguous));
    std::printf("\n");
    if (!res.empty() && verbose) {
        const auto pm =
            clf.analyzeParameters(buf.data(), buf.size(), res[0]);
        std::printf("    params valid=%d order=%d sps=%.17g rate=%.17g "
                    "mer=%.17g evm=%.17g\n",
                    static_cast<int>(pm.valid), pm.order, pm.sps,
                    pm.symbolRateNorm, pm.merDb, pm.evmRmsPercent);
    }
}

}  // namespace

int main(int argc, char** argv) {
    bool verbose = false;
    for (int i = 1; i < argc; ++i)
        if (std::strcmp(argv[i], "--verbose") == 0) verbose = true;

    std::printf("IQClassify Diagnose (Compiler-Vergleich)\n");
    std::printf("compiler=%s\n",
#if defined(__clang__)
                "clang"
#elif defined(__GNUC__)
                "gcc"
#else
                "other"
#endif
    );

    // Die Faelle entsprechen den in der Testsuite compilerabhaengigen
    // Szenarien (siehe docs/TESTSZENARIEN.md). Feste Seeds: die Signale
    // muessen zwischen zwei Laeufen identisch sein, sonst ist der Vergleich
    // wertlos.
    std::vector<Case> cases;
    {
        std::mt19937 rng(1);
        cases.push_back({"bpsk-clip1",
                         iqtest::clipPulse(iqtest::genPsk(rng, 2, 400, 8), 1.0)});
    }
    {
        std::mt19937 rng(2);
        cases.push_back({"bpsk-compress",
                         iqtest::compressPulse(iqtest::genPsk(rng, 2, 400, 8),
                                               3.0)});
    }
    {
        std::mt19937 rng(3);
        cases.push_back({"barker13", iqtest::genBarker(rng, 13, 8, 2)});
    }
    {
        std::mt19937 rng(4);
        cases.push_back({"frank8", iqtest::genFrank(rng, 8, 8)});
    }
    {
        std::mt19937 rng(815 + 100);
        std::vector<cd> sig = iqtest::genPsk(rng, 4, 800, 8);
        sig = iqtest::addPhaseNoise(rng, sig, 0.35);
        cases.push_back({"qpsk-pn035", sig});
    }
    {
        std::mt19937 rng(6);
        cases.push_back({"qpsk-plain", iqtest::genPsk(rng, 4, 400, 8)});
    }

    for (const Case& c : cases) report(c, verbose);
    std::printf("Ende\n");
    return 0;
}
