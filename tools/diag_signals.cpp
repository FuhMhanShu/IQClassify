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
#include "iqclassify/Dsp.hpp"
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

std::uint64_t hashDoubles(const std::vector<double>& v) {
    std::uint64_t h = 1469598103934665603ULL;
    for (const double x : v) {
        unsigned char buf[sizeof(double)];
        std::memcpy(buf, &x, sizeof(double));
        for (std::size_t i = 0; i < sizeof(double); ++i) {
            h ^= buf[i];
            h *= 1099511628211ULL;
        }
    }
    return h;
}

// Primitiv-Pruefsummen: lokalisieren, *welche* Bausteine zwischen zwei
// Compilern abweichen, bevor ein ganzer Fall verglichen wird. Reine
// Ganzzahlarithmetik (mt19937, Mischen) muss identisch sein; alles, was
// cos/sin/sqrt/log oder std::complex benutzt, ist der eigentliche
// Verdaechtige.
void reportPrimitives(bool verbose) {
    {
        std::mt19937 rng(1);
        std::vector<double> v;
        v.reserve(1024);
        for (int i = 0; i < 1024; ++i) v.push_back(iqtest::uniform01(rng));
        std::printf("prim-uniform01         %016llx\n",
                    static_cast<unsigned long long>(hashDoubles(v)));
    }
    {
        std::mt19937 rng(2);
        std::vector<double> v;
        v.reserve(1024);
        for (int i = 0; i < 1024; ++i) v.push_back(iqtest::normalSample(rng));
        std::printf("prim-normalSample      %016llx\n",
                    static_cast<unsigned long long>(hashDoubles(v)));
    }
    {
        std::mt19937 rng(3);
        std::vector<double> v;
        v.reserve(256);
        for (int i = 0; i < 256; ++i)
            v.push_back(static_cast<double>(iqtest::uniformInt(rng, 0, 3)));
        std::printf("prim-uniformInt        %016llx\n",
                    static_cast<unsigned long long>(hashDoubles(v)));
    }
    {
        std::vector<double> v;
        for (int i = 0; i < 64; ++i) {
            const double a = 0.1 * static_cast<double>(i);
            v.push_back(std::cos(a));
            v.push_back(std::sin(a));
        }
        std::printf("prim-cos-sin           %016llx\n",
                    static_cast<unsigned long long>(hashDoubles(v)));
    }
    {
        std::vector<double> v;
        for (int i = 1; i <= 64; ++i) {
            const double x = static_cast<double>(i) * 0.1;
            v.push_back(std::sqrt(x));
            v.push_back(std::log(x));
        }
        std::printf("prim-sqrt-log          %016llx\n",
                    static_cast<unsigned long long>(hashDoubles(v)));
    }
    {
        const std::vector<double> taps = iqclassify::detail::rrcTaps(8, 0.25, 4);
        std::printf("prim-rrcTaps           %016llx\n",
                    static_cast<unsigned long long>(hashDoubles(taps)));
        // Einzelne Taps mit voller Praezision: Tap 16 ist der Mittelwert
        // (t = 0, reine Arithmetik), Tap 8 und 0 durchlaufen die
        // sin/cos-Zweige. So ist im Log ablesbar, welcher Zweig abweicht.
        if (taps.size() > 16) {
            std::printf("prim-rrc-tap0          %.17g\n", taps[0]);
            std::printf("prim-rrc-tap8          %.17g\n", taps[8]);
            std::printf("prim-rrc-tap16         %.17g\n", taps[16]);
        }
    }
    {
        // Dieselben Argumente wie in rrcTaps(8, 0.25, 4), getrennt nach
        // sin/cos: zeigt, ob eine libm-Funktion bei *diesen* Argumenten
        // abweicht oder erst die Verrechnung (z. B. sincos-Zusammenfassung).
        const double pi = 3.14159265358979323846;
        const double alpha = 0.25;
        const long ntaps = 4 * 8 + 1;
        std::vector<double> vs;
        std::vector<double> vc;
        for (long i = 0; i < ntaps; ++i) {
            const double t =
                (static_cast<double>(i) - (ntaps - 1) / 2.0) / 8.0;
            vs.push_back(std::sin(pi * t * (1.0 - alpha)));
            vc.push_back(std::cos(pi * t * (1.0 + alpha)));
        }
        std::printf("prim-rrc-sin           %016llx\n",
                    static_cast<unsigned long long>(hashDoubles(vs)));
        std::printf("prim-rrc-cos           %016llx\n",
                    static_cast<unsigned long long>(hashDoubles(vc)));
        if (verbose) {
            for (long i = 0; i < ntaps; ++i)
                std::printf("    tap[%2ld] sin=%.17g cos=%.17g\n", i,
                            vs[static_cast<std::size_t>(i)],
                            vc[static_cast<std::size_t>(i)]);
        }
    }
    {
        // std::complex-Arithmetik (Summe ueber 64 Produkte).
        cd acc(0.0, 0.0);
        for (int i = 0; i < 64; ++i) {
            const cd a(std::cos(0.05 * i), std::sin(0.07 * i));
            const cd b(std::cos(0.11 * i), std::sin(0.13 * i));
            acc += a * b;
        }
        const std::vector<cd> v{acc};
        std::printf("prim-complex-mul       %016llx\n",
                    static_cast<unsigned long long>(hashSamples(v)));
    }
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
        // Stufen derselben Erzeugung: roh (Generator), ungeclippt mit anderem
        // Seed (nur Generator) und geclippt. Damit laesst sich ablesen, ob die
        // Abweichung im Generator (RRC/Leistungsnormierung) oder erst in der
        // Nachbearbeitung (clipPulse) entsteht.
        std::mt19937 rng(1);
        cases.push_back({"bpsk-raw", iqtest::genPsk(rng, 2, 400, 8)});
    }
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

    reportPrimitives(verbose);
    for (const Case& c : cases) report(c, verbose);
    std::printf("Ende\n");
    return 0;
}
