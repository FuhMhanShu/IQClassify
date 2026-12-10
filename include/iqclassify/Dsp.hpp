// IQClassify - interne DSP-Hilfsfunktionen (FFT, Statistik).
// Dieser Header ist ein Implementierungsdetail; Anwender binden
// iqclassify.hpp ein.

#pragma once

#include <atomic>
#include <complex>
#include <cstddef>
#include <exception>
#include <mutex>
#include <thread>
#include <utility>
#include <vector>

namespace iqclassify {
namespace detail {

using cd = std::complex<double>;

// Kleinstgroesse >= x, die eine Zweierpotenz ist.
std::size_t pow2ceil(std::size_t x);

// Fouriertransformierte in place, Laenge muss Zweierpotenz sein.
// forward: negativer Exponent; invert: positiver Exponent, 1/n-Skalierung.
// Ruft intern pocketfft auf (unterstuetzt beliebige Laengen, daher ohne
// Einschraenkung sicher); die Zweierpotenz-Anforderung haelt den
// Aufrufer einfach und die Plancache-Nutzung vorhersagbar).
void fftInPlace(std::vector<cd>& a, bool invert);

// Fouriertransformierte einer kopierten Quelle (Nullen angehaengt bis n).
std::vector<cd> fftPadded(const cd* x, std::size_t len, std::size_t n,
                          bool invert);

// 10*log10 mit Untergrenze gegen -300 dB.
double db10(double v);

// Median einer Liste (Mittel der mittleren beiden Elemente bei gerader Zahl).
double median(std::vector<double>& v);
double medianOf(const std::vector<double>& v);

// 2n auf Zweierpotenz gerundet (Pufferlaenge fuer zykische Korrelationen).
std::size_t protoPad(std::size_t n);

// Impuls-Begrenzer (Despiker) fuer Stoerimpulse auf einem Puls.
//
// Physik: ein Zuend-, ESD- oder Schaltimpuls ist ein bis wenige Samples
// langer Ausreisser weit ueber dem lokalen Pegel. Er ist *nicht* bandbegrenzt
// (er entsteht hinter dem Empfangsfilter bzw. im ADC) und verfaelscht damit
// drei Dinge gleichzeitig: die Huellkurvenstatistik (CV/PAPR ->
// OFDM-Fehlalarm), das Spektrum (Bandbreite, Bandaufteilung, SNR) und die
// Momentanfrequenz (Phasenspruenge).
//
// Verfahren: Referenz ist der gleitende Median des Betrags ueber
// 2*win+1 Samples. Ist ein Sample deutlich groesser als diese Referenz
// (Faktor `ratio`) und bleibt der Ausreisser kurz (zusammenhaengender Lauf
// hoechstens `maxRun` Samples), wird der Betrag auf den *lokalen Median*
// gezogen (nicht nur auf die Schwelle - ein auf `ratio` mal Median
// begrenzter Impuls waere selbst noch ein Ausreisser von 10 dB). Die *Phase
// bleibt erhalten*, denn bei PSK/QAM traegt sie die Information und ein
// Impuls ist ein additiver Stoerzeiger.
//
// Warum der Median und nicht der Nachbarwert: ein Impuls darf bis zu
// `maxRun` Samples breit sein; der Median ueber ein Fenster von 9 Samples
// bleibt davon unbeeinflusst. Warum `maxRun`: ein *breiter* Ausreisser ist
// kein Impuls, sondern ein anderes Signal (z. B. ein staerkerer Puls im
// selben Band) und wird nicht angetastet.
//
// QAM256 hat ein Verhaeltnis Spitze/Median von etwa 2.2 und bleibt bei
// `ratio` >= 3 unberuehrt; ein OFDM-Puls (Rayleigh-Huellkurve) wird nur an
// wenigen Ausreissern und dort nur leicht beschnitten. Digitale Stille
// (Median ~ 0) wird uebersprungen.
//
// ---- Nur Pulse reparieren, nie Rauschen
//
// Ein Ausreisser-Kriterium relativ zum *lokalen* Median ist blind dafuer, ob
// die Umgebung Signal oder Rauschen ist: in Rauschen ueberschreiten rund
// 0.2 % der Samples das Dreifache des lokalen Medians (Rayleigh-Verteilung,
// P(|n| > 3*med) = exp(-9 ln2) = 0.002). Solche Spitzen zu interpolieren ist
// nicht nur nutzlos, es veraendert die Statistik eines ansonsten
// unberuehrten Ausschnitts: gemessen kippte ein Barker-7-Puls (56 Samples,
// 20 dB SNR) von "BarkerCode" (Konfidenz 0.79) auf "BPSK" (0.90), nachdem
// der Begrenzer zwei *Rausch*spitzen im Segmentvorlauf interpoliert hatte.
//
// Deshalb die Bedingung "in Signal eingebettet": der groesste Nachbarwert
// ausserhalb des Laufs (`nbMax`, Amplitude) muss um `floorDb` ueber dem
// Amplituden-Rauschboden des Puffers liegen (floorAmp = sqrt(Rauschleistung
// pro Sample), siehe PulseSegmenter::noiseFloor). Nur dann ist der Lauf ein
// Stoerimpuls *auf* einem Puls. Ist floorAmp <= 0, entfaellt die Bedingung
// (dann entscheidet allein das Spitzen-/Plateau-Kriterium).
//
// Dokumentierte Grenze: besteht der Puffer ausschliesslich aus Signal (kein
// Stilleanteil), schaetzt noiseFloor den Boden aus dem Signal selbst; dann
// liegt `nbMax` nicht mehr floorDb ueber dem Boden und die Impulsreparatur
// unterbleibt. Fuer Aufnahmen mit Einschaltluecken - der Normalfall - ist
// der Boden korrekt.
//
// Gibt die Anzahl der korrigierten Samples zurueck (0 = unveraendert).
std::size_t despike(std::vector<cd>& y, std::size_t win, double ratio,
                    std::size_t maxRun, double floorAmp = 0.0,
                    double floorDb = 6.0);

// ---- Zyklische Kohaerenz (zyklostationaeres Merkmal zweiter/ vierter
// Ordnung)
//
// Fuer ein Signal y[n] ist
//     Q_m = |sum_n y[n]^m| / sum_n |y[n]|^m     (0 <= Q_m <= 1)
// der Betrag des zyklischen Moments der Ordnung m, normiert auf das
// m-te absolute Moment. Physikalisch ist das die Amplitude der Spektrallinie
// bei der zyklischen Frequenz alpha = 0 des m-ten Potenzsignals; nach
// Entfernung von Traeger und Chirprate entspricht sie der
// Phasensymmetrie der Konstellation:
//
//   - BPSK: Symbole sind reell -> y^2 ist konstant positiv -> Q_2 ~ 1
//   - QPSK: Symbole auf 4 Phasen -> y^2 hat 2 gleichphasige Lagen
//     (0 und pi), deren Summe sich aufhebt -> Q_2 ~ 0, Q_4 ~ 1
//   - QAM >= 16: amplitudenmoduliert, Q_2 ~ 0, Q_4 klein
//   - CW: exakt konstante Phase -> Q_m ~ 1 (fuer jedes m)
//
// Der grosse Vorteil gegenueber Phasenfaltung auf den Symbolen: die Statistik
// braucht *keine* Symboltakt-Schaetzung und ist invariant gegen eine
// globale Phasendrehung (|sum y^m| bleibt unter y -> y*e^{j*phi} gleich),
// gegen Amplitudenskalierung (Zaehler und Nenner skalieren gleich) und
// gegen die Lage im Band. Sie ist damit der robusteste BPSK/QPSK- und
// CW-Unterscheider und zugleich das Guetemass fuer den Autofokus.
//
// stride > 1 wertet nur jedes stride-te Sample aus (Autofokus-Performance);
// fuer die Entscheidung selbst wird stride = 1 verwendet.
double cyclicCoherence(const std::vector<cd>& y, int m, std::size_t stride);

// ---- Autofokus auf die Chirprate (Traegerdrift-Entzerrung)
//
// Sucht die Chirprate `a` (Einheit cycles/sample^2, Phase = -pi*a*t^2), die
// die zyklische Kohaerenz maximiert. Verfahren: grobes Raster der Breite
// 1/n^2 (dann ist der Phasenschritt des Dechirp-Faktors unter pi, also
// eindeutig), danach Halbierung mit Nachbarschaftsvergleich.
//
// Warum ueberhaupt ein kohaerenter Suchlauf: die Steigung aus einem
// Kleinste-Quadrate-Fit an die Momentanfrequenz hat eine Rauschgrenze von
// etwa 5e-7 cycles/sample^2 (gemessen bei 3700 Samples, 20 dB). Ein Fehler
// df in der Rate erzeugt aber eine Restphase von pi*df*n^2 - bei n = 3700
// sind das schon bei df = 5e-7 rund 21 rad. Der Kleinste-Quadrate-Schaetzer
// ist damit *strukturell* zu ungenau: er zerstoert saubere Pulse, wenn man
// ihn anwendet. Die kohaerente Suche erreicht df ~ 5e-9 (Faktor 100) und
// kostet nur wenige Auswertungen auf einem dezimierten Signal.
//
// a0 ist der Startpunkt (z. B. der Kleinste-Quadrate-Schaetzer), `range` die
// halbe Suchbreite. Rueckgabe: beste Chirprate; *bestQ erhaelt die dort
// erreichte Kohaerenz (0, wenn keine gefunden wurde), *evals die Anzahl der
// Auswertungen (fuer die Laufzeitdokumentation).
double autofocusChirpRate(const std::vector<cd>& y, double a0, double range,
                          double* bestQ = nullptr, int* evals = nullptr);

// Ergebnis einer robusten Geradenanpassung y = slope*x + intercept.
struct RobustLine {
    double slope = 0.0;
    double intercept = 0.0;
    // Bestimmtheitsmass, berechnet NUR auf den Inliern (Ausreisser duerfen
    // die Guete einer ansonsten klaren Gerade nicht bestrafen).
    double r2 = 0.0;
    // Anteil der Inlier an der gewichteten Gesamtmasse [0,1]. Trennt
    // "Gerade mit Stoerungen" (hoch) von "zwei Moden / Treppe" (niedrig).
    double inlierFrac = 0.0;
    // Robuste Streuung der Residuen (1.4826*MAD) in y-Einheiten.
    double sigma = 0.0;
};

// Robuste Geradenanpassung: gewichtete Kleinste-Quadrate-Startloesung,
// danach Iteratively Reweighted Least Squares mit Tukey-Biweight
// (c = 4.685, 99 %-Effizienz unter Gauss-Rauschen). Die Skala kommt aus dem
// Median der absoluten Residuen (MAD), ist also selbst ausreisserfest.
// Damit beeinflussen Phasen-Entpackungsspruenge, kurze Frequenz-Einbrueche
// und Amplituden-Notches (dort ist die Phase Zufall) den Fit nicht, waehrend
// eine echte Kruemmung oder ein Zwei-Ton-Signal weiterhin einen niedrigen
// R^2 und einen niedrigen Inlier-Anteil liefert.
//
// x/y/w zeigen auf n Werte (w > 0). Nicht-endliche Werte werden
// uebersprungen. Bei n == 0 oder Gesamtgewicht 0 bleibt das Ergebnis 0.
RobustLine robustLineFit(const double* x, const double* y, const double* w,
                         std::size_t n);

// Kontinuierliche Phase (Unwrapping +-pi) einer komplexen Folge; das erste
// Element ist phase(y[0]).
std::vector<double> unwrapPhase(const std::vector<cd>& y);

// Root-raised-cosine-Impulsantwort (Sender-/Empfangsfilter), summen-
// normiert auf 1. sps Samples pro Symbol, Rolloff alpha, Laenge
// span*sps+1 Taps. Analytische Stammfunktion an allen Singularitaeten.
std::vector<double> rrcTaps(long sps, double alpha, long span);

// Effektive Thread-Anzahl: requested <= 0 -> automatisch
// (min(hardware_concurrency, 8)); sonst min(requested, hardware_concurrency).
unsigned effectiveThreads(int requested);

// Fuehrt f(i) fuer i in [0, n) verteilt auf bis zu `threads` Threads aus
// (atomarer Work-Counter; threads <= 1 oder n == 0 -> seriell im aufrufenden
// Thread). pocketfft-Plancache und fftInPlace sind thread-sicher.
//
// Ausnahmen: f(i) darf werfen. Die Ausnahme wird in std::exception_ptr
// gesichert, die uebrigen Arbeiter brechen ab, alle Threads werden gejoint und
// die erste Ausnahme wird im aufrufenden Thread erneut geworfen. Ohne diese
// Behandlung wuerde jede Ausnahme in einem std::thread zu std::terminate -
// bei einer Bibliothek, die in fremde Prozesse eingebettet wird, waere das
// ein Programmabbruch aus einer Allokationsfehlersituation heraus.
// Ebenfalls abgesichert: schlaegt schon das Erzeugen eines Threads fehl,
// werden die bereits laufenden vor dem Weiterwerfen eingeholt (sonst
// terminiert der Destruktor eines joinable std::thread).
template <typename F>
void parallelFor(std::size_t n, unsigned threads, F&& f) {
    if (n == 0) return;
    if (threads <= 1) {
        for (std::size_t i = 0; i < n; ++i) f(i);
        return;
    }
    if (threads > n) threads = static_cast<unsigned>(n);
    std::atomic<std::size_t> next{0};
    std::exception_ptr failure;
    std::mutex failureMutex;
    // Ein Fehler beendet die gesamte Schleife: der Zaehler wird auf n
    // gesetzt, damit kein Arbeiter noch neue Indizes zieht.
    const auto worker = [&]() noexcept {
        try {
            for (;;) {
                const std::size_t i = next.fetch_add(1);
                if (i >= n) return;
                f(i);
            }
        } catch (...) {
            const std::lock_guard<std::mutex> lock(failureMutex);
            if (!failure) failure = std::current_exception();
            next.store(n);
        }
    };
    std::vector<std::thread> pool;
    pool.reserve(threads - 1);
    try {
        for (unsigned t = 1; t < threads; ++t) pool.emplace_back(worker);
    } catch (...) {
        next.store(n);
        for (auto& th : pool) th.join();
        throw;
    }
    worker();
    for (auto& th : pool) th.join();
    if (failure) std::rethrow_exception(failure);
}

}  // namespace detail
}  // namespace iqclassify
