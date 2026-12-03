// IQClassify - deterministische Testsignale fuer die Klassifikator-Testsuite.
//
// Die Generatoren entsprechen der Parameterwelt der Validierungsreferenz
// (RRC-Pulsformung alpha 0.25, FSK-Tonabstand 1/8, OFDM nfft 256, cp 64,
// Chirp-Hub 0.20). Alle Zufallsanteile laufen ueber std::mt19937 mit
// festen Seeds; die Suite ist dadurch voll reproduzierbar.

#pragma once

#include <complex>
#include <cstddef>
#include <random>
#include <vector>

namespace iqtest {

using cd = std::complex<double>;

// PSK mit M Phasenlagen (M = 2 -> BPSK, M = 4 -> QPSK).
std::vector<cd> genPsk(std::mt19937& rng, int m, std::size_t nsym, int sps,
                       double alpha = 0.25);

// Wie genPsk, meldet zusaetzlich den gesendeten Konstellationsindex je
// Symbol in der Konvention der Bibliothek (Bit 0 = +1 bei BPSK; bei QPSK
// Index = 2*bI + bQ mit bI = (Re < 0), bQ = (Im < 0)). Damit lassen sich
// Bitfehlerraten der Demodulation pruefen, ohne die Bit-Zuordnung der
// Bibliothek zu verwenden.
std::vector<cd> genPskSymbols(std::mt19937& rng, int m, std::size_t nsym,
                              int sps, std::vector<int>& indexOut,
                              double alpha = 0.25);

// Quadraturamplitude (16/64/256), gleichverteilig ueber das Levelgitter.
std::vector<cd> genQam(std::mt19937& rng, int m, std::size_t nsym, int sps,
                       double alpha = 0.25);

// Wie genQam, meldet zusaetzlich den Levelindex je Zweig (iI, iQ) ueber
// indexOut = iI*side + iQ (side = sqrt(m), Levelindex 0 = kleinster Pegel).
std::vector<cd> genQamSymbols(std::mt19937& rng, int m, std::size_t nsym,
                              int sps, std::vector<int>& indexOut,
                              double alpha = 0.25);

// 2-FSK mit Tonabstand sep (fraktional zur Abtastrate).
std::vector<cd> genFsk2(std::mt19937& rng, std::size_t nsym, int sps,
                        double sep = 1.0 / 8.0);

// Wie genFsk2, meldet zusaetzlich die gesendeten Bits (0 = unterer Ton,
// 1 = oberer Ton).
std::vector<cd> genFsk2Bits(std::mt19937& rng, std::size_t nsym, int sps,
                            std::vector<int>& bitsOut, double sep = 1.0 / 8.0);

// Linearer Chirp ueber die Bandbreite bw (fraktional).
std::vector<cd> genChirp(std::size_t nsamp, double bw, bool up = true);

// Frank-Code der Ordnung M (polyphase Radar-Code, Laenge N = M^2 Chips):
// Chip (i,j), i,j = 0..M-1, hat die Phase 2*pi*i*j/M; jedes Chip wird mit
// sps Samples RRC-geformt (alpha). Die Momentanfrequenz bildet eine Treppe
// mit M Stufen der Laenge M*sps (Stufenhub 1/(M*sps) fraktional).
std::vector<cd> genFrank(std::mt19937& rng, int m, int sps,
                         double alpha = 0.25);

// P-Code (polyphase Radar-Code, Lewis-Kretschmer), p = 1..4:
//   P1: Laenge M^2, Phase(m,n) = -(pi/M)(M-2m)(M-2n)
//   P2: Laenge M^2, Phase(m,n) = -(pi/M)(M-2m)(M-2n-1)
//   P3: Laenge M,   Phase(m)   =  (pi/M) m^2          (Chirp-artig)
//   P4: Laenge M,   Phase(m)   =  (pi/M) m^2 - pi m   (Chirp-artig)
// Chips RRC-geformt mit sps Samples (alpha). P1/P2 bilden wie der Frank-Code
// eine Frequenz-Treppe, P3/P4 sind lineare Chirps.
std::vector<cd> genPcode(std::mt19937& rng, int p, int m, int sps,
                         double alpha = 0.25);

// Barker-Code der Laenge len (2,3,4,5,7,11,13) als BPSK-Puls: Chips +/-1
// nach der Barker-Folge, repeats Perioden, RRC-geformt mit sps Samples.
std::vector<cd> genBarker(std::mt19937& rng, int len, int sps,
                          int repeats = 1, double alpha = 0.25);

// Bekannte Barker-Folgen (+1/-1), Index = Laenge.
const std::vector<int>& barkerSeq(int len);

// Unmodulierter Traeger (CW) mit Zufallsphase.
std::vector<cd> genCw(std::mt19937& rng, std::size_t nsamp);

// Amplitudenschwankende Variante eines Pulses (Huellkurve multipliziert,
// anschliessend auf mittlere Leistung 1 normiert):
//   mode 0: Zufallsamplitude pro Sample in [1-depth, 1] (depth z. B. 0.7)
//   mode 1: langsamer Sinus-Fade zwischen 1-depth und 1
//   mode 2: Gauss'scher Einbruch in der Pulsmitte um den Faktor (1-depth)
std::vector<cd> applyEnv(const std::vector<cd>& sig, int mode, double depth,
                         std::mt19937& rng);

// OFDM: nfft Nutztraeger, cp Samples zyklisches Praefix, nsym Symbole,
// load Anteil belegter Traeger (symmetrisch um DC, QPSK-Beladung).
std::vector<cd> genOfdm(std::mt19937& rng, int nfft, int cp, int nsym,
                        double load = 1.0);

// Frequenzverschiebung um fc (fraktional, Vorzeichen wie die Referenz).
std::vector<cd> mix(const std::vector<cd>& sig, double fc);

// Additives weisses Gaussrauschen auf ein Signal mit 1 mittlerer Leistung.
std::vector<cd> noised(std::mt19937& rng, const std::vector<cd>& sig,
                       double snrDb);

// IQ-Strom-Recorder: platziert Pulse (sequenziell oder ueberlagert) und
// fuelle Zwischenraeume mit schwachem Schweberausch.
class Recorder {
public:
    static constexpr std::size_t kAtEnd =
        static_cast<std::size_t>(-1);

    explicit Recorder(double silenceSigma = 0.008)
        : sigma_(silenceSigma) {}

    void silence(std::size_t nsamp);

    // Fuegt einen Puls bei fc und SNR snrDb hinzu; at gibt die absolute
    // Startposition an (kAtEnd: anhaengen am Ende).
    void add(const std::vector<cd>& sig, double fc, double snrDb,
             std::size_t at = kAtEnd);

    const std::vector<cd>& buffer() const { return buf_; }

private:
    std::vector<cd> buf_;
    double sigma_;
    int silenceCount_ = 0;
    int pulseCount_ = 0;
};

}  // namespace iqtest
