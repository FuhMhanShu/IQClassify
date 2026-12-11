// IQClassify - blockunabhaengige, begrenzte Streaming-Verarbeitung.
#pragma once

#include <mutex>
#include <vector>
#include "Classifier.hpp"

namespace iqclassify {

// Fenster und Ueberlappung in Originalsamples. Der Aufrufer dimensioniert
// den Kontext nach der maximal erwarteten Pulslaenge + Rauschreferenz.
// Kein Versprechen fuer Pulse, die laenger als der Kontext sind.
struct StreamingConfig {
    std::size_t windowSamples = 65536;
    std::size_t overlapSamples = 32768;
};

// Eine Instanz je chronologischem IQ-Strom. push/flush/reset sind gegen
// gleichzeitigen Zugriff geschuetzt; die Reihenfolge der Eingangsbloecke
// bleibt die Verantwortung des Aufrufers. Keine Callbacks unter dem Lock.
// Die Ergebnisindizes sind absolut seit reset(). Burst-Fusion gilt nur
// innerhalb eines Analysefensters, nicht ueber die gesamte Aufnahmedauer.
class StreamingClassifier {
public:
    explicit StreamingClassifier(const ClassifierConfig& classifierConfig,
                                 const StreamingConfig& streamingConfig = {});
    std::vector<PulseResult> push(const std::complex<double>* iq, std::size_t n);
    std::vector<PulseResult> pushF(const std::complex<float>* iq, std::size_t n);
    // Rest analysieren und Stream abschliessen. Danach reset() vor push().
    // Wiederholtes flush() liefert leer.
    std::vector<PulseResult> flush();
    void reset();
    std::size_t bufferedSamples() const;

private:
    template<class Sample>
    std::vector<PulseResult> pushImpl(const Sample* iq, std::size_t n);
    void process(bool final, std::vector<PulseResult>& output);

    ModulationClassifier classifier_;
    StreamingConfig config_;
    // Gespiegelter Ringpuffer: contiguous window fuer die bestehende
    // Batch-API, ohne beim Weiterschieben Ueberlappdaten zu kopieren.
    std::vector<std::complex<double>> ring_;
    std::size_t head_ = 0;
    std::size_t count_ = 0;
    std::vector<PulseResult> recent_;
    std::size_t base_ = 0;
    bool closed_ = false;
    mutable std::mutex mutex_;
};

} // namespace iqclassify
