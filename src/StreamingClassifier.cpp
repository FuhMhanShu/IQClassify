#include "iqclassify/StreamingClassifier.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace iqclassify {

StreamingClassifier::StreamingClassifier(const ClassifierConfig& classifierConfig,
                                         const StreamingConfig& streamingConfig)
    : classifier_(classifierConfig), config_(streamingConfig) {
    if (config_.windowSamples == 0 || config_.overlapSamples < 2 ||
        config_.overlapSamples >= config_.windowSamples ||
        config_.windowSamples - config_.overlapSamples < 2)
        throw std::invalid_argument("Invalid streaming window/overlap");
    if (config_.windowSamples > ring_.max_size() / 2)
        throw std::length_error("Streaming window exceeds ring capacity");
    ring_.resize(2 * config_.windowSamples);
}

template<class Sample>
std::vector<PulseResult> StreamingClassifier::pushImpl(const Sample* iq,
                                                       std::size_t n) {
    std::lock_guard<std::mutex> lock(mutex_);
    if (closed_) throw std::logic_error("Reset closed IQ stream before push");
    if (n != 0 && iq == nullptr) throw std::invalid_argument("Null IQ block");
    if (n > std::numeric_limits<std::size_t>::max() - base_ - count_)
        throw std::overflow_error("IQ stream sample index overflow");
    std::vector<PulseResult> output;
    while (n > 0) {
        const auto count = std::min(n, config_.windowSamples - count_);
        std::size_t writePos = (head_ + count_) % config_.windowSamples;
        for (std::size_t i = 0; i < count; ++i) {
            const std::complex<double> sample(static_cast<double>(iq[i].real()),
                                               static_cast<double>(iq[i].imag()));
            ring_[writePos] = sample;
            ring_[writePos + config_.windowSamples] = sample;
            if (++writePos == config_.windowSamples) writePos = 0;
        }
        count_ += count;
        iq += count;
        n -= count;
        if (count_ == config_.windowSamples) process(false, output);
    }
    return output;
}

std::vector<PulseResult> StreamingClassifier::push(
    const std::complex<double>* iq, std::size_t n) {
    return pushImpl(iq, n);
}

std::vector<PulseResult> StreamingClassifier::pushF(
    const std::complex<float>* iq, std::size_t n) {
    return pushImpl(iq, n);
}

void StreamingClassifier::process(bool final, std::vector<PulseResult>& output) {
    const auto hop = config_.windowSamples - config_.overlapSamples;
    const auto left = base_ == 0 ? 0 : config_.overlapSamples / 2;
    const auto right = final ? count_ : hop + config_.overlapSamples / 2;
    auto pulses = classifier_.classify(ring_.data() + head_, count_);
    const std::size_t previousCount = recent_.size();
    for (auto& pulse : pulses) {
        // Grobe Zeitgrenzen sind bei Rauschen stabiler als eine einzelne
        // Amplitudenschwelle. Die Besitzgrenze liegt mitten im Ueberlapp.
        const auto middle = pulse.startSample + pulse.numSamples / 2;
        if (middle < left || (!final && middle >= right)) continue;
        pulse.truncated = pulse.truncated || pulse.startSample == 0 ||
            pulse.startSample + pulse.numSamples >= count_;
        pulse.startSample += base_;
        pulse.startSampleFine += base_;
        // Messungen an zwei Fenstergrenzen koennen leicht verschoben
        // sein. Nur stark zeitlich ueberlappende, frequenznahe Pulse
        // sind Duplikate (benachbarte echte Pulse bleiben getrennt).
        const auto duplicate = [&](const PulseResult& old) {
            const auto lo = std::max(old.startSample, pulse.startSample);
            const auto hi = std::min(old.startSample + old.numSamples,
                                     pulse.startSample + pulse.numSamples);
            double distance = std::abs(old.centerFreqRefined - pulse.centerFreqRefined);
            distance = std::min(distance, 1.0 - distance);
            return hi > lo && static_cast<double>(hi - lo) >
                0.5 * static_cast<double>(std::min(old.numSamples, pulse.numSamples)) &&
                distance < 0.25 * std::min(static_cast<double>(old.bandwidthNorm),
                                           static_cast<double>(pulse.bandwidthNorm));
        };
        if (std::any_of(recent_.begin(),
                recent_.begin() + static_cast<std::ptrdiff_t>(previousCount),
                duplicate)) continue;
        if (pulse.truncated) pulse.ambiguous = true;
        recent_.push_back(pulse);
        output.push_back(std::move(pulse));
    }
    if (!final) {
        base_ += hop;
        head_ = (head_ + hop) % config_.windowSamples;
        count_ -= hop;
        recent_.erase(std::remove_if(recent_.begin(), recent_.end(),
            [&](const PulseResult& pulse) {
                return pulse.startSample + pulse.numSamples <= base_;
            }), recent_.end());
    }
}

std::vector<PulseResult> StreamingClassifier::flush() {
    std::lock_guard<std::mutex> lock(mutex_);
    std::vector<PulseResult> output;
    if (!closed_) {
        if (count_ != 0) process(true, output);
        head_ = count_ = 0;
        recent_.clear();
        closed_ = true;
    }
    return output;
}

void StreamingClassifier::reset() {
    std::lock_guard<std::mutex> lock(mutex_);
    base_ = 0;
    head_ = count_ = 0;
    recent_.clear();
    closed_ = false;
}

std::size_t StreamingClassifier::bufferedSamples() const {
    std::lock_guard<std::mutex> lock(mutex_);
    return count_;
}

} // namespace iqclassify
