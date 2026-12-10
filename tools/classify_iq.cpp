// Dependency-free streaming CLI for little-endian interleaved IQ samples.
// The Python adapter handles SigMF JSON metadata; this tool only reads data.
#include "iqclassify/iqclassify.hpp"

#include <array>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
enum class Format { Cf32, Cf64, Ci16 };

template<class Unsigned>
Unsigned readLittleEndian(const unsigned char* bytes) {
    Unsigned result = 0;
    for (std::size_t i = 0; i < sizeof(Unsigned); ++i)
        result |= static_cast<Unsigned>(static_cast<Unsigned>(bytes[i]) << (8 * i));
    return result;
}

double readComponent(const unsigned char* bytes, Format format) {
    if (format == Format::Ci16) {
        const auto value = readLittleEndian<std::uint16_t>(bytes);
        const int signedValue = value >= 32768 ? static_cast<int>(value) - 65536
                                               : static_cast<int>(value);
        return signedValue / 32768.0;
    }
    if (format == Format::Cf32) {
        static_assert(sizeof(float) == 4 && std::numeric_limits<float>::is_iec559,
                      "cf32 requires IEEE-754 float");
        const auto bits = readLittleEndian<std::uint32_t>(bytes);
        float value;
        std::memcpy(&value, &bits, sizeof(value));
        return static_cast<double>(value);
    }
    static_assert(sizeof(double) == 8 && std::numeric_limits<double>::is_iec559,
                  "cf64 requires IEEE-754 double");
    const auto bits = readLittleEndian<std::uint64_t>(bytes);
    double value;
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

std::size_t parseSize(const std::string& value) {
    std::size_t end = 0;
    if (value.empty() || value.front() == '-')
        throw std::invalid_argument("Invalid sample count");
    const auto parsed = std::stoull(value, &end);
    if (end != value.size() || parsed > std::numeric_limits<std::size_t>::max())
        throw std::invalid_argument("Invalid sample count");
    return static_cast<std::size_t>(parsed);
}
} // namespace

int main(int argc, char** argv) {
    try {
        auto classifier = iqclassify::ClassifierConfig::robustReceiverProfile();
        iqclassify::StreamingConfig streaming;
        std::string path, formatName;
        bool csv = false;
        for (int i = 1; i < argc; ++i) {
            const std::string option = argv[i];
            if (option == "--help") {
                std::cout << "Usage: iqclassify_iq --format cf32_le|cf64_le|ci16_le "
                    "[--window N] [--overlap N] [--csv] [--standard] FILE|-\n";
                return 0;
            }
            if (option == "--csv") csv = true;
            else if (option == "--standard") classifier = iqclassify::ClassifierConfig{};
            else if (option == "--format" || option == "--window" || option == "--overlap") {
                if (++i == argc) throw std::invalid_argument("Missing option value");
                if (option == "--format") formatName = argv[i];
                else if (option == "--window") streaming.windowSamples = parseSize(argv[i]);
                else streaming.overlapSamples = parseSize(argv[i]);
            } else if (path.empty() && (option == "-" || (!option.empty() && option.front() != '-'))) path = option;
            else throw std::invalid_argument("Unexpected argument: " + option);
        }
        if (path.empty()) throw std::invalid_argument("Missing input FILE or -");
        Format format;
        std::size_t componentBytes;
        if (formatName == "cf32_le") { format = Format::Cf32; componentBytes = 4; }
        else if (formatName == "cf64_le") { format = Format::Cf64; componentBytes = 8; }
        else if (formatName == "ci16_le") { format = Format::Ci16; componentBytes = 2; }
        else throw std::invalid_argument("Specify --format cf32_le, cf64_le or ci16_le");
        std::ifstream file;
        if (path != "-") {
            file.open(path, std::ios::binary);
            if (!file) throw std::runtime_error("Cannot open IQ file");
        }
        std::istream& input = path == "-" ? std::cin : file;
        iqclassify::StreamingClassifier stream(classifier, streaming);
        constexpr std::size_t blockSamples = 4096;
        const std::size_t sampleBytes = 2 * componentBytes;
        std::vector<unsigned char> bytes(blockSamples * sampleBytes);
        std::vector<std::complex<double>> samples;
        samples.reserve(blockSamples);
        bool first = true;
        // Write results incrementally: even file-sized input does not require
        // retaining the pulse list. An input error returns nonzero.
        const auto write = [&](const std::vector<iqclassify::PulseResult>& pulses) {
            if (pulses.empty()) return;
            if (csv) {
                const auto data = iqclassify::pulsesToCsv(pulses);
                std::cout << data.substr(first ? 0 : data.find('\n') + 1);
            } else {
                const auto data = iqclassify::pulsesToJson(pulses);
                if (!first) std::cout << ',';
                std::cout << data.substr(1, data.size() - 2);
            }
            first = false;
        };
        if (!csv) std::cout << '[';
        while (input) {
            input.read(reinterpret_cast<char*>(bytes.data()),
                       static_cast<std::streamsize>(bytes.size()));
            const auto count = static_cast<std::size_t>(input.gcount());
            if (count % sampleBytes != 0)
                throw std::runtime_error("Truncated complex IQ sample");
            samples.clear();
            for (std::size_t i = 0; i < count; i += sampleBytes)
                samples.emplace_back(readComponent(bytes.data() + i, format),
                                     readComponent(bytes.data() + i + componentBytes, format));
            write(stream.push(samples.data(), samples.size()));
        }
        if (input.bad() || !input.eof()) throw std::runtime_error("IQ read error");
        write(stream.flush());
        if (!csv) std::cout << "]\n";
        else if (first) std::cout << iqclassify::pulsesToCsv({});
        if (!std::cout) throw std::runtime_error("Output write error");
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "iqclassify_iq: " << error.what() << '\n';
        return 1;
    }
}
