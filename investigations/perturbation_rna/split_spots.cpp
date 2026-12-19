// research/investigations/perturbation_rna/split_spots.cpp
// Verify every paired FASTQ spot from fasterq-dump and emit two mate streams.
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>

struct Fastq {
    std::string header, sequence, plus, quality;
};

bool read_fastq(std::istream& input, Fastq& record) {
    if (!std::getline(input, record.header)) {
        return false;
    }
    if (!std::getline(input, record.sequence) ||
        !std::getline(input, record.plus) ||
        !std::getline(input, record.quality)) {
        throw std::runtime_error("Truncated FASTQ record");
    }
    if (record.header.empty() || record.header[0] != '@' ||
        record.plus.empty() || record.plus[0] != '+' ||
        record.sequence.size() != record.quality.size()) {
        throw std::runtime_error("Malformed FASTQ record");
    }
    return true;
}

int main(int argc, char** argv) {
    try {
        if (argc != 5 && argc != 6) {
            throw std::runtime_error("usage: split_spots R1.fifo R2.fifo expected_pairs expected_bases [first_spot]");
        }
        std::ios::sync_with_stdio(false);
        const uint64_t expected_pairs = std::stoull(argv[3]);
        const uint64_t expected_bases = std::stoull(argv[4]);
        const uint64_t first_spot = argc == 6 ? std::stoull(argv[5]) : 1;
        std::array<std::ofstream, 2> outputs = {std::ofstream(argv[1]), std::ofstream(argv[2])};
        if (!outputs[0] || !outputs[1]) {
            throw std::runtime_error("Unable to open mate output streams");
        }
        std::array<Fastq, 2> mates;
        std::array<uint64_t, 2> bases{0, 0}, q30{0, 0};
        std::array<std::map<size_t, uint64_t>, 2> lengths;
        uint64_t pairs = 0;
        while (read_fastq(std::cin, mates[0])) {
            if (!read_fastq(std::cin, mates[1])) {
                throw std::runtime_error("Unpaired FASTQ spot");
            }
            const auto a = mates[0].header.substr(0, mates[0].header.find_first_of(" \t"));
            const auto b = mates[1].header.substr(0, mates[1].header.find_first_of(" \t"));
            if (a.size() < 4 || b.size() < 4 ||
                (a.substr(a.size() - 2) != "/1" && a.substr(a.size() - 2) != ".1") ||
                (b.substr(b.size() - 2) != "/2" && b.substr(b.size() - 2) != ".2") ||
                a.substr(0, a.size() - 2) != b.substr(0, b.size() - 2)) {
                throw std::runtime_error("Unexpected pair headers " + a + " " + b);
            }
            const std::string spot = a.substr(0, a.size() - 2);
            const size_t delimiter = spot.find_last_of('.');
            if (delimiter == std::string::npos || std::stoull(spot.substr(delimiter + 1)) != pairs + first_spot) {
                throw std::runtime_error("Nonconsecutive SRA spot ID: " + spot);
            }
            for (size_t i = 0; i < 2; ++i) {
                const auto& rec = mates[i];
                auto& out = outputs[i];
                out << spot << '\n' << rec.sequence << "\n+\n" << rec.quality << '\n';
                if (!out) {
                    throw std::runtime_error("Mate output stream failed");
                }
                bases[i] += rec.sequence.size();
                ++lengths[i][rec.sequence.size()];
                for (const unsigned char q : rec.quality) {
                    if (q < 33 || q > 126) {
                        throw std::runtime_error("Invalid quality character");
                    }
                    q30[i] += (q >= 63);
                }
            }
            ++pairs;
        }
        if (!std::cin.eof() || pairs != expected_pairs || (expected_bases != 0 && bases[0] + bases[1] != expected_bases)) {
            throw std::runtime_error("Unexpected FASTQ totals: " + std::to_string(pairs) +
                                     " pairs " + std::to_string(bases[0] + bases[1]) + " bases");
        }
        for (auto& output : outputs) {
            output.close();
            if (!output) {
                throw std::runtime_error("Mate output stream could not be closed");
            }
        }
        // Emit a complete library QC record; no per-read values are retained.
        std::cout << "{\"pairs\":" << pairs;
        for (size_t i = 0; i < 2; ++i) {
            std::cout << ",\"bases_R" << i+1 << "\":" << bases[i]
                      << ",\"q30_bases_R" << i+1 << "\":" << q30[i]
                      << ",\"Q30_R" << i+1 << "\":"
                      << static_cast<double>(q30[i]) / bases[i]
                      << ",\"lengths_R" << i+1 << "\":{";
            bool first = true;
            for (const auto& entry : lengths[i]) {
                if (!first) std::cout << ",";
                std::cout << "\"" << entry.first << "\":" << entry.second;
                first = false;
            }
            std::cout << "}";
        }
        std::cout << "}\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
