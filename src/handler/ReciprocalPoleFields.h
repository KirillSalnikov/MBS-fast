#pragma once

#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>
#include "compl.hpp"

// Per-pose diagnostic for the homogeneous, nonabsorbing column experiment.
// A path may be split into several beams. Test reverse membership only after
// collecting all beams, including paths whose exit is invisible.
class ReciprocalPoleFields {
public:
    using Jones = std::array<complex, 4>;
    using Path = std::vector<int>;

    ReciprocalPoleFields(const char *scaleFile, const char *outputFile)
    {
        if (!scaleFile && !outputFile) return;
        if (!scaleFile || !outputFile)
            throw std::invalid_argument("specify both reciprocal pole diagnostic files");
        std::ifstream input(scaleFile);
        if (!input) throw std::runtime_error("cannot open reciprocal pole scale list");
        double r;
        while (input >> r) {
            if (!(r > 0) || !std::isfinite(r))
                throw std::invalid_argument("pole size ratios must be positive and finite");
            scales.push_back(r);
        }
        if (!input.eof() || scales.empty())
            throw std::invalid_argument("invalid reciprocal pole scale list");
        total.resize(scales.size());
        output = outputFile;
    }

    bool active() const { return !scales.empty(); }
    const std::vector<double>& ratios() const { return scales; }

    std::vector<Jones>& record(const Path& path, bool visible)
    {
        auto& amplitudes = byPath[path];
        if (visible && amplitudes.empty()) amplitudes.resize(scales.size());
        return amplitudes;
    }

    void add(size_t size, const Jones& beam, std::vector<Jones>& visible)
    {
        for (size_t j = 0; j < beam.size(); ++j) {
            total[size][j] += beam[j];
            if (!visible.empty()) visible[size][j] += beam[j];
        }
    }

    void write() const
    {
        std::vector<Jones> missing(scales.size());
        for (const auto& entry : byPath) {
            const Path& path = entry.first;
            if (path.empty() || entry.second.empty()) continue;
            if (byPath.count(Path(path.rbegin(),path.rend()))) continue;
            for (size_t i = 0; i < scales.size(); ++i)
                for (size_t j = 0; j < 4; ++j) missing[i][j] += entry.second[i][j];
        }
        std::ofstream out(output);
        out.exceptions(std::ios::badbit | std::ios::failbit);
        out << std::scientific << std::setprecision(17);
        for (size_t i = 0; i < scales.size(); ++i) {
            for (const auto& v : total[i]) out << real(v) << ' ' << imag(v) << ' ';
            for (const auto& v : missing[i]) out << real(v) << ' ' << imag(v) << ' ';
            out << '\n';
        }
        out.close();
    }

private:
    std::string output;
    std::vector<double> scales;
    std::vector<Jones> total;
    std::map<Path, std::vector<Jones>> byPath;
};
