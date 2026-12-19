// reviews/final/scan_starts.cpp
// Enumerate every left endpoint in the pooled footprints. At a fixed start
// the widths that touch a target form an integer interval. Prefix sums of
// the width increments reconstruct all requested probabilities at once.
#include <algorithm>
#include <cassert>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using Interval = std::pair<int, int>;
using Intervals = std::map<std::string, std::vector<Interval>>;

Intervals read_bed(const char *path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error(std::string("Cannot open ")+path);
    Intervals data;
    std::string chrom;
    int start, end;
    while (in >> chrom) {
        if (!(in >> start >> end) || start < 0 || end <= start)
            throw std::runtime_error("Invalid BED3 record");
        auto &g = data[chrom];
        if (!g.empty() && g.back().second >= start)
            throw std::runtime_error("Use sorted, reduced non-adjacent regions");
        g.emplace_back(start, end);
    }
    if (data.empty()) throw std::runtime_error("Empty input");
    return data;
}

int main(int argc, char **argv) {
    if (argc != 4) throw std::runtime_error("Usage: scan_starts space.bed target.bed maxWidth");
    auto regions = read_bed(argv[1]);
    auto targets = read_bed(argv[2]);
    int maxw = std::stoi(argv[3]);
    if (maxw < 1 || maxw > 1000000) throw std::runtime_error("Unexpected maximum width");
    std::vector<long long> all(maxw+2), hits(maxw+2);
    for (const auto &[chr, r]: regions) {
        auto t = targets[chr].begin();
        for (const auto &[left, right]: r) {
            for (int start=left; start<right; ++start) {
                while (t!=targets[chr].end() && start>=t->second) ++t;
                int limit=std::min(maxw, right-start);
                ++all[1];
                --all[limit+1];
                if (t==targets[chr].end()) continue;
                int minw=std::max(1, t->first-start+1);
                if (minw<=limit) {
                    ++hits[minw];
                    --hits[limit+1];
                }
            }
        }
    }
    for (int w=1; w<=maxw; ++w) {
        all[w]+=all[w-1];
        hits[w]+=hits[w-1];
        assert(all[w]>=hits[w] && hits[w]>=0);
        std::cout<<w<<"\t"<<all[w]<<"\t"<<hits[w]<<"\n";
    }
}
