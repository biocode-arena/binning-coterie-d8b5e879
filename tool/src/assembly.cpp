#include "assembly.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <map>
#include <memory>
#include <stdexcept>

#include "parallel.h"

namespace {

std::string slurp(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::runtime_error("cannot open " + path);
    in.seekg(0, std::ios::end);
    std::string s((size_t)in.tellg(), '\0');
    in.seekg(0);
    in.read(s.data(), (std::streamsize)s.size());
    if (!in) throw std::runtime_error("cannot read " + path);
    return s;
}

}  // namespace

Assembly read_assembly(const std::string& fasta, const std::string& depth_table) {
    Assembly a;
    {
        std::string text = slurp(fasta);
        size_t at = 0;
        while (at < text.size()) {
            size_t nl = text.find('\n', at);
            if (nl == std::string::npos) nl = text.size();
            if (text[at] == '>') {
                size_t e = at + 1;
                while (e < nl && !std::isspace((unsigned char)text[e])) ++e;
                a.name.emplace_back(text, at + 1, e - at - 1);
                a.seq.emplace_back();
            } else if (!a.seq.empty()) {
                size_t e = nl;
                while (e > at && std::isspace((unsigned char)text[e - 1])) --e;
                a.seq.back().append(text, at, e - at);
            }
            at = nl + 1;
        }
    }
    int n = a.size();
    if (!n) throw std::runtime_error("no contigs in " + fasta);
    a.index.reserve(n * 2);
    a.length.resize(n);
    for (int i = 0; i < n; ++i) {
        a.length[i] = (int64_t)a.seq[i].size();
        a.index.emplace(a.name[i], i);
    }
    parallel_for(n, 64, [&](size_t i, int) {
        for (char& c : a.seq[i]) c &= (char)~32;
    });

    std::string text = slurp(depth_table);
    size_t at = 0;
    bool header = true;
    while (at < text.size()) {
        size_t nl = text.find('\n', at);
        if (nl == std::string::npos) nl = text.size();
        std::vector<const char*> f{text.data() + at};
        for (size_t i = at; i < nl; ++i)
            if (text[i] == '\t') f.push_back(text.data() + i + 1);
        if (header) {
            header = false;
            a.samples = f.size() >= 4 ? (int)(f.size() - 3 + 1) / 2 : 0;
            a.depth.assign((size_t)n * a.samples, -1.0);
            a.variance.assign((size_t)n * a.samples, -1.0);
        } else if (f.size() >= 3) {
            std::string id(f[0], f[1] - 1);
            auto hit = a.index.find(id);
            if (hit != a.index.end()) {
                for (int s = 0; s < a.samples; ++s) {
                    size_t c = 3 + 2 * (size_t)s, k = (size_t)hit->second * a.samples + s;
                    if (c < f.size()) a.depth[k] = std::max(0.0, std::strtod(f[c], nullptr));
                    if (c + 1 < f.size()) a.variance[k] = std::max(0.0, std::strtod(f[c + 1], nullptr));
                    if (!std::isfinite(a.depth[k])) a.depth[k] = -1;
                    if (!std::isfinite(a.variance[k])) a.variance[k] = -1;
                }
            }
        }
        at = nl + 1;
    }
    return a;
}

std::vector<OverlapEdge> end_overlaps(const Assembly& a, int& graph_k) {
    constexpr int SEED = 31, REACH = 320;
    int n = a.size();
    auto code = [](char c) -> int { return c == 'A' ? 0 : c == 'C' ? 1 : c == 'G' ? 2 : c == 'T' ? 3 : -1; };
    // Oriented strings: flag 0 reads the contig forward, 1 reads its reverse complement.
    auto base = [&](int c, int rev, int64_t i) -> int {
        const std::string& s = a.seq[c];
        if (!rev) return code(s[i]);
        int v = code(s[s.size() - 1 - i]);
        return v < 0 ? v : 3 - v;
    };
    struct Seed {
        uint64_t key;
        int32_t contig;
        int32_t rev;
    };
    std::vector<Seed> seeds;
    for (int c = 0; c < n; ++c) {
        if (a.length[c] < 2 * SEED) continue;
        for (int rev = 0; rev < 2; ++rev) {
            uint64_t key = 0;
            bool good = true;
            for (int i = 0; i < SEED && good; ++i) {
                int v = base(c, rev, i);
                good = v >= 0;
                key = key << 2 | (uint64_t)(v & 3);
            }
            if (good) seeds.push_back({key, c, rev});
        }
    }
    std::sort(seeds.begin(), seeds.end(), [](const Seed& x, const Seed& y) {
        return std::tie(x.key, x.contig, x.rev) < std::tie(y.key, y.contig, y.rev);
    });
    std::vector<std::vector<OverlapEdge>> found(n);
    constexpr uint64_t MASK = (1ull << (2 * SEED)) - 1;
    parallel_for(n, 64, [&](size_t ci, int) {
        int c = (int)ci;
        int64_t len = a.length[c];
        if (len < 2 * SEED) return;
        for (int rev = 0; rev < 2; ++rev) {
            uint64_t key = 0;
            int run = 0;
            int64_t from = std::max<int64_t>(1, len - REACH);
            for (int64_t i = from; i < len; ++i) {
                int v = base(c, rev, i);
                run = v < 0 ? 0 : run + 1;
                key = (key << 2 | (uint64_t)(v & 3)) & MASK;
                if (run < SEED) continue;
                int64_t start = i - SEED + 1, over = len - start;
                auto it = std::lower_bound(seeds.begin(), seeds.end(), key,
                                           [](const Seed& s, uint64_t k) { return s.key < k; });
                for (; it != seeds.end() && it->key == key; ++it) {
                    if (it->contig == c || a.length[it->contig] <= over) continue;
                    bool same = true;
                    for (int64_t j = SEED; j < over && same; ++j)
                        same = base(c, rev, start + j) == base(it->contig, it->rev, j);
                    if (!same) continue;
                    // Leaving c through its right end (forward) or left end (reverse).
                    uint8_t end_c = rev ? 0 : 1, end_t = it->rev ? 1 : 0;
                    // Every overlap is visited from both strands; keep the a < b view once.
                    if (c < it->contig) found[c].push_back({c, it->contig, end_c, end_t, (int32_t)over});
                }
            }
        }
    });
    std::vector<OverlapEdge> edges;
    for (auto& f : found) edges.insert(edges.end(), f.begin(), f.end());
    std::map<int, int> hist;
    for (auto& e : edges) hist[e.length]++;
    graph_k = 0;
    int best = 0;
    for (auto [len, k] : hist)
        if (k > best) best = k, graph_k = len;
    if (best < 5 || best * 4 < (int)edges.size()) graph_k = 0;
    return edges;
}
