#include "homology.h"

#include <algorithm>
#include <array>

#include "parallel.h"

namespace {

constexpr int CODONS = 8;             // seed samples two bases from each of eight codons
constexpr int SPAN = 3 * CODONS - 1;  // 11011011011011011011011
constexpr int BLOCK = 1000;
constexpr int MIN_SEEDS = 3;          // shared seeds that make a block homologous
constexpr double COPY = 0.95;         // blocks sharing more seeds than this are near-identical copies
constexpr size_t MAX_GROUP = 200;     // seeds in more places than this are uninformative
constexpr uint32_t SAMPLE = 8;        // keep one seed in eight

struct Seed {
    uint32_t key;
    int32_t contig;
};

uint32_t mix(uint32_t h) {
    h ^= h >> 16;
    h *= 0x7feb352dU;
    h ^= h >> 15;
    h *= 0x846ca68bU;
    h ^= h >> 16;
    return h;
}

struct Hit {
    int32_t pos;
    uint32_t key;
};

// Lists the sampled seeds of one contig; keys are strand independent.
void scan(const std::string& s, std::vector<Hit>& out) {
    int64_t n = (int64_t)s.size();
    static const auto CODE = [] {
        std::array<uint8_t, 256> t;
        t.fill(4);
        t['A'] = 0, t['C'] = 1, t['G'] = 2, t['T'] = 3;
        return t;
    }();
    // Windows three bases apart share all but one codon, so each phase rolls on its own.
    uint32_t fwd[3] = {0, 0, 0}, rev[3] = {0, 0, 0};
    uint32_t prev = 0;
    int run = 0, phase = 0;
    for (int64_t i = 0; i < n; ++i) {
        uint32_t v = CODE[(uint8_t)s[i]];
        if (v > 3) v = 0, run = -1;
        ++run;
        fwd[phase] = fwd[phase] << 4 | prev << 2 | v;
        rev[phase] = rev[phase] >> 4 | ((3 - v) << 2 | (3 - prev)) << 28;
        prev = v;
        if (run >= SPAN) {
            uint32_t key = std::min(fwd[phase], rev[phase]), h = mix(key);
            if (h % SAMPLE == 0) {
                // Low-complexity seeds recur by chance.
                uint32_t seen = 0;
                for (int c = 0; c < CODONS; ++c) seen |= 1u << ((key >> (4 * c)) & 15);
                if (__builtin_popcount(seen) >= 5) out.push_back({(int32_t)(i - SPAN + 1), h});
            }
        }
        phase = phase == 2 ? 0 : phase + 1;
    }
}

}  // namespace

Homology find_homology(const Assembly& a) {
    int n = a.size();
    Homology out;
    out.first.assign(n + 1, 0);
    for (int i = 0; i < n; ++i) out.first[i + 1] = out.first[i] + std::max<int64_t>(1, (a.length[i] + BLOCK / 2) / BLOCK);

    std::vector<std::vector<Hit>> hits(n);
    parallel_for(n, 8, [&](size_t i, int) {
        hits[i].reserve(a.length[i] / SAMPLE + 16);
        scan(a.seq[i], hits[i]);
    });

    // Partition by key prefix so every bucket sorts independently.
    constexpr int BITS = 12, BUCKETS = 1 << BITS;
    int slices = std::min(n, 64);
    std::vector<std::vector<int>> work(slices);
    {
        std::vector<int> order(n);
        for (int i = 0; i < n; ++i) order[i] = i;
        std::stable_sort(order.begin(), order.end(), [&](int x, int y) { return a.length[x] > a.length[y]; });
        for (int i = 0; i < n; ++i) work[i % slices].push_back(order[i]);
    }
    std::vector<std::vector<uint32_t>> tally(slices, std::vector<uint32_t>(BUCKETS, 0));
    parallel_for(slices, 1, [&](size_t w, int) {
        for (int i : work[w])
            for (const Hit& h : hits[i]) tally[w][h.key >> (32 - BITS)]++;
    });
    std::vector<size_t> start(BUCKETS + 1, 0);
    std::vector<std::vector<size_t>> at(slices, std::vector<size_t>(BUCKETS));
    size_t total = 0;
    for (int b = 0; b < BUCKETS; ++b) {
        start[b] = total;
        for (int w = 0; w < slices; ++w) at[w][b] = total, total += tally[w][b];
    }
    start[BUCKETS] = total;
    std::vector<Seed> seeds(total);
    parallel_for(slices, 1, [&](size_t w, int) {
        for (int i : work[w])
            for (const Hit& h : hits[i]) seeds[at[w][h.key >> (32 - BITS)]++] = {h.key, i};
    });
    // Within each bucket sort, then drop repeats inside one contig and seeds private to one contig.
    std::vector<size_t> stop(BUCKETS);
    parallel_for(BUCKETS, 4, [&](size_t b, int) {
        auto lo = seeds.begin() + start[b], hi = seeds.begin() + start[b + 1];
        std::sort(lo, hi, [](const Seed& x, const Seed& y) { return x.key != y.key ? x.key < y.key : x.contig < y.contig; });
        auto w = lo;
        for (auto i = lo; i < hi;) {
            auto j = i, k = w;
            int last = -1;
            for (; j < hi && j->key == i->key; ++j)
                if (j->contig != last) last = j->contig, *k++ = *j;
            if (k - w >= 2 && (size_t)(k - w) <= MAX_GROUP) w = k;
            i = j;
        }
        stop[b] = w - seeds.begin();
    });

    std::vector<std::vector<std::pair<int32_t, int32_t>>> found(n);   // (block, partner)
    parallel_for(n, 16, [&](size_t i, int) {
        thread_local std::vector<int32_t> partners;
        int64_t len = a.length[i], blocks = out.blocks((int)i), current = 0;
        int in_block = 0;
        partners.clear();
        auto flush = [&] {
            std::sort(partners.begin(), partners.end());
            for (size_t x = 0; x < partners.size();) {
                size_t y = x;
                while (y < partners.size() && partners[y] == partners[x]) ++y;
                // Identity near 100% points to redundant assembly or a mobile element rather than
                // to a related genome, so such copies carry no evidence either way.
                bool copy = (double)(y - x) >= COPY * in_block;
                if (y - x >= MIN_SEEDS && !copy) found[i].push_back({(int32_t)current, partners[x]});
                x = y;
            }
            partners.clear();
            in_block = 0;
        };
        for (const Hit& hit : hits[i]) {
            uint32_t h = hit.key;
            int64_t b = std::min(hit.pos * blocks / len, blocks - 1);
            if (b != current) flush(), current = b;
            ++in_block;
            size_t bucket = h >> (32 - BITS);
            auto lo = seeds.begin() + start[bucket], hi = seeds.begin() + stop[bucket];
            auto it = std::lower_bound(lo, hi, h, [](const Seed& s, uint32_t k) { return s.key < k; });
            for (; it != hi && it->key == h; ++it)
                if (it->contig != (int32_t)i) partners.push_back(it->contig);
        }
        flush();
        hits[i] = {};
    });
    out.offset.assign(out.first[n] + 1, 0);
    for (int i = 0; i < n; ++i)
        for (auto& f : found[i]) out.offset[out.first[i] + f.first + 1]++;
    for (size_t g = 0; g + 1 < out.offset.size(); ++g) out.offset[g + 1] += out.offset[g];
    out.partner.reserve(out.offset.back());
    for (int i = 0; i < n; ++i)
        for (auto& f : found[i]) out.partner.push_back(f.second);
    return out;
}
