#include "bam.h"

#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <stdexcept>

#include "inflate.h"
#include "parallel.h"

namespace {

struct Mapping {
    const uint8_t* data = nullptr;
    size_t size = 0;
    explicit Mapping(const std::string& path) {
        int fd = open(path.c_str(), O_RDONLY);
        if (fd < 0) throw std::runtime_error("cannot open BAM " + path);
        struct stat st;
        if (fstat(fd, &st) || st.st_size == 0) {
            close(fd);
            throw std::runtime_error("cannot read BAM " + path);
        }
        size = st.st_size;
        void* p = mmap(nullptr, size, PROT_READ, MAP_PRIVATE, fd, 0);
        close(fd);
        if (p == MAP_FAILED) throw std::runtime_error("cannot map BAM " + path);
        data = (const uint8_t*)p;
    }
    void read_all_soon() const {
        madvise((void*)data, size, MADV_SEQUENTIAL);
        madvise((void*)data, size, MADV_WILLNEED);
    }
    ~Mapping() {
        if (data) munmap((void*)data, size);
    }
};

template <class T>
inline T get(const uint8_t* p) {
    T v;
    std::memcpy(&v, p, sizeof v);
    return v;
}

struct Block {
    size_t offset;       // of the deflate payload
    uint32_t payload;    // compressed bytes
    uint32_t inflated;   // uncompressed bytes
};

// Reads one BGZF header; returns total block size, or 0 when malformed.
size_t read_block(const Mapping& m, size_t at, Block& b) {
    if (at + 18 > m.size) return 0;
    const uint8_t* p = m.data + at;
    if (p[0] != 31 || p[1] != 139 || p[2] != 8 || !(p[3] & 4)) return 0;
    size_t extra = get<uint16_t>(p + 10), q = 12;
    size_t total = 0;
    if (at + 12 + extra > m.size) return 0;
    while (q + 4 <= 12 + extra) {
        size_t n = get<uint16_t>(p + q + 2);
        if (p[q] == 'B' && p[q + 1] == 'C' && n == 2) total = get<uint16_t>(p + q + 4) + 1u;
        q += 4 + n;
    }
    if (total < 12 + extra + 8 || at + total > m.size) return 0;
    b.offset = at + 12 + extra;
    b.payload = total - 12 - extra - 8;
    b.inflated = get<uint32_t>(p + total - 4);
    return b.inflated > 65536 ? 0 : total;
}

// Inter-contig observation from one alignment record.
struct Sighting {
    int32_t a, b;          // a < b
    uint8_t end_a, end_b;
    uint8_t from_a;        // the confidently mapped record lies on contig a
    uint8_t split;         // long-read split rather than mate pair
    int32_t reach;         // summed distance from the 5' ends to the joined contig ends
};

struct Local {
    std::vector<Sighting> seen;
    std::vector<uint32_t> insert_hist = std::vector<uint32_t>(20001, 0);
    double aligned_bases = 0;
    uint64_t primary = 0, paired = 0;
};

constexpr int MIN_MAPQ = 20;

struct CigarSpan {
    int64_t ref = 0, lead = 0, tail = 0;
};

CigarSpan span_of(const uint8_t* cig, int n) {
    CigarSpan s;
    for (int i = 0; i < n; ++i) {
        uint32_t c = get<uint32_t>(cig + 4 * i);
        int op = c & 15;
        int64_t len = c >> 4;
        if (op == 0 || op == 2 || op == 3 || op == 7 || op == 8) s.ref += len;
        else if (op == 4 || op == 5) (s.ref == 0 ? s.lead : s.tail) += len;
    }
    return s;
}

CigarSpan span_of(const char* c, const char* stop) {
    CigarSpan s;
    int64_t len = 0;
    for (; c < stop; ++c) {
        if (*c >= '0' && *c <= '9') {
            len = len * 10 + (*c - '0');
            continue;
        }
        if (*c == 'M' || *c == 'D' || *c == 'N' || *c == '=' || *c == 'X') s.ref += len;
        else if (*c == 'S' || *c == 'H') (s.ref == 0 ? s.lead : s.tail) += len;
        len = 0;
    }
    return s;
}

const uint8_t* find_sa(const uint8_t* t, const uint8_t* end) {
    while (t + 3 < end) {
        char type = t[2];
        if (t[0] == 'S' && t[1] == 'A' && type == 'Z') return t + 3;
        t += 3;
        switch (type) {
            case 'A': case 'c': case 'C': t += 1; break;
            case 's': case 'S': t += 2; break;
            case 'i': case 'I': case 'f': t += 4; break;
            case 'Z': case 'H':
                while (t < end && *t) ++t;
                ++t;
                break;
            case 'B': {
                if (t + 5 > end) return nullptr;
                char sub = t[0];
                size_t w = (sub == 'c' || sub == 'C') ? 1 : (sub == 's' || sub == 'S') ? 2 : 4;
                t += 5 + w * (size_t)get<uint32_t>(t + 1);
                break;
            }
            default: return nullptr;
        }
    }
    return nullptr;
}

struct Placement {
    int contig;
    int64_t start, stop;   // reference span
    int64_t lead, tail;    // clipped bases in reference orientation
    bool reverse;
    int64_t read_start;    // first aligned base in read orientation
};

// Joins two consecutive placements of a long read when the breakpoint sits on contig ends.
void join_split(const Placement& x, const Placement& y, const std::vector<int64_t>& length,
                std::vector<Sighting>& out) {
    if (x.contig == y.contig) return;
    const Placement &first = x.read_start <= y.read_start ? x : y;
    const Placement &second = x.read_start <= y.read_start ? y : x;
    // The read leaves `first` in its forward direction and enters `second`.
    uint8_t end_first = first.reverse ? 0 : 1;
    uint8_t end_second = second.reverse ? 1 : 0;
    int64_t gap_first = end_first ? length[first.contig] - first.stop : first.start;
    int64_t gap_second = end_second ? length[second.contig] - second.stop : second.start;
    if (gap_first > 1000 || gap_second > 1000) return;
    Sighting s;
    s.split = 1;
    s.from_a = 1;
    s.reach = (int32_t)(gap_first + gap_second);
    if (first.contig < second.contig) {
        s.a = first.contig, s.b = second.contig, s.end_a = end_first, s.end_b = end_second;
    } else {
        s.a = second.contig, s.b = first.contig, s.end_a = end_second, s.end_b = end_first;
    }
    out.push_back(s);
}

struct Scanner {
    const std::unordered_map<std::string, int>& contig_index;
    const std::vector<int64_t>& contig_length;
    std::vector<int> ref_to_contig;

    // Interprets one record; `r` points at its block_size field.
    void take(const uint8_t* r, Local& me) const {
        const uint8_t* end = r + 4 + get<uint32_t>(r);
        r += 4;
        int ref = get<int32_t>(r), pos = get<int32_t>(r + 4);
        int name_len = r[8], mapq = r[9], cigars = get<uint16_t>(r + 12), flag = get<uint16_t>(r + 14);
        int seq_len = get<int32_t>(r + 16), mate_ref = get<int32_t>(r + 20), mate_pos = get<int32_t>(r + 24);
        int tlen = get<int32_t>(r + 28);
        if (flag & (4 | 0x100 | 0x200 | 0x400 | 0x800)) return;
        if (ref < 0 || ref >= (int)ref_to_contig.size() || ref_to_contig[ref] < 0) return;
        me.primary++;
        me.aligned_bases += seq_len;
        const uint8_t* cig = r + 32 + name_len;
        int c = ref_to_contig[ref];
        if ((flag & 1) && !(flag & 8)) {
            me.paired++;
            if (mate_ref == ref) {
                if (tlen > 0 && tlen <= 20000 && (flag & 2)) me.insert_hist[tlen]++;
                return;
            }
            if (mapq < MIN_MAPQ || mate_ref < 0 || mate_ref >= (int)ref_to_contig.size()) return;
            int m = ref_to_contig[mate_ref];
            if (m < 0) return;
            bool rev = flag & 16, mate_rev = flag & 32;
            int64_t mine = rev ? pos + span_of(cig, cigars).ref : contig_length[c] - pos;
            int64_t other = mate_rev ? (int64_t)mate_pos + seq_len : contig_length[m] - mate_pos;
            int64_t reach = mine + other;
            if (reach > 20000) return;
            Sighting s;
            s.split = 0;
            s.reach = (int32_t)reach;
            uint8_t em = rev ? 0 : 1, eo = mate_rev ? 0 : 1;
            if (c < m) s.a = c, s.b = m, s.end_a = em, s.end_b = eo, s.from_a = 1;
            else s.a = m, s.b = c, s.end_a = eo, s.end_b = em, s.from_a = 0;
            me.seen.push_back(s);
            return;
        }
        if (mapq < MIN_MAPQ || (flag & 1)) return;
        size_t fixed = 32 + (size_t)name_len + 4 * (size_t)cigars + (seq_len + 1) / 2 + seq_len;
        if (r + fixed >= end) return;
        const uint8_t* sa = find_sa(r + fixed, end);
        if (!sa) return;
        std::vector<Placement> parts;
        CigarSpan s = span_of(cig, cigars);
        bool rev = flag & 16;
        parts.push_back({c, pos, pos + s.ref, s.lead, s.tail, rev, rev ? s.tail : s.lead});
        const char *p = (const char*)sa, *stop = (const char*)end;
        while (p < stop && *p) {
            // rname,pos,strand,CIGAR,mapQ,NM;
            const char* f[7];
            int k = 0;
            f[k++] = p;
            while (p < stop && *p && *p != ';') {
                if (*p == ',' && k < 6) f[k++] = p + 1;
                ++p;
            }
            if (k < 6) break;
            auto hit = contig_index.find(std::string(f[0], f[1] - 1));
            if (hit != contig_index.end() && std::atoi(f[4]) >= MIN_MAPQ) {
                int64_t q = std::atoll(f[1]) - 1;
                CigarSpan t = span_of(f[3], f[4] - 1);
                bool back = *f[2] == '-';
                parts.push_back({hit->second, q, q + t.ref, t.lead, t.tail, back, back ? t.tail : t.lead});
            }
            if (p < stop && *p == ';') ++p;
        }
        std::sort(parts.begin(), parts.end(), [](const Placement& x, const Placement& y) {
            return x.read_start != y.read_start ? x.read_start < y.read_start : x.contig < y.contig;
        });
        for (size_t k = 0; k + 1 < parts.size(); ++k) join_split(parts[k], parts[k + 1], contig_length, me.seen);
    }
};

// Offsets at which decoding may start or stop, taken from a BAI linear index.
struct Piece {
    uint64_t from, to;   // virtual offsets; `to` is exclusive
};

bool read_file(const std::string& path, std::vector<uint8_t>& out) {
    FILE* f = std::fopen(path.c_str(), "rb");
    if (!f) return false;
    std::fseek(f, 0, SEEK_END);
    long n = std::ftell(f);
    std::fseek(f, 0, SEEK_SET);
    out.resize(n > 0 ? n : 0);
    bool ok = n > 0 && std::fread(out.data(), 1, n, f) == (size_t)n;
    std::fclose(f);
    return ok;
}

// Plans which parts of the file hold reads near contig ends. Returns false without a usable index.
bool plan_pieces(const std::string& bam, size_t bam_size, const std::vector<int>& ref_to_contig,
                 const std::vector<int64_t>& length, std::vector<Piece>& pieces) {
    std::vector<uint8_t> raw;
    std::string stem = bam.size() > 4 ? bam.substr(0, bam.size() - 4) : bam;
    if (!read_file(bam + ".bai", raw) && !read_file(stem + ".bai", raw)) return false;
    size_t at = 0;
    bool ok = true;
    auto u32 = [&]() -> uint32_t {
        if (at + 4 > raw.size()) return ok = false, 0;
        at += 4;
        return get<uint32_t>(raw.data() + at - 4);
    };
    auto u64 = [&]() -> uint64_t {
        if (at + 8 > raw.size()) return ok = false, 0;
        at += 8;
        return get<uint64_t>(raw.data() + at - 8);
    };
    if (raw.size() < 8 || std::memcmp(raw.data(), "BAI\1", 4)) return false;
    at = 4;
    uint32_t refs = u32();
    if (refs != ref_to_contig.size()) return false;
    for (uint32_t r = 0; r < refs && ok; ++r) {
        uint32_t bins = u32();
        uint64_t lo = ~0ull, hi = 0;
        for (uint32_t b = 0; b < bins && ok; ++b) {
            uint32_t bin = u32(), chunks = u32();
            for (uint32_t c = 0; c < chunks && ok; ++c) {
                uint64_t x = u64(), y = u64();
                if (bin == 37450) continue;   // metadata pseudo-bin
                lo = std::min(lo, x);
                hi = std::max(hi, y);
            }
        }
        uint32_t windows = u32();
        if (!ok || at + 8ull * windows > raw.size()) return false;
        const uint8_t* linear = raw.data() + at;
        at += 8ull * windows;
        if (lo >= hi) continue;
        if ((hi >> 16) > bam_size) return false;
        int c = ref_to_contig[r];
        if (c < 0) continue;
        auto window = [&](int64_t w) -> uint64_t {
            uint64_t v = w < (int64_t)windows ? get<uint64_t>(linear + 8 * w) : hi;
            return std::clamp(v ? v : lo, lo, hi);
        };
        // Reads near the left end lie in window 0; a margin of two windows covers long reads
        // that start inside the wanted zone but follow earlier starts in the file.
        constexpr int64_t W = 16384;
        int64_t left = 3, right = std::max<int64_t>(0, (length[c] - 2 * W) / W);
        if (right <= left + 1) {
            pieces.push_back({lo, hi});
        } else {
            pieces.push_back({lo, window(left)});
            pieces.push_back({std::max(window(right), window(left)), hi});
        }
    }
    if (!ok) return false;
    // Join touching pieces so that short contigs do not decode shared blocks twice, then cap
    // the size of each piece at existing record boundaries.
    std::sort(pieces.begin(), pieces.end(), [](const Piece& x, const Piece& y) { return x.from < y.from; });
    std::vector<Piece> joined;
    for (auto& p : pieces) {
        if (p.from >= p.to) continue;
        if (!joined.empty() && p.from < joined.back().to) return false;
        if (!joined.empty() && p.from == joined.back().to && (p.to >> 16) - (joined.back().from >> 16) < (1u << 20)) joined.back().to = p.to;
        else joined.push_back(p);
    }
    pieces.swap(joined);
    return true;
}

// Decodes one independent stretch of records.
bool scan_piece(const Mapping& file, const Piece& piece, const Scanner& scan, Local& me, std::atomic<uint64_t>& records) {
    thread_local std::vector<uint8_t> buf;
    size_t at = piece.from >> 16, skip = piece.from & 0xffff;
    size_t end_block = piece.to >> 16, end_skip = piece.to & 0xffff;
    size_t have = 0;
    uint64_t seen = 0;
    while (at < end_block || (at == end_block && end_skip)) {
        Block b;
        size_t step = read_block(file, at, b);
        if (!step) return false;
        if (buf.size() < have + 65536) buf.resize(have + (1u << 20));
        if (!inflate_block(file.data + b.offset, b.payload, buf.data() + have, b.inflated)) return false;
        size_t limit = have + (at == end_block ? std::min<size_t>(end_skip, b.inflated) : b.inflated);
        size_t p = have ? 0 : skip;
        skip = 0;
        while (p + 4 <= limit) {
            size_t n = get<uint32_t>(buf.data() + p);
            if (n < 32 || n > (1u << 30)) return false;
            if (p + 4 + n > limit) break;
            scan.take(buf.data() + p, me);
            ++seen;
            p += 4 + n;
        }
        bool last = at == end_block;
        have = limit - std::min(p, limit);
        std::memmove(buf.data(), buf.data() + p, have);
        at += step;
        if (last) break;
    }
    records += seen;
    return have == 0;
}

}  // namespace

BamStats scan_bam(const std::string& path, const std::unordered_map<std::string, int>& contig_index,
                  const std::vector<int64_t>& contig_length, std::vector<EndLink>& links) {
    Mapping file(path);
    std::vector<Block> blocks;
    size_t walked = 0;
    // Block headers are discovered on demand; an indexed scan only ever needs the first few.
    auto more_blocks = [&](size_t want) {
        size_t total = 0;
        while (walked < file.size && total < want) {
            Block b;
            size_t step = read_block(file, walked, b);
            if (!step) throw std::runtime_error("malformed BGZF block in " + path);
            if (b.inflated) blocks.push_back(b), total += b.inflated;
            walked += step;
        }
    };

    Scanner scan{contig_index, contig_length, {}};
    std::vector<int>& ref_to_contig = scan.ref_to_contig;
    std::vector<Local> local(g_threads);
    BamStats stats;
    bool header_done = false;
    std::vector<uint8_t> buf;       // carry-over bytes followed by the current batch
    size_t carry = 0;
    constexpr size_t BATCH = 48u << 20;

    bool indexed = false;
    for (size_t first = 0;;) {
        if (first == blocks.size()) more_blocks(header_done ? BATCH : 1u << 20);
        if (first == blocks.size()) break;
        size_t last = first, total = 0;
        std::vector<size_t> place;
        while (last < blocks.size() && (total < BATCH || last == first)) {
            place.push_back(carry + total);
            total += blocks[last++].inflated;
        }
        if (buf.size() < carry + total) buf.resize(carry + total);
        std::atomic<bool> ok{true};
        parallel_for(last - first, 8, [&](size_t i, int) {
            const Block& b = blocks[first + i];
            if (!inflate_block(file.data + b.offset, b.payload, buf.data() + place[i], b.inflated)) ok = false;
        });
        if (!ok) throw std::runtime_error("corrupt BGZF data in " + path);
        first = last;
        size_t have = carry + total, at = 0;

        if (!header_done) {
            // Header records are small enough to parse serially once fully buffered.
            auto need = [&](size_t n) { return at + n <= have; };
            bool complete = false;
            do {
                if (!need(12)) break;
                if (std::memcmp(buf.data(), "BAM\1", 4)) throw std::runtime_error("not a BAM: " + path);
                size_t text = get<uint32_t>(buf.data() + 4);
                at = 8;
                if (!need(text + 4)) break;
                at += text;
                size_t refs = get<uint32_t>(buf.data() + at);
                at += 4;
                ref_to_contig.assign(refs, -1);
                size_t r = 0;
                for (; r < refs; ++r) {
                    if (!need(4)) break;
                    size_t n = get<uint32_t>(buf.data() + at);
                    if (!need(4 + n + 4)) break;
                    std::string name((const char*)buf.data() + at + 4, n ? n - 1 : 0);
                    auto hit = contig_index.find(name);
                    if (hit != contig_index.end()) ref_to_contig[r] = hit->second;
                    at += 8 + n;
                }
                complete = r == refs;
            } while (false);
            if (!complete) {
                carry = have;
                continue;
            }
            header_done = true;
            std::vector<Piece> pieces;
            if (plan_pieces(path, file.size, ref_to_contig, contig_length, pieces)) {
                std::atomic<bool> good{true};
                std::atomic<uint64_t> records{0};
                parallel_for(pieces.size(), 1, [&](size_t i, int w) {
                    if (!scan_piece(file, pieces[i], scan, local[w], records)) good = false;
                });
                if (good) {
                    indexed = true;
                    stats.records = records;
                    break;
                }
                // A stale index: forget partial results and read everything.
                local.assign(g_threads, Local());
            }
            file.read_all_soon();
        }

        std::vector<size_t> starts;
        while (at + 4 <= have) {
            size_t n = get<uint32_t>(buf.data() + at);
            if (n < 32) throw std::runtime_error("malformed BAM record in " + path);
            if (at + 4 + n > have) break;
            starts.push_back(at);
            at += 4 + n;
        }
        stats.records += starts.size();
        parallel_for(starts.size(), 2048, [&](size_t i, int w) {
            scan.take(buf.data() + starts[i], local[w]);
        });
        carry = have - at;
        std::memmove(buf.data(), buf.data() + at, carry);
    }
    if (!header_done) throw std::runtime_error("truncated BAM header in " + path);
    if (carry && !indexed) throw std::runtime_error("truncated BAM record in " + path);

    std::vector<uint64_t> hist(20001, 0);
    std::vector<Sighting> all;
    double bases = 0;
    uint64_t primary = 0, paired = 0, proper = 0;
    for (auto& l : local) {
        for (size_t i = 0; i < hist.size(); ++i) hist[i] += l.insert_hist[i], proper += l.insert_hist[i];
        all.insert(all.end(), l.seen.begin(), l.seen.end());
        bases += l.aligned_bases;
        primary += l.primary;
        paired += l.paired;
    }
    stats.read_length = primary ? bases / primary : 0;
    stats.paired = paired * 2 > primary;
    stats.insert_limit = 1000;
    if (proper >= 1000) {
        uint64_t run = 0;
        for (size_t i = 0; i < hist.size(); ++i) {
            run += hist[i];
            if (run * 1000 >= proper * 995) {
                stats.insert_limit = std::min<double>(1.1 * i + 20, 5000);
                break;
            }
        }
    }
    std::erase_if(all, [&](const Sighting& s) { return !s.split && s.reach > stats.insert_limit; });
    auto key = [](const Sighting& s) {
        return std::tuple(s.a, s.b, s.end_a, s.end_b, s.split, s.from_a);
    };
    std::sort(all.begin(), all.end(), [&](const Sighting& x, const Sighting& y) { return key(x) < key(y); });
    for (size_t i = 0; i < all.size();) {
        const Sighting& h = all[i];
        uint32_t from[2] = {0, 0}, split = 0;
        size_t j = i;
        for (; j < all.size() && all[j].a == h.a && all[j].b == h.b && all[j].end_a == h.end_a && all[j].end_b == h.end_b; ++j) {
            if (all[j].split) ++split;
            else ++from[all[j].from_a];
        }
        // Each fragment is seen from both sides; the weaker side bounds confident support.
        float pairs = (float)std::min(from[0], from[1]);
        if (pairs > 0 || split > 0) links.push_back({h.a, h.b, h.end_a, h.end_b, pairs, (float)split});
        i = j;
    }
    return stats;
}
