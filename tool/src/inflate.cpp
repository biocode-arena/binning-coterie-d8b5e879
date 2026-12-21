#include "inflate.h"

#include <cstring>

namespace {

// Table entry layout (32 bit):
//   bits 0-7   code bits to consume (first level) or sub-table index bits
//   bits 8-15  kind: 0 literal, 1 length/distance base, 2 end of block, 3 sub-table, 4 invalid
//   bits 16-31 literal value, base index, or sub-table offset
constexpr int LIT_BITS = 11;
constexpr int DIST_BITS = 8;
constexpr uint32_t K_LIT = 0, K_BASE = 1, K_EOB = 2, K_SUB = 3, K_BAD = 4;

constexpr uint16_t LEN_BASE[31] = {3,  4,  5,  6,  7,  8,  9,  10, 11,  13,  15,  17,  19,  23, 27, 31,
                                   35, 43, 51, 59, 67, 83, 99, 115, 131, 163, 195, 227, 258, 0,  0};
constexpr uint8_t LEN_EXTRA[31] = {0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2,
                                   3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0, 0, 0};
constexpr uint16_t DIST_BASE[32] = {1,   2,   3,   4,   5,   7,    9,    13,   17,   25,   33,
                                    49,  65,  97,  129, 193, 257,  385,  513,  769,  1025, 1537,
                                    2049, 3073, 4097, 6145, 8193, 12289, 16385, 24577, 0, 0};
constexpr uint8_t DIST_EXTRA[32] = {0, 0, 0, 0, 1, 1, 2, 2,  3,  3,  4,  4,  5,  5,  6, 6,
                                    7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13, 13, 0, 0};

inline uint32_t pack(uint32_t bits, uint32_t kind, uint32_t value) {
    return bits | (kind << 8) | (value << 16);
}

inline uint32_t reverse_bits(uint32_t v, int n) {
    uint32_t r = 0;
    for (int i = 0; i < n; ++i) r |= ((v >> i) & 1u) << (n - 1 - i);
    return r;
}

struct Tables {
    uint32_t lit[(1 << LIT_BITS) + 4608];
    uint32_t dist[(1 << DIST_BITS) + 2048];
};

// Builds a two-level decoding table. `is_dist` selects symbol semantics.
bool build(const uint8_t* lens, int n, int root, bool is_dist, uint32_t* table, int capacity) {
    int count[16] = {0};
    for (int i = 0; i < n; ++i) count[lens[i]]++;
    count[0] = 0;
    uint32_t next[16];
    uint32_t code = 0;
    int used = 0;
    long left = 1;
    for (int b = 1; b < 16; ++b) {
        left = (left << 1) - count[b];
        if (left < 0) return false;
        code = (code + (b > 1 ? count[b - 1] : 0)) << 1;
        next[b] = code;
        used += count[b];
    }
    for (int i = 0; i < (1 << root); ++i) table[i] = pack(1, K_BAD, 0);
    if (used == 0) return is_dist;
    int longest = 15;
    while (longest && !count[longest]) --longest;
    int sub_bits = longest > root ? longest - root : 0;
    int free_slot = 1 << root;
    for (int s = 0; s < n; ++s) {
        int len = lens[s];
        if (!len) continue;
        uint32_t rev = reverse_bits(next[len]++, len);
        uint32_t kind, value;
        if (is_dist) {
            kind = s < 30 ? K_BASE : K_BAD;
            value = s;
        } else if (s < 256) {
            kind = K_LIT;
            value = s;
        } else if (s == 256) {
            kind = K_EOB;
            value = 0;
        } else {
            kind = s < 286 ? K_BASE : K_BAD;
            value = s - 257;
        }
        if (len <= root) {
            for (uint32_t i = rev; i < (1u << root); i += 1u << len) table[i] = pack(len, kind, value);
        } else {
            uint32_t low = rev & ((1u << root) - 1);
            if (((table[low] >> 8) & 255) != K_SUB) {
                if (free_slot + (1 << sub_bits) > capacity) return false;
                table[low] = pack(sub_bits, K_SUB, free_slot);
                for (int i = 0; i < (1 << sub_bits); ++i) table[free_slot + i] = pack(1, K_BAD, 0);
                free_slot += 1 << sub_bits;
            }
            uint32_t base = table[low] >> 16;
            for (uint32_t i = rev >> root; i < (1u << sub_bits); i += 1u << (len - root))
                table[base + i] = pack(len - root, kind, value);
        }
    }
    return true;
}

struct BitReader {
    const uint8_t* p;
    const uint8_t* end;
    uint64_t buf = 0;
    int bits = 0;
    int overrun = 0;

    inline void refill() {
        if (end - p >= 8) {
            uint64_t w;
            std::memcpy(&w, p, 8);
            buf |= w << bits;
            p += (63 - bits) >> 3;
            bits |= 56;
        } else {
            while (bits <= 56) {
                if (p < end) buf |= (uint64_t)*p++ << bits;
                else ++overrun;
                bits += 8;
            }
        }
    }
    inline uint32_t peek(int n) const { return (uint32_t)(buf & ((1ull << n) - 1)); }
    inline void drop(int n) {
        buf >>= n;
        bits -= n;
    }
    inline uint32_t take(int n) {
        uint32_t v = peek(n);
        drop(n);
        return v;
    }
};

inline uint32_t lookup(BitReader& br, const uint32_t* table, int root) {
    uint32_t e = table[br.peek(root)];
    if (((e >> 8) & 255) == K_SUB) {
        br.drop(root);
        e = table[(e >> 16) + br.peek(e & 255)];
    }
    br.drop(e & 255);
    return e;
}

bool read_dynamic(BitReader& br, Tables& t) {
    static constexpr uint8_t ORDER[19] = {16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15};
    br.refill();
    int hlit = br.take(5) + 257, hdist = br.take(5) + 1, hclen = br.take(4) + 4;
    if (hlit > 286) return false;
    uint8_t cl[19] = {0};
    for (int i = 0; i < hclen; ++i) {
        br.refill();
        cl[ORDER[i]] = br.take(3);
    }
    uint32_t ct[1 << 7];
    // Code-length symbols are all below 256, so literal semantics fit.
    if (!build(cl, 19, 7, false, ct, 1 << 7)) return false;
    uint8_t lens[320] = {0};
    int i = 0;
    while (i < hlit + hdist) {
        br.refill();
        uint32_t e = lookup(br, ct, 7);
        if (((e >> 8) & 255) != K_LIT) return false;
        int sym = e >> 16, rep;
        uint8_t v = 0;
        if (sym < 16) {
            lens[i++] = sym;
            continue;
        }
        if (sym == 16) {
            if (!i) return false;
            v = lens[i - 1];
            rep = 3 + br.take(2);
        } else if (sym == 17) {
            rep = 3 + br.take(3);
        } else {
            rep = 11 + br.take(7);
        }
        if (i + rep > hlit + hdist) return false;
        while (rep--) lens[i++] = v;
    }
    return build(lens, hlit, LIT_BITS, false, t.lit, sizeof t.lit / 4) &&
           build(lens + hlit, hdist, DIST_BITS, true, t.dist, sizeof t.dist / 4);
}

void fixed_tables(Tables& t) {
    uint8_t lens[288];
    for (int i = 0; i < 288; ++i) lens[i] = i < 144 ? 8 : i < 256 ? 9 : i < 280 ? 7 : 8;
    build(lens, 288, LIT_BITS, false, t.lit, sizeof t.lit / 4);
    uint8_t d[32];
    std::memset(d, 5, sizeof d);
    build(d, 32, DIST_BITS, true, t.dist, sizeof t.dist / 4);
}

}  // namespace

bool inflate_block(const uint8_t* in, size_t in_len, uint8_t* out, size_t out_len) {
    BitReader br{in, in + in_len};
    thread_local Tables t;
    uint8_t *o = out, *oend = out + out_len;
    bool last = false;
    while (!last) {
        br.refill();
        last = br.take(1);
        int type = br.take(2);
        if (type == 0) {
            br.drop(br.bits & 7);
            // Return whole buffered bytes to the input before copying.
            int whole = br.bits >> 3;
            br.p -= whole - br.overrun;
            br.buf = 0;
            br.bits = 0;
            if (br.end - br.p < 4) return false;
            size_t len = br.p[0] | (br.p[1] << 8);
            if ((size_t)(br.p[2] | (br.p[3] << 8)) != (len ^ 0xffff)) return false;
            br.p += 4;
            if ((size_t)(br.end - br.p) < len || (size_t)(oend - o) < len) return false;
            std::memcpy(o, br.p, len);
            br.p += len;
            o += len;
            br.overrun = 0;
            continue;
        }
        if (type == 1) fixed_tables(t);
        else if (type == 2) {
            if (!read_dynamic(br, t)) return false;
        } else return false;

        for (;;) {
            br.refill();
            uint32_t e = lookup(br, t.lit, LIT_BITS);
            uint32_t kind = (e >> 8) & 255;
            if (kind == K_LIT) {
                if (o >= oend) return false;
                *o++ = e >> 16;
                e = lookup(br, t.lit, LIT_BITS);
                kind = (e >> 8) & 255;
                if (kind == K_LIT) {
                    if (o >= oend) return false;
                    *o++ = e >> 16;
                    if (br.overrun > 8) return false;
                    continue;
                }
                br.refill();
            }
            if (kind == K_EOB) break;
            if (kind != K_BASE) return false;
            uint32_t s = e >> 16;
            size_t len = LEN_BASE[s] + br.take(LEN_EXTRA[s]);
            e = lookup(br, t.dist, DIST_BITS);
            if (((e >> 8) & 255) != K_BASE) return false;
            s = e >> 16;
            size_t dist = DIST_BASE[s] + br.take(DIST_EXTRA[s]);
            if (dist > (size_t)(o - out) || len > (size_t)(oend - o)) return false;
            const uint8_t* from = o - dist;
            if (dist >= 8 && (size_t)(oend - o) >= len + 8) {
                uint8_t* stop = o + len;
                do {
                    std::memcpy(o, from, 8);
                    o += 8;
                    from += 8;
                } while (o < stop);
                o = stop;
            } else {
                while (len--) *o++ = *from++;
            }
            if (br.overrun > 8) return false;
        }
    }
    return o == oend;
}
