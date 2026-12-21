#include "composition.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>

#include "linalg.h"
#include "parallel.h"
#include "tuning.h"

namespace {

constexpr int K = 4;
constexpr int WORDS = 1 << (2 * K);

struct WordMap {
    std::array<int, WORDS> slot;
    int size = 0;
    WordMap() {
        std::array<int, WORDS> first;
        first.fill(-1);
        for (int w = 0; w < WORDS; ++w) {
            int r = 0, x = w;
            for (int i = 0; i < K; ++i) r = r << 2 | (3 - (x & 3)), x >>= 2;
            int c = std::min(w, r);
            if (first[c] < 0) first[c] = size++;
            slot[w] = first[c];
        }
    }
};
const WordMap WORD;

// Counts strand-collapsed words in [from, to).
void count_words(const std::string& s, int64_t from, int64_t to, std::vector<double>& out) {
    std::array<uint32_t, WORDS> raw{};
    int w = 0, run = 0;
    for (int64_t i = from; i < to; ++i) {
        int v;
        switch (s[i]) {
            case 'A': v = 0; break;
            case 'C': v = 1; break;
            case 'G': v = 2; break;
            case 'T': v = 3; break;
            default: run = 0; continue;
        }
        w = (w << 2 | v) & (WORDS - 1);
        if (++run >= K) raw[w]++;
    }
    out.assign(WORD.size, 0.0);
    for (int i = 0; i < WORDS; ++i) out[WORD.slot[i]] += raw[i];
}

// Word counts of consecutive windows of UNIT bases, so any larger window is a cheap sum.
constexpr int64_t UNIT = 1000;
struct Tiles {
    std::vector<std::vector<uint16_t>> count;   // per contig, [tile * words]
};

Tiles tile_words(const Assembly& a) {
    Tiles t;
    t.count.resize(a.size());
    parallel_for(a.size(), 8, [&](size_t i, int) {
        int64_t tiles = a.length[i] / UNIT;
        if (tiles < 2) return;
        t.count[i].resize(tiles * WORD.size);
        std::vector<double> c;
        for (int64_t w = 0; w < tiles; ++w) {
            count_words(a.seq[i], w * UNIT, (w + 1) * UNIT, c);
            for (int k = 0; k < WORD.size; ++k) t.count[i][w * WORD.size + k] = (uint16_t)c[k];
        }
    });
    return t;
}

// Square-root frequencies stabilise multinomial variance.
void to_feature(std::vector<double>& c) {
    double total = 0;
    for (double v : c) total += v;
    for (double& v : c) v = std::sqrt((v + 0.5) / (total + 0.5 * c.size()));
}

// Pooled within-contig scatter of windows of one size.
struct Scatter {
    std::vector<double> m;
    double dof = 0;
};

Scatter window_scatter(const Assembly& a, const Tiles& tiles, int64_t window, const std::vector<double>* axes, int dims) {
    int D = axes ? dims : WORD.size;
    int n = a.size();
    std::vector<int> use;
    for (int i = 0; i < n; ++i)
        if (a.length[i] >= 2 * window) use.push_back(i);
    // Partial sums are stored per fixed slice so the total is independent of scheduling.
    constexpr size_t SLICES = 64;
    std::vector<Scatter> part(SLICES);
    parallel_for(SLICES, 1, [&](size_t sl, int) {
        Scatter& me = part[sl];
        me.m.assign((size_t)D * D, 0.0);
        std::vector<double> c;
        for (size_t u = sl; u < use.size(); u += SLICES) {
            int i = use[u];
            int64_t have = a.length[i] / window;
            int64_t take = std::min<int64_t>(have, 40);
            std::vector<double> rows((size_t)take * D), mean(D, 0.0);
            for (int64_t t = 0; t < take; ++t) {
                int64_t w = t * have / take;
                int64_t per = window / UNIT;
                c.assign(WORD.size, 0.0);
                for (int64_t u = w * per; u < (w + 1) * per; ++u)
                    for (int k = 0; k < WORD.size; ++k) c[k] += tiles.count[i][u * WORD.size + k];
                to_feature(c);
                double* row = &rows[t * D];
                if (axes) {
                    for (int k = 0; k < D; ++k) row[k] = 0;
                    for (int j = 0; j < WORD.size; ++j)
                        for (int k = 0; k < D; ++k) row[k] += c[j] * (*axes)[j * D + k];
                } else {
                    std::copy(c.begin(), c.end(), row);
                }
                for (int k = 0; k < D; ++k) mean[k] += row[k] / take;
            }
            for (int64_t t = 0; t < take; ++t) {
                double* row = &rows[t * D];
                for (int k = 0; k < D; ++k) row[k] -= mean[k];
                for (int p = 0; p < D; ++p) {
                    double v = row[p];
                    double* dst = &me.m[p * D];
                    if (axes) dst[p] += v * v;
                    else
                        for (int q = 0; q < D; ++q) dst[q] += v * row[q];
                }
            }
            me.dof += (double)(take - 1);
        }
    });
    Scatter sum;
    sum.m.assign((size_t)D * D, 0.0);
    for (auto& p : part) {
        for (size_t i = 0; i < sum.m.size(); ++i) sum.m[i] += p.m[i];
        sum.dof += p.dof;
    }
    return sum;
}

}  // namespace

Composition learn_composition(const Assembly& a, int max_dims) {
    double edge_scale = 1;
    tune("COTERIE_EDGE", edge_scale);
    int n = a.size(), D = WORD.size;
    std::vector<double> feat((size_t)n * D);
    parallel_for(n, 16, [&](size_t i, int) {
        std::vector<double> c;
        count_words(a.seq[i], 0, a.length[i], c);
        to_feature(c);
        std::copy(c.begin(), c.end(), feat.begin() + i * D);
    });

    // Reference window: the longest size that still leaves plenty of replicate windows.
    int64_t window = 1000;
    for (int64_t w : {4000, 2000}) {
        double dof = 0;
        for (int i = 0; i < n; ++i)
            if (a.length[i] >= 2 * w) dof += std::min<int64_t>(a.length[i] / w, 40) - 1;
        if (dof >= 300) {
            window = w;
            break;
        }
    }
    Tiles tiles = tile_words(a);
    Scatter within = window_scatter(a, tiles, window, nullptr, 0);
    if (within.dof < 1) {
        // Too little sequence to observe replicates: fall back to multinomial noise.
        within.m.assign((size_t)D * D, 0.0);
        for (int i = 0; i < D; ++i) within.m[i * D + i] = 0.25 / window;
        within.dof = 1;
    }
    double trace = 0;
    for (double& v : within.m) v /= within.dof;
    for (int i = 0; i < D; ++i) trace += within.m[i * D + i];
    double rho = std::clamp(D / (D + within.dof), 0.02, 0.6);
    for (int i = 0; i < D; ++i)
        for (int j = 0; j < D; ++j) {
            double& v = within.m[i * D + j];
            v *= 1 - rho;
            if (i == j) v += rho * (0.5 * v / (1 - rho) + 0.5 * trace / D);
        }

    // Total scatter across contigs; long contigs count more but none dominates.
    std::vector<double> weight(n), mean(D, 0.0);
    double weight_sum = 0;
    for (int i = 0; i < n; ++i) {
        weight[i] = a.length[i] < window ? 0 : std::sqrt((double)std::min<int64_t>(a.length[i], 100000));
        weight_sum += weight[i];
    }
    if (weight_sum == 0) {
        std::fill(weight.begin(), weight.end(), 1.0);
        weight_sum = n;
    }
    for (int i = 0; i < n; ++i)
        for (int k = 0; k < D; ++k) mean[k] += weight[i] / weight_sum * feat[(size_t)i * D + k];
    parallel_for(n, 256, [&](size_t i, int) {
        for (int k = 0; k < D; ++k) feat[i * D + k] -= mean[k];
    });
    std::vector<double> total((size_t)D * D, 0.0);
    parallel_for(D, 1, [&](size_t p, int) {
        for (int i = 0; i < n; ++i) {
            double v = weight[i] / weight_sum * feat[(size_t)i * D + p];
            if (v == 0) continue;
            for (int q = 0; q < D; ++q) total[p * D + q] += v * feat[(size_t)i * D + q];
        }
    });

    // Generalised eigenproblem total * v = lambda * within * v via Cholesky whitening.
    std::vector<double> chol = within.m;
    cholesky(chol, D);
    std::vector<double> inv((size_t)D * D, 0.0);
    for (int c = 0; c < D; ++c)
        for (int i = c; i < D; ++i) {
            double s = i == c ? 1.0 : 0.0;
            for (int k = c; k < i; ++k) s -= chol[i * D + k] * inv[k * D + c];
            inv[i * D + c] = s / chol[i * D + i];
        }
    std::vector<double> half((size_t)D * D, 0.0), white((size_t)D * D, 0.0);
    for (int i = 0; i < D; ++i)
        for (int k = 0; k <= i; ++k)
            for (int j = 0; j < D; ++j) half[i * D + j] += inv[i * D + k] * total[k * D + j];
    for (int i = 0; i < D; ++i)
        for (int j = 0; j < D; ++j)
            for (int k = 0; k <= j; ++k) white[i * D + j] += half[i * D + k] * inv[j * D + k];
    std::vector<double> val, vec;
    symmetric_eigen(white, D, val, vec);

    // Average noise carried by the contigs that formed the total scatter.
    double carried = 0;
    for (int i = 0; i < n; ++i) carried += weight[i] / weight_sum * std::min(1.0, (double)window / a.length[i]);
    // Pure noise spreads sample eigenvalues up to the Marchenko-Pastur edge; axes below it carry
    // no evidence of genome structure at this sample size.
    double square_sum = 0;
    for (double w : weight) square_sum += (w / weight_sum) * (w / weight_sum);
    double edge = std::pow(1 + std::sqrt(D * square_sum), 2) * carried * edge_scale;
    int dims = 0;
    while (dims < std::min(max_dims, D) && val[dims] > edge) ++dims;
    dims = std::max(dims, std::min(4, D));

    std::vector<double> axes((size_t)D * dims, 0.0);
    for (int j = 0; j < D; ++j)
        for (int k = 0; k < dims; ++k)
            for (int i = j; i < D; ++i) axes[j * dims + k] += inv[i * D + j] * vec[i * D + k];

    Composition c;
    c.dims = dims;
    c.x.resize((size_t)n * dims);
    c.noise.resize((size_t)n * dims);
    parallel_for(n, 64, [&](size_t i, int) {
        std::vector<double> p(dims, 0.0);
        for (int j = 0; j < D; ++j)
            for (int k = 0; k < dims; ++k) p[k] += feat[i * D + j] * axes[j * dims + k];
        for (int k = 0; k < dims; ++k) c.x[i * dims + k] = (float)p[k];
    });

    // Fit variance(L) = floor + slope / L per axis from several window sizes.
    c.floor.assign(dims, 0.0);
    c.slope.assign(dims, (double)window);
    std::vector<std::pair<double, std::vector<double>>> points;
    std::vector<double> point_weight;
    for (int64_t w : {1000, 2000, 4000, 8000, 16000, 32000}) {
        Scatter s = window_scatter(a, tiles, w, &axes, dims);
        if (s.dof < 30) continue;
        std::vector<double> v(dims);
        for (int k = 0; k < dims; ++k) v[k] = s.m[k * dims + k] / s.dof;
        points.push_back({(double)w, v});
        point_weight.push_back(std::min(s.dof, 2000.0));
    }
    for (int k = 0; k < dims; ++k) {
        if (points.size() >= 2) {
            // Relative least squares, i.e. residuals measured against the observed variance.
            double s11 = 0, s12 = 0, s22 = 0, t1 = 0, t2 = 0;
            for (size_t p = 0; p < points.size(); ++p) {
                double v = points[p].second[k], w = point_weight[p];
                double u1 = 1 / v, u2 = 1 / (points[p].first * v);
                s11 += w * u1 * u1, s12 += w * u1 * u2, s22 += w * u2 * u2, t1 += w * u1, t2 += w * u2;
            }
            double det = s11 * s22 - s12 * s12;
            double fl = det > 0 ? (t1 * s22 - t2 * s12) / det : 0;
            double sl = det > 0 ? (s11 * t2 - s12 * t1) / det : 0;
            if (fl < 0 || sl <= 0) fl = 0, sl = t2 / s22;
            c.floor[k] = fl;
            c.slope[k] = sl;
        }
        // Contigs sample more genomic variety than neighbouring windows do.
        c.floor[k] = std::max(c.floor[k], 0.05 * c.slope[k] / 4000);
    }
    c.spread.assign(dims, 0.0);
    for (int k = 0; k < dims; ++k) {
        double noise = 0;
        for (int i = 0; i < n; ++i) noise += weight[i] / weight_sum * (c.floor[k] + c.slope[k] / a.length[i]);
        c.spread[k] = std::max(val[k] - noise, 0.1 * val[k]);
    }
    for (int i = 0; i < n; ++i)
        for (int k = 0; k < dims; ++k)
            c.noise[(size_t)i * dims + k] = (float)(c.floor[k] + c.slope[k] / a.length[i]);
    return c;
}
