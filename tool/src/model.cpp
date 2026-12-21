#include "model.h"

#include <algorithm>
#include <bit>
#include <cmath>
#include <numeric>

#include "parallel.h"
#include "tuning.h"

namespace {
constexpr double PSEUDO_DEPTH = 0.05;
constexpr int MAX_AXES = 48;
constexpr int MAX_SAMPLES = 64;
constexpr double LOG_2PI = 1.8378770664093453;

double log_add(double x, double y) {
    double hi = std::max(x, y), lo = std::min(x, y);
    return hi + std::log1p(std::exp(lo - hi));
}
// Log likelihood ratio (related genome versus same genome) of finding `shared` of `blocks`
// regions again in a counterpart covering a fraction `cover` of its genome.
double relative_ratio(double blocks, double shared, double cover) {
    constexpr double TEMPER = 0.5;   // neighbouring blocks are not independent
    shared = std::min(shared, blocks);
    double miss = blocks - shared;
    auto like = [&](double q) { return TEMPER * (shared * std::log(q) + miss * std::log1p(-q)); };
    double same = log_add(log_add(std::log(0.40) + like(0.02), std::log(0.35) + like(0.07)), std::log(0.25) + like(0.16));
    same = log_add(same, std::log(0.05) - blocks / 10 + like(0.7));   // short mobile elements
    double other = std::log(0.35) + like(0.03);                       // similar by coincidence
    for (auto [prior, q] : {std::pair{0.25, 0.92}, std::pair{0.15, 0.65}, std::pair{0.25, 0.35}})
        other = log_add(other, std::log(prior) + like(0.03 + 0.95 * q * cover));
    return other - same;
}
}  // namespace

Tuning::Tuning() {
    tune("COTERIE_LUMP", lump);
    tune("COTERIE_KINDRED", kindred);
    tune("COTERIE_STRAIN", strain);
    tune("COTERIE_KINFLOOR", kin_floor);
}

Evidence::Evidence(const Assembly& a, const Composition& c, double read_length)
    : a_(a), c_(c), D_(c.dims), S_(a.samples), read_length_(read_length) {
    int n = a.size();
    // An evenly spaced subset by length rank keeps the density estimate cheap.
    std::vector<int> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](int x, int y) { return a.length[x] > a.length[y]; });
    int take = std::min(n, 600);
    for (int i = 0; i < take; ++i) reference_.push_back(order[(int64_t)i * n / take]);
    set_noise(initial_noise());
}

Noise Evidence::initial_noise() const {
    Noise start;
    start.depth_cv.assign(S_, 0.10);
    start.depth_phi.assign(S_, 1.5);
    tune("COTERIE_COMP0", start.composition);
    for (double& v : start.depth_cv) tune("COTERIE_CV0", v);
    for (double& v : start.depth_phi) tune("COTERIE_PHI0", v);
    return start;
}

void Evidence::set_noise(const Noise& nz) {
    noise_ = nz;
    int n = a_.size(), A = axes();
    point_.assign((size_t)n * A, 0.f);
    var_.assign((size_t)n * A, 1.f);
    parallel_for(n, 256, [&](size_t i, int) {
        float *p = &point_[i * A], *v = &var_[i * A];
        for (int k = 0; k < D_; ++k) {
            p[k] = c_.x[i * D_ + k];
            v[k] = (float)(noise_.composition * c_.noise[i * D_ + k]);
        }
        double copies = std::max(1.0, a_.length[i] / read_length_);
        for (int s = 0; s < S_; ++s) {
            double d = a_.depth[i * S_ + s], var = a_.variance[i * S_ + s];
            if (d < 0) {
                v[D_ + s] = 1e4f;
                continue;
            }
            double raw = std::max(var, d) + 1.0 / copies;
            double se2 = noise_.depth_phi[s] * raw / copies;
            double shown = d + PSEUDO_DEPTH;
            p[D_ + s] = (float)std::log(shown);
            v[D_ + s] = (float)std::min(9.0, se2 / (shown * shown) + noise_.depth_cv[s] * noise_.depth_cv[s]);
        }
    });
    tau_.assign(A, 0.0);
    for (int k = 0; k < D_; ++k) tau_[k] = noise_.composition * c_.floor[k];
    for (int s = 0; s < S_; ++s) tau_[D_ + s] = 0.5 * noise_.depth_cv[s] * noise_.depth_cv[s];
}

Group Evidence::single(int i) const {
    int A = axes();
    Group g;
    g.weight.resize(A);
    g.mean.resize(A);
    for (int k = 0; k < A; ++k) {
        g.weight[k] = 1.0 / var_[(size_t)i * A + k];
        g.mean[k] = point_[(size_t)i * A + k];
    }
    g.bases = (double)a_.length[i];
    g.count = 1;
    settle(g);
    return g;
}

void Evidence::add(Group& g, const Group& h) const {
    if (g.weight.empty()) {
        g = h;
        return;
    }
    for (int k = 0; k < axes(); ++k) {
        double w = g.weight[k] + h.weight[k];
        g.mean[k] += (h.mean[k] - g.mean[k]) * h.weight[k] / w;
        g.weight[k] = w;
    }
    g.bases += h.bases;
    g.count += h.count;
}

void Evidence::remove(Group& g, const Group& h) const {
    for (int k = 0; k < axes(); ++k) {
        double w = std::max(g.weight[k] - h.weight[k], 1e-9);
        g.mean[k] = (g.weight[k] * g.mean[k] - h.weight[k] * h.mean[k]) / w;
        g.weight[k] = w;
    }
    g.bases -= h.bases;
    g.count -= h.count;
}

namespace {

// Branch-free exponential, accurate to about 1e-9 relative, written so the compiler can vectorise it.
inline double quick_exp(double x) {
    constexpr double MAGIC = 6755399441055744.0;
    double n = x * 1.4426950408889634 + MAGIC;
    double r = x - (n - MAGIC) * 0.6931471805599453;
    double p = 1 + r * (1 + r * (0.5 + r * (1.0 / 6 + r * (1.0 / 24 + r * (1.0 / 120 + r * (1.0 / 720 + r * (1.0 / 5040)))))));
    return p * std::bit_cast<double>((std::bit_cast<uint64_t>(n) + 1023) << 52);
}

struct Terms {
    double tight, far, strain, kindred;   // log densities up to shared constants
};

WIDE_LOOP
double chi_square(const double* v, const double* q, int n) {
    double s = 0;
#pragma omp simd reduction(+ : s)
    for (int k = 0; k < n; ++k) s += q[k] / v[k];
    return s;
}

WIDE_LOOP
Terms score_axes(const double* v0, const double* q, const double* spread, int n, double scale) {
    // Products replace sums of logarithms; with at most 48 axes they stay inside double range.
    double pv = 1, pf = 1, ps = 1, pk = 1, qv = 0, qf = 0, qs = 0;
#pragma omp simd reduction(* : pv, pf, ps, pk) reduction(+ : qv, qf, qs)
    for (int k = 0; k < n; ++k) {
        double v = scale * v0[k];
        double f = v + 2 * spread[k], s = v + 0.01 * spread[k] + 0.05, g = v + 0.05 * spread[k] + 2.0;
        double iv = 1 / v;
        pv *= v;
        pf *= f;
        ps *= s;
        qv += q[k] * iv;
        qf += q[k] / f;
        qs += q[k] / s;
        // Relatives drift apart along a few axes and agree on the rest.
        double lift = 0.5 * q[k] * (iv - 1 / g);
        lift = lift < 14.0 ? lift : 14.0;
        pk *= 0.8 + 0.2 * std::sqrt(v / g) * quick_exp(lift);
    }
    Terms t;
    t.tight = -0.5 * (std::log(pv) + qv);
    t.far = -0.5 * (std::log(pf) + qf);
    t.strain = -0.5 * (std::log(ps) + qs);
    t.kindred = t.tight + std::log(pk);
    return t;
}

}  // namespace

double Evidence::composition_ratio(const Group& a, const Group& b, double shared) const {
    const Group& small = a.bases <= b.bases ? a : b;
    const Group& large = a.bases <= b.bases ? b : a;
    // Contigs that were grouped for being alike share their deviation from the genome mean, so
    // the mean of a group is less certain than independent contigs would suggest. The effect
    // fades once a group spans a good part of a genome.
    double ws = 1 + tuning_.lump * small.count * small.fade, wl = 1 + tuning_.lump * large.count * large.fade;
    double v[MAX_AXES], q[MAX_AXES];
    const double *iws = small.weight.data(), *iwl = large.weight.data(), *ms = small.mean.data(), *ml = large.mean.data();
    for (int k = 0; k < D_; ++k) {
        v[k] = ws / iws[k] + wl / iwl[k] + small.fade * tau_[k];
        q[k] = (ms[k] - ml[k]) * (ms[k] - ml[k]);
    }
    // How atypical a region is (islands, rRNA) is a property of the region, so the same scale
    // mixture is applied under every hypothesis and oddity alone favours none. Only short
    // stretches can be strongly atypical.
    constexpr int SCALES = 4;
    constexpr double SCALE[SCALES] = {1, 2, 4, 9};
    double chi = chi_square(v, q, D_);
    if (chi > 9.0 * (D_ + 60)) return std::max(-200.0, 10 - 0.5 * (chi / 9 - D_));
    double odd = std::exp(-small.bases / 60000);
    double prior[SCALES] = {0, 0.2, 0.05 * odd + 1e-6, 0.02 * odd + 1e-9};
    prior[0] = 1 - prior[1] - prior[2] - prior[3];
    double kin = relative_ratio(std::max(1.0, small.bases / 1000), shared, std::min(0.95, large.bases / 2.5e6));
    kin = std::max(kin, tuning_.kin_floor);
    double same = -1e300, other = -1e300;
    for (int m = 0; m < SCALES; ++m) {
        Terms t = score_axes(v, q, c_.spread.data(), D_, SCALE[m]);
        double p = std::log(prior[m]);
        same = log_add(same, p + t.tight);
        // Related genomes in the community get their own, tighter, components.
        double near = log_add(tuning_.kindred + t.kindred, tuning_.strain + t.strain) + kin;
        other = log_add(other, p + log_add(t.far - 0.05, near));
    }
    return same - other;
}

void Evidence::settle(Group& g) const {
    g.fade = 0.15 + 0.85 * std::exp(-g.bases / 300000);
    if (!S_) return;
    // Kernel density of the community's depth profiles around this group.
    int A = axes(), S = std::min(S_, MAX_SAMPLES), R = (int)reference_.size();
    double inv[MAX_SAMPLES], base = 0, wide = 0;
    for (int s = 0; s < S; ++s) {
        double v = 1 / g.weight[D_ + s];
        inv[s] = -0.5 / (v + 0.17);
        base -= 0.5 * (std::log(v + 0.17) + LOG_2PI);
        wide -= 0.5 * (std::log(v + 4.0) + LOG_2PI);
    }
    double sum = 0;
    for (int r = 0; r < R; ++r) {
        const float* p = &point_[(size_t)reference_[r] * A + D_];
        double q = 0;
        for (int s = 0; s < S; ++s) q += (g.mean[D_ + s] - p[s]) * (g.mean[D_ + s] - p[s]) * inv[s];
        sum += quick_exp(std::max(q, -600.0));
    }
    // A wide component keeps unusual profiles from looking impossible.
    g.backdrop = log_add(base + std::log(sum / R + 1e-280) - 0.05, wide - 3.0);
}

double Evidence::depth_ratio(const Group& a, const Group& b) const {
    if (!S_) return 0;
    int S = std::min(S_, MAX_SAMPLES);
    const Group& small = a.bases <= b.bases ? a : b;
    const Group& large = a.bases <= b.bases ? b : a;
    double det_v = 1, chi = 0, i1 = 0, i2 = 0, log_v = 0;
    for (int s = 0; s < S; ++s) {
        int k = D_ + s;
        double v = 1 / small.weight[k] + 1 / large.weight[k] + tau_[k];
        double d = small.mean[k] - large.mean[k];
        det_v *= v;
        if (det_v < 1e-200) log_v += std::log(det_v), det_v = 1;
        chi += d * d / v;
        i1 += d / v;
        i2 += 1 / v;
    }
    log_v += std::log(det_v);
    double plain = -0.5 * (log_v + S * LOG_2PI + chi);
    double wild = -0.5 * (log_v + S * (LOG_2PI + std::log(6.0)) + chi / 6);
    // Collapsed repeats shift all samples by one common log factor.
    constexpr double SHIFT_VAR = 0.5;
    double det = 1 + SHIFT_VAR * i2;
    double shifted = plain - 0.5 * std::log(det) + 0.5 * SHIFT_VAR * i1 * i1 / det;
    double repeat = 0.01 + 0.12 * std::exp(-small.bases / 4000.0);
    double same = log_add(std::log(0.95 - repeat) + plain, std::log(repeat) + shifted);
    same = log_add(same, std::log(0.05) + wild);
    return same - small.backdrop;
}
