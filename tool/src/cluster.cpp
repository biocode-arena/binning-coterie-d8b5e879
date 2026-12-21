#include "cluster.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
#include <queue>
#include <tuple>

#include "parallel.h"

namespace {

constexpr double TIE_CAP = 9.0;

// Genomes rarely exceed this size, so evidence must be stronger for giant unions.
double giant_penalty(double bases) { return std::clamp((bases - 8e6) / 2e6, 0.0, 4.0); }

// Wrongly joining two well assembled genomes costs far more than leaving fragments apart.
double bulk_penalty(double smaller) { return 2.5 * std::clamp((smaller - 3e5) / 1e6, 0.0, 1.0); }

struct Edge {
    int to;
    double tie;      // accumulated adjacency evidence
    double score;
};

// Homologous blocks between two units: `out` lie on the owner, `in` on the partner.
struct Kin {
    int to;
    double out, in;
    bool operator<(const Kin& o) const { return to < o.to; }
};
using KinList = std::vector<Kin>;

struct Node {
    Group g;
    std::vector<Edge> near;
    KinList kin;     // sorted by partner
    bool alive = true;
};

struct Merge {
    double score;
    int a, b;
    bool operator<(const Merge& o) const {
        if (score != o.score) return score < o.score;
        if (a != o.a) return a > o.a;
        return b > o.b;
    }
};

// Orthologous regions match one to one, so both directions agree for related genomes; repeat
// families inflate only one of them.
double shared_with(const Node& x, int partner) {
    auto it = std::lower_bound(x.kin.begin(), x.kin.end(), Kin{partner, 0, 0});
    return it != x.kin.end() && it->to == partner ? std::min(it->out, it->in) : 0.0;
}

void fold_kin(KinList& v) {
    std::sort(v.begin(), v.end(), [](const Kin& p, const Kin& q) { return std::tie(p.to, p.out, p.in) < std::tie(q.to, q.out, q.in); });
    size_t w = 0;
    for (size_t r = 0; r < v.size(); ++r) {
        if (w && v[w - 1].to == v[r].to) v[w - 1].out += v[r].out, v[w - 1].in += v[r].in;
        else v[w++] = v[r];
    }
    v.resize(w);
}

double pair_score(const Evidence& ev, const Node& x, const Node& y, double shared, double tie) {
    return ev.ratio(x.g, y.g, shared) + std::min(tie, TIE_CAP) - giant_penalty(x.g.bases + y.g.bases)
           - bulk_penalty(std::min(x.g.bases, y.g.bases));
}

// Prior odds shrink with the number of genomes a contig could come from.
double threshold_for(const std::vector<double>& bases, double floor, double offset) {
    double total = 0, h = 0;
    for (double b : bases) total += b;
    for (double b : bases)
        if (b > 0) h -= b / total * std::log(b / total);
    return std::clamp(offset + h, floor, 5.5);
}

// Homologous blocks between contig-level or cluster-level units. A block counts once per partner
// unit; blocks found in many units (repeats) are discounted.
std::vector<KinList> kinship(const Homology& hom, const std::vector<int>& unit, int units) {
    int n = (int)unit.size();
    std::vector<KinList> part(n), out(units);
    parallel_for(n, 32, [&](size_t i, int) {
        std::vector<int> seen;
        for (int64_t g = hom.first[i]; g < hom.first[i + 1]; ++g) {
            seen.clear();
            for (int64_t o = hom.offset[g]; o < hom.offset[g + 1]; ++o) {
                int u = unit[hom.partner[o]];
                if (u != unit[i]) seen.push_back(u);
            }
            std::sort(seen.begin(), seen.end());
            seen.erase(std::unique(seen.begin(), seen.end()), seen.end());
            double w = std::min(1.0, 4.0 / std::max<size_t>(1, seen.size()));
            for (int u : seen) part[i].push_back({u, w, 0});
        }
        fold_kin(part[i]);
    });
    for (int i = 0; i < n; ++i)
        for (auto& p : part[i]) {
            out[unit[i]].push_back(p);
            out[p.to].push_back({unit[i], 0, p.out});
        }
    parallel_for(units, 64, [&](size_t u, int) { fold_kin(out[u]); });
    return out;
}

inline float squared(const float* p, const float* t, const float* inv, int n) {
    float s = 0;
#pragma omp simd reduction(+ : s)
    for (int k = 0; k < n; ++k) s += (p[k] - t[k]) * (p[k] - t[k]) * inv[k];
    return s;
}

// Nearest longer contigs under a cheap diagonal distance, then rescored exactly.
std::vector<std::vector<Edge>> seed_neighbours(const Assembly& a, const Evidence& ev, const std::vector<Node>& node,
                                               const TieList& ties, int keep, int longest) {
    int n = a.size(), A = ev.axes();
    int active = longest > 0 ? std::min(n, longest) : n;
    std::vector<int> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](int x, int y) { return a.length[x] > a.length[y]; });
    std::vector<float> pts((size_t)n * A);
    for (int r = 0; r < n; ++r) std::copy_n(ev.point(order[r]), A, &pts[(size_t)r * A]);
    std::vector<std::vector<Edge>> out(n);
    int shortlist = keep * 4;
    parallel_for(active, 16, [&](size_t r, int) {
        int i = order[r];
        const float *p = &pts[r * A], *v = ev.spread(i);
        thread_local std::vector<float> inv;
        thread_local std::vector<std::pair<float, int>> cand;
        inv.resize(A);
        for (int k = 0; k < A; ++k) inv[k] = 1.f / (1.4f * v[k]);
        cand.clear();
        float limit = 1e30f;
        for (size_t q = 0; q < r; ++q) {
            const float* t = &pts[q * A];
            // Leading axes carry most of the separation, so they settle most pairs.
            float s = squared(p, t, inv.data(), std::min(A, 8));
            if (s >= limit) continue;
            if (A > 8) s += squared(p + 8, t + 8, inv.data() + 8, A - 8);
            if (s < limit) {
                cand.push_back({s, (int)q});
                if ((int)cand.size() >= 4 * shortlist) {
                    std::nth_element(cand.begin(), cand.begin() + shortlist, cand.end());
                    cand.resize(shortlist);
                    limit = 0;
                    for (auto& c : cand) limit = std::max(limit, c.first);
                }
            }
        }
        if ((int)cand.size() > shortlist) {
            std::nth_element(cand.begin(), cand.begin() + shortlist, cand.end());
            cand.resize(shortlist);
        }
        std::sort(cand.begin(), cand.end());
        std::vector<Edge> e;
        for (auto& c : cand) {
            int j = order[c.second];
            double tie = 0;
            for (auto& t : ties[i])
                if (t.to == j) tie += t.gain;
            e.push_back({j, tie, pair_score(ev, node[i], node[j], shared_with(node[i], j), tie)});
        }
        std::sort(e.begin(), e.end(), [](const Edge& x, const Edge& y) { return x.score != y.score ? x.score > y.score : x.to < y.to; });
        if ((int)e.size() > keep) e.resize(keep);
        for (auto& t : ties[i]) {
            if (a.length[t.to] < a.length[order[active - 1]]) continue;
            bool known = false;
            for (auto& x : e) known |= x.to == t.to;
            if (!known) e.push_back({t.to, t.gain, pair_score(ev, node[i], node[t.to], shared_with(node[i], t.to), t.gain)});
        }
        out[i] = std::move(e);
    });
    return out;
}

// Greedy best-first merging over sparse candidate lists.
struct Forest {
    const Evidence& ev;
    double threshold;
    std::vector<Node> node;
    std::vector<int> parent;
    std::priority_queue<Merge> queue;

    Forest(const Evidence& e, double t, std::vector<Node> start) : ev(e), threshold(t), node(std::move(start)) {
        parent.resize(node.size());
        std::iota(parent.begin(), parent.end(), 0);
        parent.reserve(2 * node.size());
        node.reserve(2 * node.size());
    }

    int find(int x) {
        while (parent[x] != x) x = parent[x] = parent[parent[x]];
        return x;
    }

    // Loads candidate edges listed per node; pairs seen from both sides are stored once.
    void connect(const std::vector<std::vector<Edge>>& lists) {
        std::vector<std::pair<std::pair<int, int>, Edge>> all;
        for (int x = 0; x < (int)lists.size(); ++x)
            for (auto& e : lists[x]) all.push_back({{std::min(x, e.to), std::max(x, e.to)}, e});
        std::stable_sort(all.begin(), all.end(), [](const auto& p, const auto& q) { return p.first < q.first; });
        for (size_t i = 0; i < all.size(); ++i) {
            if (i && all[i].first == all[i - 1].first) continue;
            auto [x, y] = all[i].first;
            const Edge& e = all[i].second;
            node[x].near.push_back({y, e.tie, e.score});
            node[y].near.push_back({x, e.tie, e.score});
            if (e.score > threshold) queue.push({e.score, x, y});
        }
    }

    template <class T, class Id, class Add>
    static void fold(std::vector<T>& v, Id id, Add add) {
        size_t w = 0;
        for (size_t r = 0; r < v.size(); ++r) {
            if (w && id(v[w - 1]) == id(v[r])) add(v[w - 1], v[r]);
            else v[w++] = v[r];
        }
        v.resize(w);
    }

    void unite(int x, int y) {
        int id = (int)node.size();
        node.emplace_back();
        parent.push_back(id);
        parent[x] = parent[y] = id;
        Node& c = node[id];
        c.g = node[x].g;
        ev.add(c.g, node[y].g);
        ev.settle(c.g);
        node[x].alive = node[y].alive = false;
        std::vector<Edge> pool;
        for (int side : {x, y}) {
            for (auto& e : node[side].near) {
                int t = find(e.to);
                if (t != id) pool.push_back({t, e.tie, 0});
            }
            for (auto& k : node[side].kin) {
                int t = find(k.to);
                if (t != id) c.kin.push_back({t, k.out, k.in});
            }
        }
        std::sort(pool.begin(), pool.end(), [](const Edge& p, const Edge& q) { return p.to != q.to ? p.to < q.to : p.tie < q.tie; });
        fold(pool, [](const Edge& e) { return e.to; }, [](Edge& p, const Edge& q) { p.tie += q.tie; });
        fold_kin(c.kin);
        for (auto& e : pool) e.score = pair_score(ev, c, node[e.to], shared_with(c, e.to), e.tie);
        constexpr size_t CAP = 160;
        if (pool.size() > CAP) {
            // Physically adjacent candidates are never dropped.
            std::sort(pool.begin(), pool.end(), [](const Edge& p, const Edge& q) {
                bool tp = p.tie > 0, tq = q.tie > 0;
                if (tp != tq) return tp;
                return p.score != q.score ? p.score > q.score : p.to < q.to;
            });
            size_t tied = 0;
            while (tied < pool.size() && pool[tied].tie > 0) ++tied;
            pool.resize(std::min(pool.size(), std::max(CAP, tied + CAP / 2)));
        }
        for (auto& e : pool) {
            auto& near = node[e.to].near;
            std::erase_if(near, [&](const Edge& q) { return q.to == x || q.to == y; });
            near.push_back({id, e.tie, e.score});
            if (e.score > threshold) queue.push({e.score, e.to, id});
        }
        c.near = std::move(pool);
        for (int side : {x, y}) node[side] = Node(), node[side].alive = false;
    }

    void drain() {
        while (!queue.empty()) {
            Merge m = queue.top();
            queue.pop();
            if (node[m.a].alive && node[m.b].alive) unite(m.a, m.b);
        }
    }

    std::vector<int> labels(int n) {
        std::vector<int> label(n);
        std::map<int, int> compact;
        for (int i = 0; i < n; ++i) label[i] = compact.emplace(find(i), (int)compact.size()).first->second;
        return label;
    }
};

double derived_threshold(const std::vector<Group>& g, const ClusterOptions& opt) {
    if (opt.merge_threshold > 0) return opt.merge_threshold;
    std::vector<double> bases;
    for (auto& x : g)
        if (x.count > 1 || x.bases >= 50000) bases.push_back(x.bases);
    return threshold_for(bases, opt.threshold_floor, opt.threshold_offset);
}

std::vector<Group> gather(const Evidence& ev, const std::vector<int>& label, const std::vector<Group>& self) {
    std::vector<Group> g(*std::max_element(label.begin(), label.end()) + 1);
    for (size_t i = 0; i < label.size(); ++i) ev.add(g[label[i]], self[i]);
    parallel_for(g.size(), 64, [&](size_t c, int) { ev.settle(g[c]); });
    return g;
}

void compact_labels(std::vector<int>& label) {
    std::map<int, int> compact;
    for (int& l : label) l = compact.emplace(l, (int)compact.size()).first->second;
}

}  // namespace

std::vector<int> agglomerate(const Assembly& a, const Evidence& ev, const TieList& ties, const Homology& hom, const ClusterOptions& opt) {
    int n = a.size();
    std::vector<Node> node(n);
    std::vector<int> unit(n);
    std::iota(unit.begin(), unit.end(), 0);
    auto kin = kinship(hom, unit, n);
    parallel_for(n, 256, [&](size_t i, int) { node[i].g = ev.single((int)i), node[i].kin = std::move(kin[i]); });
    auto seeds = seed_neighbours(a, ev, node, ties, opt.neighbours, opt.longest);
    Forest f(ev, opt.merge_threshold > 0 ? opt.merge_threshold : opt.seed_threshold, std::move(node));
    f.connect(seeds);
    f.drain();
    std::vector<int> label = f.labels(n);
    merge_clusters(a, ev, ties, hom, opt, label);
    return label;
}

void merge_clusters(const Assembly& a, const Evidence& ev, const TieList& ties, const Homology& hom, const ClusterOptions& opt, std::vector<int>& label) {
    int n = a.size();
    std::vector<Group> self(n);
    parallel_for(n, 256, [&](size_t i, int) { self[i] = ev.single((int)i); });
    for (int round = 0; round < 4; ++round) {
        std::vector<Group> group = gather(ev, label, self);
        int k = (int)group.size();
        double threshold = derived_threshold(group, opt);
        std::vector<Node> node(k);
        auto kin = kinship(hom, label, k);
        for (int c = 0; c < k; ++c) node[c].g = std::move(group[c]), node[c].kin = std::move(kin[c]);
        std::vector<std::vector<Edge>> tie(k);
        for (int i = 0; i < n; ++i)
            for (auto& t : ties[i])
                if (label[t.to] < label[i]) tie[label[i]].push_back({label[t.to], t.gain, 0});
        std::vector<int> big;
        for (int c = 0; c < k; ++c)
            if (k <= 3000 || node[c].g.bases >= 20000 || node[c].g.count >= 4) big.push_back(c);
        std::stable_sort(big.begin(), big.end(), [&](int x, int y) { return node[x].g.bases > node[y].g.bases; });
        if (big.size() > 5000) big.resize(5000);
        std::vector<std::vector<Edge>> found(k);
        // Every cluster is compared with all sizeable ones and with its physical neighbours.
        std::vector<int> rank(k, 1 << 30);
        for (size_t r = 0; r < big.size(); ++r) rank[big[r]] = (int)r;
        int A = ev.axes();
        std::vector<float> centre(big.size() * A);
        for (size_t r = 0; r < big.size(); ++r)
            for (int q = 0; q < A; ++q) centre[r * A + q] = (float)node[big[r]].g.mean[q];
        parallel_for(k, 64, [&](size_t c, int) {
            auto& t = tie[c];
            std::sort(t.begin(), t.end(), [](const Edge& p, const Edge& q) { return p.to != q.to ? p.to < q.to : p.tie < q.tie; });
            Forest::fold(t, [](const Edge& e) { return e.to; }, [](Edge& p, const Edge& q) { p.tie += q.tie; });
        });
        parallel_for(k, 4, [&](size_t c, int) {
            auto t = tie[c];   // private copy: other workers read tie[c]
            for (auto& e : t) {
                e.score = pair_score(ev, node[c], node[e.to], shared_with(node[c], e.to), e.tie);
                found[c].push_back(e);
            }
            std::vector<int> rivals;
            if (rank[c] < (1 << 30) || big.size() <= 32) {
                rivals = big;
            } else if (opt.longest > 0) {
                return;   // a sketch of the community needs no stragglers
            } else {
                // Small units only meet the sizeable clusters nearest to them.
                thread_local std::vector<std::pair<float, int>> near;
                std::vector<float> inv(A), at(A);
                for (int q = 0; q < A; ++q) inv[q] = (float)node[c].g.weight[q], at[q] = (float)node[c].g.mean[q];
                near.resize(big.size());
                for (size_t r = 0; r < big.size(); ++r) near[r] = {squared(at.data(), &centre[r * A], inv.data(), A), (int)r};
                std::nth_element(near.begin(), near.begin() + 24, near.end());
                for (int r = 0; r < 24; ++r) rivals.push_back(big[near[r].second]);
                std::sort(rivals.begin(), rivals.end(), [&](int x, int y) { return rank[x] < rank[y]; });
            }
            for (int b : rivals) {
                if (rank[b] >= rank[c]) break;
                if (std::any_of(t.begin(), t.end(), [&](const Edge& e) { return e.to == b; })) continue;
                double joint = 0;
                for (auto& e : tie[b]) if (e.to == (int)c) joint += e.tie;
                double s = pair_score(ev, node[c], node[b], shared_with(node[c], b), joint);
                if (s > threshold - 6) found[c].push_back({b, joint, s});
            }
        });
        Forest f(ev, threshold, std::move(node));
        f.connect(found);
        bool any = !f.queue.empty();
        f.drain();
        std::vector<int> up = f.labels(k);
        for (int& l : label) l = up[l];
        compact_labels(label);
        if (!any) break;
    }
}

void refine(const Assembly& a, const Evidence& ev, const TieList& ties, const Homology& hom, const ClusterOptions& opt, std::vector<int>& label) {
    int n = a.size();
    std::vector<Group> self(n);
    parallel_for(n, 256, [&](size_t i, int) { self[i] = ev.single((int)i); });
    for (int round = 0; round < 6; ++round) {
        std::vector<Group> group = gather(ev, label, self);
        int k = (int)group.size();
        double threshold = derived_threshold(group, opt);
        std::vector<int> hubs;
        for (int c = 0; c < k; ++c)
            if (group[c].count >= 3 || group[c].bases >= 50000) hubs.push_back(c);
        if (hubs.empty()) return;
        std::vector<int> next(n);
        int A = ev.axes(), H = (int)hubs.size();
        std::vector<float> centre((size_t)H * A);
        for (int h = 0; h < H; ++h)
            for (int k = 0; k < A; ++k) centre[(size_t)h * A + k] = (float)group[hubs[h]].mean[k];
        parallel_for(n, 16, [&](size_t i, int) {
            int own = label[i];
            // Dominant contigs define their cluster and stay put.
            if (group[own].count > 1 && a.length[i] > 0.5 * group[own].bases) {
                next[i] = own;
                return;
            }
            std::map<int, double> tie;
            for (auto& t : ties[i]) tie[label[t.to]] += t.gain;
            std::map<int, double> kin;
            for (int64_t g = hom.first[i]; g < hom.first[i + 1]; ++g) {
                std::vector<int> seen;
                for (int64_t o = hom.offset[g]; o < hom.offset[g + 1]; ++o) seen.push_back(label[hom.partner[o]]);
                std::sort(seen.begin(), seen.end());
                seen.erase(std::unique(seen.begin(), seen.end()), seen.end());
                for (int c : seen) kin[c] += 1;
            }
            // Exact scores are only needed for plausible homes: near, adjacent, or current.
            std::vector<int> homes = hubs;
            constexpr int SHORTLIST = 24;
            if (H > SHORTLIST) {
                const float *p = ev.point((int)i), *v = ev.spread((int)i);
                std::vector<std::pair<float, int>> far(H);
                for (int h = 0; h < H; ++h) {
                    const float* m = &centre[(size_t)h * A];
                    float s = 0;
                    for (int k = 0; k < A; ++k) s += (p[k] - m[k]) * (p[k] - m[k]) / v[k];
                    far[h] = {s, hubs[h]};
                }
                std::nth_element(far.begin(), far.begin() + SHORTLIST, far.end());
                homes.clear();
                for (int h = 0; h < SHORTLIST; ++h) homes.push_back(far[h].second);
                for (auto& t : tie) homes.push_back(t.first);
                homes.push_back(own);
                std::sort(homes.begin(), homes.end());
                homes.erase(std::unique(homes.begin(), homes.end()), homes.end());
                std::erase_if(homes, [&](int c) { return !(group[c].count >= 3 || group[c].bases >= 50000); });
            }
            double best = -1e300, second = -1e300;
            int pick = -1;
            for (int c : homes) {
                auto t = tie.find(c), h = kin.find(c);
                double link = t == tie.end() ? 0 : std::min(t->second, TIE_CAP);
                double shared = h == kin.end() ? 0 : h->second;
                double s;
                if (c == own) {
                    if (group[c].count < 2) continue;
                    Group rest = group[c];
                    ev.remove(rest, self[i]);
                    ev.settle(rest);
                    s = ev.ratio(self[i], rest, shared);
                } else {
                    s = ev.ratio(self[i], group[c], shared);
                }
                s += link;
                if (s > best) second = best, best = s, pick = c;
                else if (s > second) second = s;
            }
            bool sure = pick >= 0 && best > threshold && best - second > opt.margin;
            if (sure) next[i] = pick;
            else if (pick == own && best > threshold - 2 && best - second > 1.0) next[i] = own;
            else next[i] = group[own].count >= 3 || group[own].bases >= 50000 ? -1 : own;
        });
        int moved = 0;
        for (int i = 0; i < n; ++i) {
            if (next[i] < 0) next[i] = k++;
            moved += next[i] != label[i];
        }
        label = next;
        compact_labels(label);
        if (moved * 500 < n) break;
    }
}

Noise relearn_noise(const Assembly& a, const Evidence& ev, const Composition& c, double read_length, const ClusterOptions& opt, const std::vector<int>& label) {
    Noise out = ev.noise();
    int n = a.size(), D = ev.dims(), S = ev.samples();
    int k = *std::max_element(label.begin(), label.end()) + 1;
    std::vector<Group> group(k);
    std::vector<Group> self(n);
    for (int i = 0; i < n; ++i) {
        self[i] = ev.single(i);
        ev.add(group[label[i]], self[i]);
    }
    auto trimmed = [](std::vector<double>& z, double at) {
        std::nth_element(z.begin(), z.begin() + (size_t)(at * (z.size() - 1)), z.end());
        return z[(size_t)(at * (z.size() - 1))];
    };
    std::vector<double> comp;
    std::vector<std::vector<double>> longs(S), shorts(S);
    for (int i = 0; i < n; ++i) {
        const Group& g = group[label[i]];
        if (g.count < 4 || g.bases < 200000 || a.length[i] > 0.4 * g.bases) continue;
        Group rest = g;
        ev.remove(rest, self[i]);
        const float* p = ev.point(i);
        double z = 0;
        for (int d = 0; d < D; ++d) {
            double e = p[d] - rest.mean[d];
            z += e * e / (c.noise[(size_t)i * D + d] + 1 / rest.weight[d]);
        }
        comp.push_back(z / D);
        for (int s = 0; s < S; ++s) {
            double d = a.depth[(size_t)i * S + s];
            if (d < 1) continue;
            double e = p[D + s] - rest.mean[D + s];
            double sampling = std::max(d, a.variance[(size_t)i * S + s]) / std::max(1.0, a.length[i] / read_length) / (d * d);
            if (sampling < 4e-4) longs[s].push_back(e * e);
            else shorts[s].push_back(e * e / sampling);
        }
    }
    // Estimates from few contigs are drawn towards the starting values.
    const Noise base = ev.initial_noise();
    auto blend = [&](double estimate, double prior, size_t count) {
        double w = count / (count + opt.noise_inertia);
        return std::exp(w * std::log(estimate) + (1 - w) * std::log(prior));
    };
    if (comp.size() >= 20) {
        // The median of a chi-square mean with many axes is close to its expectation.
        out.composition = blend(std::clamp(1.1 * trimmed(comp, 0.6), 1.0, 3.0), base.composition, comp.size());
    }
    for (int s = 0; s < S; ++s) {
        if (longs[s].size() >= 10) out.depth_cv[s] = blend(std::clamp(1.3 * std::sqrt(trimmed(longs[s], 0.5) / 0.455), 0.04, 0.25), base.depth_cv[s], longs[s].size());
        if (shorts[s].size() >= 20) out.depth_phi[s] = blend(std::clamp(1.2 * trimmed(shorts[s], 0.5) / 0.455, 1.0, 6.0), base.depth_phi[s], shorts[s].size());
    }
    return out;
}
