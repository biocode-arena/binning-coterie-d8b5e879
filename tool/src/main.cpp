// Coterie: groups contigs into genome bins using signals calibrated on the input itself.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>

#include "assembly.h"
#include "bam.h"
#include "cluster.h"
#include "composition.h"
#include "model.h"
#include "parallel.h"
#include "tuning.h"

namespace {

double clock_s() {
    using namespace std::chrono;
    return duration<double>(steady_clock::now().time_since_epoch()).count();
}

std::vector<std::string> read_manifest(const std::string& path) {
    std::vector<std::string> out;
    if (path == "-") return out;
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot open manifest " + path);
    size_t slash = path.rfind('/');
    std::string dir = slash == std::string::npos ? "" : path.substr(0, slash + 1);
    std::string line;
    while (std::getline(in, line)) {
        size_t b = line.find_first_not_of(" \t\r"), e = line.find_last_not_of(" \t\r");
        if (b == std::string::npos) continue;
        line = line.substr(b, e - b + 1);
        if (line == "-" || line[0] == '#') continue;
        // Extra tab separated columns (for example an index path) are ignored.
        line = line.substr(0, line.find('\t'));
        out.push_back(line[0] == '/' ? line : dir + line);
    }
    return out;
}

// Combines BAM links and exact overlaps into adjacency evidence per contig pair.
TieList build_ties(const Assembly& a, std::vector<EndLink> links, const std::vector<OverlapEdge>& overlaps, int graph_k) {
    int n = a.size();
    struct Arc {
        int a, b, ea, eb;
        double pairs, reads;
        int overlap;
    };
    std::map<std::tuple<int, int, int, int>, Arc> arcs;
    auto arc = [&](int x, int y, int ex, int ey) -> Arc& {
        return arcs.try_emplace({x, y, ex, ey}, Arc{x, y, ex, ey, 0, 0, 0}).first->second;
    };
    for (auto& l : links) {
        Arc& r = arc(l.a, l.b, l.end_a, l.end_b);
        r.pairs += l.pairs;
        r.reads += l.reads;
    }
    for (auto& o : overlaps) {
        bool graph = graph_k && o.length == graph_k;
        if (!graph && o.length < 60) continue;
        Arc& r = arc(o.a, o.b, o.end_a, o.end_b);
        r.overlap = std::max(r.overlap, graph ? 2 : 1);
    }
    // Support competes at each contig end, which discounts repeats joined to many places.
    std::vector<double> load(2 * (size_t)n, 0.0);
    auto strength = [](const Arc& r) { return r.pairs + 2 * r.reads + (r.overlap == 2 ? 3 : r.overlap ? 1 : 0); };
    for (auto& [key, r] : arcs) {
        load[2 * (size_t)r.a + r.ea] += strength(r);
        load[2 * (size_t)r.b + r.eb] += strength(r);
    }
    std::map<std::pair<int, int>, double> gain;
    double scale = 1.6;
    tune("COTERIE_TIE", scale);
    for (auto& [key, r] : arcs) {
        double s = strength(r);
        double share = std::min(s / load[2 * (size_t)r.a + r.ea], s / load[2 * (size_t)r.b + r.eb]);
        double g = scale * std::log1p(s) * std::sqrt(share);
        double& total = gain[{r.a, r.b}];
        total = std::min(6.0, total + g);
    }
    TieList ties(n);
    for (auto& [p, g] : gain) {
        ties[p.first].push_back({p.second, (float)g});
        ties[p.second].push_back({p.first, (float)g});
    }
    return ties;
}

// Without alignments, long contigs that show no de Bruijn overlaps suggest long reads.
double guess_read_length(const Assembly& a, int graph_k) {
    std::vector<int64_t> len = a.length;
    std::sort(len.rbegin(), len.rend());
    double total = 0, run = 0;
    for (int64_t l : len) total += (double)l;
    for (int64_t l : len) {
        run += (double)l;
        if (2 * run >= total) return graph_k == 0 && l > 100000 ? 8000 : 150;
    }
    return 150;
}

#ifdef COTERIE_TUNING
// Development aid: prints the evidence behind every assignment and every close cluster pair.
void explain(const Assembly& a, const Evidence& ev, const TieList& ties, const Homology& hom, const std::vector<int>& label) {
    if (!std::getenv("COTERIE_DEBUG")) return;
    int k = *std::max_element(label.begin(), label.end()) + 1;
    std::vector<Group> g(k);
    for (int i = 0; i < a.size(); ++i) ev.add(g[label[i]], ev.single(i));
    for (auto& x : g) ev.settle(x);
    for (int i = 0; i < a.size(); ++i) {
        std::vector<std::tuple<double, int, double, double, double>> r;
        for (int c = 0; c < k; ++c) {
            if (g[c].count < 3 && g[c].bases < 50000) continue;
            Group rest = g[c];
            if (label[i] == c) {
                if (rest.count < 2) continue;
                ev.remove(rest, ev.single(i));
                ev.settle(rest);
            }
            double tie = 0;
            for (auto& t : ties[i]) if (label[t.to] == c) tie += t.gain;
            double shared = 0;
            for (int64_t q = hom.first[i]; q < hom.first[i + 1]; ++q)
                for (int64_t o = hom.offset[q]; o < hom.offset[q + 1]; ++o)
                    if (label[hom.partner[o]] == c) { ++shared; break; }
            double x = ev.composition_ratio(ev.single(i), rest, shared), y = ev.depth_ratio(ev.single(i), rest);
            r.push_back({x + y + tie, c, x, y, tie});
        }
        std::sort(r.rbegin(), r.rend());
        std::fprintf(stderr, "DBG\t%s\t%ld\t%d", a.name[i].c_str(), (long)a.length[i], label[i] + 1);
        for (size_t q = 0; q < r.size() && q < 3; ++q)
            std::fprintf(stderr, "\tbin%d:%.1f(%.1f,%.1f,%.1f)", std::get<1>(r[q]) + 1, std::get<0>(r[q]), std::get<2>(r[q]), std::get<3>(r[q]), std::get<4>(r[q]));
        std::fprintf(stderr, "\n");
    }
    for (int c = 0; c < k; ++c)
        for (int d = 0; d < c; ++d) {
            if (g[c].bases < 8000 || g[d].bases < 8000) continue;
            double x = ev.composition_ratio(g[c], g[d], 0), y = ev.depth_ratio(g[c], g[d]);
            if (x + y > -25) std::fprintf(stderr, "PAIR\tbin%d(%d,%.0f)\tbin%d(%d,%.0f)\t%.1f\t%.1f\n", c + 1, g[c].count, g[c].bases, d + 1, g[d].count, g[d].bases, x, y);
        }
}
#endif

}  // namespace

int main(int argc, char** argv) {
    if (argc != 6) {
        std::cerr << "usage: coterie <contigs.fna> <depth.tsv> <bams_manifest|-> <out.tsv> <threads>\n";
        return 2;
    }
    try {
        g_threads = std::clamp(std::atoi(argv[5]), 1, 256);
        double t0 = clock_s(), t = t0;
        auto lap = [&](const std::string& what) {
            double now = clock_s();
            std::fprintf(stderr, "[coterie] %-28s %7.2fs\n", what.c_str(), now - t);
            t = now;
        };
        Assembly a = read_assembly(argv[1], argv[2]);
        lap("read " + std::to_string(a.size()) + " contigs");

        int graph_k = 0;
        std::vector<OverlapEdge> overlaps = end_overlaps(a, graph_k);
        lap("overlaps " + std::to_string(overlaps.size()) + " k=" + std::to_string(graph_k));

        std::vector<EndLink> links;
        double read_length = 0;
        for (auto& path : read_manifest(argv[3])) {
            // A damaged BAM costs its links, not the whole run.
            try {
                BamStats s = scan_bam(path, a.index, a.length, links);
                read_length = std::max(read_length, s.read_length);
            } catch (const std::exception& e) {
                std::cerr << "[coterie] warning: " << e.what() << "\n";
            }
        }
        if (read_length <= 0) read_length = guess_read_length(a, graph_k);
        lap("links " + std::to_string(links.size()));

        double max_axes = 40;
        tune("COTERIE_AXES", max_axes);
        Composition comp = learn_composition(a, (int)max_axes);
        lap("composition axes " + std::to_string(comp.dims));

        Homology hom = find_homology(a);
        lap("homologous blocks " + std::to_string(hom.partner.size()));

        // Ablation switches for development builds.
        double use_homology = 1, use_overlaps = 1, relearn = 2;
        tune("COTERIE_USE_HOMOLOGY", use_homology);
        tune("COTERIE_USE_OVERLAPS", use_overlaps);
        tune("COTERIE_RELEARN", relearn);
        if (use_homology == 0) std::fill(hom.offset.begin(), hom.offset.end(), 0);
        if (use_overlaps == 0) overlaps.clear();

        TieList ties = build_ties(a, links, overlaps, graph_k);
        Evidence ev(a, comp, read_length);
        ClusterOptions opt;
        tune("COTERIE_T", opt.merge_threshold);
        tune("COTERIE_FLOOR", opt.threshold_floor);
        tune("COTERIE_OFFSET", opt.threshold_offset);
        tune("COTERIE_SEED", opt.seed_threshold);
        tune("COTERIE_MARGIN", opt.margin);
        tune("COTERIE_INERTIA", opt.noise_inertia);
        // Noise levels are learned on the longest contigs, then everything is clustered once.
        ClusterOptions sketch = opt;
        sketch.longest = 20000;
        std::vector<int> label = agglomerate(a, ev, ties, hom, sketch);
        lap("first clustering");
        for (int round = 0; round < relearn; ++round) {
            Noise nz = relearn_noise(a, ev, comp, read_length, opt, label);
            std::ostringstream msg;
            msg << "noise " << nz.composition;
            for (double v : nz.depth_cv) msg << " cv" << v;
            for (double v : nz.depth_phi) msg << " phi" << v;
            ev.set_noise(nz);
            label = agglomerate(a, ev, ties, hom, round + 1 < relearn ? sketch : opt);
            lap(msg.str());
        }
        for (int round = 0; round < 3; ++round) {
            refine(a, ev, ties, hom, opt, label);
            merge_clusters(a, ev, ties, hom, opt, label);
        }
        lap("refinement");

#ifdef COTERIE_TUNING
        explain(a, ev, ties, hom, label);
#endif
        std::ofstream out(argv[4], std::ios::binary);
        for (int i = 0; i < a.size(); ++i) out << a.name[i] << "\tbin" << label[i] + 1 << "\n";
        out.close();
        if (!out) throw std::runtime_error(std::string("cannot write ") + argv[4]);
        std::fprintf(stderr, "[coterie] total %.2fs\n", clock_s() - t0);
    } catch (const std::exception& e) {
        std::cerr << "coterie: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
