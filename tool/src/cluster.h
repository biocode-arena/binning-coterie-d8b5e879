// Agglomeration, refinement and recruitment of contigs.
#pragma once
#include <vector>

#include "homology.h"
#include "model.h"

struct Tie {            // contig adjacency evidence, stored for both directions
    int32_t to;
    float gain;         // log likelihood ratio contributed by the adjacency
};
using TieList = std::vector<std::vector<Tie>>;

struct ClusterOptions {
    double merge_threshold = 0;   // log odds; 0 derives it from community size
    double threshold_floor = 2.5;
    double threshold_offset = 1.0;
    double seed_threshold = 5.0;  // first pass over single contigs
    double margin = 1.6;          // required lead over the runner-up when moving a contig
    double noise_inertia = 150;   // contigs needed before learned noise outweighs the defaults
    int neighbours = 20;
    int longest = 0;              // when positive, only this many of the longest contigs take part
};

// Returns a cluster label per contig (every contig is labelled).
std::vector<int> agglomerate(const Assembly& a, const Evidence& ev, const TieList& ties, const Homology& hom, const ClusterOptions& opt);

// Moves contigs between clusters until assignments settle; doubtful ones become singletons.
void refine(const Assembly& a, const Evidence& ev, const TieList& ties, const Homology& hom, const ClusterOptions& opt, std::vector<int>& label);

// Re-estimates within-genome scatter from current clusters.
Noise relearn_noise(const Assembly& a, const Evidence& ev, const Composition& c, double read_length, const ClusterOptions& opt, const std::vector<int>& label);

// Merges whole clusters until no pair passes the threshold.
void merge_clusters(const Assembly& a, const Evidence& ev, const TieList& ties, const Homology& hom, const ClusterOptions& opt, std::vector<int>& label);
