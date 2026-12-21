// Learned oligonucleotide metric: axes that separate genomes, with length-aware noise.
#pragma once
#include <cstdint>
#include <vector>

#include "assembly.h"

struct Composition {
    int dims = 0;
    std::vector<float> x;        // [contig * dims], centred coordinates
    std::vector<float> noise;    // [contig * dims], within-genome variance at that contig length
    std::vector<double> floor;   // length-independent within-genome variance per axis
    std::vector<double> slope;   // variance per base^-1
    std::vector<double> spread;  // between-genome variance per axis
};

Composition learn_composition(const Assembly& a, int max_dims);
