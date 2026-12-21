// Shared coding sequence between contigs. A genome rarely holds two copies of a region, whereas
// related genomes hold one each, so homology argues against a common origin.
#pragma once
#include <cstdint>
#include <vector>

#include "assembly.h"

struct Homology {
    // Block b of contig i has global index first[i] + b; partners of a block are the other contigs
    // holding a homologous copy, sorted, in partner[offset[g] .. offset[g + 1]).
    std::vector<int64_t> first;       // size contigs + 1
    std::vector<int64_t> offset;      // size blocks + 1
    std::vector<int32_t> partner;
    int32_t blocks(int contig) const { return (int32_t)(first[contig + 1] - first[contig]); }
};

Homology find_homology(const Assembly& a);
