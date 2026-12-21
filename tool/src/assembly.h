// Contigs, depth table and exact end overlaps.
#pragma once
#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

#include "bam.h"

struct Assembly {
    std::vector<std::string> name;
    std::vector<std::string> seq;     // upper case
    std::vector<int64_t> length;
    std::unordered_map<std::string, int> index;
    int samples = 0;
    std::vector<double> depth;        // [contig * samples + s], negative when missing
    std::vector<double> variance;
    int size() const { return (int)name.size(); }
};

Assembly read_assembly(const std::string& fasta, const std::string& depth_table);

struct OverlapEdge {
    int32_t a, b;
    uint8_t end_a, end_b;
    int32_t length;
};

// Exact suffix/prefix overlaps between contig ends; `graph_k` receives the dominant overlap
// length of a de Bruijn assembly, or 0 when no such mode exists.
std::vector<OverlapEdge> end_overlaps(const Assembly& a, int& graph_k);
