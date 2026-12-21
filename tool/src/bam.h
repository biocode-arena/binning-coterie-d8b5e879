// Alignment evidence that two contigs are neighbours on one chromosome.
#pragma once
#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

// End codes: 0 = left end of the contig, 1 = right end.
struct EndLink {
    int32_t a, b;        // contig indices, a < b
    uint8_t end_a, end_b;
    float pairs;         // well-supported spanning fragments
    float reads;         // well-supported split long reads
};

struct BamStats {
    double read_length = 0;   // mean aligned primary read length
    double insert_limit = 0;  // upper insert size used for pair links
    uint64_t records = 0;
    bool paired = false;
};

// Scans one BAM and appends its links. Contigs are matched by name. Throws on malformed input.
BamStats scan_bam(const std::string& path, const std::unordered_map<std::string, int>& contig_index,
                  const std::vector<int64_t>& contig_length, std::vector<EndLink>& links);
