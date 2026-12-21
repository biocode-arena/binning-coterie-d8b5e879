// Evidence model: how likely two groups of contigs belong to one genome.
#pragma once
#include <cstdint>
#include <vector>

#include "assembly.h"
#include "composition.h"

struct Noise {
    double composition = 1.5;        // inflation of window-derived composition variance
    std::vector<double> depth_cv;    // per-sample relative depth scatter between contigs
    std::vector<double> depth_phi;   // per-sample inflation of read-sampling variance
};

struct Tuning {
    double lump = 1.5;       // shared deviation of co-clustered contigs, relative to contig noise
    double kindred = -3.5;   // log prior of a compositionally close relative
    double strain = -4.6;    // log prior of an indistinguishable composition
    double kin_floor = 0;   // most credit that absent homology can give to a common origin
    Tuning();
};

// Sufficient statistics of a group of contigs. Axis order: composition axes, then samples.
struct Group {
    std::vector<double> weight;      // summed precision
    std::vector<double> mean;        // precision weighted mean
    double bases = 0;
    int count = 0;
    // Derived by Evidence::settle once the statistics are final.
    double fade = 1;                 // how strongly selection effects blur the mean
    double backdrop = 0;             // log density of the depth profile in the community
};

class Evidence {
public:
    Evidence(const Assembly& a, const Composition& c, double read_length);

    void set_noise(const Noise& n);
    const Noise& noise() const { return noise_; }
    Noise initial_noise() const;
    int dims() const { return D_; }
    int samples() const { return S_; }
    int axes() const { return D_ + S_; }

    Group single(int contig) const;
    void add(Group& g, const Group& h) const;
    void remove(Group& g, const Group& h) const;
    void settle(Group& g) const;     // call after a series of add/remove

    // Log likelihood ratio (same genome versus unrelated) for two disjoint groups.
    // `shared` counts blocks of the smaller group that recur in the larger one.
    double composition_ratio(const Group& a, const Group& b, double shared) const;
    double depth_ratio(const Group& a, const Group& b) const;
    double ratio(const Group& a, const Group& b, double shared) const {
        return composition_ratio(a, b, shared) + depth_ratio(a, b);
    }

    const float* point(int contig) const { return &point_[(size_t)contig * axes()]; }
    const float* spread(int contig) const { return &var_[(size_t)contig * axes()]; }

private:
    const Assembly& a_;
    const Composition& c_;
    int D_, S_;
    double read_length_;
    Noise noise_;
    Tuning tuning_;
    std::vector<float> point_, var_;   // [contig * axes]
    std::vector<int> reference_;       // contigs that describe the community's depth landscape
    std::vector<double> tau_;          // residual mean uncertainty of a group
};
