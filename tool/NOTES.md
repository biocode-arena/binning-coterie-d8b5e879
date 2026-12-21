# Coterie 1.0.0

Coterie groups metagenomic contigs into genome bins on CPU. It is written in C++20 with no
third-party libraries. It ships no trained models, marker genes or reference data: the composition
metric and the noise levels are estimated from each input. A small set of scalar defaults
(thresholds, prior weights) was chosen by hand and checked on the supplied development set.

## Algorithm

Every decision is a log likelihood ratio (LLR): "these two groups of contigs come from one genome"
against "they come from different genomes". Four signals contribute.

### Composition
1. Strand-collapsed tetranucleotide counts are turned into square-root frequencies.
2. Windows cut from the same contig give the within-genome covariance. Contigs give the total
   covariance. A generalised eigenproblem yields axes that separate genomes relative to that noise
   (linear discriminant analysis with contigs as classes). Axes below the Marchenko-Pastur noise
   edge are dropped, and at most 40 are kept.
3. For each axis, variance is fitted as `floor + slope / length` from windows of 1 to 32 kb, so short
   contigs carry correspondingly weak evidence.
4. The "same genome" density is compared with a mixture for "different genome": an unrelated genome,
   a relative that differs on a few axes, and a genome with nearly identical composition. The last
   two cap how much composition alone can prove. Short atypical regions are handled by a scale
   mixture that is shared by both hypotheses.

### Depth
Log depth per library is compared with a variance built from read sampling (depth-table variance,
contig length, read length) and a relative scatter term. The alternative is a kernel density of the
community's depth profiles. A common shift over all libraries is allowed with low prior weight, which
covers collapsed repeats. Any number of libraries from one upwards is accepted (at most 64 are used).

### Adjacency
Three observations suggest that two contig ends are neighbours: read pairs whose summed distance to
the ends fits the insert size, long reads split across two contig ends, and exact suffix/prefix
overlaps (the dominant overlap length is recognised as the de Bruijn k). Support competes at each
contig end, which discounts repeats. Total adjacency evidence between two groups is capped.

### Homology exclusion
A genome rarely has two copies of a region, but two related genomes have one each. Shared regions
are found with spaced seeds that read two bases from each of eight codons and skip the third codon
position. Homologous 1 kb blocks are counted in both directions and the smaller count is used,
because repeat families inflate only one direction. Blocks that are near-identical are ignored. The
result can only argue against a merge, never for one.

### Clustering
1. Each contig is linked to its best-scoring longer contigs and to its physical neighbours.
2. Groups are merged greedily, best LLR first; group statistics are updated after every merge.
3. Depth and composition noise are re-estimated from the clusters, shrunk towards the defaults when
   few contigs support the estimate, and clustering is repeated (two rounds).
4. Contigs are re-scored against all plausible clusters. A contig moves only with sufficient evidence
   and a clear lead over the runner-up, otherwise it is set aside. Cluster merging and this step
   alternate three times.

The merge threshold is `1 + entropy of the cluster sizes`, limited to 2.5 to 5.5, so larger
communities need stronger evidence. The scoring rule makes a wrongly added base cost about five
times what a correctly added base earns, hence the cautious defaults. Contigs without a partner are
written as single-contig bins.

## Workflow

Inputs: contig FASTA, depth table, BAM manifest (or a manifest holding `-`), output path, threads.
Output: one line `contig<TAB>bin` for every contig.

| Stage | Source file | Produces |
| --- | --- | --- |
| Entry point | `run.sh` | starts `build/coterie`, building it first if missing |
| Build | `build.sh` | compiles `src/*.cpp` with g++ |
| Orchestration, link weighting, output | `src/main.cpp` | adjacency evidence and the bin table |
| FASTA, depth table, end overlaps | `src/assembly.cpp` | sequences, depths, overlap edges |
| BAM scan | `src/bam.cpp` | read-pair and split-read links, read length |
| DEFLATE decoding | `src/inflate.cpp` | uncompressed BGZF blocks |
| Composition metric | `src/composition.cpp`, `src/linalg.h` | axes, coordinates, length-aware noise |
| Homologous blocks | `src/homology.cpp` | contigs sharing each 1 kb block |
| Evidence model | `src/model.cpp` | LLRs between groups |
| Clustering and refinement | `src/cluster.cpp` | final labels |
| Threads, development switches | `src/parallel.h`, `src/tuning.h` | shared helpers |

When a `.bai` file lies next to a BAM, only reads near contig ends are decoded. Without a usable
index the whole file is read. A missing or damaged BAM produces a warning and costs its links, not
the run. Results do not depend on the thread count, and no random numbers are used.

## References

No code was taken from other programs. The ideas build on published work:

- Teeling et al. 2004, tetranucleotide usage for assigning genomic fragments.
- Albertsen et al. 2013 and Alneberg et al. 2014 (CONCOCT), depth across samples for binning.
- Kang et al. 2019 (MetaBAT 2), combining composition and depth likelihoods in a graph.
- Fisher 1936, linear discriminant analysis; Ioffe 2006 and Prince and Elder 2007, probabilistic LDA.
- Marchenko and Pastur 1967, eigenvalue distribution of noise covariance matrices.
- Ma, Tromp and Li 2002 (PatternHunter), spaced seeds.
- RFC 1951 (DEFLATE) and the SAM/BAM format specification, for file decoding.

## Development results

All numbers come from the supplied `dev/mini` set: 187 contigs, 6 genomes, 4 Illumina libraries,
9.7 Mb. Scores are `score_points` from the supplied `score.py` (100 is perfect).

### Main result

    binner/build.sh
    binner/run.sh ../dev/mini/contigs.fna ../dev/mini/depth.tsv ../dev/mini/bams out.tsv 8

| Input | Score | Wall time, 8 threads |
| --- | --- | --- |
| BAMs with indices | 100.000 | 0.25 s |
| BAMs without indices | 100.000 | 0.41 s |
| No BAMs | 100.000 | 0.15 s |

With indexed BAMs the wall time was 1.08 s on 1 thread, 0.60 s on 2 and 0.36 s on 4. Peak resident
memory was 47 MB. Output was byte-identical for 1, 2, 4 and 8 threads.

This set also served for choosing defaults, so 100 is not an estimate of performance on new data.

### Harder subsets

The full set is nearly saturated, so subsets of it were used for design choices. No sequence, read or
depth value was generated. Depth columns were selected for 1, 2 or 4 libraries, and contigs were
selected in four ways: all (`full`), only contigs up to 100, 70, 50, 35, 25, 20, 15 or 10 kb (`cut`),
four random halves (`half`), and four random two-thirds samples of contigs up to 60 kb (`mid`). Each
subset was scored with `score.py` against its own FASTA, without BAMs, on one thread per run: 153
cases per row.

| Configuration | full | cut | half | mid | 1 library | 2 libraries | 4 libraries | all cases |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Default | 99.71 | 90.04 | 98.89 | 93.42 | 91.24 | 94.43 | 98.69 | 93.49 |
| No homology exclusion | 99.71 | 90.00 | 98.77 | 93.43 | 91.20 | 94.42 | 98.51 | 93.44 |
| No end overlaps | 99.00 | 85.36 | 98.20 | 89.18 | 87.31 | 90.85 | 98.09 | 90.08 |
| No noise re-estimation | 99.75 | 90.04 | 98.54 | 92.63 | 90.88 | 94.26 | 98.41 | 93.22 |

Reading the table:

- End overlaps help clearly.
- Homology exclusion and noise re-estimation are within noise here. The set has only one related pair
  of genomes (two *Prochlorococcus*, sharing about a third of their blocks, against at most 2% for
  unrelated pairs), and depth already separates that pair. Homology exclusion is kept for communities
  with close relatives, where its benefit was not measured.

On 68 single-library cases with BAMs, removing all adjacency evidence (links and overlaps) lowered
the mean from 91.68 to 87.31.

On the uncut contig set, 14 combinations of libraries with and without BAMs gave a mean of 99.81 and a
minimum of 99.1. The weakest group was contigs up to 10 kb, with a mean of 73.6.

Defaults for the merge threshold, group uncertainty, starting noise, prior weights, axis cutoff and
link weight were each varied on these subsets. The chosen values were best or within about 0.1 points
of the best. Most alternatives were 0.1 to 1 point lower.

The subset cases used a development build (`CXXFLAGS=-DCOTERIE_TUNING binner/build.sh`), in which
environment variables such as `COTERIE_USE_HOMOLOGY=0` override defaults. The regular build ignores
them. The helper scripts that selected subsets and ran these cases are not part of the tool.

### Checks

- AddressSanitizer, UndefinedBehaviorSanitizer and ThreadSanitizer reported nothing on the
  development set.
- A single contig, a depth table without samples or with missing contigs, a manifest holding `-`, a
  missing BAM and a truncated BAM all produced valid output.

### Not measured

- HiFi-like input: none was supplied. The split-read links, the handling of near-identical contigs
  and the read-length guess used without BAMs have therefore never been exercised on real long reads.
- Large communities: the development set has 187 contigs. Runtime, memory and accuracy for thousands
  of contigs or dozens of genomes are unknown.
- Mixtures of closely related strains: none are in the development set.
- Comparison with other binners: none was run.

## Limits

- Neighbour search compares all pairs of contigs, so its cost grows with the square of their number.
  Cheap early rejection, short candidate lists and a cap of 20,000 contigs in the noise-learning rounds
  keep the constant small, but the effect at scale was not measured.
- With one library, short contigs from a genome that has no cluster of its own can be absorbed by a
  similar cluster. This was the main source of contamination in the subset tests.
- Genomic islands and plasmids whose composition differs strongly from their host may stay in separate
  bins, particularly with one library.
- Repeats present in several genomes are assigned to at most one of them.
- Strains with near-identical sequence can only be separated by depth.
- Unions above 8 Mb need extra evidence, so very large genomes may be split.
- Only `.bai` indices are used. BAMs with other index types are read completely.
- No completeness or contamination estimate is reported, and many small single-contig bins are
  expected. Filter them by size if only near-complete genomes are of interest.
- The build needs a C++20 compiler (GCC 15.3 was used). Other compilers were not tested.
