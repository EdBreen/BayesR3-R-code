# The QTL-MAS 2010 simulated livestock-style pedigree dataset

This directory contains the simulated genomic data from the [14th QTL-MAS workshop](http://jay.up.poznan.pl/qtlmas2010/). [Szydlowski and Paczyńska (2011)](https://doi.org/10.1186/1753-6561-5-S3-S3) describe the simulation. The files include the data formatted for BayesR3, a phased VCF file and a genetic map.

The [simVCF identity-by-descent database](#the-simvcf-identity-by-descent-database) identifies chromosome segments that individuals inherited from the same founder chromosome copy. The section below explains how the reconstruction used the pedigree and phased genotypes, how to interpret uncertain endpoints and how to reproduce the database.

## Pedigree [49.9 KB] (pedigree.txt)

The pedigree consists of 3226 individuals in 5 generations (F0-F4). The 20 founders comprise 5 males and 15 females. A female mates once and gives birth to about 30 progeny. The four columns in the pedigree file are `ID`, `MaleParent`, `FemaleParent` and `Sex`. M denotes male, F denotes female and 0 denotes a missing parent.

The pedigree file was corrected on 18 March 2010. Individual 89 is female and individual 374 is male. Javad Nadaf identified these errors.

## Phenotypes [30.7 KB] (simPhen.txt)

Two traits are observed. Trait Q is a quantitative trait, whereas trait B is a binary trait. Young individuals (generation F4: individuals 2327 to 3226) have no phenotypic records.

## Genome [5 MB] (simGen.txt.gz)

The simulated genome is about 500 million base pairs long. It consists of 5 chromosomes, each of about 100 million base pairs. The physical position of each observed SNP is known. The file [marker-info.txt](marker-info.txt) gives the position of each SNP. Column 1 is for SNP marker number, column 2 is chromosome number where the SNP is located, column 3 is the chromosomal position in bp.

## Marker data [11 MB] (genotypes.txt.gz)

Each individual is genotyped for 10031 biallelic SNPs. There are 3226 rows in the genotype file, each row for a single individual. The first column contains the individual identifier. The remaining columns contain the alleles.

## simVCF.vcf.gz

`simVCF.vcf` is a phased VCF representation of the full QTL-MAS 2010 `simData` SNP genotype panel. It is generated from `genotypes-true-phase.txt.gz` and `marker-info.txt`, preserving all individuals and all biallelic SNP markers in the phased form `paternal|maternal`. The genotype file provides the paternal and maternal allele for each marker for each individual, while `marker-info.txt` provides marker identifier, chromosome, and physical position. A companion `simVCF_cm.map` file can be generated using the simulation assumption `1 Mb = 1 cM`, with cM positions calculated within chromosome. This VCF is intended as a whole-dataset phased input for PBWT/TPBWT testing.

## simVCF_cm.map.gz

`simVCF_cm.map` is a companion genetic-map file for `simVCF.vcf`. It is generated from `marker-info.txt` using the QTL-MAS simulation assumption `1 Mb = 1 cM` between adjacent markers. The file stores chromosome-local cumulative cM positions, with the first marker on each chromosome assigned `0 cM`. This map is intended for use with the whole-dataset phased `simVCF.vcf` in PBWT/TPBWT testing and related tools that expect marker-level cM coordinates. The file has four tab-separated columns and no header.

- column 1: chromosome name, with `chr` prefix added if needed
- column 2: marker ID from `marker-info.txt`
- column 3: chromosome-local cumulative cM position
- column 4: physical base-pair position from `marker-info.txt`

If recombination fractions are required, they should be calculated from adjacent interval distances, not from the cumulative cM value itself. For adjacent markers `i−1` and `i`, calculate the interval distance as follows.

```text
d_cM = cM_i - cM_(i-1)
```

Convert the interval distance to Morgans.

```text
d_M = d_cM / 100
```

Haldane’s mapping function gives the following recombination fraction.

```text
r = 0.5 * (1 - exp(-2d_M))
```

Kosambi’s mapping function gives the following recombination fraction.

```text
r = 0.5 * tanh(2d_M)
```

### Problems

Geneticists may want to recover the genetic architecture of traits Q and B, and genetic links between the traits. Breeders may be interested in the breeding value of each individual. The original simulation data include true simulated breeding values, phased SNP data and QTL positions. For questions about the original dataset, contact [qtlmas@jay.up.poznan.pl](mailto:qtlmas@jay.up.poznan.pl)

## The simVCF identity-by-descent database

Two haplotypes share a segment identical by descent (IBD) when they inherit it from the same ancestral chromosome copy. The simVCF IBD database traces inheritance back to the 20 founders in the recorded pedigree. Researchers can use the reference IBD intervals to assess whether a method detects a shared segment and how accurately it identifies both endpoints.

### Which archive should I use?

| Archive | When to use it |
|---|---|
| [simVCF_IBD_reference.zip](https://github.com/EdBreen/BayesR3-R-code/releases/download/simVCF-IBD-v1.0/simVCF_IBD_reference.zip) (72.8 MB) | Start here to evaluate IBD detection. The five files in `benchmark/` contain reference IBD intervals of at least 200 consecutive SNPs shared by haplotypes from different individuals. The archive also contains all inputs and scripts needed to rebuild both sets of intervals. |
| [simVCF_IBD_all_pairs.zip](https://github.com/EdBreen/BayesR3-R-code/releases/download/simVCF-IBD-v1.0/simVCF_IBD_all_pairs.zip) (439.6 MB) | Use the five files in `pairs/` to examine intervals of any length, study uncertainty or compare the two haplotypes of the same individual. |

### How the database was constructed

The reconstruction matched the individual identifiers in [simVCF.vcf.gz](simVCF.vcf.gz) to the sire and dam records in [pedigree.txt](pedigree.txt). It checked the SNP identifiers and positions against [simVCF_cm.map.gz](simVCF_cm.map.gz). For each offspring, haplotype H0 came from the sire and haplotype H1 came from the dam. All 64,318,772 offspring alleles agreed with an allele of the recorded transmitting parent.

Each of the 20 founders contributed two copies of each chromosome. The reconstruction assigned a distinct label to each of the 40 founder copies on that chromosome, even when two copies had identical SNP sequences. For example, `5.H0` and `5.H1` identify the two chromosome copies of founder 5.

A SNP was informative when the transmitting parent was heterozygous. At that SNP, the offspring allele identified which of the parent’s two chromosome copies the offspring inherited. When consecutive informative SNPs identified the same parental copy, the reconstruction assumed that the offspring inherited that copy at every intervening SNP.

When consecutive informative SNPs identified different parental copies, either copy remained possible at each intervening SNP. Both copies also remained possible before the first informative SNP and after the last. If the transmitting parent had no informative SNPs on a chromosome, both copies remained possible throughout that chromosome.

At each SNP, the reconstruction traced every possible path of inheritance back through the pedigree. It classified the founder origin as **resolved** if all paths led to the same founder copy. It classified the founder origin as **uncertain** if two or more founder copies remained possible. The reconstruction retained all possible founder copies when tracing inheritance in descendants.

### Example from chromosome 1

Individual 21 inherited haplotype H0 from sire 5. At SNP 1,875, the offspring allele identified the sire’s H0. At SNP 1,879, it identified the sire’s H1. The sire was homozygous at SNPs 1,876–1,878, so the offspring alleles could not identify which copy the sire transmitted at those three SNPs.

| SNPs on chromosome 1 | Possible founder copies for `21.H0` | Founder origin |
|---|---|---|
| 1 | `5.H0` or `5.H1` | Uncertain |
| 2–1,875 | `5.H0` | Resolved |
| 1,876–1,878 | `5.H0` or `5.H1` | Uncertain |
| 1,879–1,976 | `5.H1` | Resolved |

The reference IBD interval for `5.H0` and `21.H0` therefore extends from SNP 2 to SNP 1,875, a total of 1,874 SNPs. The two haplotypes may also share SNP 1 or one or more SNPs after SNP 1,875. The pedigree and phased genotypes cannot establish exactly where sharing began or ended.

### How to interpret a reference IBD interval

A reference IBD interval contains at least 200 consecutive SNPs at which two haplotypes from different individuals trace to the same single founder copy. The interval ends at the last SNP before either haplotype changes founder copy or has more than one possible founder copy. An interval can also end at the chromosome boundary.

The fields `left_uncertain` and `right_uncertain` describe the two endpoints separately. The reconstruction examined the SNP immediately outside each endpoint to determine whether the two haplotypes could still share the founder copy assigned to the interval.

| Flag | Interpretation |
|---|---|
| `0` | The endpoint is resolved. The interval reached a chromosome boundary or the adjacent SNP rules out continued sharing of that founder copy. |
| `1` | The endpoint is uncertain. Both haplotypes could still carry that founder copy at the adjacent SNP. |

In the chromosome 1 example, both flags equal 1. The reference interval establishes sharing across 1,874 SNPs, but it cannot establish the full length of the inherited segment.

The `start` and `end` fields number SNPs from 1 on each chromosome. Both endpoints count towards the length, so `markers = end - start + 1`. The file `tables/markers.tsv.gz` maps each chromosome and SNP number to the original SNP identifier, physical position in base pairs and genetic position in centimorgans.

### Evaluating IBD recovery and endpoint agreement

The five files in `benchmark/` contain 13,071,347 reference IBD intervals. Each row describes one haplotype pair on one chromosome. Several pairs can share the same interval.

| Chromosome | SNPs | Reference IBD intervals | Intervals with both endpoints resolved |
|---|---:|---:|---:|
| 1 | 1,976 | 2,637,057 | 76,504 |
| 2 | 2,058 | 2,641,957 | 116,975 |
| 3 | 2,048 | 2,640,660 | 93,543 |
| 4 | 1,991 | 2,488,072 | 48,527 |
| 5 | 1,958 | 2,663,601 | 63,094 |
| **Total** | **10,031** | **13,071,347** | **398,643** |

To assess full recovery, use all 13,071,347 reference IBD intervals. Count an interval as recovered if one reported segment for the same haplotype pair on the same chromosome spans the entire interval. A reported segment can extend beyond either endpoint.

To assess agreement at both endpoints, use the 398,643 intervals for which `left_uncertain` and `right_uncertain` both equal 0. Exact agreement requires a single reported segment for the same haplotype pair on the same chromosome to start and end at the same SNPs as the reference IBD interval.

### Intervals of all lengths

The files in `pairs/` classify each interval according to what the pedigree and phased genotypes establish about the two haplotypes. The files include each unordered pair of distinct haplotypes once per interval and omit regions where the two haplotypes have no possible founder copy in common.

| Value of `status` | Interpretation |
|---|---|
| `RESOLVED` | Both haplotypes trace to the same identified founder copy. |
| `SHARED_UNRESOLVED` | Both haplotypes inherited the same ancestral copy, but the reconstruction cannot identify which founder copy it came from. |
| `POSSIBLE` | The haplotypes could share a founder copy, but the pedigree also allows them to have inherited different copies. |

To select the intervals used in the benchmark, retain rows where `status` is `RESOLVED`, `id1` differs from `id2` and `markers` is at least 200. Use the files in `benchmark/` for the endpoint flags.

### How to reproduce the database

Extract `simVCF_IBD_reference.zip` on Linux. The scripts require Bash, Python 3.10 or later with NumPy, g++ with C++17, the zlib development files and standard GNU command-line tools. The archive includes the phased VCF file, genetic map and pedigree in `input/`.

```bash
cd simVCF_IBD_reference
sha256sum -c SHA256SUMS
IBD_JOBS=5 bash rebuild.sh reconstructed
```

The script writes the results to a new directory named `reconstructed`. Choose an unused directory name for each run. The script compares the new summary and validation results with those distributed in the archive.

| Path inside the reference archive | Contents |
|---|---|
| `benchmark/chr1.resolved_min200.tsv.gz` through `benchmark/chr5.resolved_min200.tsv.gz` | Each file contains the reference IBD intervals and endpoint flags for one chromosome. |
| `tables/origins.tsv.gz` | This file lists the possible founder copies for each haplotype across each chromosome. |
| `tables/uncertain_regions.tsv.gz` | This file identifies regions with more than one possible founder copy and records the reason for the uncertainty. |
| `tables/crossovers.tsv.gz` | This file identifies consecutive informative SNPs that indicate a change of parental copy. |
| `simVCF_IBD_summary.tsv` | This file gives the counts for each chromosome and the totals across all five chromosomes. |
| `checks/validation.tsv` | This file reports the results of the inheritance and interval checks for each chromosome. |

### Limits of the reconstruction

The reconstruction used the pedigree and phased SNPs independently of the haplotype matching methods under evaluation. The original simulation records of crossover positions were unavailable. Two crossovers between informative SNPs could leave the same parental copy at both SNPs and go undetected.

Across the 6,452 haplotypes, the founder origin remained uncertain at 3,493,014 of 64,720,012 SNP positions (5.40%). The reference IBD intervals describe inheritance through the 20 recorded founders. They cannot establish whether different founders inherited identical sequences from an earlier common ancestor.
