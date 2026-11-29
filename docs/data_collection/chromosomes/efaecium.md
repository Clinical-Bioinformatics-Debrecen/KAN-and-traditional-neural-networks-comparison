
# Enterococcus faecium – Genome Data Collection and Selection

## 1. Overview

This document describes the genome data collection, quality assessment, pairwise genomic similarity analysis, hierarchical clustering, and representative genome selection workflow for *Enterococcus faecium*.

The objective was to collect 100 genome assemblies, extract their chromosomal sequences, evaluate genome quality and genetic diversity, and select 10 representative genomes for downstream comparative genomic sequence classification.

This workflow is part of the project:

**Comparing Kolmogorov–Arnold Networks and Traditional Neural Networks in Genomic Sequence Classification.**

The selected genomes will serve as representative reference sequences for subsequent analyses.

## 2. Data Source and Collection

### 2.1. Data source

Genome assemblies were obtained from the NCBI RefSeq database using NCBI Datasets.

A total of 100 *Enterococcus faecium* assembly accessions were selected for the initial dataset.

The selection was based on available assembly metadata, including:

- Assembly accession
- Organism and strain information
- Assembly level
- Assembly status
- Total sequence length
- Number of contigs
- GC percentage
- CheckM completeness
- CheckM contamination

All 100 selected assemblies were successfully downloaded.

### 2.2. Download and chromosome extraction

Genome assemblies were downloaded and processed using:

` scripts/download/download_and_extract_chromosomes.py `

The workflow used the NCBI sequence report to identify sequences assigned to the chromosome molecule type.

Only chromosomal sequences were extracted. Plasmid sequences were excluded from this chromosome-specific dataset.

The following command was used:

```bash
python3 scripts/download/download_and_extract_chromosomes.py \
    --accessions data/metadata/efaecium_accessions.txt \
    --species efaecium
```

Extraction results:

| Metric | Result |
|---|---:|
| Assembly records | 100 |
| Successful assemblies | 100 |
| Extracted chromosome records | 100 |
| Failed assembly records | 0 |
| Unique assemblies | 100 |

Each assembly yielded one chromosomal sequence.

The extracted chromosome FASTA files are stored in:

`data/processed/chromosomes/efaecium/`

Extraction metadata:

`data/metadata/efaecium_chromosome_extraction_summary.tsv`

## 3. Genome Quality Assessment

Genome quality was evaluated using CheckM completeness and contamination metrics.

The following criteria were applied:

- Completeness >= 95%
- Contamination <= 2%

Assemblies with missing quality metrics were assigned a review status rather than being automatically considered suitable.

### 3.1. Quality screening results

| Quality status | Number of genomes |
|---|---:|
| PASS | 99 |
| REVIEW_MISSING_METRIC | 1 |
| FAIL | 0 |
| Total | 100 |

The genome assigned to the review category was:

- Assembly: GCF_001721905.1
- Strain: ISMMS_VRE_11
- Reason: Missing contamination metric

The remaining 99 genomes fulfilled the predefined quality criteria.

Quality assessment outputs:

- `results/metrics/efaecium_quality_screen.tsv`
- `results/metrics/efaecium_quality_pass.tsv`

## 4. Pairwise Genome Similarity Analysis

### 4.1. Average Nucleotide Identity (ANI)

Pairwise genomic similarity was calculated using FastANI (version 1.34).

All 100 genomes were compared against each other in both directions.

The number of unique pairwise comparisons was:

100 × 99 / 2 = 4,950

All 4,950 unique genome pairs had complete bidirectional comparison results.

### 4.2. ANI results

| Statistic | ANI |
|---|---:|
| Mean | 98.2400% |
| Median | 99.1226% |
| Minimum | 94.0635% |
| Maximum | 100.0000% |

The results indicate relatively high genomic similarity across the dataset, although substantial variation was also observed.

### 4.3. Reciprocal fragment coverage

In addition to ANI, reciprocal fragment coverage was evaluated.

For each comparison direction, coverage was calculated as:

`Coverage (%) = 100 × mapped fragments / total query fragments`

The reciprocal coverage of a genome pair was defined as the minimum coverage observed in the two comparison directions.

Results:

| Statistic | Reciprocal coverage |
|---|---:|
| Mean | 84.74% |
| Median | 85.15% |
| Minimum | 69.22% |
| Maximum | 100.00% |

Coverage distribution:

| Coverage threshold | Number of pairs |
|---|---:|
| >= 95% | 106 / 4,950 |
| >= 90% | 469 / 4,950 |
| >= 85% | 2,540 / 4,950 |
| >= 80% | 4,090 / 4,950 |
| >= 75% | 4,862 / 4,950 |
| >= 50% | 4,950 / 4,950 |

Pairwise ANI results were stored in:

- `results/metrics/efaecium_all_vs_all.tsv`
- `results/metrics/efaecium_all_vs_all.tsv.matrix`
- `results/metrics/efaecium_ani_pairs.csv`
- `results/metrics/efaecium_pairwise_summary.tsv`

## 5. ANI Matrix and Heatmap

A full symmetric 100 × 100 ANI matrix was reconstructed from the pairwise ANI summary.

The diagonal values were set to 100%, representing self-comparisons.

Hierarchical clustering was performed using:

- Distance measure: 100 - ANI
- Linkage method: Average linkage

The clustering order was used to generate a reordered ANI matrix and a heatmap with dendrogram.

The following script was used:

` scripts/evaluation/plot_ani_heatmap.py `

Main outputs:

- `results/figures/efaecium_ani_matrix.tsv`
- `results/figures/efaecium_ani_cluster_order.tsv`
- `results/figures/efaecium_ani_heatmap.png`

## 6. Hierarchical Clustering

Hierarchical clustering was performed using four ANI-derived distance thresholds:

- 99.9%
- 99.5%
- 99.0%
- 98.0%

The following script was used:

` scripts/evaluation/cluster_ani.py `

### 6.1. Cluster distribution

| ANI threshold | Number of clusters |
|---|---:|
| 99.9% | 68 |
| 99.5% | 38 |
| 99.0% | 9 |
| 98.0% | 3 |

At the 98.0% threshold, the 100 genomes were assigned to three major clusters:

| Cluster | Number of genomes |
|---|---:|
| Cluster 1 | 89 |
| Cluster 2 | 4 |
| Cluster 3 | 7 |
| Total | 100 |

At the 99.0% threshold, nine subclusters were identified:

| 98% cluster | 99% subcluster sizes |
|---|---|
| Cluster 1 | 78, 8, 1, 1, 1 |
| Cluster 2 | 2, 2 |
| Cluster 3 | 6, 1 |

These finer subclusters were used to guide representative genome selection.

The cluster assignments were stored in:

`results/metrics/efaecium_cluster_assignments.tsv`

### 6.2. ANI and coverage between clusters

Reciprocal coverage and mean ANI were evaluated within and between the three major clusters.

| Cluster pair | Number of pairs | Mean ANI (%) | Mean coverage (%) |
|---|---:|---:|---:|
| 1–1 | 3,916 | 99.1602 | 85.99 |
| 1–2 | 356 | 97.2941 | 78.54 |
| 1–3 | 623 | 94.6909 | 79.93 |
| 2–2 | 6 | 99.1251 | 91.29 |
| 2–3 | 28 | 97.8671 | 88.68 |
| 3–3 | 21 | 99.0754 | 91.75 |

The two smaller clusters showed relatively high within-cluster ANI and reciprocal coverage.

Their mean ANI values were approximately 99.1%, whereas the mean ANI between them was 97.8671%.

The large Cluster 1 also showed high internal ANI, but a wider range of genomic similarity and coverage values.

These results supported the use of the three major clusters as the basis for representative genome selection.

Cluster coverage results:

`results/metrics/efaecium_cluster_coverage.tsv`

## 7. Representative Genome Selection

### 7.1. Selection strategy

Ten representative genomes were selected from the original set of 100 assemblies.

The selection aimed to:

- Represent all three major 98% ANI clusters.
- Include representatives from all nine 99% subclusters.
- Minimize redundancy between selected genomes.
- Prioritize high-quality assemblies.
- Consider both genetic similarity and reciprocal fragment coverage.

Within multi-genome subclusters, medoid analysis was used to identify central representatives.

The medoid was defined as the genome with the highest mean pairwise ANI relative to the other members of its subcluster.

For the largest 78-genome subcluster, an additional genetically more divergent representative was selected.

### 7.2. Representative distribution

| Major cluster | Selected genomes |
|---|---:|
| Cluster 1 | 6 |
| Cluster 2 | 2 |
| Cluster 3 | 2 |
| Total | 10 |

All nine 99% subclusters were represented.

### 7.3. Selected genomes

| Assembly accession | Strain | 98% cluster | Completeness (%) | Contamination (%) |
|---|---|---:|---:|---:|
| GCF_001635875.1 | E39 | 1 | 98.35 | 0.13 |
| GCF_005166365.1 | NM213 | 1 | 99.61 | 0.16 |
| GCF_007923905.2 | HN11 | 1 | 97.48 | 0.13 |
| GCF_006280355.1 | F17E0263 | 1 | 97.69 | 0.40 |
| GCF_007923885.2 | SDGJP3 | 1 | 95.85 | 0.19 |
| GCF_006741355.1 | QU 50 | 1 | 99.09 | 0.23 |
| GCF_012045505.1 | BIOPOP-3 WT | 2 | 98.11 | 0.94 |
| GCF_003269465.1 | BM4105-RF | 2 | 99.12 | 0.13 |
| GCF_004015145.1 | CBA7134 | 3 | 97.51 | 0.19 |
| GCF_004103475.1 | SRCM103470 | 3 | 98.56 | 1.36 |

All selected genomes had PASS quality status.

### 7.4. Selection rationale

- GCF_001635875.1 (E39) was selected as the medoid of the largest 78-genome subcluster.
- GCF_005166365.1 (NM213) was selected as an additional, more divergent representative of the same subcluster.
- GCF_007923905.2 (HN11) was selected as the medoid of the 8-genome subcluster.
- GCF_006280355.1 (F17E0263), GCF_007923885.2 (SDGJP3), and GCF_006741355.1 (QU 50) represent the three singleton subclusters within Cluster 1.
- GCF_012045505.1 (BIOPOP-3 WT) was preferred over BIOPOP-3 ALE because of its higher completeness. The two genomes showed 99.9983% mean ANI and 99.89% reciprocal coverage.
- GCF_003269465.1 (BM4105-RF) was preferred over HY07 because of its higher completeness and lower contamination.
- GCF_004015145.1 (CBA7134) was selected as the medoid of the 6-genome subcluster within Cluster 3.
- GCF_004103475.1 (SRCM103470) represents the singleton subcluster within Cluster 3.

### 7.5. Pairwise validation of selected genomes

All ten selected genomes were subjected to pairwise validation.

The expected number of unique comparisons was:

10 × 9 / 2 = 45

All 45 pairwise comparisons were available.

| Statistic | Result |
|---|---:|
| Number of selected genomes | 10 |
| Complete pairwise comparisons | 45 / 45 |
| Mean ANI | 96.4229% |
| Median ANI | 94.8385% |
| Minimum ANI | 94.1510% |
| Maximum ANI | 99.1146% |
| Mean reciprocal coverage | 83.73% |
| Median reciprocal coverage | 82.58% |
| Minimum reciprocal coverage | 77.96% |
| Maximum reciprocal coverage | 91.21% |

Coverage distribution among selected genomes:

| Coverage threshold | Number of pairs |
|---|---:|
| >= 95% | 0 / 45 |
| >= 90% | 2 / 45 |
| >= 85% | 15 / 45 |
| >= 80% | 40 / 45 |

The relatively wide ANI range reflects the genetic diversity represented by the selected genomes.

The selected genomes were not required to meet a 95% reciprocal coverage threshold for every pair, as the objective was to represent genetic diversity rather than select only highly similar genomes.

Pairwise validation results:

`results/metrics/efaecium_selected_10_pairwise_check.tsv`

## 8. Selected FASTA Files and Integrity Verification

The ten selected chromosomal FASTA files were copied into a separate directory:

`data/processed/selected/efaecium_provisional/`

The selected accession list is stored in:

`results/metrics/efaecium_selected_10.txt`

SHA256 checksums were generated for all ten FASTA files:

`results/metrics/efaecium_selected_10_sha256.txt`

All ten checksum verification results returned `OK`.

The original downloaded assemblies and extracted chromosome files were retained separately.

## 9. Main Output Files

### Metadata

- `data/metadata/efaecium_accessions.txt`
- `data/metadata/efaecium_genomes.txt`
- `data/metadata/efaecium_candidates_100.tsv`
- `data/metadata/efaecium_chromosome_extraction_summary.tsv`

### Quality assessment

- `results/metrics/efaecium_quality_screen.tsv`
- `results/metrics/efaecium_quality_pass.tsv`

### ANI and clustering

- `results/metrics/efaecium_all_vs_all.tsv`
- `results/metrics/efaecium_pairwise_summary.tsv`
- `results/metrics/efaecium_cluster_coverage.tsv`
- `results/metrics/efaecium_cluster_assignments.tsv`
- `results/figures/efaecium_ani_matrix.tsv`
- `results/figures/efaecium_ani_cluster_order.tsv`
- `results/figures/efaecium_ani_heatmap.png`

### Representative genome selection

- `results/metrics/efaecium_selection_candidates.tsv`
- `results/metrics/efaecium_representative_10_provisional.tsv`
- `results/metrics/efaecium_selected_10.txt`
- `results/metrics/efaecium_selected_10_pairwise_check.tsv`
- `results/metrics/efaecium_selected_10_sha256.txt`

## 10. Current Status and Next Steps

The initial *Enterococcus faecium* chromosome collection and representative genome selection have been completed.

The current dataset consists of ten provisionally selected, quality-screened chromosomal sequences representing the genetic diversity observed in the original 100-genome dataset.

The following steps remain:

1. Finalize the representative genome set.
2. Perform any additional integrity checks required.
3. Apply the same standardized collection and selection workflow to the remaining ESKAPEE organisms.
4. Integrate the selected genomic sequences into the downstream sequence classification dataset.

**Note:** This document describes the chromosome-specific RefSeq collection. Plasmid and bacteriophage sequence collection from PLSDB2 and PhageScope are separate components of the wider project and are not included in the present workflow.

---

**Workflow status:** Provisional representative genome selection completed.

**Data collection source:** NCBI RefSeq / NCBI Datasets.

**FastANI version:** 1.34.
