# WGSExonDel

WGSExonDel is a configurable bioinformatics workflow for detecting and prioritizing candidate exon-level deletions from short-read whole-genome sequencing (WGS) BAM files. It analyzes a user-defined set of disease-associated genes and integrates read-depth, split-read, and discordant read-pair evidence.

The workflow is designed for targeted reanalysis of WGS data. It does not perform genome-wide structural-variant calling.

> **Research use only.** WGSExonDel is not a clinical diagnostic tool. All candidate events require manual review and independent experimental validation.

## Overview

WGSExonDel uses three complementary evidence types:

- **Read depth:** gene- and window-level depth analysis, followed by base-level CUSUM detection of deletion-supporting intervals.
- **Split reads:** primary and supplementary alignment (SA) records are used to infer deletion breakpoints and cluster supporting reads.
- **Discordant read pairs:** deletion-like paired-end fragments are extracted directly from the target BAM and clustered by genomic interval.

The split-read cluster defines each candidate event. Depth and discordant evidence are used to support and prioritize the split-read-defined interval.

The default configuration uses `db/Genes/HCMClassic8Genes.tsv`. The gene list can be replaced to analyze another disease-associated gene set. The current configuration key is `HCM_CORE_GENE_LIST`, despite its legacy name, it specifies the target gene list and is not restricted to HCM.

## Workflow

The main script, `WGSExonDel.pl`, validates the inputs and configuration, then generates one executable shell script per sample. It does not run the complete analysis itself.

```text
Input WGS BAM
     |
     v
S1_TargetBam
  Extract selected genes and flanking regions
     |
     +----------------------+----------------------+
     |                      |                      |
     v                      v                      v
S2_Depth              S3_SplitReads         S4_DiscordantReads
Depth and CUSUM       Extract, annotate     Extract and cluster
evidence              and cluster split     discordant pairs
                      reads
                             |                      |
                             +----------+-----------+
                                        |
                                        v
                                  S5_Candidates
                              Integrate evidence
                                        |
                                        v
                                   S6_Report
                              MANE gene/exon annotation
```

All downstream analyses use the generated `SAMPLE.target.bam`, the original WGS BAM is used only for target-region extraction.

| Stage | Main scripts | Purpose |
|---|---|---|
| **S1_TargetBam** | `ExtractTargetBAM.pl` | Extract selected gene regions plus `TARGET_REGION_FLANK` from the original WGS BAM. |
| **S2_Depth** | `RunGeneMeanDepth.pl`, `RunSampleCUSUMDepth.pl`, `CUSUMDepthDel.pl`, `PlotDepthRatio.py` | Calculate gene/window depth, identify low-depth windows, detect CUSUM deletion-supporting intervals, and generate a depth-ratio plot. |
| **S3_SplitReads** | `ExtractSASplitReads.pl`, `IdentifyIntragenicDeletions.pl`, `ClusterSASplitReads.pl` | Extract primary/SA read records, infer deletion breakpoints, annotate split-read records, and cluster valid deletion-supporting reads. |
| **S4_DiscordantReads** | `ExtractValidTLEN.pl`, `PlotTLENDistribution.py`, `ExtractDiscordantPairs.pl`, `ClusterDiscordantReads.pl` | Optionally summarize insert-size (TLEN) distribution, then extract/filter discordant read pairs directly from the target BAM and cluster them. |
| **S5_Candidates** | `MergeEvidence.pl` | Generate evidence-specific candidate tables and integrate evidence using passed split-read clusters as candidate backbones. |
| **S6_Report** | `AnnotateCandidates.pl` | Annotate candidate intervals with MANE RefSeq gene, transcript, and exon information. |

TLEN quality-control plotting is optional and controlled by `RUN_TLEN_QC` in the configuration file. Discordant-pair extraction and clustering remain part of the workflow.

## Depth baseline

`MEAN_DEPTH` is the shared fixed baseline for both window-level depth-ratio analysis and CUSUM analysis. Its default value is `30` (30X).

The window-level depth ratio is calculated as:

```text
Depth_Ratio = Window_Mean_Depth / MEAN_DEPTH
```

`Gene_Mean_Depth` is still reported in `gene_mean_depth.tsv` and `window_depth_ratio.tsv` as a descriptive QC metric, but it is not used as the normalization baseline or as a filter for evaluating windows. This avoids masking a broad deletion when the deletion itself lowers the mean depth across most of a gene.

The same `MEAN_DEPTH` value is passed to CUSUM, so the two depth-based analyses use a consistent baseline. Set `MEAN_DEPTH` in `conf/exondel.conf` to match the expected sequencing depth of the samples when it differs from the default. The former `MIN_GENE_MEAN_DEPTH` and `CUSUM_BASELINE=auto` settings are no longer used.

## Evidence integration

Only split-read clusters that pass the configured support and breakpoint filters are used to define candidate events. Depth-only or discordant-only signals are not independently reported as merged candidates.

Depth support is assigned when the union of overlapping CUSUM deletion intervals covers at least `EVIDENCE_OVERLAP_FRACTION` of the split-read candidate interval. Discordant support is assigned when at least one passing discordant cluster meets the same overlap requirement.

The candidate evidence levels are:

| Evidence level | Rule |
|---|---|
| **High** | Split + Depth + Discordant |
| **Moderate** | Split + Depth, without qualifying Discordant support |
| **Low** | Split without qualifying Depth support, regardless of Discordant support |

These evidence levels describe sequencing support for a candidate event. They do not indicate pathogenicity or clinical classification.

Candidate and annotation coordinates use **1-based, closed intervals**. Exon overlap is evaluated using `MIN_EXON_OVERLAP_FRACTION`.

## Requirements

- Linux
- Perl 5
- Python 3
- samtools
- Bash
- Python packages: `pandas`, `numpy`, and `matplotlib`

Install the Python packages if needed:

```bash
python3 -m pip install pandas numpy matplotlib
```

Input BAM files should be coordinate-sorted and indexed. The BAM and selected annotation files must use the same reference genome build.

## Quick start

### 1. Get the repository

```bash
git clone https://github.com/Xiaohuaniu0032/WGSExonDel.git
cd WGSExonDel
```

### 2. Configure the workflow

Copy the example configuration and edit the executable and gene-list paths:

```bash
cp conf/exondel.example.conf conf/exondel.conf
```

At minimum, set the following entries in `conf/exondel.conf` to valid absolute paths:

```text
PYTHON=/absolute/path/to/python3
SAMTOOLS=/absolute/path/to/samtools
HCM_CORE_GENE_LIST=/absolute/path/to/WGSExonDel/db/Genes/HCMClassic8Genes.tsv
MEAN_DEPTH=30
```

The gene list is a tab-delimited file with a `Gene` column. The first column contains gene symbols, an `Evidence` or `Classification` column can be used to provide gene-level classification information. See `db/Genes/HCMClassic8Genes.tsv` for an example.

Algorithm thresholds, the shared depth baseline (`MEAN_DEPTH`), thread settings, target-region flank size, and optional TLEN QC are also configured in this file.

### 3. Prepare the BAM list

Create a two-column, TAB-delimited file. Each row contains a sample ID and the absolute path to its coordinate-sorted BAM file. Do not add a header.

```text
Sample_01<TAB>/absolute/path/to/Sample_01.bam
Sample_02<TAB>/absolute/path/to/Sample_02.bam
```

Ensure that each BAM has an index, for example:

```bash
samtools index /absolute/path/to/Sample_01.bam
```

### 4. Generate sample run scripts

Select the reference genome build with `--GenomeBuild`. Supported values are `hg19` and `hg38`, the default is `hg19`.

```bash
perl WGSExonDel.pl \
  --Config conf/exondel.conf \
  --BamList bam.list \
  --OutDir results \
  --GenomeBuild hg38
```

The main script creates one shell script per sample:

```text
results/Sample_01/run_Sample_01.sh
results/Sample_02/run_Sample_02.sh
```

### 5. Run the analysis

Run each generated script directly or submit it to an HPC scheduler:

```bash
bash results/Sample_01/run_Sample_01.sh
```

The main script records run parameters and software versions in `run_info.tsv`. Stage-specific logs are written to the sample's `logs/` directory.

## Output structure

Each sample has the following output structure:

```text
results/
└── SAMPLE/
    ├── run_SAMPLE.sh
    ├── run_info.tsv
    ├── logs/
    ├── S1_TargetBam/
    │   ├── SAMPLE.target.bam
    │   ├── SAMPLE.target.bam.bai
    │   ├── SAMPLE.target_regions.bed
    │   ├── SAMPLE.target_regions.tsv
    │   └── SAMPLE.target_bam.summary.tsv
    ├── S2_Depth/
    │   ├── gene_mean_depth.tsv
    │   ├── window_depth_ratio.tsv
    │   ├── window_candidates.tsv
    │   ├── gene_depth/
    │   ├── cusum_events.tsv
    │   └── depth_ratio.pdf
    ├── S3_SplitReads/
    │   ├── split_reads.tsv
    │   └── split_clusters.tsv
    ├── S4_DiscordantReads/
    │   ├── discordant_pairs.tsv
    │   ├── discordant_clusters.tsv
    │   ├── tlen_summary.tsv
    │   └── tlen_distribution.pdf
    ├── S5_Candidates/
    │   ├── depth_candidates.tsv
    │   ├── split_candidates.tsv
    │   ├── discordant_candidates.tsv
    │   └── merged_candidates.tsv
    └── S6_Report/
        └── annotated_candidates.tsv
```

The TLEN files are generated only when `RUN_TLEN_QC=1`. Temporary TLEN data are removed after plotting.

### Key result files

| File | Description |
|---|---|
| `S2_Depth/cusum_events.tsv` | CUSUM deletion-supporting intervals used for depth evidence integration. |
| `S3_SplitReads/split_reads.tsv` | Extracted split-read records with inferred breakpoint and junction annotations. |
| `S3_SplitReads/split_clusters.tsv` | Split-read clusters and their support status. |
| `S4_DiscordantReads/discordant_pairs.tsv` | Filtered discordant read pairs. |
| `S4_DiscordantReads/discordant_clusters.tsv` | Discordant read-pair clusters and their support status. |
| `S5_Candidates/merged_candidates.tsv` | Split-centered candidates with integrated depth and discordant evidence. |
| `S6_Report/annotated_candidates.tsv` | Final candidate table annotated with MANE gene, transcript, region, and affected-exon information. |

## Repository structure

```text
WGSExonDel/
├── WGSExonDel.pl                  # Main workflow generator
├── bin/                           # Core pipeline modules
├── conf/                          # Example configuration
├── db/
│   ├── Annotation/                # hg19/hg38 MANE gene and exon coordinates
│   ├── Genes/                     # Default and phenotype-associated gene lists
│   └── MANE/                      # MANE source and RefSeq transcript table
├── example/                       # Example BAM-list template
├── scripts/
│   ├── Benchmark/SVCaller/        # DELLY, LUMPY, and Manta comparison utilities
│   ├── BuildReference/            # MANE coordinate-table preparation
│   ├── DepthQC/                   # Optional depth-QC utilities
│   ├── HPO/                       # HPO-associated gene-list extraction
│   ├── Plotting/                  # Gene-structure plotting
│   ├── Simulation/                # Simulated deletion data utilities
│   └── Utilities/                 # Supporting scripts
└── test/                          # Test configuration, input list, and example outputs
```

Database sources and preparation instructions are described in the relevant subdirectory README files:

- [Database resources](db/README.md)
- [MANE annotation tables](db/Annotation/README.md)
- [MANE transcript table](db/MANE/README.md)
- [HPO-associated cardiomyopathy gene lists](db/Genes/CardiomyopathyRelatedHPO/README.md)

## Limitations

- The workflow analyzes only the genes supplied in the configured gene list, it is not a genome-wide SV caller.
- Genes absent from the selected MANE gene annotation cannot be processed by the standard annotation workflow.
- The final candidate set is split-read-centered. Deletions without qualifying split-read support may not be reported, even if depth or discordant signals are present.
- Breakpoints in repetitive, low-complexity, or poorly mappable regions may not be reliably detected.
- Performance can be affected by sequencing depth, mapping quality, GC bias, local mappability, and library insert-size distribution.
- The included test outputs demonstrate workflow execution and file formats, they do not establish analytical sensitivity, specificity, precision, or clinical validity.
- The checked-in `test/results` are historical snapshots from the previous depth-baseline implementation. Regenerate them with the current configuration before using them as expected outputs for the shared `MEAN_DEPTH` workflow.
- Evidence level is not equivalent to pathogenicity. Candidates must be reviewed in the context of the phenotype, inheritance, family segregation, and orthogonal validation results.

## Citation and license

A formal publication citation is not yet available. When using WGSExonDel, cite the repository and report the repository commit or release, reference genome build, MANE annotation version, gene-list version, and relevant configuration parameters.

No license file is currently included in the repository. Reuse and redistribution terms have therefore not yet been specified.

## Contact

Maintainer: [Xiaohuaniu0032](https://github.com/Xiaohuaniu0032)

Repository: https://github.com/Xiaohuaniu0032/WGSExonDel
