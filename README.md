# WGSExonDel

WGSExonDel is a configurable bioinformatics workflow for detecting and prioritizing candidate exon-level deletions from short-read whole-genome sequencing (WGS) BAM files. It analyzes a user-defined disease-associated gene list and integrates read-depth, split-read, and discordant read-pair evidence.

The workflow is designed for targeted reanalysis of WGS data. It is not a genome-wide structural-variant caller.

> **Research use only.** WGSExonDel is not a clinical diagnostic tool. Candidate events require manual review and independent experimental validation.

## Overview

WGSExonDel combines three complementary evidence types:

- **Read depth:** gene-level and window-level depth analysis, followed by CUSUM detection of deletion-supporting intervals.
- **Split reads:** SA-tag records are used to infer deletion breakpoints. Soft-clipped sequences are also rescued against the configured reference FASTA. Both evidence sources are merged and clustered.
- **Discordant read pairs:** deletion-like read pairs are extracted directly from the target BAM and clustered by genomic interval.

Passing split-read clusters define candidate events. Read-depth and discordant evidence are then used to support and prioritize these candidates. Depth-only or discordant-only signals are not independently promoted to merged candidates.

The default gene list is `db/Genes/HCMClassic8Genes.tsv`. The gene list can be replaced to analyze other disease-associated genes. The configuration key `HCM_CORE_GENE_LIST` retains its legacy name and is not restricted to hypertrophic cardiomyopathy.

## Workflow

The original WGS BAM is first reduced to a target BAM containing the selected genes and their configured flanking regions. All downstream analyses use this target BAM.

```text
Original WGS BAM
       |
       v
  S1_TargetBam
       |
       v
  SAMPLE.target.bam
       |
       +--------------------+---------------------+
       |                    |                     |
       v                    v                     v
   S2_Depth            S3_SplitReads       S4_DiscordantReads
   Depth and           SA and SoftClip     Discordant-pair
   CUSUM evidence      evidence            evidence
       |                    |                     |
       +--------------------+---------------------+
                            |
                            v
                      S5_Candidates
                    Evidence integration
                            |
                            v
                        S6_Report
                    MANE gene and exon annotation
```

The generated sample shell script runs the following numbered steps in order. Optional TLEN quality control retains its assigned step numbers when skipped.

| Step | Stage | Operation |
|---|---|---|
| 00 | S1_TargetBam | Extract the target BAM |
| 01 | S2_Depth | Calculate gene and window depth |
| 02 | S2_Depth | Detect CUSUM depth evidence |
| 03 | S2_Depth | Generate the depth-ratio plot |
| 04 | S3_SplitReads | Extract SA split reads |
| 05 | S3_SplitReads | Infer and annotate SA breakpoints |
| 06 | S3_SplitReads | Rescue soft-clipped sequences |
| 07 | S3_SplitReads | Merge SA and SoftClip read-level evidence |
| 08 | S3_SplitReads | Cluster combined split-read evidence |
| 09 | S4_DiscordantReads | Extract TLEN values for optional QC |
| 10 | S4_DiscordantReads | Plot the TLEN distribution for optional QC |
| 11 | S4_DiscordantReads | Extract discordant read pairs |
| 12 | S4_DiscordantReads | Cluster discordant read pairs |
| 13 | S5_Candidates | Integrate split-read, depth, and discordant evidence |
| 14 | S6_Report | Annotate candidate genes and exons |

| Stage | Main scripts | Purpose |
|---|---|---|
| **S1_TargetBam** | `ExtractTargetBAM.pl` | Extract selected gene regions and flanking sequences from the original WGS BAM. |
| **S2_Depth** | `RunGeneMeanDepth.pl`, `RunSampleCUSUMDepth.pl`, `CUSUMDepthDel.pl`, `PlotDepthRatio.py` | Calculate gene and window depth, identify low-depth intervals, detect CUSUM deletion-supporting regions, and generate a depth-ratio plot. |
| **S3_SplitReads** | `ExtractSASplitReads.pl`, `IdentifyIntragenicDeletions.pl`, `RescueSoftClippedReads.pl`, `RescueSoftClippedReads.py`, `MergeSplitReadEvidence.pl`, `ClusterSplitReadEvidence.pl` | Extract and annotate SA split reads, rescue SoftClip evidence, merge read-level evidence, and cluster the combined records. |
| **S4_DiscordantReads** | `ExtractValidTLEN.pl`, `PlotTLENDistribution.py`, `ExtractDiscordantPairs.pl`, `ClusterDiscordantReads.pl` | Optionally summarize insert-size distribution, then extract and cluster discordant read pairs. |
| **S5_Candidates** | `MergeEvidence.pl` | Generate evidence-specific candidate tables and integrate evidence using passing split-read clusters as candidate backbones. |
| **S6_Report** | `AnnotateCandidates.pl` | Annotate candidate intervals with MANE gene, transcript, region, and exon information. |

For reads with both SA and nearby SoftClip evidence, SA evidence has priority during clustering to avoid counting the same read twice. TLEN QC is optional and controlled by `RUN_TLEN_QC`. Discordant-pair extraction and clustering remain part of the workflow regardless of this setting.

## Depth baseline

`MEAN_DEPTH` is the shared fixed baseline for window-level depth-ratio analysis and CUSUM analysis. Its default value is `30` (30X).

```text
Depth_Ratio = Window_Mean_Depth / MEAN_DEPTH
```

`Gene_Mean_Depth` is reported in `gene_mean_depth.tsv` and `window_depth_ratio.tsv` as a descriptive QC metric. It is not used as the normalization baseline or as a filter for evaluating windows. This avoids masking a broad deletion when the deletion itself lowers the mean depth across much of a gene.

Set `MEAN_DEPTH` in the configuration file to match the expected sequencing depth of the samples. The same value is used by both depth-based analyses.

## Evidence integration

Only split-read clusters with `Cluster_Status=Pass` are used to define merged candidate events. `LowSupport` clusters remain in `split_clusters.tsv` for review but are not promoted to candidates.

- **Depth support:** the union of overlapping CUSUM deletion intervals must cover at least `EVIDENCE_OVERLAP_FRACTION` of the split-read candidate interval.
- **Discordant support:** at least one discordant cluster must individually overlap the candidate interval by the configured fraction.

The evidence levels retain the established rules:

| Evidence level | Rule |
|---|---|
| **High** | Split + Depth + Discordant |
| **Moderate** | Split + Depth, without qualifying Discordant support |
| **Low** | Split without qualifying Depth support, regardless of Discordant support |

Evidence levels describe sequencing support only. They do not indicate pathogenicity or clinical classification.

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

Input BAM files must be coordinate-sorted and indexed. The BAM, reference FASTA, and selected MANE annotation files must use the same genome build. The configured reference FASTA must be uncompressed. If its `.fai` index is absent, the main script creates it with samtools.

## Quick start

### 1. Get the repository

```bash
git clone https://github.com/Xiaohuaniu0032/WGSExonDel.git
cd WGSExonDel
```

### 2. Configure the workflow

Copy the example configuration:

```bash
cp conf/exondel.example.conf conf/exondel.conf
```

Set the executable, gene-list, and reference paths in `conf/exondel.conf`:

```text
PYTHON=/absolute/path/to/python3
SAMTOOLS=/absolute/path/to/samtools
HCM_CORE_GENE_LIST=/absolute/path/to/WGSExonDel/db/Genes/HCMClassic8Genes.tsv
REFERENCE_FASTA=/absolute/path/to/hg19.fa
MEAN_DEPTH=30
```

The current workflow also requires the following SoftClip rescue parameters. Add any missing entries to the configuration file and do not duplicate keys that are already present:

```text
MIN_SOFTCLIP_LENGTH=20
MIN_PRIMARY_ALIGNMENT_LENGTH=20
MAX_SOFTCLIP_MISMATCHES=1
ALLOW_SOFTCLIP_INSERTION=0
ALLOW_SOFTCLIP_DELETION=0
SOFTCLIP_SEARCH_FLANK=10000
MIN_DEL_SIZE=1
```

The reference FASTA must match the selected genome build and must be uncompressed. Supported genome builds are `hg19` and `hg38`.

The gene list is a tab-delimited file with a `Gene` column. See `db/Genes/HCMClassic8Genes.tsv` for an example. Algorithm thresholds, thread settings, target-region flank size, and optional TLEN QC are also configured in this file.

### 3. Prepare the BAM list

Create a two-column, tab-delimited file with no header. Each row contains a sample ID and the absolute path to its coordinate-sorted BAM file:

```text
Sample_01<TAB>/absolute/path/to/Sample_01.bam
Sample_02<TAB>/absolute/path/to/Sample_02.bam
```

Ensure that each BAM has an index. For example:

```bash
samtools index /absolute/path/to/Sample_01.bam
```

### 4. Generate sample run scripts

Select the reference genome build with `--GenomeBuild`. The default is `hg19`.

```bash
perl WGSExonDel.pl --Config conf/exondel.conf --BamList bam.list --OutDir results --GenomeBuild hg38
```

The main script validates the configuration and generates one executable shell script per sample. It does not run the complete analysis itself:

```text
results/Sample_01/run_Sample_01.sh
results/Sample_02/run_Sample_02.sh
```

### 5. Run the analysis

Run a generated script directly or submit it to an HPC scheduler:

```bash
bash results/Sample_01/run_Sample_01.sh
```

The workflow records parameters and software versions in `run_info.tsv`. Step-specific logs are written to the sample's `logs/` directory.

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
    │   ├── softclip_alignments.tsv
    │   ├── softclip_deletion_candidates.tsv
    │   ├── split_evidence.tsv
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
| `S3_SplitReads/split_reads.tsv` | SA split-read records with inferred breakpoint annotations. |
| `S3_SplitReads/softclip_alignments.tsv` | Alignment results for rescued soft-clipped sequences. |
| `S3_SplitReads/softclip_deletion_candidates.tsv` | Deletion candidates inferred from SoftClip rescue. |
| `S3_SplitReads/split_evidence.tsv` | Combined read-level SA and SoftClip evidence. |
| `S3_SplitReads/split_clusters.tsv` | Combined split-read clusters, support counts, and cluster status. |
| `S4_DiscordantReads/discordant_pairs.tsv` | Filtered discordant read pairs. |
| `S4_DiscordantReads/discordant_clusters.tsv` | Clusters of discordant read pairs. |
| `S5_Candidates/split_candidates.tsv` | Candidate intervals derived from passing split-read clusters. |
| `S5_Candidates/merged_candidates.tsv` | Split-centered candidates with integrated depth and discordant evidence. |
| `S6_Report/annotated_candidates.tsv` | Final candidate table annotated with MANE gene, transcript, region, and affected-exon information. |

## Repository structure

```text
WGSExonDel/
├── WGSExonDel.pl              # Main workflow generator
├── bin/                       # Core analysis modules
├── conf/                      # Example configuration
├── db/
│   ├── Annotation/            # hg19 and hg38 MANE gene and exon coordinates
│   ├── Genes/                 # Default and phenotype-associated gene lists
│   └── MANE/                  # MANE source data and RefSeq transcript table
├── example/                   # BAM-list template
├── scripts/                   # Benchmarking and supporting utilities
└── test/                      # Test configuration, input list, and test runner
```

Database sources and preparation instructions are described in the relevant subdirectory README files:

- [Database resources](db/README.md)
- [MANE annotation tables](db/Annotation/README.md)
- [MANE transcript table](db/MANE/README.md)
- [HPO-associated cardiomyopathy gene lists](db/Genes/CardiomyopathyRelatedHPO/README.md)

## Limitations

- The workflow analyzes only genes supplied in the configured gene list. It is not a genome-wide SV caller.
- The merged candidate set requires passing split-read support. Deletions supported only by read depth or discordant read pairs may not be reported as merged candidates.
- Genes absent from the selected MANE annotation cannot be processed by the standard annotation workflow.
- Breakpoints in repetitive, low-complexity, or poorly mappable regions may not be reliably detected.
- Performance can be affected by sequencing depth, mapping quality, GC bias, local mappability, and library insert-size distribution.
- Evidence level is not equivalent to pathogenicity. Candidates should be reviewed with phenotype, inheritance, family segregation, and orthogonal validation results.

## Citation and license

A formal publication citation is not yet available. When using WGSExonDel, cite the repository and report the repository commit or release, reference genome build, MANE annotation version, gene-list version, and relevant configuration parameters.

No license file is currently included in the repository. Reuse and redistribution terms have therefore not yet been specified.

## Contact

Maintainer: [Xiaohuaniu0032](https://github.com/Xiaohuaniu0032)

Repository: https://github.com/Xiaohuaniu0032/WGSExonDel
