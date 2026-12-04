# Simulation Data

This directory contains the simulated sequencing data information, ground-truth deletion coordinates, and WGSExonDel analysis configuration used to evaluate the performance of WGSExonDel.

The simulation dataset consists of paired-end short reads generated from wild-type (WT) and heterozygous deletion (DEL) haplotypes. Nine hypertrophic cardiomyopathy (HCM)-associated genes and seven deletion-size groups were included, resulting in 189 simulated samples.

## Directory Structure

```text
Simulation/
├── README.md
├── Simulate.sh
├── exondel.example.conf
└── random_gene_del.all.truth.tsv
```

| File | Description |
|---|---|
| `README.md` | Simulation protocol and reproducibility documentation |
| `Simulate.sh` | FASTQ simulation command wrapper |
| `exondel.example.conf` | WGSExonDel configuration used for simulation analysis |
| `random_gene_del.all.truth.tsv` | Ground-truth information for all simulated deletion events |

Raw FASTQ files are hosted on Zenodo and are not stored directly in this GitHub directory.

## 1. Data Availability

The simulated paired-end FASTQ dataset is publicly available through Zenodo.

- **Dataset:** [Simulated sequencing data for WGSExonDel](https://zenodo.org/records/24808882)
- **DOI:** [10.5281/zenodo.24808882](https://doi.org/10.5281/zenodo.24808882)

The ground-truth deletion coordinates and simulation parameters for all 189 samples are provided in `random_gene_del.all.truth.tsv`.

The analysis configuration used for WGSExonDel is provided in `exondel.example.conf`.

## 2. Simulation Design

### 2.1 Target Genes

Nine HCM-associated genes were selected using:

`db/Genes/HCMClassic8Genes.tsv`

The selected genes are:

| Gene |
|---|
| MYBPC3 |
| MYH7 |
| TNNT2 |
| TNNI3 |
| TPM1 |
| ACTC1 |
| MYL2 |
| MYL3 |
| FHOD3 |

Gene coordinates and transcript information were obtained from the hg19 MANE RefSeq annotation:

`db/Annotation/hg19/MANERefSeqGenes.tsv`

### 2.2 Deletion Size Groups

Seven deletion-size groups were designed. Three independent replicates were generated for each gene in each group.

| Deletion size (bp) | Number of samples |
|---|---:|
| 50–100 | 27 |
| 100–200 | 27 |
| 200–500 | 27 |
| 500–1,000 | 27 |
| 1,000–2,000 | 27 |
| 2,000–5,000 | 27 |
| 5,000–10,000 | 27 |
| **Total** | **189** |

Each group contains nine genes × three replicates.

The actual deletion sizes are recorded in the `Del_Size_bp` column of `random_gene_del.all.truth.tsv`.

### 2.3 Sequencing Parameters

| Parameter | Value |
|---|---:|
| Reference genome | hg19 |
| Sequencing mode | Paired-end |
| Read length | 150 bp |
| Total simulated depth | 30X |
| WT haplotype depth | 15X |
| DEL haplotype depth | 15X |
| Insert size mean | 350 bp |
| Insert size standard deviation | 50 bp |
| Sequencing error rate | 0.001 |
| Flanking region | 50,000 bp per side |
| Replicates per gene per size group | 3 |
| Base random seed | 20260527 |

### 2.4 Simulation Strategy

FASTQ files were generated using the custom Perl script:

[`SimulateRandomGeneWGSDeletionWithFlank.pl`](../scripts/Simulation/SimulateRandomGeneWGSDeletionWithFlank.pl)

The simulation procedure is as follows:

1. Extract the reference sequence covering each target gene and its flanking regions.
2. Generate a WT haplotype using the original reference sequence.
3. Generate a DEL haplotype by removing a randomly selected genomic interval within the original gene boundaries.
4. Simulate paired-end reads independently from the WT and DEL haplotypes.
5. Combine reads from both haplotypes to generate a heterozygous deletion sample.
6. Record the true deletion coordinates, sequencing parameters, fragment counts, and random seed.

The FASTQ simulation region is defined as:

```text
Simulation_Start = max(1, Gene_Start - Flank)
Simulation_End   = min(Chromosome_Length, Gene_End + Flank)
```

Deletion events are restricted to the original gene coordinates:

```text
Gene_Start <= Del_Start <= Del_End <= Gene_End
```

Deletion coordinates use 1-based, closed intervals.

**Note:** The simulated reads are generated from gene-centered regions with flanking sequences, rather than from the entire human genome. Deletion breakpoints are randomly generated within gene boundaries and are not restricted to exon boundaries.

### 2.5 Random Seed

The base random seed is 20260527.

Each deletion event uses an event-specific random seed derived from the base seed and event index.

The actual seed for each sample is recorded in the `Seed` column of `random_gene_del.all.truth.tsv`.

For the current dataset, the event-specific seeds range from 20260528 to 20260716.

## 3. FASTQ Generation

### 3.1 Requirements

- Perl 5
- samtools
- hg19 reference genome FASTA
- hg19 MANE gene coordinate annotation
- HCM target gene list

The reference FASTA must have a corresponding `.fai` index.

### 3.2 Prepare Reference Genome

Generate the FASTA index:

```bash
samtools faidx /path/to/hg19.fa
```

### 3.3 Generate Simulated FASTQ Files

Run the following command from the repository root directory:

```bash
perl scripts/Simulation/SimulateRandomGeneWGSDeletionWithFlank.pl \
    --ref /path/to/hg19.fa \
    --gene-txt db/Annotation/hg19/MANERefSeqGenes.tsv \
    --gene-list db/Genes/HCMClassic8Genes.tsv \
    --outdir random_gene_del_sim \
    --samtools /path/to/samtools \
    --replicates 3 \
    --seed 20260527 \
    --sample-prefix HCM \
    --read-len 150 \
    --depth 30 \
    --insert-mean 350 \
    --insert-sd 50 \
    --error-rate 0.001 \
    --flank 50000
```

### 3.4 Output Files

The generated FASTQ directory has the following structure:

```text
random_gene_del_sim/
├── HCM_ACTC1_DEL_50_100_rep1/
│   ├── HCM_ACTC1_DEL_50_100_rep1.R1.fastq
│   ├── HCM_ACTC1_DEL_50_100_rep1.R2.fastq
│   └── HCM_ACTC1_DEL_50_100_rep1.truth.txt
├── HCM_ACTC1_DEL_50_100_rep2/
│   └── ...
└── random_gene_del.all.truth.tsv
```

The main output files are:

- `*.R1.fastq`: Forward reads.
- `*.R2.fastq`: Reverse reads.
- `*.truth.txt`: Individual sample ground-truth information.
- `random_gene_del.all.truth.tsv`: Aggregated ground-truth information for all simulated samples.

The aggregated truth file is maintained in:

`Simulation/random_gene_del.all.truth.tsv`

## 4. FASTQ Alignment

### 4.1 Alignment Software

- BWA-MEM
- samtools

The same hg19 reference genome must be used for FASTQ alignment and subsequent WGSExonDel analysis.

Prepare the BWA index:

```bash
bwa index /path/to/hg19.fa
```

### 4.2 Generate Alignment Scripts

Use the existing utility:

[`MakeBatchBWAMarkdupShell.pl`](../scripts/Utilities/MakeBatchBWAMarkdupShell.pl)

```bash
perl scripts/Utilities/MakeBatchBWAMarkdupShell.pl \
    --indir /path/to/random_gene_del_sim \
    --ref /path/to/hg19.fa \
    --outdir /path/to/simulated_bam \
    --threads 8 \
    --bwa /path/to/bwa \
    --samtools /path/to/samtools
```

The utility generates individual alignment scripts for each sample and a batch execution script:

```text
simulated_bam/
├── run_all_bwa_markdup.sh
├── HCM_ACTC1_DEL_50_100_rep1/
│   └── HCM_ACTC1_DEL_50_100_rep1.bwa_markdup.sh
└── ...
```

Execute the batch script:

```bash
bash /path/to/simulated_bam/run_all_bwa_markdup.sh
```

### 4.3 Alignment Workflow

The alignment and BAM processing workflow includes:

| Step | Operation |
|---|---|
| 1 | BWA-MEM paired-end alignment |
| 2 | samtools name sorting |
| 3 | samtools fixmate (`-m`) |
| 4 | Coordinate sorting |
| 5 | Duplicate marking using samtools markdup (`-s`) |
| 6 | BAM indexing |

The final BAM files are named:

```text
SAMPLE.sorted.markdup.bam
SAMPLE.sorted.markdup.bam.bai
```

Temporary BAM files are removed after successful processing.

## 5. WGSExonDel Analysis

### 5.1 Prepare BAM List

Use `PrepareInputBamList.pl` to generate the BAM input list.

First, collect all BAM file paths:

```bash
find /path/to/simulated_bam \
    -type f -name '*.sorted.markdup.bam' | sort \
    > bam_paths.txt
```

Generate the BAM list:

```bash
perl scripts/Utilities/PrepareInputBamList.pl \
    bam_paths.txt \
    bam.list
```

The output contains two tab-delimited columns without a header:

```text
HCM_ACTC1_DEL_50_100_rep1    /path/to/HCM_ACTC1_DEL_50_100_rep1.sorted.markdup.bam
HCM_ACTC1_DEL_50_100_rep2    /path/to/HCM_ACTC1_DEL_50_100_rep2.sorted.markdup.bam
```

### 5.2 Configuration

The simulation-specific WGSExonDel configuration is:

`Simulation/exondel.example.conf`

Before running the analysis, update the following environment-dependent paths:

| Parameter | Description |
|---|---|
| `PYTHON` | Absolute path to the Python executable |
| `SAMTOOLS` | Absolute path to samtools |
| `HCM_CORE_GENE_LIST` | Absolute path to `db/Genes/HCMClassic8Genes.tsv` |
| `REFERENCE_FASTA` | Absolute path to the hg19 reference FASTA |

The reference genome used for alignment and analysis must be consistent.

### 5.3 Run WGSExonDel

Run the main workflow from the repository root:

```bash
perl WGSExonDel.pl \
    --Config Simulation/exondel.example.conf \
    --BamList /path/to/bam.list \
    --OutDir /path/to/WGSExonDel_results \
    --GenomeBuild hg19
```

WGSExonDel generates an individual execution script for each sample:

```text
WGSExonDel_results/
├── HCM_ACTC1_DEL_50_100_rep1/
│   └── run_HCM_ACTC1_DEL_50_100_rep1.sh
└── ...
```

Execute the generated scripts:

```bash
for script in /path/to/WGSExonDel_results/*/run_*.sh; do
    [ -f "$script" ] && bash "$script"
done
```

## 6. WGSExonDel Analysis Parameters

The following parameters are defined in `exondel.example.conf` and represent the configuration used for the simulation analysis.

### 6.1 Target BAM and Read Filtering

| Parameter | Value |
|---|---:|
| TARGET_REGION_FLANK | 5,000 |
| TARGET_BAM_THREADS | 4 |
| MIN_MAPQ | 20 |
| EXCLUDE_DUPLICATES | 1 |

### 6.2 Read-depth Analysis

| Parameter | Value |
|---|---:|
| WINDOW_SIZE | 500 |
| WINDOW_STEP | 200 |
| MIN_WINDOW_SIZE | 200 |
| MEAN_DEPTH | 30 |
| DEL_DEPTH_RATIO_CUTOFF | 0.65 |
| MIN_CONSECUTIVE_DEL_WINDOWS | 3 |

The window-level depth ratio is calculated as:

```text
Depth_Ratio = Window_Mean_Depth / MEAN_DEPTH
```

### 6.3 CUSUM Analysis

| Parameter | Value |
|---|---:|
| CUSUM_BIN_SIZE | 1 |
| CUSUM_K | 0.1 |
| CUSUM_H | 5 |
| CUSUM_DEL_RATIO | 0.65 |
| CUSUM_MIN_BINS | 3 |
| CUSUM_MIN_LEN | 1 |
| CUSUM_EDGE_RATIO | 0.80 |
| CUSUM_RECOVER_RATIO | 0.80 |
| CUSUM_RECOVER_BINS | 3 |

### 6.4 Split-read Analysis

| Parameter | Value |
|---|---:|
| SPLIT_READ_THREADS | 4 |
| SA_SPLIT_CLUSTER_WINDOW | 20 |
| SA_SPLIT_MIN_SUPPORT_READS | 3 |

### 6.5 TLEN Quality Control

| Parameter | Value |
|---|---:|
| RUN_TLEN_QC | 1 |
| TLEN_MAX_PAIRS | 1,000,000 |
| TLEN_THREADS | 4 |
| TLEN_RANDOM_SEED | 20260701 |

### 6.6 Discordant Read-pair Analysis

| Parameter | Value |
|---|---:|
| MIN_DISCORDANT_INSERT_SIZE | 500 |
| MIN_DISCORDANT_PAIRS | 3 |
| DISCORDANT_CLUSTER_DISTANCE | 500 |
| FILTER_DELETION_ORIENTATION | 1 |
| DISCORDANT_READ_THREADS | 4 |

### 6.7 SoftClip Rescue

| Parameter | Value |
|---|---:|
| MIN_SOFTCLIP_LENGTH | 20 |
| MIN_PRIMARY_ALIGNMENT_LENGTH | 20 |
| MAX_SOFTCLIP_MISMATCHES | 1 |
| ALLOW_SOFTCLIP_INSERTION | 0 |
| ALLOW_SOFTCLIP_DELETION | 0 |
| SOFTCLIP_SEARCH_FLANK | 10,000 |
| MIN_DEL_SIZE | 1 |

### 6.8 Evidence Integration and Annotation

| Parameter | Value |
|---|---:|
| EVIDENCE_OVERLAP_FRACTION | 0.70 |
| MIN_EXON_OVERLAP_FRACTION | 0.20 |

**Note:** Three parameters control different genomic regions and should not be confused:

- `Flank_bp=50000`: Flanking sequence included during FASTQ simulation.
- `TARGET_REGION_FLANK=5000`: Flanking sequence used during target BAM extraction.
- `SOFTCLIP_SEARCH_FLANK=10000`: Search region used during SoftClip rescue.

The complete parameter definitions and descriptions are available in `exondel.example.conf`.

## 7. Ground-truth Data

The ground-truth information for all simulated deletion events is provided in:

`random_gene_del.all.truth.tsv`

Each row represents one simulated deletion event.

Important columns include:

| Column | Description |
|---|---|
| Sample | Simulated sample identifier |
| Gene | Target gene |
| Transcript | MANE RefSeq transcript |
| Chrom | Chromosome |
| Strand | Gene strand |
| Gene_Start / Gene_End | Original gene coordinates |
| Gene_Length | Original gene length |
| Flank_bp | Simulated flanking region |
| Sim_Start / Sim_End | FASTQ simulation region |
| Length_Bin | Deletion-size group |
| Replicate | Replicate number |
| Del_Start / Del_End | True deletion breakpoints |
| Del_Size_bp | Actual deletion size |
| WT_Haplotype_Length | WT haplotype length |
| DEL_Haplotype_Length | DEL haplotype length |
| Depth | Total simulated sequencing depth |
| WT_Depth / DEL_Depth | Haplotype-specific sequencing depth |
| Read_Length | Read length |
| Insert_Mean / Insert_SD | Insert-size parameters |
| Error_Rate | Sequencing error rate |
| WT_Fragment_Number / DEL_Fragment_Number | Simulated fragment counts |
| Seed | Event-specific random seed |
| R1_FASTQ / R2_FASTQ | Relative FASTQ file paths |

This file serves as the ground truth for evaluating WGSExonDel candidate detection.

The deletion coordinates are represented using 1-based, closed intervals, with:

```text
Del_Size_bp = Del_End - Del_Start + 1
```

The FASTQ paths recorded in this table are paths generated during simulation, not download URLs.

## 8. Analysis Results and Performance Evaluation

WGSExonDel processes each simulated sample through six analysis stages:

| Stage | Description |
|---|---|
| S1_TargetBam | Target BAM extraction |
| S2_Depth | Read-depth and CUSUM analysis |
| S3_SplitReads | SA and SoftClip evidence extraction and clustering |
| S4_DiscordantReads | Discordant read-pair extraction and clustering |
| S5_Candidates | Evidence integration and candidate identification |
| S6_Report | Candidate gene and exon annotation |

The principal output files include:

- `S3_SplitReads/split_clusters.tsv`
- `S4_DiscordantReads/discordant_clusters.tsv`
- `S5_Candidates/merged_candidates.tsv`
- `S6_Report/annotated_candidates.tsv`

The final annotated candidates should be compared with the corresponding ground-truth deletion coordinates.

Performance evaluation should include:

1. Detection sensitivity across all simulated deletion events.
2. Detection sensitivity stratified by deletion-size group.
3. Detection performance across different target genes.
4. Comparison between detected and true deletion breakpoints.

The event-matching criteria, including breakpoint tolerance and interval-overlap requirements, should be defined and documented before calculating detection performance.

The analysis output files are generated during execution and are not maintained as part of this simulation data directory.

## 9. Reproducibility

The following information should be retained when reproducing the simulation and analysis:

- Reference genome assembly and FASTA file.
- MANE RefSeq gene annotation.
- Target gene list.
- FASTQ simulation script and parameters.
- Ground-truth deletion coordinates and random seeds.
- BWA and samtools versions.
- WGSExonDel configuration file.
- WGSExonDel Git commit or release version.
- Final candidate results and performance evaluation criteria.

Software versions can be recorded using:

```bash
bwa 2>&1 | head -n 3
samtools --version | head -n 1
perl -v
python --version
```

All environment-specific absolute paths should be updated to match the local computing environment.

## 10. Limitations

The current simulation design has several limitations:

- Reads are generated from gene-centered regions with 50 kb flanking sequences rather than complete genome-wide background sequencing.
- Deletions are randomly generated within gene boundaries and are not restricted to exon regions.
- All simulated samples contain heterozygous deletion events.
- WT-only negative control samples are not included.
- The simulation does not fully reproduce all technical biases and mapping complexities encountered in real WGS data.

Therefore, this simulation primarily evaluates the ability of WGSExonDel to detect heterozygous intragenic deletions across different deletion sizes. It does not independently establish specificity or clinical diagnostic performance.

## References

- [WGSExonDel GitHub Repository](https://github.com/Xiaohuaniu0032/WGSExonDel)
- [Simulation Dataset – Zenodo](https://doi.org/10.5281/zenodo.24808882)
- [FASTQ Simulation Script](../scripts/Simulation/SimulateRandomGeneWGSDeletionWithFlank.pl)
- [BWA Alignment Utility](../scripts/Utilities/MakeBatchBWAMarkdupShell.pl)
- [BAM List Preparation Utility](../scripts/Utilities/PrepareInputBamList.pl)
- [MANE RefSeq Annotation](../db/Annotation/README.md)
