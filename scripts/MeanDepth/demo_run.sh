#!/bin/bash

# FqList.tsv           Required, sample name and absolute FASTQ path
# -j, --threads        Number of SeqKit threads (default: 4)
# -g, --genomeSize     Genome size in bp (default: 3100000000)
# --stats              Existing SeqKit statistics file (optional)
#                      Default: FqList.tsv.stats.tsv if available
# --fresh              Recalculate statistics (default: disabled)
# -h, --help           Show help message
# --stats and --fresh are mutually exclusive

perl FqDepth.pl FqList.tsv \
    --threads 4 \
    --genomeSize 3100000000 \
    > FqDepth.tsv



#!/bin/bash

# BamList.tsv          Required, sample name and absolute BAM path
# -r, --readLength     Read length in bp (default: 100)
# -g, --genomeSize     Genome size in bp (default: 3100000000)
# -h, --help           Show help message

perl BamDepth.pl BamList.tsv \
    --readLength 100 \
    --genomeSize 3100000000 \
    > BamDepth.tsv
