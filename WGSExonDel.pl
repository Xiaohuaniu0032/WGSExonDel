#!/usr/bin/env perl
# -*- coding: utf-8 -*-

use strict;
use warnings;
use Getopt::Long qw(GetOptions Configure);
use File::Path qw(make_path);
use File::Basename qw(dirname);
use File::Spec;
use Cwd qw(abs_path);
use FindBin qw($Bin);

Configure(qw(no_ignore_case no_auto_abbrev));

# ============================================================
# WGSExonDel.pl
#
# Main workflow generator for exon-level deletion detection.
# Generates one executable run shell per sample; it does not run
# the complete analysis itself.
#
# Evidence workflow:
#   Depth + CUSUM
#   SA split reads
#   SoftClip rescue
#   Merge SA and SoftClip read-level evidence
#   Cluster combined split-read evidence
#   Discordant read pairs
#
# Candidate integration:
#   PASS split-read evidence clusters define candidate events.
#   Depth and discordant evidence support/prioritize those events.
#   SA takes priority when the same read has nearby SA and SoftClip evidence
#   to avoid double-counting.
# ============================================================

my %OPT = (
    OutDir      => 'results',
    GenomeBuild => 'hg19',
);

GetOptions(
    'Config=s'      => \$OPT{Config},
    'BamList=s'     => \$OPT{BamList},
    'OutDir=s'      => \$OPT{OutDir},
    'GenomeBuild=s' => \$OPT{GenomeBuild},
    'Help|h'        => \$OPT{Help},
) or die usage();

if ($OPT{Help}) {
    print usage();
    exit 0;
}

die usage() unless defined $OPT{Config} && defined $OPT{BamList};

my $config = resolve_existing_file($OPT{Config}, 'Config file');
my $bam_list = resolve_existing_file($OPT{BamList}, 'BAM list');
my $project_root = abs_path($Bin);
die "[ERROR] Cannot resolve WGSExonDel project root: $Bin\n"
    unless defined $project_root && -d $project_root;

my $genome_build = lc($OPT{GenomeBuild} // '');
die "[ERROR] GenomeBuild must be hg19 or hg38: $genome_build\n"
    unless $genome_build eq 'hg19' || $genome_build eq 'hg38';

my %CONF = read_config($config);

# ------------------------------------------------------------
# Runtime executables
# ------------------------------------------------------------
my $perl = abs_path($^X) || $^X;
my $python = get_conf_required(\%CONF, 'PYTHON');
my $samtools = get_conf_required(\%CONF, 'SAMTOOLS');

for my $entry (
    [PERL     => $perl],
    [PYTHON   => $python],
    [SAMTOOLS => $samtools],
) {
    my ($name, $path) = @$entry;
    die "[ERROR] $name must be an absolute path: $path\n"
        unless defined $path && $path =~ m{^/};
    check_executable($path, $name);
}

# ------------------------------------------------------------
# Required configuration and workflow parameters
# ------------------------------------------------------------
my @required_config_keys = qw(
    PYTHON SAMTOOLS HCM_CORE_GENE_LIST REFERENCE_FASTA
    TARGET_REGION_FLANK TARGET_BAM_THREADS
    MIN_MAPQ EXCLUDE_DUPLICATES
    WINDOW_SIZE WINDOW_STEP MIN_WINDOW_SIZE
    DEL_DEPTH_RATIO_CUTOFF MIN_CONSECUTIVE_DEL_WINDOWS
    CUSUM_BIN_SIZE CUSUM_K CUSUM_H CUSUM_DEL_RATIO
    CUSUM_MIN_BINS CUSUM_MIN_LEN CUSUM_EDGE_RATIO
    CUSUM_RECOVER_RATIO CUSUM_RECOVER_BINS
    SPLIT_READ_THREADS
    MIN_SOFTCLIP_LENGTH MIN_PRIMARY_ALIGNMENT_LENGTH MAX_SOFTCLIP_MISMATCHES
    ALLOW_SOFTCLIP_INSERTION ALLOW_SOFTCLIP_DELETION
    SOFTCLIP_SEARCH_FLANK MIN_DEL_SIZE
    RUN_TLEN_QC MIN_DISCORDANT_INSERT_SIZE MIN_DISCORDANT_PAIRS
    DISCORDANT_CLUSTER_DISTANCE FILTER_DELETION_ORIENTATION DISCORDANT_READ_THREADS
    EVIDENCE_OVERLAP_FRACTION MIN_EXON_OVERLAP_FRACTION
);

my $run_tlen_qc = normalize_bool(
    get_conf_required(\%CONF, 'RUN_TLEN_QC'), 'RUN_TLEN_QC'
);
push @required_config_keys, qw(TLEN_MAX_PAIRS TLEN_THREADS TLEN_RANDOM_SEED)
    if $run_tlen_qc;

for my $key (@required_config_keys) {
    get_conf_required(\%CONF, $key);
}

# ------------------------------------------------------------
# Resolve annotation, gene list and reference FASTA
# ------------------------------------------------------------
my $annotation_dir = "$project_root/db/Annotation/$genome_build";
my $exon_txt = resolve_existing_file(
    "$annotation_dir/MANERefSeqExons.tsv", 'MANE exon annotation'
);
my $gene_txt = resolve_existing_file(
    "$annotation_dir/MANERefSeqGenes.tsv", 'MANE gene annotation'
);
my $core_gene_list = resolve_config_path(
    get_conf_required(\%CONF, 'HCM_CORE_GENE_LIST')
);
my $reference_fasta = resolve_config_path(
    get_conf_required(\%CONF, 'REFERENCE_FASTA')
);

# The first SoftClip-rescue implementation uses an uncompressed FASTA.
die "[ERROR] REFERENCE_FASTA must be an uncompressed FASTA file: $reference_fasta\n"
    if $reference_fasta =~ /\.(?:gz|bgz|bgzip)$/i;

check_exon_txt_format($exon_txt);
check_gene_txt_format($gene_txt);
check_core_gene_list_format($core_gene_list);

# Create the FASTA index once when it is absent. RescueSoftClippedReads.pl
# also checks the index before analysis, but doing this here makes setup fail
# early rather than halfway through a sample run.
my $reference_fai = "$reference_fasta.fai";
if (!-s $reference_fai) {
    print "[INFO] FASTA index not found; creating: $reference_fai\n";
    my $status = system { $samtools } $samtools, 'faidx', $reference_fasta;
    die "[ERROR] samtools faidx failed for REFERENCE_FASTA: $reference_fasta\n"
        if $status != 0;
}
die "[ERROR] FASTA index was not created: $reference_fai\n"
    unless -s $reference_fai;

# ------------------------------------------------------------
# Validate algorithm parameters
# ------------------------------------------------------------
validate_nonnegative_integer('TARGET_REGION_FLANK',
    get_conf_required(\%CONF, 'TARGET_REGION_FLANK'));
validate_positive_integer('TARGET_BAM_THREADS',
    get_conf_required(\%CONF, 'TARGET_BAM_THREADS'));
validate_nonnegative_integer('MIN_MAPQ',
    get_conf_required(\%CONF, 'MIN_MAPQ'));
normalize_bool(get_conf_required(\%CONF, 'EXCLUDE_DUPLICATES'), 'EXCLUDE_DUPLICATES');

for my $key (qw(WINDOW_SIZE WINDOW_STEP MIN_WINDOW_SIZE MIN_CONSECUTIVE_DEL_WINDOWS)) {
    validate_positive_integer($key, get_conf_required(\%CONF, $key));
}
die "[ERROR] MIN_WINDOW_SIZE cannot exceed WINDOW_SIZE\n"
    if $CONF{MIN_WINDOW_SIZE} > $CONF{WINDOW_SIZE};
my $mean_depth = exists $CONF{MEAN_DEPTH} ? $CONF{MEAN_DEPTH} : 30;
validate_positive_number('MEAN_DEPTH', $mean_depth);
$CONF{MEAN_DEPTH} = $mean_depth;
validate_fraction('DEL_DEPTH_RATIO_CUTOFF',
    get_conf_required(\%CONF, 'DEL_DEPTH_RATIO_CUTOFF'));

my %CUSUM = (
    bin_size      => get_conf_required(\%CONF, 'CUSUM_BIN_SIZE'),
    k             => get_conf_required(\%CONF, 'CUSUM_K'),
    h             => get_conf_required(\%CONF, 'CUSUM_H'),
    del_ratio     => get_conf_required(\%CONF, 'CUSUM_DEL_RATIO'),
    min_bins      => get_conf_required(\%CONF, 'CUSUM_MIN_BINS'),
    min_len       => get_conf_required(\%CONF, 'CUSUM_MIN_LEN'),
    edge_ratio    => get_conf_required(\%CONF, 'CUSUM_EDGE_RATIO'),
    recover_ratio => get_conf_required(\%CONF, 'CUSUM_RECOVER_RATIO'),
    recover_bins  => get_conf_required(\%CONF, 'CUSUM_RECOVER_BINS'),
);
validate_cusum_params(\%CUSUM);

validate_positive_integer('SPLIT_READ_THREADS',
    get_conf_required(\%CONF, 'SPLIT_READ_THREADS'));

# ClusterSplitReadEvidence.pl accepts the new generic parameter names and
# retains compatibility with the previous SA-specific names.
my $split_cluster_window_key = exists $CONF{SPLIT_EVIDENCE_CLUSTER_WINDOW}
    ? 'SPLIT_EVIDENCE_CLUSTER_WINDOW'
    : 'SA_SPLIT_CLUSTER_WINDOW';
my $split_min_support_key = exists $CONF{SPLIT_EVIDENCE_MIN_SUPPORT_READS}
    ? 'SPLIT_EVIDENCE_MIN_SUPPORT_READS'
    : 'SA_SPLIT_MIN_SUPPORT_READS';
validate_nonnegative_integer(
    $split_cluster_window_key,
    get_conf_required(\%CONF, $split_cluster_window_key)
);
validate_positive_integer(
    $split_min_support_key,
    get_conf_required(\%CONF, $split_min_support_key)
);

my %SOFTCLIP = (
    min_softclip_length => get_conf_required(\%CONF, 'MIN_SOFTCLIP_LENGTH'),
    min_primary_length  => get_conf_required(\%CONF, 'MIN_PRIMARY_ALIGNMENT_LENGTH'),
    max_mismatches      => get_conf_required(\%CONF, 'MAX_SOFTCLIP_MISMATCHES'),
    allow_insertion     => get_conf_required(\%CONF, 'ALLOW_SOFTCLIP_INSERTION'),
    allow_deletion      => get_conf_required(\%CONF, 'ALLOW_SOFTCLIP_DELETION'),
    search_flank        => get_conf_required(\%CONF, 'SOFTCLIP_SEARCH_FLANK'),
    min_del_size        => get_conf_required(\%CONF, 'MIN_DEL_SIZE'),
);
validate_positive_integer('MIN_SOFTCLIP_LENGTH', $SOFTCLIP{min_softclip_length});
validate_positive_integer('MIN_PRIMARY_ALIGNMENT_LENGTH', $SOFTCLIP{min_primary_length});
validate_nonnegative_integer('MAX_SOFTCLIP_MISMATCHES', $SOFTCLIP{max_mismatches});
normalize_bool($SOFTCLIP{allow_insertion}, 'ALLOW_SOFTCLIP_INSERTION');
normalize_bool($SOFTCLIP{allow_deletion}, 'ALLOW_SOFTCLIP_DELETION');
validate_positive_integer('SOFTCLIP_SEARCH_FLANK', $SOFTCLIP{search_flank});
validate_positive_integer('MIN_DEL_SIZE', $SOFTCLIP{min_del_size});

validate_positive_integer('MIN_DISCORDANT_INSERT_SIZE',
    get_conf_required(\%CONF, 'MIN_DISCORDANT_INSERT_SIZE'));
validate_positive_integer('MIN_DISCORDANT_PAIRS',
    get_conf_required(\%CONF, 'MIN_DISCORDANT_PAIRS'));
validate_nonnegative_integer('DISCORDANT_CLUSTER_DISTANCE',
    get_conf_required(\%CONF, 'DISCORDANT_CLUSTER_DISTANCE'));
normalize_bool(get_conf_required(\%CONF, 'FILTER_DELETION_ORIENTATION'),
    'FILTER_DELETION_ORIENTATION');
validate_positive_integer('DISCORDANT_READ_THREADS',
    get_conf_required(\%CONF, 'DISCORDANT_READ_THREADS'));

my $evidence_overlap_fraction = get_conf_required(\%CONF, 'EVIDENCE_OVERLAP_FRACTION');
validate_fraction('EVIDENCE_OVERLAP_FRACTION', $evidence_overlap_fraction);
validate_fraction('MIN_EXON_OVERLAP_FRACTION',
    get_conf_required(\%CONF, 'MIN_EXON_OVERLAP_FRACTION'));

my %TLEN;
if ($run_tlen_qc) {
    %TLEN = (
        max_pairs   => get_conf_required(\%CONF, 'TLEN_MAX_PAIRS'),
        threads     => get_conf_required(\%CONF, 'TLEN_THREADS'),
        random_seed => get_conf_required(\%CONF, 'TLEN_RANDOM_SEED'),
    );
    validate_positive_integer('TLEN_MAX_PAIRS', $TLEN{max_pairs});
    validate_positive_integer('TLEN_THREADS', $TLEN{threads});
    validate_integer('TLEN_RANDOM_SEED', $TLEN{random_seed});
}

# Store canonical paths in run metadata.
$CONF{REFERENCE_FASTA} = $reference_fasta;
$CONF{HCM_CORE_GENE_LIST} = $core_gene_list;

# ------------------------------------------------------------
# Output directory
# ------------------------------------------------------------
die "[ERROR] OutDir must not be empty\n" unless defined $OPT{OutDir} && $OPT{OutDir} ne '';
my $outdir = File::Spec->rel2abs($OPT{OutDir});
make_path($outdir) unless -d $outdir;
$outdir = abs_path($outdir);
die "[ERROR] Cannot create or resolve output directory: $OPT{OutDir}\n"
    unless defined $outdir && -d $outdir;

# ------------------------------------------------------------
# Pipeline scripts
# ------------------------------------------------------------
my %SCRIPT = (
    target_bam          => "$Bin/bin/ExtractTargetBAM.pl",
    depth               => "$Bin/bin/RunGeneMeanDepth.pl",
    sample_cusum        => "$Bin/bin/RunSampleCUSUMDepth.pl",
    cusum_depth         => "$Bin/bin/CUSUMDepthDel.pl",
    plot_depth          => "$Bin/bin/PlotDepthRatio.py",
    split_extract       => "$Bin/bin/ExtractSASplitReads.pl",
    split_identify      => "$Bin/bin/IdentifyIntragenicDeletions.pl",
    softclip_rescue     => "$Bin/bin/RescueSoftClippedReads.pl",
    softclip_rescue_py  => "$Bin/bin/RescueSoftClippedReads.py",
    split_merge         => "$Bin/bin/MergeSplitReadEvidence.pl",
    split_cluster       => "$Bin/bin/ClusterSplitReadEvidence.pl",
    tlen_extract        => "$Bin/bin/ExtractValidTLEN.pl",
    tlen_plot           => "$Bin/bin/PlotTLENDistribution.py",
    discordant_extract  => "$Bin/bin/ExtractDiscordantPairs.pl",
    discordant_cluster  => "$Bin/bin/ClusterDiscordantReads.pl",
    merge               => "$Bin/bin/MergeEvidence.pl",
    annotate            => "$Bin/bin/AnnotateCandidates.pl",
);

my @required_scripts = qw(
    target_bam depth sample_cusum cusum_depth plot_depth
    split_extract split_identify softclip_rescue softclip_rescue_py
    split_merge split_cluster discordant_extract discordant_cluster merge annotate
);
push @required_scripts, qw(tlen_extract tlen_plot) if $run_tlen_qc;
for my $key (@required_scripts) {
    check_script($SCRIPT{$key}, $key);
}

# ------------------------------------------------------------
# BAM list and sample shell generation
# ------------------------------------------------------------
my @samples = read_bam_list($bam_list);
die "[ERROR] No valid sample found in BAM list: $bam_list\n" unless @samples;

print_summary(
    config                    => $config,
    project_root              => $project_root,
    genome_build              => $genome_build,
    bam_list                  => $bam_list,
    exon_txt                  => $exon_txt,
    gene_txt                  => $gene_txt,
    core_gene_list            => $core_gene_list,
    reference_fasta           => $reference_fasta,
    outdir                    => $outdir,
    perl                      => $perl,
    python                    => $python,
    samtools                  => $samtools,
    run_tlen_qc               => $run_tlen_qc,
    mean_depth                => $mean_depth,
    target_region_flank       => $CONF{TARGET_REGION_FLANK},
    target_bam_threads        => $CONF{TARGET_BAM_THREADS},
    split_read_threads        => $CONF{SPLIT_READ_THREADS},
    discordant_read_threads   => $CONF{DISCORDANT_READ_THREADS},
    evidence_overlap_fraction => $evidence_overlap_fraction,
    cusum_ref                 => \%CUSUM,
    softclip_ref              => \%SOFTCLIP,
    tlen_ref                  => \%TLEN,
    sample_num                => scalar(@samples),
);

for my $item (@samples) {
    my $sample = $item->{sample};
    my $bam = $item->{bam};

    my %DIR = prepare_sample_dirs($outdir, $sample);
    my %OUT = build_sample_outputs($sample, \%DIR);
    my $sample_shell = "$DIR{sample}/run_${sample}.sh";

    write_sample_shell(
        shell                     => $sample_shell,
        sample                    => $sample,
        bam                       => $bam,
        config                    => $config,
        genome_build              => $genome_build,
        core_gene_list            => $core_gene_list,
        exon_txt                  => $exon_txt,
        gene_txt                  => $gene_txt,
        reference_fasta           => $reference_fasta,
        perl                      => $perl,
        python                    => $python,
        samtools                  => $samtools,
        conf_ref                  => \%CONF,
        run_info                  => "$DIR{sample}/run_info.tsv",
        run_tlen_qc               => $run_tlen_qc,
        mean_depth                => $mean_depth,
        depth_ratio_cutoff        => $CONF{DEL_DEPTH_RATIO_CUTOFF},
        evidence_overlap_fraction => $evidence_overlap_fraction,
        script_ref                => \%SCRIPT,
        dir_ref                   => \%DIR,
        out_ref                   => \%OUT,
    );

    chmod 0755, $sample_shell
        or die "[ERROR] Cannot chmod sample shell: $sample_shell: $!\n";
    print "[INFO] Sample shell generated: $sample_shell\n";
}

print "\n[INFO] All sample shells generated successfully\n\n";
print "Run example:\n";
print "  bash $outdir/SAMPLE/run_SAMPLE.sh\n\n";
exit 0;

# ============================================================
# Sample shell writer
# ============================================================

sub write_sample_shell {
    my %args = @_;
    my ($shell, $sample, $bam, $config) = @args{qw(shell sample bam config)};
    my ($genome_build, $core_gene_list, $exon_txt, $gene_txt, $reference_fasta) =
        @args{qw(genome_build core_gene_list exon_txt gene_txt reference_fasta)};
    my ($perl, $python, $samtools) = @args{qw(perl python samtools)};
    my ($conf_ref, $run_info, $run_tlen_qc) = @args{qw(conf_ref run_info run_tlen_qc)};
    my ($mean_depth, $depth_ratio_cutoff, $evidence_overlap_fraction) =
        @args{qw(mean_depth depth_ratio_cutoff evidence_overlap_fraction)};
    my ($script_ref, $dir_ref, $out_ref) = @args{qw(script_ref dir_ref out_ref)};

    open my $SH, '>', $shell
        or die "[ERROR] Cannot write sample shell: $shell: $!\n";

    write_header(
        fh             => $SH,
        sample         => $sample,
        config         => $config,
        original_bam   => $bam,
        target_bam     => $out_ref->{target_bam},
        genome_build   => $genome_build,
        exon_txt       => $exon_txt,
        gene_txt       => $gene_txt,
        core_gene_list => $core_gene_list,
        reference_fasta => $reference_fasta,
        outdir         => $dir_ref->{sample},
    );

    my @directories = @{$dir_ref}{qw(log target_bam depth split discordant candidate report)};
    print {$SH} 'mkdir -p ', join(' ', map { shell_quote($_) } @directories), "\n\n";

    write_run_info_shell(
        fh              => $SH,
        file            => $run_info,
        sample          => $sample,
        bam             => $bam,
        config          => $config,
        genome_build    => $genome_build,
        gene_annotation => $gene_txt,
        exon_annotation => $exon_txt,
        core_gene_list  => $core_gene_list,
        reference_fasta => $reference_fasta,
        perl            => $perl,
        python          => $python,
        samtools        => $samtools,
        mean_depth      => $mean_depth,
        conf_ref        => $conf_ref,
    );

    my $cmd;
    $cmd = command_line(
        $perl, $script_ref->{target_bam},
        '--Config', $config,
        '--GeneAnnotation', $gene_txt,
        '--Sample', $sample,
        '--Bam', $bam,
        '--OutDir', $dir_ref->{target_bam},
    );
    write_cmd($SH, 'Step 00: extract_target_bam', $cmd,
        "$dir_ref->{log}/00.extract_target_bam.log");

    $cmd = command_line(
        $perl, $script_ref->{depth},
        '--Config', $config,
        '--GeneAnnotation', $gene_txt,
        '--Bam', $out_ref->{target_bam},
        '--Sample', $sample,
        '--MeanDepth', $mean_depth,
        '--Out', $out_ref->{window_candidates},
    );
    write_cmd($SH, 'Step 01: gene_mean_depth_and_window_ratio', $cmd,
        "$dir_ref->{log}/01.depth_analysis.log");

    $cmd = command_line(
        $perl, $script_ref->{sample_cusum},
        '--Config', $config,
        '--MeanDepth', $mean_depth,
        '--InDir', $out_ref->{gene_depth_dir},
        '--GeneSummary', $out_ref->{gene_mean_depth},
        '--Out', $out_ref->{cusum_events},
        '--Perl', $perl,
        '--Script', $script_ref->{cusum_depth},
    );
    write_cmd($SH, 'Step 02: cusum_depth_evidence', $cmd,
        "$dir_ref->{log}/02.cusum_depth.log");

    $cmd = command_line(
        $python, $script_ref->{plot_depth},
        '--Input', $out_ref->{window_depth_ratio},
        '--Output', $out_ref->{depth_plot_pdf},
        '--DepthRatioCutoff', $depth_ratio_cutoff,
    );
    write_cmd($SH, 'Step 03: plot_depth_ratio', $cmd,
        "$dir_ref->{log}/03.depth_ratio_plot.log");

    $cmd = command_line(
        $perl, $script_ref->{split_extract},
        '--Config', $config,
        '--Bam', $out_ref->{target_bam},
        '--Sample', $sample,
        '--Out', $out_ref->{split_reads},
    );
    write_cmd($SH, 'Step 04: extract_raw_sa_split_reads', $cmd,
        "$dir_ref->{log}/04.extract_split_reads.log");

    $cmd = command_line(
        $perl, $script_ref->{split_identify},
        '--Input', $out_ref->{split_reads},
        '--Out', $out_ref->{split_reads},
    );
    write_cmd($SH, 'Step 05: annotate_sa_split_read_breakpoints', $cmd,
        "$dir_ref->{log}/05.annotate_split_read_breakpoints.log");

    # SoftClip rescue writes read alignments and deletion candidates. Its
    # deletion candidates are merged with valid SA records before clustering.
    $cmd = command_line(
        $perl, $script_ref->{softclip_rescue},
        '--Config', $config,
        '--Bam', $out_ref->{target_bam},
        '--Sample', $sample,
        '--GeneAnnotation', $gene_txt,
        '--GeneList', $core_gene_list,
        '--OutDir', $dir_ref->{split},
    );
    write_cmd($SH, 'Step 05A: rescue_soft_clipped_reads', $cmd,
        "$dir_ref->{log}/05A.rescue_soft_clipped_reads.log");

    $cmd = command_line(
        $perl, $script_ref->{split_merge},
        '--SAInput', $out_ref->{split_reads},
        '--SoftClipInput', $out_ref->{softclip_candidates},
        '--Out', $out_ref->{split_evidence},
    );
    write_cmd($SH, 'Step 06: merge_sa_and_softclip_evidence', $cmd,
        "$dir_ref->{log}/06.merge_split_read_evidence.log");

    $cmd = command_line(
        $perl, $script_ref->{split_cluster},
        '--Config', $config,
        '--Input', $out_ref->{split_evidence},
        '--ClustersOut', $out_ref->{split_clusters},
    );
    write_cmd($SH, 'Step 07: cluster_combined_split_read_evidence', $cmd,
        "$dir_ref->{log}/07.cluster_split_read_evidence.log");

    if ($run_tlen_qc) {
        $cmd = command_line(
            $perl, $script_ref->{tlen_extract},
            '--Config', $config,
            '--Bam', $out_ref->{target_bam},
            '--Out', $out_ref->{valid_tlen_tmp},
        );
        write_cmd($SH, 'Step 08: extract_valid_tlen', $cmd,
            "$dir_ref->{log}/08.extract_tlen.log");

        $cmd = command_line(
            $python, $script_ref->{tlen_plot},
            '--Input', $out_ref->{valid_tlen_tmp},
            '--Output', $out_ref->{tlen_plot_pdf},
            '--Summary', $out_ref->{tlen_summary},
            '--Sample', $sample,
        );
        write_cmd($SH, 'Step 09: plot_tlen_distribution', $cmd,
            "$dir_ref->{log}/09.tlen_plot.log");
        print {$SH} 'rm -f ', shell_quote($out_ref->{valid_tlen_tmp}), "\n\n";
    }
    else {
        my @remove = @{$out_ref}{qw(valid_tlen_tmp tlen_summary tlen_plot_pdf)};
        print {$SH} 'rm -f ', join(' ', map { shell_quote($_) } @remove), "\n\n";
        write_cmd($SH, 'Step 08: TLEN QC skipped',
            command_line('echo', '[INFO] RUN_TLEN_QC=0; TLEN QC skipped'),
            "$dir_ref->{log}/08.extract_tlen.log");
        write_cmd($SH, 'Step 09: TLEN plot skipped',
            command_line('echo', '[INFO] RUN_TLEN_QC=0; TLEN plot skipped'),
            "$dir_ref->{log}/09.tlen_plot.log");
    }

    $cmd = command_line(
        $perl, $script_ref->{discordant_extract},
        '--Config', $config,
        '--Bam', $out_ref->{target_bam},
        '--Sample', $sample,
        '--Out', $out_ref->{discordant_pairs},
    );
    write_cmd($SH, 'Step 10: extract_discordant_pairs', $cmd,
        "$dir_ref->{log}/10.extract_discordant_pairs.log");

    $cmd = command_line(
        $perl, $script_ref->{discordant_cluster},
        '--Config', $config,
        '--Input', $out_ref->{discordant_pairs},
        '--ClustersOut', $out_ref->{discordant_clusters},
    );
    write_cmd($SH, 'Step 11: cluster_discordant_pairs', $cmd,
        "$dir_ref->{log}/11.cluster_discordant_pairs.log");

    $cmd = command_line(
        $perl, $script_ref->{merge},
        '--Sample', $sample,
        '--Depth', $out_ref->{cusum_events},
        '--Split', $out_ref->{split_clusters},
        '--Discordant', $out_ref->{discordant_clusters},
        '--DepthCandidatesOut', $out_ref->{depth_candidates},
        '--SplitCandidatesOut', $out_ref->{split_candidates},
        '--DiscordantCandidatesOut', $out_ref->{discordant_candidates},
        '--MinOverlap', $evidence_overlap_fraction,
        '--Out', $out_ref->{merged},
    );
    write_cmd($SH, 'Step 12: merge_split_depth_discordant_evidence', $cmd,
        "$dir_ref->{log}/12.merge_evidence.log");

    $cmd = command_line(
        $perl, $script_ref->{annotate},
        '--Config', $config,
        '--GeneAnnotation', $gene_txt,
        '--ExonAnnotation', $exon_txt,
        '--Input', $out_ref->{merged},
        '--Out', $out_ref->{annotated},
    );
    write_cmd($SH, 'Step 13: annotate_candidates', $cmd,
        "$dir_ref->{log}/13.annotate_candidates.log");

    my @final_messages = (
        "[INFO] Genome build: $genome_build",
        "[INFO] Finished sample: $sample",
        "[INFO] Original BAM: $bam",
        "[INFO] Target BAM: $out_ref->{target_bam}",
        "[INFO] Gene mean depth: $out_ref->{gene_mean_depth}",
        "[INFO] Window depth-ratio table: $out_ref->{window_depth_ratio}",
        "[INFO] CUSUM events: $out_ref->{cusum_events}",
        "[INFO] Depth-ratio plot: $out_ref->{depth_plot_pdf}",
        "[INFO] SA split-read table: $out_ref->{split_reads}",
        "[INFO] Combined split-read evidence: $out_ref->{split_evidence}",
        "[INFO] Split-read evidence clusters: $out_ref->{split_clusters}",
        "[INFO] SoftClip alignments: $out_ref->{softclip_alignments}",
        "[INFO] SoftClip DEL candidates: $out_ref->{softclip_candidates}",
        "[INFO] Filtered discordant pairs: $out_ref->{discordant_pairs}",
        "[INFO] Discordant clusters: $out_ref->{discordant_clusters}",
        "[INFO] Depth candidates: $out_ref->{depth_candidates}",
        "[INFO] Split candidates: $out_ref->{split_candidates}",
        "[INFO] Discordant candidates: $out_ref->{discordant_candidates}",
        "[INFO] Merged candidates: $out_ref->{merged}",
        "[INFO] Final report: $out_ref->{annotated}",
    );
    for my $message (@final_messages) {
        print {$SH} 'printf "%s\\n" ', shell_quote($message), "\n";
    }

    close $SH or die "[ERROR] Failed to close sample shell: $shell: $!\n";
}

sub write_header {
    my %args = @_;
    my $fh = $args{fh};
    print {$fh} <<'HEADER';
#!/usr/bin/env bash
set -euo pipefail

############################################################
# Auto-generated by WGSExonDel.pl
HEADER
    for my $item (
        ['Sample', $args{sample}],
        ['Config', $args{config}],
        ['Genome build', $args{genome_build}],
        ['Gene annotation', $args{gene_txt}],
        ['Exon annotation', $args{exon_txt}],
        ['Gene list', $args{core_gene_list}],
        ['Reference FASTA', $args{reference_fasta}],
        ['Original BAM', $args{original_bam}],
        ['Target BAM', $args{target_bam}],
        ['Output directory', $args{outdir}],
    ) {
        my ($label, $value) = @$item;
        $value = '' unless defined $value;
        $value =~ s/[\r\n]/ /g;
        print {$fh} "# $label: $value\n";
    }
    print {$fh} <<'HEADER';
#
# Workflow:
#   00. Extract target BAM
#   01. Calculate gene/window depth
#   02. Run CUSUM depth analysis
#   03. Plot depth ratio
#   04. Extract SA split reads
#   05. Annotate SA split-read breakpoints
#   05A. Rescue soft-clipped sequences
#   06. Merge SA and SoftClip read-level evidence
#   07. Cluster combined split-read evidence
#   08-09. Optional TLEN QC
#   10. Extract discordant read pairs
#   11. Cluster discordant read pairs
#   12. Integrate split-read, depth and discordant evidence
#   13. Annotate candidate exons
#
# SA takes priority over nearby SoftClip evidence from the same read
# to prevent double-counting during split-read clustering.
############################################################

HEADER
}

sub write_cmd {
    my ($fh, $message, $cmd, $log) = @_;
    print {$fh} 'echo "[INFO] ', $message, ' $(date)"', "\n";
    print {$fh} $cmd, ' > ', shell_quote($log), " 2>&1\n\n";
}

sub command_line {
    return join(' ', map { shell_quote($_) } @_);
}

# ============================================================
# Output directories and filenames
# ============================================================

sub prepare_sample_dirs {
    my ($outdir, $sample) = @_;
    my %dir = (
        sample     => "$outdir/$sample",
        log        => "$outdir/$sample/logs",
        target_bam => "$outdir/$sample/S1_TargetBam",
        depth      => "$outdir/$sample/S2_Depth",
        split      => "$outdir/$sample/S3_SplitReads",
        discordant => "$outdir/$sample/S4_DiscordantReads",
        candidate  => "$outdir/$sample/S5_Candidates",
        report     => "$outdir/$sample/S6_Report",
    );
    make_path($dir{sample}) unless -d $dir{sample};
    return %dir;
}

sub build_sample_outputs {
    my ($sample, $dir) = @_;
    return (
        target_bam             => "$dir->{target_bam}/$sample.target.bam",
        target_bai             => "$dir->{target_bam}/$sample.target.bam.bai",
        target_bed             => "$dir->{target_bam}/$sample.target_regions.bed",
        target_region_tsv      => "$dir->{target_bam}/$sample.target_regions.tsv",
        target_bam_summary     => "$dir->{target_bam}/$sample.target_bam.summary.tsv",
        gene_mean_depth        => "$dir->{depth}/gene_mean_depth.tsv",
        window_depth_ratio     => "$dir->{depth}/window_depth_ratio.tsv",
        window_candidates      => "$dir->{depth}/window_candidates.tsv",
        gene_depth_dir         => "$dir->{depth}/gene_depth",
        cusum_events           => "$dir->{depth}/cusum_events.tsv",
        depth_plot_pdf         => "$dir->{depth}/depth_ratio.pdf",
        split_reads            => "$dir->{split}/split_reads.tsv",
        split_evidence         => "$dir->{split}/split_evidence.tsv",
        split_clusters         => "$dir->{split}/split_clusters.tsv",
        softclip_alignments    => "$dir->{split}/softclip_alignments.tsv",
        softclip_candidates    => "$dir->{split}/softclip_deletion_candidates.tsv",
        valid_tlen_tmp         => "$dir->{discordant}/.valid_tlen.tmp.tsv",
        tlen_plot_pdf          => "$dir->{discordant}/tlen_distribution.pdf",
        tlen_summary           => "$dir->{discordant}/tlen_summary.tsv",
        discordant_pairs       => "$dir->{discordant}/discordant_pairs.tsv",
        discordant_clusters    => "$dir->{discordant}/discordant_clusters.tsv",
        depth_candidates       => "$dir->{candidate}/depth_candidates.tsv",
        split_candidates       => "$dir->{candidate}/split_candidates.tsv",
        discordant_candidates  => "$dir->{candidate}/discordant_candidates.tsv",
        merged                 => "$dir->{candidate}/merged_candidates.tsv",
        annotated              => "$dir->{report}/annotated_candidates.tsv",
    );
}

# ============================================================
# BAM list and input validation
# ============================================================

sub read_bam_list {
    my ($file) = @_;
    open my $fh, '<', $file or die "[ERROR] Cannot open BAM list: $file: $!\n";
    my (@samples, %seen_sample, %seen_bam);
    my $line_no = 0;

    while (my $line = <$fh>) {
        $line_no++;
        chomp $line;
        $line =~ s/\r$//;
        next if $line =~ /^\s*$/ || $line =~ /^\s*#/;

        my @fields = split /\t/, $line, -1;
        die "[ERROR] Invalid BAM list format at line $line_no. Expected exactly two TAB-delimited columns:\n"
          . "        SampleID<TAB>/absolute/path/to/sample.bam\n"
            unless @fields == 2;

        my ($sample, $bam) = map { trim($_) } @fields;
        die "[ERROR] Empty sample name at line $line_no\n" unless length $sample;
        die "[ERROR] Empty BAM path at line $line_no\n" unless length $bam;
        die "[ERROR] Invalid sample name at line $line_no: $sample\n"
            unless $sample =~ /^[A-Za-z0-9][A-Za-z0-9_.-]*$/;
        die "[ERROR] BAM path must be absolute at line $line_no: $bam\n"
            unless $bam =~ m{^/};
        die "[ERROR] BAM file must end with .bam at line $line_no: $bam\n"
            unless $bam =~ /\.bam$/i;

        my $abs_bam = abs_path($bam);
        die "[ERROR] BAM file not found or empty at line $line_no: $bam\n"
            unless defined $abs_bam && -s $abs_bam;
        check_bam_index($abs_bam);

        die "[ERROR] Duplicated sample name at line $line_no: $sample\n"
            if $seen_sample{$sample}++;
        die "[ERROR] Duplicated BAM path at line $line_no: $abs_bam\n"
            if $seen_bam{$abs_bam}++;

        push @samples, { sample => $sample, bam => $abs_bam };
    }
    close $fh or die "[ERROR] Failed to close BAM list: $file\n";
    return @samples;
}

sub check_bam_index {
    my ($bam) = @_;
    my $bai1 = "$bam.bai";
    my $bai2 = $bam;
    $bai2 =~ s/\.bam$/.bai/i;
    die "[ERROR] BAM index not found for: $bam\n        Expected: $bai1 or $bai2\n"
        unless -s $bai1 || -s $bai2;
}

sub resolve_existing_file {
    my ($path, $label) = @_;
    die "[ERROR] $label path is empty\n" unless defined $path && $path ne '';
    my $abs = abs_path($path);
    die "[ERROR] $label not found or empty: $path\n"
        unless defined $abs && -f $abs && -s $abs && -r $abs;
    return $abs;
}

sub resolve_config_path {
    my ($path) = @_;
    die "[ERROR] Configured paths must be absolute: $path\n"
        unless defined $path && $path =~ m{^/};
    return resolve_existing_file($path, 'Configured file');
}

# ============================================================
# Configuration parser
# ============================================================

sub read_config {
    my ($file) = @_;
    my %allowed = map { $_ => 1 } qw(
        PYTHON SAMTOOLS HCM_CORE_GENE_LIST REFERENCE_FASTA
        TARGET_REGION_FLANK TARGET_BAM_THREADS MIN_MAPQ EXCLUDE_DUPLICATES
        WINDOW_SIZE WINDOW_STEP MIN_WINDOW_SIZE MEAN_DEPTH
        DEL_DEPTH_RATIO_CUTOFF MIN_CONSECUTIVE_DEL_WINDOWS
        CUSUM_BIN_SIZE CUSUM_K CUSUM_H CUSUM_DEL_RATIO
        CUSUM_MIN_BINS CUSUM_MIN_LEN CUSUM_EDGE_RATIO CUSUM_RECOVER_RATIO
        CUSUM_RECOVER_BINS SPLIT_READ_THREADS
        SPLIT_EVIDENCE_CLUSTER_WINDOW SPLIT_EVIDENCE_MIN_SUPPORT_READS
        SA_SPLIT_CLUSTER_WINDOW SA_SPLIT_MIN_SUPPORT_READS
        MIN_SOFTCLIP_LENGTH MIN_PRIMARY_ALIGNMENT_LENGTH MAX_SOFTCLIP_MISMATCHES
        ALLOW_SOFTCLIP_INSERTION ALLOW_SOFTCLIP_DELETION
        SOFTCLIP_SEARCH_FLANK MIN_DEL_SIZE
        RUN_TLEN_QC TLEN_MAX_PAIRS TLEN_THREADS TLEN_RANDOM_SEED
        MIN_DISCORDANT_INSERT_SIZE MIN_DISCORDANT_PAIRS
        DISCORDANT_CLUSTER_DISTANCE FILTER_DELETION_ORIENTATION
        DISCORDANT_READ_THREADS EVIDENCE_OVERLAP_FRACTION MIN_EXON_OVERLAP_FRACTION
    );

    open my $fh, '<', $file or die "[ERROR] Cannot open config file: $file: $!\n";
    my (%conf, $line_no);
    $line_no = 0;
    while (my $line = <$fh>) {
        $line_no++;
        chomp $line;
        $line =~ s/\r$//;
        next if $line =~ /^\s*$/ || $line =~ /^\s*#/;
        $line =~ s/\s+#.*$//;

        die "[ERROR] Invalid config line $file:$line_no: $line\n"
            unless $line =~ /^\s*([A-Z][A-Z0-9_]*)\s*=\s*(.*?)\s*$/;
        my ($key, $value) = ($1, $2);
        $value = trim($value);
        $value =~ s/^(['"])(.*)\1$/$2/;
        die "[ERROR] Empty value for config parameter $key in $file\n" unless length $value;
        die "[ERROR] Duplicate config parameter '$key' in $file\n" if exists $conf{$key};
        die "[ERROR] Unknown config parameter '$key' in $file\n" unless $allowed{$key};
        $conf{$key} = $value;
    }
    close $fh or die "[ERROR] Failed to close config file: $file\n";
    return %conf;
}

sub get_conf_required {
    my ($conf, $key) = @_;
    die "[ERROR] Required config parameter missing: $key\n"
        unless exists $conf->{$key} && defined $conf->{$key} && $conf->{$key} ne '';
    return $conf->{$key};
}

# ============================================================
# Validation helpers
# ============================================================

sub normalize_bool {
    my ($value, $name) = @_;
    die "[ERROR] $name is undefined\n" unless defined $value;
    $value = lc trim($value);
    return 1 if $value =~ /^(?:1|yes|true|on)$/;
    return 0 if $value =~ /^(?:0|no|false|off)$/;
    die "[ERROR] $name must be boolean (1/0, yes/no, true/false, on/off): $value\n";
}

sub validate_bool {
    my ($name, $value) = @_;
    normalize_bool($value, $name);
}

sub validate_positive_integer {
    my ($name, $value) = @_;
    die "[ERROR] $name must be a positive integer: $value\n"
        unless defined $value && $value =~ /^\d+$/ && $value > 0;
}

sub validate_nonnegative_integer {
    my ($name, $value) = @_;
    die "[ERROR] $name must be a non-negative integer: $value\n"
        unless defined $value && $value =~ /^\d+$/;
}

sub validate_integer {
    my ($name, $value) = @_;
    die "[ERROR] $name must be an integer: $value\n"
        unless defined $value && $value =~ /^-?\d+$/;
}

sub validate_positive_number {
    my ($name, $value) = @_;
    die "[ERROR] $name must be numeric and > 0: $value\n"
        unless defined $value
            && $value =~ /^(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?$/
            && $value > 0;
}

sub validate_nonnegative_number {
    my ($name, $value) = @_;
    die "[ERROR] $name must be numeric and >= 0: $value\n"
        unless defined $value
            && $value =~ /^(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?$/
            && $value >= 0;
}

sub validate_fraction {
    my ($name, $value) = @_;
    die "[ERROR] $name must be numeric and > 0 and <= 1: $value\n"
        unless defined $value
            && $value =~ /^(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?$/
            && $value > 0 && $value <= 1;
}

sub validate_cusum_params {
    my ($p) = @_;
    validate_positive_integer('CUSUM_BIN_SIZE', $p->{bin_size});
    validate_nonnegative_number('CUSUM_K', $p->{k});
    validate_positive_number('CUSUM_H', $p->{h});
    validate_fraction('CUSUM_DEL_RATIO', $p->{del_ratio});
    validate_positive_integer('CUSUM_MIN_BINS', $p->{min_bins});
    validate_positive_integer('CUSUM_MIN_LEN', $p->{min_len});
    validate_fraction('CUSUM_EDGE_RATIO', $p->{edge_ratio});
    validate_fraction('CUSUM_RECOVER_RATIO', $p->{recover_ratio});
    validate_positive_integer('CUSUM_RECOVER_BINS', $p->{recover_bins});
}

sub check_executable {
    my ($path, $name) = @_;
    die "[ERROR] $name executable must be an absolute path: $path\n"
        unless defined $path && $path =~ m{^/};
    die "[ERROR] $name executable not found or not executable: $path\n"
        unless -x $path;
}

sub check_script {
    my ($path, $name) = @_;
    die "[ERROR] Pipeline script not found or empty for $name: $path\n"
        unless defined $path && -f $path && -s $path;
}

sub check_exon_txt_format {
    check_table_header($_[0], 'MANERefSeqExons.tsv', qw(Gene Transcript Exon Chrom Start End Strand));
}

sub check_gene_txt_format {
    check_table_header($_[0], 'MANERefSeqGenes.tsv', qw(Gene Transcript Chrom Start End Strand));
}

sub check_table_header {
    my ($file, $description, @required) = @_;
    open my $fh, '<', $file or die "[ERROR] Cannot open $description: $file: $!\n";
    my $header = <$fh>;
    close $fh;
    die "[ERROR] Empty $description: $file\n" unless defined $header;
    chomp $header;
    $header =~ s/\r$//;
    my @columns = split /\t/, $header, -1;
    my %seen;
    for my $column (@columns) {
        die "[ERROR] Duplicate column '$column' in $description: $file\n" if $seen{$column}++;
    }
    for my $column (@required) {
        die "[ERROR] Required column '$column' missing in $description: $file\n"
            unless exists $seen{$column};
    }
}

sub check_core_gene_list_format {
    my ($file) = @_;
    open my $fh, '<', $file or die "[ERROR] Cannot open HCM_CORE_GENE_LIST: $file: $!\n";
    my ($line_no, $data_lines, $gene_count) = (0, 0, 0);
    while (my $line = <$fh>) {
        $line_no++;
        chomp $line;
        $line =~ s/\r$//;
        next if $line =~ /^\s*$/ || $line =~ /^\s*#/;
        $line =~ s/\s+#.*$//;
        $line = trim($line);
        next unless length $line;
        $data_lines++;
        my ($gene) = split /\s+/, $line;
        next if $data_lines == 1 && $gene =~ /^Gene$/i;
        die "[ERROR] Invalid gene symbol in HCM_CORE_GENE_LIST at line $line_no: $gene\n"
            unless defined $gene && $gene =~ /^[A-Za-z0-9_.-]+$/;
        $gene_count++;
    }
    close $fh;
    die "[ERROR] No gene symbols found in HCM_CORE_GENE_LIST: $file\n" unless $gene_count;
}

# ============================================================
# Shell helpers
# ============================================================

sub shell_quote {
    my ($value) = @_;
    die "[ERROR] Undefined shell argument\n" unless defined $value;
    return "''" if $value eq '';
    return $value if $value =~ /^[A-Za-z0-9_.,\/:=+\-]+$/;
    $value =~ s/'/'\\''/g;
    return "'$value'";
}

sub write_run_info_shell {
    my %args = @_;
    my $fh = $args{fh};
    my @metadata = (
        [SampleID        => $args{sample}],
        [MeanDepth       => $args{mean_depth}],
        [OriginalBAM     => $args{bam}],
        [ConfigFile      => $args{config}],
        [GenomeBuild     => $args{genome_build}],
        [GeneAnnotation  => $args{gene_annotation}],
        [ExonAnnotation  => $args{exon_annotation}],
        [HCMCoreGeneList => $args{core_gene_list}],
        [ReferenceFasta  => $args{reference_fasta}],
        [PerlPath        => $args{perl}],
        [PythonPath      => $args{python}],
        [SamtoolsPath    => $args{samtools}],
    );

    print {$fh} "{\n  printf 'Key\\tValue\\n'\n";
    for my $item (@metadata) {
        my ($key, $value) = @$item;
        $value = '' unless defined $value;
        $value =~ s/[\t\r\n]+/ /g;
        print {$fh} '  printf \'%s\\t%s\\n\' ', shell_quote($key), ' ', shell_quote($value), "\n";
    }
    for my $key (sort keys %{ $args{conf_ref} }) {
        my $value = $args{conf_ref}{$key};
        $value = '' unless defined $value;
        $value =~ s/[\t\r\n]+/ /g;
        print {$fh} '  printf \'%s\\t%s\\n\' ',
            shell_quote("Config_$key"), ' ', shell_quote($value), "\n";
    }

    my $perl_version_cmd = shell_quote($args{perl}) . ' -e ' . shell_quote('printf "%vd\\n", $^V');
    my $python_version_cmd = shell_quote($args{python}) . ' -c ' .
        shell_quote('import sys; print(sys.version.split()[0])');
    my $samtools_version_cmd = shell_quote($args{samtools}) . ' --version | sed -n ' . shell_quote('1p');

    print {$fh} q{  printf '%s\t%s\n' 'PerlVersion' "} . '$(' . $perl_version_cmd . ')"' . "\n";
    print {$fh} q{  printf '%s\t%s\n' 'PythonVersion' "} . '$(' . $python_version_cmd . ')"' . "\n";
    print {$fh} q{  printf '%s\t%s\n' 'SamtoolsVersion' "} . '$(' . $samtools_version_cmd . ')"' . "\n";
    print {$fh} q{  printf '%s\t%s\n' 'GeneratedAt' "$(date '+%Y-%m-%d %H:%M:%S %z')"} . "\n";
    print {$fh} "} > ", shell_quote($args{file}), "\n\n";
}

sub print_summary {
    my %args = @_;
    print "\n============================================================\n";
    print "WGSExonDel pipeline setup\n";
    print "============================================================\n";
    for my $item (
        ['Config', $args{config}],
        ['Project root', $args{project_root}],
        ['Genome build', $args{genome_build}],
        ['BAM list', $args{bam_list}],
        ['Gene annotation', $args{gene_txt}],
        ['Exon annotation', $args{exon_txt}],
        ['Gene list', $args{core_gene_list}],
        ['Reference FASTA', $args{reference_fasta}],
        ['Output directory', $args{outdir}],
        ['PERL', "$args{perl} ($^V)"],
        ['PYTHON', $args{python}],
        ['SAMTOOLS', $args{samtools}],
        ['Sample number', $args{sample_num}],
    ) {
        printf "%-22s: %s\n", $item->[0], $item->[1];
    }

    print "\nWorkflow switches\n------------------------------------------------------------\n";
    print "RUN_TLEN_QC                 : $args{run_tlen_qc}\n";
    print "MEAN_DEPTH                  : $args{mean_depth}\n";

    print "\nTarget BAM and read extraction\n------------------------------------------------------------\n";
    print "TARGET_REGION_FLANK         : $args{target_region_flank}\n";
    print "TARGET_BAM_THREADS          : $args{target_bam_threads}\n";
    print "SPLIT_READ_THREADS          : $args{split_read_threads}\n";
    print "DISCORDANT_READ_THREADS     : $args{discordant_read_threads}\n";

    my $s = $args{softclip_ref};
    print "\nSoftClip rescue parameters\n------------------------------------------------------------\n";
    print "MIN_SOFTCLIP_LENGTH         : $s->{min_softclip_length}\n";
    print "MIN_PRIMARY_ALIGNMENT_LENGTH: $s->{min_primary_length}\n";
    print "MAX_SOFTCLIP_MISMATCHES     : $s->{max_mismatches}\n";
    print "ALLOW_SOFTCLIP_INSERTION    : $s->{allow_insertion}\n";
    print "ALLOW_SOFTCLIP_DELETION     : $s->{allow_deletion}\n";
    print "SOFTCLIP_SEARCH_FLANK       : $s->{search_flank}\n";
    print "MIN_DEL_SIZE                : $s->{min_del_size}\n";

    if ($args{run_tlen_qc}) {
        my $t = $args{tlen_ref};
        print "\nTLEN QC parameters\n------------------------------------------------------------\n";
        print "TLEN_MAX_PAIRS              : $t->{max_pairs}\n";
        print "TLEN_THREADS                : $t->{threads}\n";
        print "TLEN_RANDOM_SEED            : $t->{random_seed}\n";
    }

    my $c = $args{cusum_ref};
    print "\nCUSUM parameters\n------------------------------------------------------------\n";
    print "CUSUM_BIN_SIZE              : $c->{bin_size}\n";
    print "CUSUM_K                     : $c->{k}\n";
    print "CUSUM_H                     : $c->{h}\n";
    print "CUSUM_DEL_RATIO             : $c->{del_ratio}\n";
    print "CUSUM_MIN_BINS              : $c->{min_bins}\n";
    print "CUSUM_MIN_LEN               : $c->{min_len}\n";
    print "CUSUM_EDGE_RATIO            : $c->{edge_ratio}\n";
    print "CUSUM_RECOVER_RATIO         : $c->{recover_ratio}\n";
    print "CUSUM_RECOVER_BINS          : $c->{recover_bins}\n";

    print "\nEvidence integration\n------------------------------------------------------------\n";
    print "Candidate backbone          : PASS combined SA/SoftClip split-read clusters\n";
    print "Supporting evidence         : CUSUM depth + discordant read pairs\n";
    print "Read-level priority         : SA over nearby SoftClip evidence\n";
    print "EVIDENCE_OVERLAP_FRACTION   : $args{evidence_overlap_fraction}\n";
    print "============================================================\n\n";
}

sub trim {
    my ($value) = @_;
    $value = '' unless defined $value;
    $value =~ s/^\s+|\s+$//g;
    return $value;
}

sub usage {
    return <<'USAGE';
Usage:
  perl WGSExonDel.pl \
    --Config conf/exondel.conf \
    --BamList bam.list \
    --OutDir results \
    --GenomeBuild hg38

Required:
  --Config      WGSExonDel configuration file.
  --BamList     TAB-delimited BAM list with two columns:
                  SampleID    /absolute/path/to/sample.bam

Optional:
  --OutDir      Output directory. Default: results
  --GenomeBuild Reference genome build: hg19 or hg38. Default: hg19.
  --Help        Show this help message.

Generated output:
  OUTDIR/SAMPLE/run_SAMPLE.sh

Workflow:
  Step 00. Extract target BAM
  Step 01. Calculate gene and window depth
  Step 02. Run CUSUM depth analysis
  Step 03. Generate depth-ratio plot
  Step 04. Extract raw SA split reads
  Step 05. Annotate SA split-read breakpoints
  Step 05A. Rescue soft-clipped sequences
  Step 06. Merge SA and SoftClip read-level evidence
  Step 07. Cluster combined split-read evidence
  Step 08. Extract TLEN values (optional)
  Step 09. Plot TLEN distribution (optional)
  Step 10. Extract discordant read pairs
  Step 11. Cluster discordant read pairs
  Step 12. Integrate split-read, depth, and discordant evidence
  Step 13. Annotate candidates

Notes:
  1. The configured gene list defines the target genes to analyze.
  2. The original WGS BAM is used only to generate SAMPLE.target.bam.
  3. All downstream analyses use SAMPLE.target.bam.
  4. Valid SA and SoftClip deletion records are merged before clustering.
     Nearby SoftClip evidence from a read with SA support is not counted
     again; SA has priority.
  5. PASS combined split-read clusters define candidate events; depth and
     discordant evidence provide supporting validation.
  6. Genome-specific MANE annotations are selected from db/Annotation/<GenomeBuild>/.
  7. REFERENCE_FASTA must be an absolute, non-empty, uncompressed FASTA.
     A .fai index is created with samtools faidx when absent.
  8. Existing run_SAMPLE.sh files are overwritten when regenerated.
USAGE
}
