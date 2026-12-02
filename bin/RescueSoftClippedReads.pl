#!/usr/bin/env perl
use strict;
use warnings;

use Getopt::Long qw(GetOptions Configure);
Configure(qw(no_ignore_case no_auto_abbrev));

use File::Path qw(make_path);
use Cwd qw(abs_path);
use FindBin qw($Bin);

my ($config, $bam, $sample, $gene_annotation, $gene_list, $outdir);
my $help = 0;

GetOptions(
    "Config=s"         => \$config,
    "Bam=s"            => \$bam,
    "Sample=s"         => \$sample,
    "GeneAnnotation=s" => \$gene_annotation,
    "GeneList=s"       => \$gene_list,
    "OutDir=s"         => \$outdir,
    "Help"             => \$help,
) or die usage();

if ($help) {
    print usage();
    exit 0;
}

die usage()
    unless defined $config
        && defined $bam
        && defined $sample
        && defined $gene_annotation
        && defined $gene_list
        && defined $outdir;

# ------------------------------------------------------------
# Validate input files
# ------------------------------------------------------------

for my $item (
    [Config         => \$config],
    [Bam            => \$bam],
    [GeneAnnotation => \$gene_annotation],
    [GeneList       => \$gene_list],
) {
    my ($name, $path_ref) = @$item;

    $$path_ref = abs_path($$path_ref);

    die "[ERROR] File not found: $name\n"
        unless defined $$path_ref && -s $$path_ref;
}

die "[ERROR] Invalid sample name: $sample\n"
    unless $sample =~ /^[A-Za-z0-9][A-Za-z0-9_.-]*$/;

die "[ERROR] BAM file must end with .bam\n"
    unless $bam =~ /\.bam$/i;

die "[ERROR] OutDir must be an absolute path\n"
    unless $outdir =~ m{^/};

make_path($outdir) unless -d $outdir;

$outdir = abs_path($outdir);

# ------------------------------------------------------------
# Read config
# ------------------------------------------------------------

my %CONF = read_config($config);

my $python = get_conf_required(\%CONF, "PYTHON");
my $samtools = get_conf_required(\%CONF, "SAMTOOLS");
my $reference = get_conf_required(\%CONF, "REFERENCE_FASTA");

$reference = abs_path($reference);

die "[ERROR] REFERENCE_FASTA not found: $reference\n"
    unless defined $reference && -s $reference;

check_executable($python, "PYTHON");
check_executable($samtools, "SAMTOOLS");

# ------------------------------------------------------------
# Python module
# ------------------------------------------------------------

my $python_script = "$Bin/RescueSoftClippedReads.py";
$python_script = abs_path($python_script);

die "[ERROR] Python module not found: $python_script\n"
    unless defined $python_script && -s $python_script;

# ------------------------------------------------------------
# Execute
# ------------------------------------------------------------

my @cmd = (
    $python,
    $python_script,

    "--Config",         $config,
    "--Bam",            $bam,
    "--Sample",         $sample,
    "--GeneAnnotation", $gene_annotation,
    "--GeneList",       $gene_list,
    "--OutDir",         $outdir,
);

print "[INFO] Sample: $sample\n";
print "[INFO] BAM: $bam\n";
print "[INFO] Reference: $reference\n";
print "[INFO] Output: $outdir\n";

print "[CMD] ", join(" ", map { shell_quote($_) } @cmd), "\n";

system(@cmd) == 0
    or die "[ERROR] SoftClip rescue failed (exit status: $?)\n";

# ------------------------------------------------------------
# Check outputs
# ------------------------------------------------------------

my @outputs = (
    "$outdir/softclip_alignments.tsv",
    "$outdir/softclip_deletion_candidates.tsv",
);

for my $file (@outputs) {
    die "[ERROR] Output not generated: $file\n"
        unless -s $file;
}

print "[INFO] SoftClip rescue finished successfully.\n";
print "[INFO] Alignment results: $outputs[0]\n";
print "[INFO] DEL candidates: $outputs[1]\n";

exit 0;


# ============================================================
# Subroutines
# ============================================================

sub read_config {
    my ($file) = @_;

    my %conf;
    my $line_no = 0;

    open my $FH, "<", $file
        or die "[ERROR] Cannot open config: $file\n";

    while (my $line = <$FH>) {
        $line_no++;

        chomp $line;
        $line =~ s/\r$//;

        next if $line =~ /^\s*$/;
        next if $line =~ /^\s*#/;

        $line =~ s/\s+#.*$//;

        die "[ERROR] Invalid config line $line_no\n"
            unless $line =~ /^\s*([A-Z][A-Z0-9_]*)\s*=\s*(.*?)\s*$/;

        my ($key, $value) = ($1, $2);

        $value =~ s/^\s+|\s+$//g;
        $value =~ s/^['"]//;
        $value =~ s/['"]$//;

        die "[ERROR] Empty config value: $key\n"
            if $value eq "";

        die "[ERROR] Duplicate config parameter: $key\n"
            if exists $conf{$key};

        $conf{$key} = $value;
    }

    close $FH;

    return %conf;
}


sub get_conf_required {
    my ($conf_ref, $key) = @_;

    die "[ERROR] Required config parameter missing: $key\n"
        unless exists $conf_ref->{$key}
            && defined $conf_ref->{$key}
            && $conf_ref->{$key} ne "";

    return $conf_ref->{$key};
}


sub check_executable {
    my ($cmd, $name) = @_;

    die "[ERROR] Empty executable: $name\n"
        unless defined $cmd && $cmd ne "";

    if ($cmd =~ m{/}) {
        die "[ERROR] Executable not found: $cmd\n"
            unless -x $cmd;
    }
    else {
        system("command -v $cmd >/dev/null 2>&1");

        die "[ERROR] Executable not found in PATH: $cmd\n"
            if $? != 0;
    }

    return 1;
}


sub shell_quote {
    my ($value) = @_;

    return "''" if !defined $value || $value eq "";

    return $value
        if $value =~ /^[A-Za-z0-9_\.\-\/\:=,\+]+$/;

    $value =~ s/'/'\\''/g;

    return "'$value'";
}


sub usage {
    return <<'USAGE';

Usage:

  perl bin/RescueSoftClippedReads.pl \
    --Config /absolute/path/exondel.conf \
    --Bam /absolute/path/SAMPLE.target.bam \
    --Sample SAMPLE_ID \
    --GeneAnnotation /absolute/path/MANERefSeqGenes.tsv \
    --GeneList /absolute/path/target_genes.tsv \
    --OutDir /absolute/path/S3_SplitReads

Outputs:

  softclip_alignments.tsv
  softclip_deletion_candidates.tsv

USAGE
}

