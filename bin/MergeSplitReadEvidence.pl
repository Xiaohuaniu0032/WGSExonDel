#!/usr/bin/env perl
use strict;
use warnings;
use Getopt::Long qw(GetOptions Configure);
use File::Basename qw(dirname);
use File::Path qw(make_path);
use Cwd qw(abs_path);

Configure(qw(no_ignore_case no_auto_abbrev));

# Merge PASS SA split-read records and Unique SoftClip-rescue records into
# one standardized read-level evidence table. This script does NOT cluster.

my ($sa_input, $softclip_input, $out, $help);
GetOptions(
    'SAInput=s'      => \$sa_input,
    'SoftClipInput=s'=> \$softclip_input,
    'Out=s'          => \$out,
    'Help'           => \$help,
) or die usage();

if ($help) {
    print usage();
    exit 0;
}

die usage() unless defined $sa_input && defined $softclip_input && defined $out;

$sa_input       = resolve_input($sa_input, 'SA input');
$softclip_input = resolve_input($softclip_input, 'SoftClip input');

die "[ERROR] Output path must be absolute: $out\n" unless $out =~ m{^/};
make_path(dirname($out)) unless -d dirname($out);

my $out_abs = abs_path(dirname($out));
die "[ERROR] Cannot resolve output directory: " . dirname($out) . "\n"
    unless defined $out_abs && -d $out_abs;
$out = "$out_abs/" . ( $out =~ m{([^/]+)$} ? $1 : die "[ERROR] Invalid output path\n" );

for my $input ($sa_input, $softclip_input) {
    die "[ERROR] Output file must differ from input file: $input\n"
        if $out eq $input;
}

my @OUTPUT_COLUMNS = qw(
    SampleID Read_Name Flag Evidence_Source
    Primary_Chrom Primary_Start Primary_End Primary_CIGAR Primary_MAPQ Primary_Strand
    Split_Chrom Split_Start Split_End Split_CIGAR Split_MAPQ Split_Strand
    DEL_Chrom DEL_Start DEL_End DEL_Length
);

my @SA_REQUIRED = qw(
    SampleID Read_Name Flag
    Primary_Chrom Primary_Start Primary_End Primary_CIGAR Primary_MAPQ Primary_Strand
    SA_Chrom SA_Start SA_End SA_CIGAR SA_MAPQ SA_Strand
    Chrom Start End Size_bp Junction_Type Breakpoint_Status Breakpoint_Reason
);

my @SOFTCLIP_REQUIRED = qw(
    SampleID Read_Name Flag
    Primary_Chrom Primary_Start Primary_End Primary_CIGAR Primary_MAPQ Primary_Strand
    Hit_Chrom Hit_Start Hit_End Hit_Strand
    Candidate_Status DEL_Start DEL_End DEL_Length
);

my ($sa_header, $sa_rows) = read_tsv($sa_input, \@SA_REQUIRED);
my ($soft_header, $soft_rows) = read_tsv($softclip_input, \@SOFTCLIP_REQUIRED);

# The workflow runs one sample at a time. Reject mixed-sample inputs instead
# of silently combining records from different samples.
my %sample_ids;
for my $row (@$sa_rows, @$soft_rows) {
    my $sample = normalize_value($row->{SampleID});
    $sample_ids{$sample} = 1 if $sample ne 'NA';
}
die "[ERROR] Input files contain more than one SampleID: "
    . join(', ', sort keys %sample_ids) . "\n"
    if keys(%sample_ids) > 1;

my (@records, %seen_exact);
my %stats = (
    sa_input_rows             => scalar(@$sa_rows),
    sa_filtered_rows          => 0,
    sa_accepted_rows          => 0,
    softclip_input_rows       => scalar(@$soft_rows),
    softclip_filtered_rows    => 0,
    softclip_accepted_rows    => 0,
    exact_duplicate_rows      => 0,
);

# ----------------------------------------------------------------------
# SA split-read records
# ----------------------------------------------------------------------
for my $row (@$sa_rows) {
    my $status = normalize_value($row->{Breakpoint_Status});
    unless ($status eq 'PASS') {
        $stats{sa_filtered_rows}++;
        next;
    }

    my $junction = normalize_value($row->{Junction_Type});
    my $reason   = normalize_value($row->{Breakpoint_Reason});
    die "[ERROR] Unexpected PASS SA record: Junction_Type=$junction, Breakpoint_Reason=$reason\n"
        unless $junction eq 'Deletion_Gap' && $reason eq 'Valid_Deletion_Gap';

    my %record = (
        SampleID        => normalize_value($row->{SampleID}),
        Read_Name       => normalize_value($row->{Read_Name}),
        Flag            => normalize_value($row->{Flag}),
        Evidence_Source => 'SA',

        Primary_Chrom   => normalize_value($row->{Primary_Chrom}),
        Primary_Start   => normalize_value($row->{Primary_Start}),
        Primary_End     => normalize_value($row->{Primary_End}),
        Primary_CIGAR   => normalize_value($row->{Primary_CIGAR}),
        Primary_MAPQ    => normalize_value($row->{Primary_MAPQ}),
        Primary_Strand  => normalize_value($row->{Primary_Strand}),

        Split_Chrom     => normalize_value($row->{SA_Chrom}),
        Split_Start     => normalize_value($row->{SA_Start}),
        Split_End       => normalize_value($row->{SA_End}),
        Split_CIGAR     => normalize_value($row->{SA_CIGAR}),
        Split_MAPQ      => normalize_value($row->{SA_MAPQ}),
        Split_Strand    => normalize_value($row->{SA_Strand}),

        DEL_Chrom       => normalize_value($row->{Chrom}),
        DEL_Start       => normalize_value($row->{Start}),
        DEL_End         => normalize_value($row->{End}),
        DEL_Length      => normalize_value($row->{Size_bp}),
    );

    validate_record(\%record, $sa_input, 'SA');
    add_record(\%record, \@OUTPUT_COLUMNS, \@records, \%seen_exact, \%stats);
    $stats{sa_accepted_rows}++;
}

# ----------------------------------------------------------------------
# SoftClip-rescue records
# ----------------------------------------------------------------------
for my $row (@$soft_rows) {
    my $status = normalize_value($row->{Candidate_Status});
    unless ($status eq 'Unique') {
        $stats{softclip_filtered_rows}++;
        next;
    }

    my %record = (
        SampleID        => normalize_value($row->{SampleID}),
        Read_Name       => normalize_value($row->{Read_Name}),
        Flag            => normalize_value($row->{Flag}),
        Evidence_Source => 'SoftClip',

        Primary_Chrom   => normalize_value($row->{Primary_Chrom}),
        Primary_Start   => normalize_value($row->{Primary_Start}),
        Primary_End     => normalize_value($row->{Primary_End}),
        Primary_CIGAR   => normalize_value($row->{Primary_CIGAR}),
        Primary_MAPQ    => normalize_value($row->{Primary_MAPQ}),
        Primary_Strand  => normalize_value($row->{Primary_Strand}),

        Split_Chrom     => normalize_value($row->{Hit_Chrom}),
        Split_Start     => normalize_value($row->{Hit_Start}),
        Split_End       => normalize_value($row->{Hit_End}),
        Split_CIGAR     => 'NA',
        Split_MAPQ      => 'NA',
        Split_Strand    => normalize_value($row->{Hit_Strand}),

        DEL_Chrom       => normalize_value($row->{Hit_Chrom}),
        DEL_Start       => normalize_value($row->{DEL_Start}),
        DEL_End         => normalize_value($row->{DEL_End}),
        DEL_Length      => normalize_value($row->{DEL_Length}),
    );

    validate_record(\%record, $softclip_input, 'SoftClip');
    add_record(\%record, \@OUTPUT_COLUMNS, \@records, \%seen_exact, \%stats);
    $stats{softclip_accepted_rows}++;
}

# Stable, natural chromosome and coordinate ordering.
@records = sort {
       $a->{SampleID} cmp $b->{SampleID}
    || chrom_key($a->{DEL_Chrom}) cmp chrom_key($b->{DEL_Chrom})
    || $a->{DEL_Start} <=> $b->{DEL_Start}
    || $a->{DEL_End} <=> $b->{DEL_End}
    || $a->{Read_Name} cmp $b->{Read_Name}
    || source_order($a->{Evidence_Source}) <=> source_order($b->{Evidence_Source})
    || $a->{Primary_Start} <=> $b->{Primary_Start}
    || $a->{Split_Start} <=> $b->{Split_Start}
} @records;

write_tsv($out, \@OUTPUT_COLUMNS, \@records);

my %unique_reads = map { $_->{Read_Name} => 1 } @records;
my %sa_reads = map { $_->{Read_Name} => 1 }
    grep { $_->{Evidence_Source} eq 'SA' } @records;
my %softclip_reads = map { $_->{Read_Name} => 1 }
    grep { $_->{Evidence_Source} eq 'SoftClip' } @records;
my $shared_reads = 0;
$shared_reads++ for grep { exists $softclip_reads{$_} } keys %sa_reads;

for my $key (qw/
    sa_input_rows sa_filtered_rows sa_accepted_rows
    softclip_input_rows softclip_filtered_rows softclip_accepted_rows
    exact_duplicate_rows
/) {
    print STDERR "[INFO] $key: $stats{$key}\n";
}
print STDERR "[INFO] Output records       : " . scalar(@records) . "\n";
print STDERR "[INFO] Unique Read_Name     : " . scalar(keys %unique_reads) . "\n";
print STDERR "[INFO] SA unique reads      : " . scalar(keys %sa_reads) . "\n";
print STDERR "[INFO] SoftClip unique reads: " . scalar(keys %softclip_reads) . "\n";
print STDERR "[INFO] Shared reads        : $shared_reads\n";
print STDERR "[INFO] Output file         : $out\n";
exit 0;

# ======================================================================
# Subroutines
# ======================================================================

sub resolve_input {
    my ($path, $label) = @_;
    my $resolved = abs_path($path);
    die "[ERROR] $label not found or empty: $path\n"
        unless defined $resolved && -s $resolved;
    return $resolved;
}

sub read_tsv {
    my ($file, $required_ref) = @_;
    open my $fh, '<', $file or die "[ERROR] Cannot open $file: $!\n";
    my $header_line = <$fh>;
    die "[ERROR] Empty TSV file: $file\n" unless defined $header_line;
    chomp $header_line;
    $header_line =~ s/\r$//;

    my @header = split /\t/, $header_line, -1;
    die "[ERROR] Empty header in $file\n" unless @header;
    my %index;
    for my $i (0 .. $#header) {
        die "[ERROR] Empty column name in $file\n" if $header[$i] eq '';
        die "[ERROR] Duplicate column '$header[$i]' in $file\n"
            if exists $index{$header[$i]};
        $index{$header[$i]} = $i;
    }

    for my $column (@$required_ref) {
        die "[ERROR] Missing column '$column' in $file\n"
            unless exists $index{$column};
    }

    my @rows;
    my $line_no = 1;
    while (my $line = <$fh>) {
        $line_no++;
        chomp $line;
        $line =~ s/\r$//;
        next if $line eq '';
        my @values = split /\t/, $line, -1;
        die "[ERROR] Column count mismatch at $file:$line_no (expected "
            . scalar(@header) . ', observed ' . scalar(@values) . ")\n"
            unless @values == @header;
        my %row;
        @row{@header} = @values;
        push @rows, \%row;
    }
    close $fh or die "[ERROR] Failed while reading $file\n";
    return (\@header, \@rows);
}

sub normalize_value {
    my ($value) = @_;
    return 'NA' unless defined $value && $value ne '';
    return $value;
}

sub validate_record {
    my ($r, $source_file, $source) = @_;

    for my $column (qw/SampleID Read_Name Primary_Chrom Split_Chrom DEL_Chrom/) {
        die "[ERROR] Missing $column in $source record from $source_file\n"
            if !defined $r->{$column} || $r->{$column} eq '' || $r->{$column} eq 'NA';
    }

    die "[ERROR] Invalid Flag='$r->{Flag}' in $source record from $source_file\n"
        unless defined $r->{Flag} && $r->{Flag} =~ /^\d+$/ && $r->{Flag} <= 65535;

    for my $column (qw/Primary_Start Primary_End Split_Start Split_End DEL_Start DEL_End/) {
        die "[ERROR] Invalid $column='$r->{$column}' in $source record from $source_file\n"
            unless defined $r->{$column} && $r->{$column} =~ /^\d+$/ && $r->{$column} > 0;
    }

    for my $column (qw/Primary_MAPQ/) {
        die "[ERROR] Invalid $column='$r->{$column}' in $source record from $source_file\n"
            unless defined $r->{$column} && $r->{$column} =~ /^\d+$/ && $r->{$column} <= 255;
    }

    die "[ERROR] Invalid Primary_Strand='$r->{Primary_Strand}' in $source record from $source_file\n"
        unless $r->{Primary_Strand} =~ /^[+-]$/;
    die "[ERROR] Invalid Split_Strand='$r->{Split_Strand}' in $source record from $source_file\n"
        unless $r->{Split_Strand} =~ /^[+-]$/;

    for my $column (qw/Primary_CIGAR/) {
        die "[ERROR] Invalid $column='$r->{$column}' in $source record from $source_file\n"
            unless valid_cigar($r->{$column});
    }

    if ($source eq 'SA') {
        die "[ERROR] Invalid Split_CIGAR='$r->{Split_CIGAR}' in SA record from $source_file\n"
            unless valid_cigar($r->{Split_CIGAR});
        die "[ERROR] Invalid Split_MAPQ='$r->{Split_MAPQ}' in SA record from $source_file\n"
            unless defined $r->{Split_MAPQ} && $r->{Split_MAPQ} =~ /^\d+$/ && $r->{Split_MAPQ} <= 255;
    }
    else {
        die "[ERROR] SoftClip Split_CIGAR and Split_MAPQ must be NA\n"
            unless $r->{Split_CIGAR} eq 'NA' && $r->{Split_MAPQ} eq 'NA';
    }

    die "[ERROR] Invalid coordinate interval in $source record from $source_file\n"
        unless $r->{Primary_End} >= $r->{Primary_Start}
            && $r->{Split_End} >= $r->{Split_Start}
            && $r->{DEL_End} >= $r->{DEL_Start};

    die "[ERROR] Chromosome mismatch in $source record from $source_file: "
        . "Primary=$r->{Primary_Chrom}, Split=$r->{Split_Chrom}, DEL=$r->{DEL_Chrom}\n"
        unless $r->{Primary_Chrom} eq $r->{Split_Chrom}
            && $r->{Primary_Chrom} eq $r->{DEL_Chrom};

    die "[ERROR] Strand mismatch in $source record from $source_file: "
        . "Primary=$r->{Primary_Strand}, Split=$r->{Split_Strand}\n"
        unless $r->{Primary_Strand} eq $r->{Split_Strand};

    my $expected_length = $r->{DEL_End} - $r->{DEL_Start} + 1;
    die "[ERROR] DEL_Length mismatch in $source record from $source_file: "
        . "observed=$r->{DEL_Length}, expected=$expected_length\n"
        unless defined $r->{DEL_Length}
            && $r->{DEL_Length} =~ /^\d+$/
            && $r->{DEL_Length} == $expected_length;

    # The inferred deletion must be the genomic gap between the two alignments.
    my $left_end = $r->{Primary_End} < $r->{Split_End}
        ? $r->{Primary_End} : $r->{Split_End};
    my $right_start = $r->{Primary_Start} > $r->{Split_Start}
        ? $r->{Primary_Start} : $r->{Split_Start};
    die "[ERROR] DEL interval is inconsistent with Primary/Split intervals in $source record from $source_file\n"
        unless $r->{DEL_Start} == $left_end + 1
            && $r->{DEL_End} == $right_start - 1;

    return 1;
}

sub valid_cigar {
    my ($cigar) = @_;
    return 0 unless defined $cigar && $cigar ne '' && $cigar ne 'NA' && $cigar ne '*';
    return $cigar =~ /\A(?:[1-9]\d*[MIDNSHP=X])+\z/ ? 1 : 0;
}

sub add_record {
    my ($record, $columns_ref, $records_ref, $seen_ref, $stats_ref) = @_;

    my @values = map { $record->{$_} } @$columns_ref;
    my $key = join "\x1E", @values;
    if ($seen_ref->{$key}++) {
        $stats_ref->{exact_duplicate_rows}++;
        return;
    }

    push @$records_ref, $record;
}

sub write_tsv {
    my ($file, $columns_ref, $records_ref) = @_;
    my $tmp_file = "$file.tmp.$$";
    unlink $tmp_file if -e $tmp_file;
    open my $fh, '>', $tmp_file
        or die "[ERROR] Cannot write temporary output $tmp_file: $!\n";

    print {$fh} join("\t", @$columns_ref), "\n";
    for my $record (@$records_ref) {
        my @values = map {
            defined $record->{$_} && $record->{$_} ne ''
                ? $record->{$_} : 'NA'
        } @$columns_ref;
        print {$fh} join("\t", @values), "\n";
    }

    close $fh or die "[ERROR] Cannot close temporary output $tmp_file: $!\n";
    rename $tmp_file, $file
        or die "[ERROR] Cannot replace output $file with $tmp_file: $!\n";
}

sub source_order {
    return $_[0] eq 'SA' ? 0 : 1;
}

sub chrom_key {
    my ($chrom) = @_;
    $chrom =~ s/^chr//i;
    return sprintf('%09d', $chrom) if $chrom =~ /^\d+$/;
    return 'X' if uc($chrom) eq 'X';
    return 'Y' if uc($chrom) eq 'Y';
    return 'Z' if uc($chrom) eq 'M' || uc($chrom) eq 'MT';
    return 'ZZ' . $chrom;
}

sub usage {
    return <<'USAGE';
Usage:
  perl bin/MergeSplitReadEvidence.pl \
    --SAInput split_reads.tsv \
    --SoftClipInput softclip_deletion_candidates.tsv \
    --Out split_evidence.tsv

Required input filters:
  SA:       Breakpoint_Status=PASS, Junction_Type=Deletion_Gap,
            Breakpoint_Reason=Valid_Deletion_Gap
  SoftClip: Candidate_Status=Unique

The output is read-level evidence only; no clustering is performed.
USAGE
}
