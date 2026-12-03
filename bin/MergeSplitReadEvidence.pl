#!/usr/bin/env perl
use strict;
use warnings;

use Getopt::Long qw(GetOptions Configure);
use File::Basename qw(dirname basename);
use File::Path qw(make_path);
use Cwd qw(abs_path);

Configure(qw(no_ignore_case no_auto_abbrev));

# Merge valid SA split-read and SoftClip-rescue deletion records into a
# standardized read-level evidence table. This script does not cluster.

my ($sa_input, $softclip_input, $out, $help);
GetOptions(
    'SAInput=s'       => \$sa_input,
    'SoftClipInput=s' => \$softclip_input,
    'Out=s'           => \$out,
    'Help'            => \$help,
) or die usage();

if ($help) {
    print usage();
    exit 0;
}

die usage() unless defined $sa_input && defined $softclip_input && defined $out;

$sa_input       = resolve_input($sa_input, 'SA input');
$softclip_input = resolve_input($softclip_input, 'SoftClip input');

die "[ERROR] SA input and SoftClip input must be different files\n"
    if $sa_input eq $softclip_input;

die "[ERROR] Output path must be absolute: $out\n" unless $out =~ m{^/};

my $out_dir = dirname($out);
make_path($out_dir) unless -d $out_dir;
my $out_dir_abs = abs_path($out_dir);
die "[ERROR] Cannot resolve output directory: $out_dir\n"
    unless defined $out_dir_abs && -d $out_dir_abs;
$out = "$out_dir_abs/" . basename($out);

for my $input ($sa_input, $softclip_input) {
    die "[ERROR] Output file must differ from input file: $input\n"
        if $out eq $input;
}

# Keep the existing output schema unchanged. MultiHit status is used only
# for input filtering and summary statistics, not added to the output TSV.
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

# The workflow processes one sample at a time. Validate every input row,
# including rows that will later be filtered, to prevent silent mixing.
my %sample_ids;
for my $row (@$sa_rows, @$soft_rows) {
    my $sample = normalize_value($row->{SampleID});
    die "[ERROR] Missing SampleID in input row at $row->{__LINE__}\n"
        if $sample eq 'NA';
    $sample_ids{$sample} = 1;
}
die "[ERROR] Input files contain more than one SampleID: "
    . join(', ', sort keys %sample_ids) . "\n"
    if keys(%sample_ids) > 1;

my (@records, %seen_exact);
my %stats = (
    sa_input_rows          => scalar(@$sa_rows),
    sa_filtered_rows       => 0,
    sa_accepted_rows       => 0,
    softclip_input_rows    => scalar(@$soft_rows),
    softclip_filtered_rows => 0,
    softclip_accepted_rows => 0,
    softclip_unique_rows   => 0,
    softclip_multihit_rows => 0,
    exact_duplicate_rows   => 0,
);
my (%sa_filtered_status, %softclip_filtered_status);

# ----------------------------------------------------------------------
# SA split-read records
# Current IdentifyIntragenicDeletions.pl assigns PASS to valid deletion gaps
# and Filtered to records that do not represent a valid deletion.
# ----------------------------------------------------------------------
for my $row (@$sa_rows) {
    my $status = normalize_value($row->{Breakpoint_Status});
    unless ($status eq 'PASS') {
        $stats{sa_filtered_rows}++;
        $sa_filtered_status{$status}++;
        next;
    }

    my $junction = normalize_value($row->{Junction_Type});
    my $reason   = normalize_value($row->{Breakpoint_Reason});
    die "[ERROR] Invalid PASS SA record at $sa_input:$row->{__LINE__}: "
        . "Junction_Type=$junction, Breakpoint_Reason=$reason\n"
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

    validate_record(\%record, $sa_input, $row->{__LINE__}, 'SA');
    if (add_record(\%record, \@OUTPUT_COLUMNS, \@records, \%seen_exact)) {
        $stats{sa_accepted_rows}++;
    }
    else {
        $stats{exact_duplicate_rows}++;
    }
}

# ----------------------------------------------------------------------
# SoftClip-rescue records
# Keep both Unique and MultiHit. Each MultiHit row represents a distinct
# valid candidate hit for the same read and must remain a separate record.
# ----------------------------------------------------------------------
for my $row (@$soft_rows) {
    my $status = normalize_value($row->{Candidate_Status});
    unless ($status eq 'Unique' || $status eq 'MultiHit') {
        $stats{softclip_filtered_rows}++;
        $softclip_filtered_status{$status}++;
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

    validate_record(\%record, $softclip_input, $row->{__LINE__}, 'SoftClip');

    if (add_record(\%record, \@OUTPUT_COLUMNS, \@records, \%seen_exact)) {
        $stats{softclip_accepted_rows}++;
        if ($status eq 'Unique') {
            $stats{softclip_unique_rows}++;
        }
        else {
            $stats{softclip_multihit_rows}++;
        }
    }
    else {
        $stats{exact_duplicate_rows}++;
    }
}

# Stable natural chromosome and coordinate ordering. Records sharing a
# Read_Name are intentionally not collapsed unless every output field is
# identical (exact duplicate).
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

my (%unique_reads, %sa_reads, %softclip_reads, %multihit_reads);
for my $record (@records) {
    my $read_key = join "\x1E", $record->{SampleID}, $record->{Read_Name};
    $unique_reads{$read_key} = 1;
    if ($record->{Evidence_Source} eq 'SA') {
        $sa_reads{$read_key} = 1;
    }
    elsif ($record->{Evidence_Source} eq 'SoftClip') {
        $softclip_reads{$read_key} = 1;
    }
}
for my $row (@$soft_rows) {
    next unless normalize_value($row->{Candidate_Status}) eq 'MultiHit';
    my $read_key = join "\x1E", normalize_value($row->{SampleID}), normalize_value($row->{Read_Name});
    $multihit_reads{$read_key} = 1;
}
my $shared_reads = scalar grep { exists $softclip_reads{$_} } keys %sa_reads;

for my $key (qw/
    sa_input_rows sa_filtered_rows sa_accepted_rows
    softclip_input_rows softclip_filtered_rows softclip_accepted_rows
    softclip_unique_rows softclip_multihit_rows exact_duplicate_rows
/) {
    print STDERR "[INFO] $key: $stats{$key}\n";
}

for my $status (sort keys %sa_filtered_status) {
    print STDERR "[INFO] SA filtered status '$status': $sa_filtered_status{$status}\n";
}
for my $status (sort keys %softclip_filtered_status) {
    print STDERR "[INFO] SoftClip filtered status '$status': $softclip_filtered_status{$status}\n";
}

print STDERR "[INFO] Output records          : " . scalar(@records) . "\n";
print STDERR "[INFO] Unique reads            : " . scalar(keys %unique_reads) . "\n";
print STDERR "[INFO] SA unique reads         : " . scalar(keys %sa_reads) . "\n";
print STDERR "[INFO] SoftClip unique reads   : " . scalar(keys %softclip_reads) . "\n";
print STDERR "[INFO] SoftClip MultiHit reads : " . scalar(keys %multihit_reads) . "\n";
print STDERR "[INFO] Shared SA/SoftClip reads: $shared_reads\n";
print STDERR "[INFO] Output file             : $out\n";
exit 0;

# ======================================================================
# Subroutines
# ======================================================================

sub resolve_input {
    my ($path, $label) = @_;
    my $resolved = abs_path($path);
    die "[ERROR] $label not found or empty: $path\n"
        unless defined $resolved && -f $resolved && -s $resolved && -r $resolved;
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
    $header[0] =~ s/^\xEF\xBB\xBF// if @header;

    my %index;
    for my $i (0 .. $#header) {
        $header[$i] =~ s/^\s+|\s+$//g;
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
        @row{@header} = map { normalize_value($_) } @values;
        $row{__LINE__} = $line_no;
        push @rows, \%row;
    }

    close $fh or die "[ERROR] Failed while reading $file\n";
    return (\@header, \@rows);
}

sub normalize_value {
    my ($value) = @_;
    return 'NA' unless defined $value;
    $value =~ s/^\s+|\s+$//g;
    return $value eq '' ? 'NA' : $value;
}

sub validate_record {
    my ($r, $source_file, $line_no, $source) = @_;
    my $where = "$source_file line $line_no";

    for my $column (qw/SampleID Read_Name Primary_Chrom Split_Chrom DEL_Chrom/) {
        die "[ERROR] Missing $column in $source record at $where\n"
            if !defined $r->{$column} || $r->{$column} eq '' || $r->{$column} eq 'NA';
    }

    die "[ERROR] Invalid Flag='$r->{Flag}' in $source record at $where\n"
        unless is_integer($r->{Flag}) && $r->{Flag} <= 65535;

    for my $column (qw/Primary_Start Primary_End Split_Start Split_End DEL_Start DEL_End/) {
        die "[ERROR] Invalid $column='$r->{$column}' in $source record at $where\n"
            unless is_positive_integer($r->{$column});
    }

    die "[ERROR] Invalid Primary_MAPQ='$r->{Primary_MAPQ}' in $source record at $where\n"
        unless is_nonnegative_integer($r->{Primary_MAPQ}) && $r->{Primary_MAPQ} <= 255;

    for my $column (qw/Primary_Strand Split_Strand/) {
        die "[ERROR] Invalid $column='$r->{$column}' in $source record at $where\n"
            unless defined $r->{$column} && $r->{$column} =~ /^[+-]$/;
    }

    die "[ERROR] Invalid Primary_CIGAR='$r->{Primary_CIGAR}' in $source record at $where\n"
        unless valid_cigar($r->{Primary_CIGAR});

    if ($source eq 'SA') {
        die "[ERROR] Invalid Split_CIGAR='$r->{Split_CIGAR}' in SA record at $where\n"
            unless valid_cigar($r->{Split_CIGAR});
        die "[ERROR] Invalid Split_MAPQ='$r->{Split_MAPQ}' in SA record at $where\n"
            unless is_nonnegative_integer($r->{Split_MAPQ}) && $r->{Split_MAPQ} <= 255;
    }
    else {
        die "[ERROR] SoftClip Split_CIGAR and Split_MAPQ must be NA at $where\n"
            unless $r->{Split_CIGAR} eq 'NA' && $r->{Split_MAPQ} eq 'NA';
    }

    die "[ERROR] Invalid coordinate interval in $source record at $where\n"
        unless $r->{Primary_End} >= $r->{Primary_Start}
            && $r->{Split_End} >= $r->{Split_Start}
            && $r->{DEL_End} >= $r->{DEL_Start};

    die "[ERROR] Chromosome mismatch in $source record at $where: "
        . "Primary=$r->{Primary_Chrom}, Split=$r->{Split_Chrom}, DEL=$r->{DEL_Chrom}\n"
        unless normalize_chromosome($r->{Primary_Chrom})
                eq normalize_chromosome($r->{Split_Chrom})
            && normalize_chromosome($r->{Primary_Chrom})
                eq normalize_chromosome($r->{DEL_Chrom});

    die "[ERROR] Strand mismatch in $source record at $where: "
        . "Primary=$r->{Primary_Strand}, Split=$r->{Split_Strand}\n"
        unless $r->{Primary_Strand} eq $r->{Split_Strand};

    my $expected_length = $r->{DEL_End} - $r->{DEL_Start} + 1;
    die "[ERROR] DEL_Length mismatch in $source record at $where: "
        . "observed=$r->{DEL_Length}, expected=$expected_length\n"
        unless is_positive_integer($r->{DEL_Length})
            && $r->{DEL_Length} == $expected_length;

    # The deletion interval must be exactly the genomic gap between the
    # primary and split/hit alignments, independent of their query order.
    my $left_end = $r->{Primary_End} < $r->{Split_End}
        ? $r->{Primary_End} : $r->{Split_End};
    my $right_start = $r->{Primary_Start} > $r->{Split_Start}
        ? $r->{Primary_Start} : $r->{Split_Start};

    die "[ERROR] DEL interval is inconsistent with Primary/Split intervals "
        . "in $source record at $where\n"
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
    my ($record, $columns_ref, $records_ref, $seen_ref) = @_;
    my @values = map { clean_value($record->{$_}) } @$columns_ref;
    my $key = join "\x1E", @values;
    return 0 if $seen_ref->{$key}++;
    push @$records_ref, $record;
    return 1;
}

sub write_tsv {
    my ($file, $columns_ref, $records_ref) = @_;
    my $tmp_file = "$file.tmp.$$";
    unlink $tmp_file if -e $tmp_file;

    open my $fh, '>', $tmp_file
        or die "[ERROR] Cannot write temporary output $tmp_file: $!\n";

    print {$fh} join("\t", @$columns_ref), "\n";
    for my $record (@$records_ref) {
        print {$fh} join("\t", map { clean_value($record->{$_}) } @$columns_ref), "\n";
    }

    close $fh or die "[ERROR] Cannot close temporary output $tmp_file: $!\n";
    rename $tmp_file, $file
        or die "[ERROR] Cannot replace output $file with $tmp_file: $!\n";
}

sub clean_value {
    my ($value) = @_;
    return 'NA' unless defined $value && $value ne '';
    $value =~ s/[\t\r\n]/ /g;
    return $value;
}

sub is_integer {
    return defined $_[0] && $_[0] =~ /^\d+$/;
}

sub is_nonnegative_integer {
    return is_integer($_[0]);
}

sub is_positive_integer {
    return is_integer($_[0]) && $_[0] > 0;
}

sub normalize_chromosome {
    my ($chrom) = @_;
    $chrom = uc($chrom);
    $chrom =~ s/^CHR//;
    return $chrom;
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
    return 'ZZ' . uc($chrom);
}

sub usage {
    return <<'USAGE';
Usage:
  perl bin/MergeSplitReadEvidence.pl \
    --SAInput split_reads.tsv \
    --SoftClipInput softclip_deletion_candidates.tsv \
    --Out split_evidence.tsv

Input filters:
  SA:       Breakpoint_Status=PASS, Junction_Type=Deletion_Gap,
            Breakpoint_Reason=Valid_Deletion_Gap
  SoftClip: Candidate_Status=Unique or MultiHit

Output:
  Uses the existing split-evidence columns without adding fields.
  MultiHit candidate records are retained separately. Exact duplicate
  output records are removed. No clustering is performed.
USAGE
}
