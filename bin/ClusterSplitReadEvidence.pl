#!/usr/bin/env perl
use strict;
use warnings;
use Getopt::Long qw(GetOptions Configure);
Configure(qw(no_ignore_case no_auto_abbrev));
use File::Basename qw(dirname);
use File::Path qw(make_path);
use Cwd qw(abs_path);

# Cluster merged SA split-read and SoftClip-rescue deletion evidence.
# Reads are assigned to mutually exclusive support classes. SA has priority:
# a read with any SA record is counted as SA-supported, even if it also has
# SoftClip evidence. SoftClip-supported reads have no SA record.

my ($config, $input, $clusters_out, $help);
GetOptions(
    'Config=s'      => \$config,
    'Input=s'       => \$input,
    'ClustersOut=s' => \$clusters_out,
    'Help'          => \$help,
) or die usage();

if ($help) {
    print usage();
    exit 0;
}

die usage() unless defined $config && defined $input && defined $clusters_out;

$config = abs_path($config) if -e $config;
$input  = abs_path($input)  if -e $input;

die "[ERROR] Config file not found: $config\n"
    unless defined $config && -s $config;
die "[ERROR] Input file not found: $input\n"
    unless defined $input && -s $input;
die "[ERROR] Config and input paths must be absolute\n"
    unless $config =~ m{^/} && $input =~ m{^/};
die "[ERROR] Output path must be absolute\n"
    unless $clusters_out =~ m{^/};
die "[ERROR] Input and output paths must be different\n"
    if $input eq $clusters_out;

make_path(dirname($clusters_out)) unless -d dirname($clusters_out);

my %conf = read_config($config);
my ($cluster_window, $window_key) = config_value(
    \%conf, 'SPLIT_EVIDENCE_CLUSTER_WINDOW', 'SA_SPLIT_CLUSTER_WINDOW'
);
my ($min_support_reads, $support_key) = config_value(
    \%conf, 'SPLIT_EVIDENCE_MIN_SUPPORT_READS', 'SA_SPLIT_MIN_SUPPORT_READS'
);

validate_nonnegative_integer($window_key, $cluster_window);
validate_positive_integer($support_key, $min_support_reads);

if ($window_key eq 'SA_SPLIT_CLUSTER_WINDOW'
    || $support_key eq 'SA_SPLIT_MIN_SUPPORT_READS') {
    print STDERR "[WARN] Legacy SA-specific clustering configuration detected. ",
        "Consider renaming to SPLIT_EVIDENCE_CLUSTER_WINDOW and ",
        "SPLIT_EVIDENCE_MIN_SUPPORT_READS.\n";
}

my ($records_ref, $input_count) = read_evidence($input);
my $cluster_records_ref = remove_paired_softclip_evidence(
    $records_ref, $cluster_window
);
my @clusters = cluster_records($cluster_records_ref, $cluster_window);

for my $cluster (@clusters) {
    $cluster->{Cluster_Status} =
        $cluster->{Support_Reads} >= $min_support_reads ? 'Pass' : 'LowSupport';
}

write_clusters($clusters_out, \@clusters);

my $pass_count = scalar grep { $_->{Cluster_Status} eq 'Pass' } @clusters;
my $low_count  = scalar grep { $_->{Cluster_Status} eq 'LowSupport' } @clusters;

print STDERR "[INFO] Input evidence records : $input_count\n";
print STDERR "[INFO] Valid evidence records : ", scalar(@$records_ref), "\n";
print STDERR "[INFO] Clustering records     : ", scalar(@$cluster_records_ref), "\n";
print STDERR "[INFO] Paired SoftClip rows removed by SA priority: ",
    scalar(@$records_ref) - scalar(@$cluster_records_ref), "\n";
print STDERR "[INFO] Unique read names      : ",
    scalar(keys %{ { map { $_->{SampleID} . "\t" . $_->{Read_Name} => 1 } @$records_ref } }), "\n";
print STDERR "[INFO] Clusters               : ", scalar(@clusters), "\n";
print STDERR "[INFO] PASS clusters          : $pass_count\n";
print STDERR "[INFO] LowSupport clusters    : $low_count\n";
print STDERR "[INFO] Cluster output         : $clusters_out\n";
exit 0;

# ------------------------------------------------------------------
# Input reader and validation
# ------------------------------------------------------------------

sub read_evidence {
    my ($file) = @_;
    open my $fh, '<', $file or die "[ERROR] Cannot read $file: $!\n";

    my $header_line = <$fh>;
    die "[ERROR] Empty split-evidence file: $file\n" unless defined $header_line;
    chomp $header_line;
    $header_line =~ s/\r$//;

    my @header = split /\t/, $header_line, -1;
    my %index;
    for my $i (0 .. $#header) {
        die "[ERROR] Empty input column name in $file\n" if $header[$i] eq '';
        die "[ERROR] Duplicate input column '$header[$i]' in $file\n"
            if exists $index{$header[$i]};
        $index{$header[$i]} = $i;
    }

    for my $column (qw/
        SampleID Read_Name Evidence_Source
        Primary_Chrom Split_Chrom DEL_Chrom DEL_Start DEL_End DEL_Length
    /) {
        die "[ERROR] Missing column '$column' in $file\n"
            unless exists $index{$column};
    }

    my @records;
    my $input_count = 0;
    my $line_no = 1;

    while (my $line = <$fh>) {
        $line_no++;
        chomp $line;
        $line =~ s/\r$//;
        next if $line eq '';
        $input_count++;

        my @values = split /\t/, $line, -1;
        die "[ERROR] Column count mismatch at $file:$line_no (expected "
            . scalar(@header) . ", observed " . scalar(@values) . ")\n"
            unless @values == @header;

        my %record;
        @record{@header} = @values;

        for my $field (qw/SampleID Read_Name Evidence_Source Primary_Chrom Split_Chrom DEL_Chrom/) {
            die "[ERROR] Missing or NA value for '$field' at $file:$line_no\n"
                unless defined $record{$field}
                    && $record{$field} ne ''
                    && $record{$field} ne 'NA';
        }

        die "[ERROR] Unsupported Evidence_Source '$record{Evidence_Source}' at $file:$line_no\n"
            unless $record{Evidence_Source} eq 'SA'
                || $record{Evidence_Source} eq 'SoftClip';

        for my $chrom_field (qw/Primary_Chrom Split_Chrom/) {
            die "[ERROR] Chromosome mismatch at $file:$line_no: "
                . "$chrom_field=$record{$chrom_field}, DEL_Chrom=$record{DEL_Chrom}\n"
                unless normalize_chromosome($record{$chrom_field})
                    eq normalize_chromosome($record{DEL_Chrom});
        }

        my ($start, $end, $length) = @record{qw/DEL_Start DEL_End DEL_Length/};
        die "[ERROR] Invalid deletion interval at $file:$line_no\n"
            unless is_positive_integer($start)
                && is_positive_integer($end)
                && $end >= $start
                && is_positive_integer($length)
                && $length == $end - $start + 1;

        push @records, {
            SampleID      => $record{SampleID},
            Read_Name     => $record{Read_Name},
            Evidence_Source => $record{Evidence_Source},
            Chrom         => $record{DEL_Chrom},
            Start         => 0 + $start,
            End           => 0 + $end,
            Size_bp       => 0 + $length,
        };
    }

    close $fh or die "[ERROR] Failed while reading $file\n";

    @records = sort {
        $a->{SampleID} cmp $b->{SampleID}
            || chrom_key($a->{Chrom}) cmp chrom_key($b->{Chrom})
            || $a->{Start} <=> $b->{Start}
            || $a->{End} <=> $b->{End}
            || $a->{Read_Name} cmp $b->{Read_Name}
            || $a->{Evidence_Source} cmp $b->{Evidence_Source}
    } @records;

    return (\@records, $input_count);
}

# ------------------------------------------------------------------
# Remove paired SoftClip evidence when the same read has nearby SA evidence
# ------------------------------------------------------------------

sub remove_paired_softclip_evidence {
    my ($records_ref, $window) = @_;

    my %by_read;
    for my $record (@$records_ref) {
        my $key = join("\t", $record->{SampleID}, $record->{Read_Name}, $record->{Chrom});
        push @{ $by_read{$key} }, $record;
    }

    my @selected;
    for my $key (sort keys %by_read) {
        my @records = @{ $by_read{$key} };
        my @sa = grep { $_->{Evidence_Source} eq 'SA' } @records;
        my @softclip = grep { $_->{Evidence_Source} eq 'SoftClip' } @records;

        if (!@sa) {
            push @selected, @softclip;
            next;
        }

        # Retain SA records. A SoftClip record from the same read is treated
        # as corroborating evidence, not an additional clustering observation,
        # when both DEL breakpoints fall within the configured cluster window.
        push @selected, @sa;
        for my $soft (@softclip) {
            my $paired = grep {
                abs($soft->{Start} - $_->{Start}) <= $window
                    && abs($soft->{End} - $_->{End}) <= $window
            } @sa;
            push @selected, $soft unless $paired;
        }
    }

    @selected = sort {
        $a->{SampleID} cmp $b->{SampleID}
            || chrom_key($a->{Chrom}) cmp chrom_key($b->{Chrom})
            || $a->{Start} <=> $b->{Start}
            || $a->{End} <=> $b->{End}
            || $a->{Read_Name} cmp $b->{Read_Name}
            || $a->{Evidence_Source} cmp $b->{Evidence_Source}
    } @selected;

    return \@selected;
}

# ------------------------------------------------------------------
# Clustering
# ------------------------------------------------------------------

sub cluster_records {
    my ($records_ref, $window) = @_;
    return () unless @$records_ref;

    my (@clusters, @current);
    for my $record (@$records_ref) {
        if (!@current) {
            @current = ($record);
            next;
        }

        my $current_sample = $current[0]{SampleID};
        my $current_chrom  = $current[0]{Chrom};

        if ($record->{SampleID} ne $current_sample
            || $record->{Chrom} ne $current_chrom) {
            push @clusters, build_cluster(\@current);
            @current = ($record);
            next;
        }

        my $median_start = median_int(map { $_->{Start} } @current);
        my $median_end   = median_int(map { $_->{End} } @current);

        # Both deletion breakpoints must be close to the current cluster
        # medians. This prevents grouping events based on only one boundary.
        if (abs($record->{Start} - $median_start) <= $window
            && abs($record->{End} - $median_end) <= $window) {
            push @current, $record;
        }
        else {
            push @clusters, build_cluster(\@current);
            @current = ($record);
        }
    }

    push @clusters, build_cluster(\@current) if @current;

    for my $i (0 .. $#clusters) {
        $clusters[$i]{Cluster_ID} = sprintf('SR_CLUSTER_%06d', $i + 1);
    }

    return @clusters;
}

sub build_cluster {
    my ($records_ref) = @_;

    # Build one representative per Read_Name before calculating cluster
    # coordinates and size statistics. If a read has both SA and SoftClip
    # evidence in this cluster, SA takes priority. This prevents the same
    # read from contributing twice to ranges, means, or size distributions.
    my %records_by_read;
    for my $record (@$records_ref) {
        push @{ $records_by_read{$record->{Read_Name}} }, $record;
    }

    my (@representatives, %sa_reads, %softclip_reads);
    for my $read_name (sort keys %records_by_read) {
        my @read_records = @{ $records_by_read{$read_name} };
        my @sa_records = grep {
            $_->{Evidence_Source} eq 'SA'
        } @read_records;
        my @selected_records = @sa_records
            ? @sa_records
            : grep { $_->{Evidence_Source} eq 'SoftClip' } @read_records;

        next unless @selected_records;

        # Usually there is one selected record per read and source. If a
        # read has multiple records of the selected source in this cluster,
        # use their medians to create a single read-level representative.
        my $representative = {
            Read_Name => $read_name,
            Source    => @sa_records ? 'SA' : 'SoftClip',
            Start     => median_int(map { $_->{Start} } @selected_records),
            End       => median_int(map { $_->{End} } @selected_records),
            Size_bp   => median_int(map { $_->{Size_bp} } @selected_records),
        };
        push @representatives, $representative;

        if (@sa_records) {
            $sa_reads{$read_name} = 1;
        }
        else {
            $softclip_reads{$read_name} = 1;
        }
    }

    my @starts = map { $_->{Start} } @representatives;
    my @ends   = map { $_->{End} } @representatives;
    my @sizes  = map { $_->{Size_bp} } @representatives;

    # The support classes are mutually exclusive: SA takes priority.
    my $support_sa_reads = scalar keys %sa_reads;
    my $support_softclip_reads = scalar keys %softclip_reads;
    my $support_reads = scalar @representatives;

    return {
        SampleID               => $records_ref->[0]{SampleID},
        Chrom                  => $records_ref->[0]{Chrom},
        Start                  => median_int(@starts),
        End                    => median_int(@ends),
        Support_Reads          => $support_reads,
        Support_SA_Reads       => $support_sa_reads,
        Support_SoftClip_Reads => $support_softclip_reads,
        Start_Min              => min_num(@starts),
        Start_Max              => max_num(@starts),
        End_Min                => min_num(@ends),
        End_Max                => max_num(@ends),
        Mean_Size_bp           => mean_num(@sizes),
        Size_Min               => min_num(@sizes),
        Size_Max               => max_num(@sizes),
    };
}

# ------------------------------------------------------------------
# Output
# ------------------------------------------------------------------

sub write_clusters {
    my ($file, $clusters_ref) = @_;
    my $tmp_file = "$file.tmp.$$";
    unlink $tmp_file if -e $tmp_file;

    open my $fh, '>', $tmp_file
        or die "[ERROR] Cannot write $tmp_file: $!\n";

    my @header = qw(
        SampleID Cluster_ID Chrom Start End Size_bp
        Support_Reads Support_SA_Reads Support_SoftClip_Reads
        Start_Range End_Range Mean_Size_bp Size_Range_bp Cluster_Status
    );
    print {$fh} join("\t", @header), "\n";

    for my $cluster (@$clusters_ref) {
        my @values = (
            $cluster->{SampleID},
            $cluster->{Cluster_ID},
            $cluster->{Chrom},
            $cluster->{Start},
            $cluster->{End},
            $cluster->{End} - $cluster->{Start} + 1,
            $cluster->{Support_Reads},
            $cluster->{Support_SA_Reads},
            $cluster->{Support_SoftClip_Reads},
            $cluster->{Start_Min} . '-' . $cluster->{Start_Max},
            $cluster->{End_Min} . '-' . $cluster->{End_Max},
            sprintf('%.2f', $cluster->{Mean_Size_bp}),
            $cluster->{Size_Min} . '-' . $cluster->{Size_Max},
            $cluster->{Cluster_Status},
        );
        print {$fh} join("\t", @values), "\n";
    }

    close $fh or die "[ERROR] Cannot close $tmp_file: $!\n";
    rename $tmp_file, $file
        or die "[ERROR] Cannot replace cluster output $file: $!\n";
}

# ------------------------------------------------------------------
# Configuration and utility helpers
# ------------------------------------------------------------------

sub read_config {
    my ($file) = @_;
    my %config;
    open my $fh, '<', $file or die "[ERROR] Cannot read $file: $!\n";

    while (my $line = <$fh>) {
        chomp $line;
        $line =~ s/\r$//;
        next if $line =~ /^\s*(?:#|$)/;
        $line =~ s/\s+#.*$//;
        next unless $line =~ /^\s*([^=\s]+)\s*=\s*(.*?)\s*$/;
        die "[ERROR] Duplicate config key $1\n" if exists $config{$1};
        $config{$1} = $2;
    }

    close $fh or die "[ERROR] Failed while reading config $file\n";
    return %config;
}

sub config_value {
    my ($config_ref, $preferred, $legacy) = @_;
    return ($config_ref->{$preferred}, $preferred)
        if defined $config_ref->{$preferred} && $config_ref->{$preferred} ne '';
    return ($config_ref->{$legacy}, $legacy)
        if defined $config_ref->{$legacy} && $config_ref->{$legacy} ne '';
    die "[ERROR] Missing config $preferred\n";
}

sub validate_positive_integer {
    my ($name, $value) = @_;
    die "[ERROR] $name must be a positive integer\n"
        unless defined $value && $value =~ /^\d+$/ && $value > 0;
}

sub validate_nonnegative_integer {
    my ($name, $value) = @_;
    die "[ERROR] $name must be a non-negative integer\n"
        unless defined $value && $value =~ /^\d+$/;
}

sub is_positive_integer {
    return defined $_[0] && $_[0] =~ /^\d+$/ && $_[0] > 0;
}

sub median_int {
    my @values = sort { $a <=> $b } @_;
    return 0 unless @values;
    return int($values[int(@values / 2)] + 0.5) if @values % 2;
    return int(($values[@values / 2 - 1] + $values[@values / 2]) / 2 + 0.5);
}

sub mean_num {
    my @values = @_;
    return 0 unless @values;
    my $sum = 0;
    $sum += $_ for @values;
    return $sum / @values;
}

sub min_num {
    my @values = @_;
    return 0 unless @values;
    my $minimum = $values[0];
    for my $value (@values) {
        $minimum = $value if $value < $minimum;
    }
    return $minimum;
}

sub max_num {
    my @values = @_;
    return 0 unless @values;
    my $maximum = $values[0];
    for my $value (@values) {
        $maximum = $value if $value > $maximum;
    }
    return $maximum;
}

sub chrom_key {
    my ($chrom) = @_;
    $chrom =~ s/^chr//i;
    return sprintf('%09d', $chrom) if $chrom =~ /^\d+$/;
    return 'X' if uc($chrom) eq 'X';
    return 'Y' if uc($chrom) eq 'Y';
    return 'Z' . uc($chrom);
}

sub normalize_chromosome {
    my ($chrom) = @_;
    $chrom =~ s/^chr//i;
    return uc($chrom);
}

sub usage {
    return "Usage: perl ClusterSplitReadEvidence.pl --Config CONF --Input split_evidence.tsv --ClustersOut split_clusters.tsv\n";
}
