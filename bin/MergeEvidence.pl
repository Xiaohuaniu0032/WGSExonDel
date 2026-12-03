#!/usr/bin/env perl
use strict;
use warnings;
use Getopt::Long qw(GetOptions Configure);
Configure(qw(no_ignore_case no_auto_abbrev));
use File::Basename qw(dirname basename);
use File::Path qw(make_path);

my %opt = (min_overlap => 0.90);

GetOptions(
    'Sample=s'                  => \$opt{sample},
    'Depth=s'                   => \$opt{depth},
    'Split=s'                   => \$opt{split},
    'Discordant=s'              => \$opt{discordant},
    'DepthCandidatesOut=s'      => \$opt{depth_out},
    'SplitCandidatesOut=s'      => \$opt{split_out},
    'DiscordantCandidatesOut=s' => \$opt{discordant_out},
    'Out=s'                     => \$opt{out},
    'MinOverlap=f'              => \$opt{min_overlap},
    'Help'                      => \$opt{help},
) or die usage();

if ($opt{help}) {
    print usage();
    exit 0;
}

for my $key (qw/sample depth split discordant depth_out split_out discordant_out out/) {
    die "[ERROR] Missing required option: $key\n" . usage()
        unless defined $opt{$key} && $opt{$key} ne '';
}

die "[ERROR] MinOverlap must be greater than 0 and no greater than 1\n"
    unless $opt{min_overlap} > 0 && $opt{min_overlap} <= 1;
die "[ERROR] Invalid Sample ID: $opt{sample}\n"
    unless $opt{sample} =~ /^[A-Za-z0-9_.-]+$/;

for my $key (qw/depth split discordant/) {
    die "[ERROR] Input file not found or empty: $opt{$key}\n"
        unless -s $opt{$key};
}

my %input_paths = map { $opt{$_} => 1 } qw/depth split discordant/;
my %output_paths;

for my $key (qw/depth_out split_out discordant_out out/) {
    my $path = $opt{$key};

    die "[ERROR] Output path must be absolute: $path\n"
        unless $path =~ m{^/};
    die "[ERROR] Duplicate output path: $path\n"
        if $output_paths{$path}++;
    die "[ERROR] Output path must not overwrite an input file: $path\n"
        if $input_paths{$path};

    make_path(dirname($path)) unless -d dirname($path);
}

log_msg("Preparing evidence candidates for $opt{sample}");

my @depth_records = read_depth_records($opt{depth}, $opt{sample});
my @split_records = read_split_records($opt{split}, $opt{sample});
my @discordant_records = read_discordant_records(
    $opt{discordant}, $opt{sample}
);

@depth_records = sort { interval_sort($a, $b) } @depth_records;
@split_records = sort { interval_sort($a, $b) } @split_records;
@discordant_records = sort { interval_sort($a, $b) } @discordant_records;

assign_candidate_ids(\@depth_records, 'DEPTH');
assign_candidate_ids(\@split_records, 'SPLIT');
assign_candidate_ids(\@discordant_records, 'DISCORDANT');

my %depth_by_chrom = index_by_chromosome(@depth_records);
my %discordant_by_chrom = index_by_chromosome(@discordant_records);
my @merged_candidates;

# Keep the existing split-centered integration strategy and Evidence_Level
# definition unchanged. Each PASS split cluster is one candidate.
for my $split (@split_records) {
    my ($chrom, $start, $end) = @{$split}{qw/Chrom Start End/};
    my $candidate_length = interval_length($start, $end);

    die "[ERROR] Invalid split candidate interval: $chrom:$start-$end\n"
        unless $candidate_length > 0;

    # Depth support is based on the union of overlapping CUSUM DEL intervals.
    my @depth_hits = grep {
        overlap_length($start, $end, $_->{Start}, $_->{End}) > 0
    } records_for_chromosome(\%depth_by_chrom, $chrom);

    my ($depth_covered_bases, $depth_coverage_fraction) =
        covered_bases_by_union(\@depth_hits, $start, $end);

    my $depth_support =
        $depth_coverage_fraction >= $opt{min_overlap} ? 1 : 0;

    # Discordant support retains the existing interval-overlap rule:
    # an individual discordant cluster must cover at least MinOverlap
    # of the split candidate interval.
    my @discordant_overlaps = grep {
        overlap_length($start, $end, $_->{Start}, $_->{End}) > 0
    } records_for_chromosome(\%discordant_by_chrom, $chrom);

    my (@discordant_hits, $best_discordant_fraction);
    $best_discordant_fraction = 0;

    for my $discordant (@discordant_overlaps) {
        my $overlap_bases = overlap_length(
            $start, $end, $discordant->{Start}, $discordant->{End}
        );
        my $overlap_fraction = $overlap_bases / $candidate_length;

        $best_discordant_fraction = $overlap_fraction
            if $overlap_fraction > $best_discordant_fraction;

        push @discordant_hits, $discordant
            if $overlap_fraction >= $opt{min_overlap};
    }

    my $discordant_support = @discordant_hits ? 1 : 0;

    # Do not change the established Evidence_Level rule.
    my $evidence_level = $depth_support
        ? ($discordant_support ? 'High' : 'Moderate')
        : 'Low';

    my @evidence_types = ('Split');
    push @evidence_types, 'Depth' if $depth_support;
    push @evidence_types, 'Discordant' if $discordant_support;

    my $discordant_pairs = sum_unique_source_values(
        \@discordant_hits,
        'Support_Pairs'
    );

    my $median_insert_size = join_unique_values(
        map { metadata_value($_, 'Median_Insert_Size') } @discordant_hits
    );

    push @merged_candidates, {
        SampleID                    => $opt{sample},
        Candidate_ID                => sprintf(
            'CANDIDATE_%06d', scalar(@merged_candidates) + 1
        ),
        Split_Cluster_ID            => $split->{Source_ID},
        Chrom                       => $chrom,
        Start                       => $start,
        End                         => $end,
        Size_bp                     => $candidate_length,
        Split_Reads                 => $split->{Support_Reads},
        Depth_Support               => $depth_support ? 'Yes' : 'No',
        Depth_Covered_Bases         => $depth_covered_bases,
        Depth_Coverage_Fraction     => sprintf('%.4f', $depth_coverage_fraction),
        Depth_Candidate_Count       => scalar(@depth_hits),
        Discordant_Support          => $discordant_support ? 'Yes' : 'No',
        Discordant_Pairs            => $discordant_pairs,
        Discordant_Overlap_Fraction => sprintf(
            '%.4f', $best_discordant_fraction
        ),
        Discordant_Cluster_Count    => scalar(@discordant_hits),
        Median_Insert_Size          => $median_insert_size,
        Evidence_Types              => join(',', @evidence_types),
        Evidence_Level              => $evidence_level,
    };
}

# Stage all four output files first. Existing output files are replaced only
# after every new file has been written successfully.
my @staged_outputs;
my $stage_ok = eval {
    my @jobs = (
        {
            path   => $opt{depth_out},
            writer => \&write_candidate_table,
            args   => ['depth', \@depth_records],
        },
        {
            path   => $opt{split_out},
            writer => \&write_candidate_table,
            args   => ['split', \@split_records],
        },
        {
            path   => $opt{discordant_out},
            writer => \&write_candidate_table,
            args   => ['discordant', \@discordant_records],
        },
        {
            path   => $opt{out},
            writer => \&write_merged_table,
            args   => [\@merged_candidates],
        },
    );

    for my $job (@jobs) {
        my $tmp = $job->{path} . ".tmp.$$";
        unlink $tmp if -e $tmp;

        push @staged_outputs, [$tmp, $job->{path}];
        $job->{writer}->($tmp, @{$job->{args}});
    }

    1;
};

unless ($stage_ok) {
    my $error = $@ || "[ERROR] Failed to stage candidate output files\n";
    unlink $_->[0] for @staged_outputs;
    die $error;
}

for my $staged (@staged_outputs) {
    my ($tmp, $destination) = @$staged;
    rename $tmp, $destination
        or die "[ERROR] Cannot replace output $destination with $tmp: $!\n";
}

my %level_counts;
$level_counts{$_->{Evidence_Level}}++ for @merged_candidates;

log_msg('Depth candidates: ' . scalar(@depth_records));
log_msg('PASS Split candidates: ' . scalar(@split_records));
log_msg('PASS Discordant candidates: ' . scalar(@discordant_records));
log_msg('Merged Split-centered candidates: ' . scalar(@merged_candidates));
log_msg(
    'Evidence_Level: High=' . ($level_counts{High} || 0)
    . ', Moderate=' . ($level_counts{Moderate} || 0)
    . ', Low=' . ($level_counts{Low} || 0)
);
log_msg("Split candidates written to: $opt{split_out}");
exit 0;

# ------------------------------------------------------------------
# Input readers
# ------------------------------------------------------------------

sub read_depth_records {
    my ($file, $sample) = @_;
    my ($header, $rows) = read_tsv($file);
    my %index = header_index($header, $file);

    my %column = (
        sample => required_column(\%index, 'SampleID', 'Sample'),
        chrom  => required_column(\%index, 'Chrom', 'CHROM'),
        start  => required_column(\%index, 'Start', 'START'),
        end    => required_column(\%index, 'End', 'END'),
        type   => required_column(\%index, 'Type', 'TYPE'),
    );

    my @records;
    my $event_number = 0;

    for my $row_number (0 .. $#$rows) {
        my $row = $rows->[$row_number];
        my $line_number = $row_number + 2;

        my $row_sample = field_value($row, $column{sample});
        die "[ERROR] Missing SampleID in $file line $line_number\n"
            if $row_sample eq '';
        next unless $row_sample eq $sample;

        next unless field_value($row, $column{type}) =~ /DEL/i;

        my ($start, $end) = valid_interval(
            field_value($row, $column{start}),
            field_value($row, $column{end}),
            $file,
            $line_number,
        );

        my $chrom = normalize_chromosome(
            field_value($row, $column{chrom}), $file, $line_number
        );

        my %meta;
        @meta{@$header} = @$row;

        $event_number++;
        push @records, {
            SampleID => $sample,
            Chrom    => $chrom,
            Start    => $start,
            End      => $end,
            Source_ID => sprintf('DEPTH_EVENT_%06d', $event_number),
            Meta     => \%meta,
        };
    }

    return @records;
}

sub read_split_records {
    my ($file, $sample) = @_;
    my ($header, $rows) = read_tsv($file);
    my %index = header_index($header, $file);

    # These columns are generated by ClusterSplitReadEvidence.pl.
    # Requiring them prevents silently producing incomplete split candidates
    # from an old or incompatible split_clusters.tsv.
    my %column = (
        sample              => required_column(\%index, 'SampleID'),
        id                  => required_column(\%index, 'Cluster_ID'),
        chrom               => required_column(\%index, 'Chrom'),
        start               => required_column(\%index, 'Start'),
        end                 => required_column(\%index, 'End'),
        size                => required_column(\%index, 'Size_bp'),
        support_reads       => required_column(\%index, 'Support_Reads'),
        support_sa          => required_column(\%index, 'Support_SA_Reads'),
        support_softclip    => required_column(\%index, 'Support_SoftClip_Reads'),
        start_range         => required_column(\%index, 'Start_Range'),
        end_range           => required_column(\%index, 'End_Range'),
        mean_size           => required_column(\%index, 'Mean_Size_bp'),
        size_range          => required_column(\%index, 'Size_Range_bp'),
        status              => required_column(\%index, 'Cluster_Status'),
    );

    my (@records, %seen_cluster);
    my %status_counts;

    for my $row_number (0 .. $#$rows) {
        my $row = $rows->[$row_number];
        my $line_number = $row_number + 2;

        my $row_sample = field_value($row, $column{sample});
        die "[ERROR] Missing SampleID in $file line $line_number\n"
            if $row_sample eq '';
        next unless $row_sample eq $sample;

        my $cluster_id = field_value($row, $column{id});
        die "[ERROR] Missing Cluster_ID in $file line $line_number\n"
            if $cluster_id eq '';
        die "[ERROR] Duplicate Cluster_ID '$cluster_id' in $file\n"
            if $seen_cluster{$cluster_id}++;

        my $status = field_value($row, $column{status});
        die "[ERROR] Unsupported Cluster_Status '$status' in $file line $line_number\n"
            unless $status eq 'Pass' || $status eq 'LowSupport';

        $status_counts{$status}++;

        my ($start, $end) = valid_interval(
            field_value($row, $column{start}),
            field_value($row, $column{end}),
            $file,
            $line_number,
        );

        my $chrom = normalize_chromosome(
            field_value($row, $column{chrom}), $file, $line_number
        );

        my $size = required_positive_integer(
            field_value($row, $column{size}),
            'Size_bp', $file, $line_number
        );
        my $interval_size = interval_length($start, $end);

        die "[ERROR] Size_bp mismatch in $file line $line_number: "
            . "Size_bp=$size, interval_length=$interval_size\n"
            unless $size == $interval_size;

        my $support_reads = required_positive_integer(
            field_value($row, $column{support_reads}),
            'Support_Reads', $file, $line_number
        );
        my $support_sa = required_nonnegative_integer(
            field_value($row, $column{support_sa}),
            'Support_SA_Reads', $file, $line_number
        );
        my $support_softclip = required_nonnegative_integer(
            field_value($row, $column{support_softclip}),
            'Support_SoftClip_Reads', $file, $line_number
        );

        die "[ERROR] Split-read support counts do not add up in "
            . "$file line $line_number: Support_Reads=$support_reads, "
            . "SA=$support_sa, SoftClip=$support_softclip\n"
            unless $support_reads == $support_sa + $support_softclip;

        my ($start_min, $start_max) = parse_range(
            field_value($row, $column{start_range}),
            'Start_Range', $file, $line_number
        );
        my ($end_min, $end_max) = parse_range(
            field_value($row, $column{end_range}),
            'End_Range', $file, $line_number
        );
        my ($size_min, $size_max) = parse_range(
            field_value($row, $column{size_range}),
            'Size_Range_bp', $file, $line_number
        );

        die "[ERROR] Median Start is outside Start_Range in "
            . "$file line $line_number\n"
            unless $start >= $start_min && $start <= $start_max;
        die "[ERROR] Median End is outside End_Range in "
            . "$file line $line_number\n"
            unless $end >= $end_min && $end <= $end_max;

        my $mean_size = required_positive_number(
            field_value($row, $column{mean_size}),
            'Mean_Size_bp', $file, $line_number
        );
        die "[ERROR] Mean_Size_bp is outside Size_Range_bp in "
            . "$file line $line_number\n"
            unless $mean_size >= $size_min && $mean_size <= $size_max;

        # LowSupport clusters are validated but are not promoted to candidates.
        next unless $status eq 'Pass';

        my %meta;
        @meta{@$header} = @$row;

        push @records, {
            SampleID               => $sample,
            Chrom                  => $chrom,
            Start                  => $start,
            End                    => $end,
            Source_ID              => $cluster_id,
            Support_Reads          => $support_reads,
            Support_SA_Reads       => $support_sa,
            Support_SoftClip_Reads => $support_softclip,
            Meta                   => \%meta,
        };
    }

    log_msg(
        'Split clusters for ' . $sample . ': '
        . ($status_counts{Pass} || 0) . ' PASS, '
        . ($status_counts{LowSupport} || 0) . ' LowSupport'
    );

    return @records;
}

sub read_discordant_records {
    my ($file, $sample) = @_;
    my ($header, $rows) = read_tsv($file);
    my %index = header_index($header, $file);

    my %column = (
        sample => required_column(\%index, 'SampleID'),
        id     => required_column(\%index, 'Cluster_ID'),
        chrom  => required_column(\%index, 'Chrom'),
        start  => required_column(\%index, 'Start'),
        end    => required_column(\%index, 'End'),
        status => required_column(\%index, 'Cluster_Status'),
    );

    my (@records, %seen_cluster);

    for my $row_number (0 .. $#$rows) {
        my $row = $rows->[$row_number];
        my $line_number = $row_number + 2;

        my $row_sample = field_value($row, $column{sample});
        die "[ERROR] Missing SampleID in $file line $line_number\n"
            if $row_sample eq '';
        next unless $row_sample eq $sample;

        my $cluster_id = field_value($row, $column{id});
        die "[ERROR] Missing Cluster_ID in $file line $line_number\n"
            if $cluster_id eq '';
        die "[ERROR] Duplicate Cluster_ID '$cluster_id' in $file\n"
            if $seen_cluster{$cluster_id}++;

        my $status = field_value($row, $column{status});
        die "[ERROR] Unsupported Cluster_Status '$status' in $file line $line_number\n"
            unless $status eq 'Pass' || $status eq 'LowSupport';

        next unless $status eq 'Pass';

        my ($start, $end) = valid_interval(
            field_value($row, $column{start}),
            field_value($row, $column{end}),
            $file,
            $line_number,
        );

        my $chrom = normalize_chromosome(
            field_value($row, $column{chrom}), $file, $line_number
        );

        my %meta;
        @meta{@$header} = @$row;

        push @records, {
            SampleID => $sample,
            Chrom    => $chrom,
            Start    => $start,
            End      => $end,
            Source_ID => $cluster_id,
            Meta     => \%meta,
        };
    }

    return @records;
}

# ------------------------------------------------------------------
# Candidate tables
# ------------------------------------------------------------------

sub assign_candidate_ids {
    my ($records_ref, $prefix) = @_;

    for my $i (0 .. $#$records_ref) {
        $records_ref->[$i]{Candidate_ID} =
            sprintf('%s_%06d', $prefix, $i + 1);
    }
}

sub write_candidate_table {
    my ($file, $type, $records_ref) = @_;
    my @header;

    if ($type eq 'depth') {
        @header = qw(
            SampleID Candidate_ID Chrom Start End Size_bp N_Bins
            Baseline_Depth Mean_Depth Mean_Depth_Ratio Min_Depth_Ratio
            Max_CUSUM Depth_File
        );
    }
    elsif ($type eq 'split') {
        @header = qw(
            SampleID Candidate_ID Source_Cluster_ID Chrom Start End Size_bp
            Support_Reads Support_SA_Reads Support_SoftClip_Reads
            Start_Range End_Range Mean_Size_bp Size_Range_bp
        );
    }
    elsif ($type eq 'discordant') {
        @header = qw(
            SampleID Candidate_ID Source_Cluster_ID Chrom Start End Size_bp
            Support_Pairs Median_Insert_Size Mean_Insert_Size Insert_Size_Range
            Pair_Orientation_Count
        );
    }
    else {
        die "[ERROR] Unknown candidate table type: $type\n";
    }

    open my $fh, '>', $file
        or die "[ERROR] Cannot write $file: $!\n";

    print {$fh} join("\t", @header), "\n";

    for my $record (@$records_ref) {
        my %value = (
            SampleID                => $record->{SampleID},
            Candidate_ID            => $record->{Candidate_ID},
            Source_Cluster_ID       => $record->{Source_ID},
            Chrom                   => $record->{Chrom},
            Start                   => $record->{Start},
            End                     => $record->{End},
            Size_bp                 => interval_length(
                $record->{Start}, $record->{End}
            ),
            Support_Reads           => metadata_value($record, 'Support_Reads'),
            Support_SA_Reads        => metadata_value(
                $record, 'Support_SA_Reads'
            ),
            Support_SoftClip_Reads  => metadata_value(
                $record, 'Support_SoftClip_Reads'
            ),
            Start_Range             => metadata_value($record, 'Start_Range'),
            End_Range               => metadata_value($record, 'End_Range'),
            Mean_Size_bp            => metadata_value($record, 'Mean_Size_bp'),
            Size_Range_bp           => metadata_value($record, 'Size_Range_bp'),
            N_Bins                  => metadata_value($record, 'N_Bins'),
            Baseline_Depth          => metadata_value($record, 'Baseline'),
            Mean_Depth              => metadata_value($record, 'Mean_Depth'),
            Mean_Depth_Ratio        => metadata_value($record, 'Mean_Ratio'),
            Min_Depth_Ratio         => metadata_value($record, 'Min_Ratio'),
            Max_CUSUM               => metadata_value($record, 'Max_CUSUM'),
            Depth_File              => basename(
                metadata_value($record, 'Depth_File')
            ),
            Support_Pairs           => metadata_value($record, 'Support_Pairs'),
            Median_Insert_Size      => metadata_value(
                $record, 'Median_Insert_Size'
            ),
            Mean_Insert_Size        => metadata_value(
                $record, 'Mean_Insert_Size'
            ),
            Insert_Size_Range       => metadata_value(
                $record, 'Insert_Size_Range'
            ),
            Pair_Orientation_Count  => metadata_value(
                $record, 'Pair_Orientation_Count'
            ),
        );

        print {$fh} join(
            "\t", map { clean_value($value{$_}) } @header
        ), "\n";
    }

    close $fh or die "[ERROR] Cannot close $file: $!\n";
}

sub write_merged_table {
    my ($file, $records_ref) = @_;

    # Keep this schema unchanged so AnnotateCandidates.pl remains compatible.
    my @header = qw(
        SampleID Candidate_ID Split_Cluster_ID Chrom Start End Size_bp Split_Reads
        Depth_Support Depth_Covered_Bases Depth_Coverage_Fraction Depth_Candidate_Count
        Discordant_Support Discordant_Pairs Discordant_Overlap_Fraction
        Discordant_Cluster_Count Median_Insert_Size Evidence_Types Evidence_Level
    );

    open my $fh, '>', $file
        or die "[ERROR] Cannot write $file: $!\n";

    print {$fh} join("\t", @header), "\n";

    for my $record (@$records_ref) {
        print {$fh} join(
            "\t", map { clean_value($record->{$_}) } @header
        ), "\n";
    }

    close $fh or die "[ERROR] Cannot close $file: $!\n";
}

# ------------------------------------------------------------------
# TSV, validation, and interval helpers
# ------------------------------------------------------------------

sub read_tsv {
    my ($file) = @_;

    open my $fh, '<', $file
        or die "[ERROR] Cannot read $file: $!\n";

    my $line = <$fh>;
    die "[ERROR] Empty TSV: $file\n" unless defined $line;

    chomp $line;
    $line =~ s/\r$//;

    my @header = split /\t/, $line, -1;
    my %seen_header;

    for my $name (@header) {
        die "[ERROR] Empty header field in $file\n"
            if !defined $name || $name eq '';
        die "[ERROR] Duplicate header '$name' in $file\n"
            if $seen_header{$name}++;
    }

    my @rows;
    my $line_number = 1;

    while (my $row_line = <$fh>) {
        $line_number++;
        chomp $row_line;
        $row_line =~ s/\r$//;
        next if $row_line eq '';

        my @values = split /\t/, $row_line, -1;

        die "[ERROR] Column count mismatch in $file line $line_number: "
            . "expected " . scalar(@header)
            . ", observed " . scalar(@values) . "\n"
            unless @values == @header;

        push @rows, \@values;
    }

    close $fh or die "[ERROR] Failed while reading $file\n";
    return (\@header, \@rows);
}

sub header_index {
    my ($header_ref, $file) = @_;
    my %index;

    for my $i (0 .. $#$header_ref) {
        my $name = $header_ref->[$i];
        die "[ERROR] Duplicate header '$name' in $file\n"
            if exists $index{$name};
        $index{$name} = $i;
    }

    return %index;
}

sub required_column {
    my ($index_ref, @names) = @_;

    for my $name (@names) {
        return $index_ref->{$name} if exists $index_ref->{$name};
    }

    die "[ERROR] Missing required column: " . join('/', @names) . "\n";
}

sub field_value {
    my ($row_ref, $index) = @_;
    return defined $row_ref->[$index] ? $row_ref->[$index] : '';
}

sub metadata_value {
    my ($record, $name) = @_;

    return 'NA' unless $record->{Meta}
        && exists $record->{Meta}{$name};

    my $value = $record->{Meta}{$name};
    return defined $value && $value ne '' ? $value : 'NA';
}

sub valid_interval {
    my ($start, $end, $file, $line_number) = @_;
    my $where = defined $line_number
        ? "$file line $line_number"
        : $file;

    die "[ERROR] Invalid interval in $where: $start-$end\n"
        unless defined $start
            && defined $end
            && $start =~ /^\d+$/
            && $end =~ /^\d+$/
            && $start > 0
            && $end >= $start;

    return (0 + $start, 0 + $end);
}

sub normalize_chromosome {
    my ($chrom, $file, $line_number) = @_;
    my $where = defined $line_number
        ? "$file line $line_number"
        : $file;

    die "[ERROR] Missing chromosome in $where\n"
        unless defined $chrom && $chrom ne '' && $chrom ne 'NA';

    $chrom =~ s/^chr//i;
    die "[ERROR] Invalid chromosome in $where\n" if $chrom eq '';

    return 'chr' . $chrom;
}

sub required_positive_integer {
    my ($value, $name, $file, $line_number) = @_;
    die "[ERROR] Invalid $name in $file line $line_number: $value\n"
        unless defined $value && $value =~ /^\d+$/ && $value > 0;
    return 0 + $value;
}

sub required_nonnegative_integer {
    my ($value, $name, $file, $line_number) = @_;
    die "[ERROR] Invalid $name in $file line $line_number: $value\n"
        unless defined $value && $value =~ /^\d+$/;
    return 0 + $value;
}

sub required_positive_number {
    my ($value, $name, $file, $line_number) = @_;
    die "[ERROR] Invalid $name in $file line $line_number: $value\n"
        unless defined $value
            && $value =~ /^\d+(?:\.\d+)?$/
            && $value > 0;
    return 0 + $value;
}

sub parse_range {
    my ($value, $name, $file, $line_number) = @_;

    die "[ERROR] Invalid $name in $file line $line_number: $value\n"
        unless defined $value
            && $value =~ /^(\d+)-(\d+)$/;

    my ($minimum, $maximum) = (0 + $1, 0 + $2);

    die "[ERROR] Reversed $name in $file line $line_number: $value\n"
        if $minimum > $maximum;

    return ($minimum, $maximum);
}

sub index_by_chromosome {
    my @records = @_;
    my %index;

    push @{$index{$_->{Chrom}}}, $_ for @records;
    return %index;
}

sub records_for_chromosome {
    my ($index_ref, $chrom) = @_;
    return @{$index_ref->{$chrom} || []};
}

sub covered_bases_by_union {
    my ($hits_ref, $candidate_start, $candidate_end) = @_;
    return (0, 0) unless @$hits_ref;

    my @intervals = sort { $a->[0] <=> $b->[0] }
        map {
            [
                $_->{Start} > $candidate_start
                    ? $_->{Start} : $candidate_start,
                $_->{End} < $candidate_end
                    ? $_->{End} : $candidate_end,
            ]
        }
        grep {
            $_->{Start} <= $candidate_end
                && $_->{End} >= $candidate_start
        } @$hits_ref;

    return (0, 0) unless @intervals;

    my ($current_start, $current_end) = @{$intervals[0]};
    my $covered_bases = 0;

    for my $i (1 .. $#intervals) {
        if ($intervals[$i][0] <= $current_end + 1) {
            $current_end = $intervals[$i][1]
                if $intervals[$i][1] > $current_end;
        }
        else {
            $covered_bases += $current_end - $current_start + 1;
            ($current_start, $current_end) = @{$intervals[$i]};
        }
    }

    $covered_bases += $current_end - $current_start + 1;

    my $candidate_length = interval_length(
        $candidate_start, $candidate_end
    );
    my $fraction = $candidate_length
        ? $covered_bases / $candidate_length
        : 0;

    return ($covered_bases, $fraction);
}

sub sum_unique_source_values {
    my ($records_ref, $field) = @_;
    my (%seen, $sum);
    $sum = 0;

    for my $record (@$records_ref) {
        next if $seen{$record->{Source_ID}}++;

        my $value = metadata_value($record, $field);
        $sum += $value if $value =~ /^\d+(?:\.\d+)?$/;
    }

    return $sum;
}

sub join_unique_values {
    my @values = @_;
    my %seen;

    my @unique = grep {
        defined $_
            && $_ ne 'NA'
            && $_ ne ''
            && !$seen{$_}++
    } @values;

    return @unique ? join(',', @unique) : 'NA';
}

sub interval_length {
    my ($start, $end) = @_;
    return $end >= $start ? $end - $start + 1 : 0;
}

sub overlap_length {
    my ($start1, $end1, $start2, $end2) = @_;

    my $start = $start1 > $start2 ? $start1 : $start2;
    my $end = $end1 < $end2 ? $end1 : $end2;

    return $end >= $start ? $end - $start + 1 : 0;
}

sub interval_sort {
    return chrom_rank($a->{Chrom}) <=> chrom_rank($b->{Chrom})
        || $a->{Start} <=> $b->{Start}
        || $a->{End} <=> $b->{End};
}

sub chrom_rank {
    my ($chrom) = @_;
    $chrom =~ s/^chr//i;

    return 0 + $1 if $chrom =~ /^(\d+)$/;
    return 23 if uc($chrom) eq 'X';
    return 24 if uc($chrom) eq 'Y';
    return 25 if uc($chrom) eq 'M' || uc($chrom) eq 'MT';
    return 26;
}

sub clean_value {
    my ($value) = @_;

    return 'NA' unless defined $value && $value ne '';
    $value =~ s/[\t\r\n]/ /g;
    return $value;
}

sub log_msg {
    print STDERR "[INFO] $_[0]\n";
}

sub usage {
    return <<'USAGE';
Usage:
  perl MergeEvidence.pl \
    --Sample SAMPLE_ID \
    --Depth cusum_events.tsv \
    --Split split_clusters.tsv \
    --Discordant discordant_clusters.tsv \
    --DepthCandidatesOut depth_candidates.tsv \
    --SplitCandidatesOut split_candidates.tsv \
    --DiscordantCandidatesOut discordant_candidates.tsv \
    --Out merged_candidates.tsv \
    [--MinOverlap 0.90]

Purpose:
  Generate depth, split-read, and discordant candidate tables, then integrate
  evidence around each PASS split-read cluster.

Split candidate requirements:
  split_clusters.tsv must be generated by ClusterSplitReadEvidence.pl and
  contain Support_SA_Reads, Support_SoftClip_Reads, Start_Range, End_Range,
  Mean_Size_bp, and Size_Range_bp in addition to the core cluster columns.

Evidence_Level:
  High     = Split + Depth + Discordant
  Moderate = Split + Depth
  Low      = Split without sufficient Depth support

The Evidence_Level rule and existing Depth/Discordant overlap rules are
preserved.
USAGE
}
