#!/usr/bin/env perl
use strict;
use warnings;
use File::Basename qw(dirname);
use File::Spec;
use File::Temp ();
use Getopt::Long qw(GetOptions);

my $usage = <<'HELP';
Usage:
  perl BamDepth.pl SampleDepth.tsv BamList.tsv [options]
  perl BamDepth.pl SampleDepth.tsv < BamList.tsv
  perl BamDepth.pl BamList.tsv > SampleDepth.tsv

Input: two tab-separated columns, Sample and BamPath (absolute path).
The header is optional. Each coordinate-sorted BAM needs a current BAI or CSI.
Multiple independent BAMs with the same sample name are pooled in input order.

Options:
  -r, --readLength BP   Mean length of one read in bp (default 100)
  -g, --genomeSize BP   Haploid genome size in bp (default 3100000000)
  -h, --help            Show this help

Output: Sample and MeanDepthX, one row per sample.
MeanDepthX = sum of mapped records from samtools idxstats * readLength / genomeSize.
This WGS estimate counts both mates already. It does not correct for clipping,
duplicates, secondary or supplementary alignments, mate overlap or low MAPQ.
HELP

my ($readLength, $genomeSize, $showHelp) = (100, 3_100_000_000, 0);
GetOptions(
    'readLength|r=s' => \$readLength,
    'genomeSize|g=s' => \$genomeSize,
    'help|h'         => \$showHelp,
) or die $usage;
if ($showHelp) { print $usage; exit 0 }
die $usage unless @ARGV == 1 || @ARGV == 2;
die "Expected a positive --readLength in bp.\n"
    unless $readLength =~ /^\d+(?:\.\d+)?$/ && $readLength > 0;
die "Expected a positive integer for --genomeSize.\n"
    unless $genomeSize =~ /^\d+$/ && $genomeSize > 0;

# With one argument, redirected list data takes precedence over file input.
my ($outputFile, $listFile) = @ARGV;
if (!defined $listFile) {
    if ((-p STDIN || -f STDIN) && !eof(STDIN)) {
        $listFile = '-';
    } else {
        ($listFile, $outputFile) = ($outputFile, '-');
    }
}

my $listHandle;
if ($listFile eq '-') {
    $listHandle = \*STDIN;
} else {
    open $listHandle, '<', $listFile or die "Cannot read $listFile: $!\n";
}

if ($outputFile ne '-' && -e $outputFile) {
    my @source = stat($listHandle);
    my @target = stat($outputFile);
    die "The output file cannot be the input list.\n"
        if @source && @target && $source[0] == $target[0] && $source[1] == $target[1];
    die "Expected a regular output file, got '$outputFile'.\n"
        unless -f $outputFile && !-l $outputFile;
}
die "Refusing to overwrite a BAM or index file.\n" if $outputFile =~ /\.(?:bam|bai|csi)$/i;

my (%pathsBySample, %seenPaths, @sampleOrder);
while (<$listHandle>) {
    s/^\xEF\xBB\xBF// if $. == 1;
    s/[\r\n]+$//;
    next if /^\s*(?:#|$)/;
    s/^ +| +$//g;
    my @fields = /\t/ ? split(/\t/, $_, -1) : split(/ +/, $_, 2);
    s/^\s+|\s+$//g for @fields;
    die "Line $.: expected Sample<TAB>/absolute/path/to/sample.bam\n"
        unless @fields == 2 && length($fields[0]) && length($fields[1]);
    my ($sampleName, $bamPath) = @fields;
    next if !@sampleOrder && $sampleName =~ /^Sample(?:Id|Name)?$/i
        && $bamPath =~ /^(?:Absolute)?Bam(?:Path|File|FilePath)?$/i;
    die "Line $.: expected an absolute BAM path, got '$bamPath'.\n"
        unless File::Spec->file_name_is_absolute($bamPath) && $bamPath =~ /\.bam$/i;
    $bamPath = File::Spec->canonpath($bamPath);
    die "Line $.: duplicate BAM path '$bamPath'.\n" if $seenPaths{$bamPath}++;
    die "Line $.: cannot read BAM '$bamPath'.\n" unless -f $bamPath && -r _;

    # Avoid a whole-file scan when the index is absent.
    (my $stem = $bamPath) =~ s/\.bam$//i;
    my @indexPaths = ("$bamPath.bai", "$bamPath.csi", "$stem.bai", "$stem.csi");
    die "Missing index for '$bamPath'. Run samtools index first.\n"
        unless grep { -f $_ && -r _ && -s _ } @indexPaths;

    push @sampleOrder, $sampleName unless exists $pathsBySample{$sampleName};
    push @{$pathsBySample{$sampleName}}, $bamPath;
}
close $listHandle if $listFile ne '-';
die "Empty BAM list.\n" unless @sampleOrder;

my @rows = ("Sample\tMeanDepthX\n");
for my $sampleName (@sampleOrder) {
    my $mappedCount = 0;
    for my $bamPath (@{$pathsBySample{$sampleName}}) {
        $mappedCount += countMappedRecords($bamPath);
    }
    my $meanDepth = $mappedCount * $readLength / $genomeSize;
    push @rows, sprintf("%s\t%.2f\n", $sampleName, $meanDepth);
}

# Publish the result only after every BAM has been processed successfully.
if ($outputFile eq '-') {
    print STDOUT @rows or die "Cannot write to standard output: $!\n";
} else {
    my $tempFile = File::Temp->new(DIR => dirname($outputFile), TEMPLATE => 'BamDepthXXXXXX');
    my $tempPath = $tempFile->filename;
    print {$tempFile} @rows or die "Cannot write $tempPath: $!\n";
    close $tempFile or die "Cannot close $tempPath: $!\n";
    rename $tempPath, $outputFile or die "Cannot save $outputFile: $!\n";
}

sub countMappedRecords {
    my ($bamPath) = @_;
    open my $statsHandle, '-|', 'samtools', 'idxstats', $bamPath
        or die "Cannot start samtools idxstats: $!\n";
    my ($recordCount, $referenceCount) = (0, 0);
    while (<$statsHandle>) {
        s/[\r\n]+$//;
        my @fields = split /\t/, $_, -1;
        die "Invalid idxstats output for '$bamPath' at line $.\n"
            unless @fields == 4 && length($fields[0]) && $fields[1] =~ /^\d+$/
                && $fields[2] =~ /^\d+$/ && $fields[3] =~ /^\d+$/;
        next if $fields[0] eq '*';
        $recordCount += $fields[2];
        ++$referenceCount;
    }
    close $statsHandle or die "samtools idxstats failed for '$bamPath' (status $?).\n";
    die "No reference records returned for '$bamPath'.\n" unless $referenceCount;
    return $recordCount;
}
