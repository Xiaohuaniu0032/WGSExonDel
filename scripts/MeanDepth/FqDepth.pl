#!/usr/bin/env perl
use strict;
use warnings;
use Getopt::Long qw(GetOptions);
use File::Spec;
use File::Temp qw(tempfile);

my $usage = <<'HELP';
Usage: perl FqDepth.pl SampleList.tsv [options] > SampleDepth.tsv

Provide one sample name and one absolute FASTQ path per line, separated by a tab.
The header is optional. Each FASTQ path must occur only once.

Sample  FastqPath
S01     /data/run01/a.fq.gz
S01     /data/run02/b.fq.gz
S02     /data/run01/c.fastq.gz

  --stats FILE         Read a SeqKit stats -T table. By default, use the input
                       list name with .stats.tsv appended if that file exists.
  --fresh              Ignore cached statistics and scan the FASTQ files.
  -j, --threads N      Set the number of SeqKit threads (default 4).
  -g, --genomeSize N   Set the haploid genome size in bp (default 3100000000).
  -h, --help           Show this help.

Files are grouped by sample name in order of first appearance.
ReadsM counts reads in millions. BasesGb counts sequence bases in billions.
MeanDepthX equals the total number of bases divided by the haploid genome size.
If SeqKit is unavailable, Perl reads four-line FASTQ records using gzip for .gz.
HELP

my ($genomeSize, $threadCount) = (3_100_000_000, 4);
my ($statsFile, $forceScan, $showHelp);
GetOptions(
    'genomeSize|genome-size|g=s' => \$genomeSize,
    'threads|j=i'               => \$threadCount,
    'stats=s'                   => \$statsFile,
    'fresh'                     => \$forceScan,
    'help|h'                    => \$showHelp,
) or die $usage;
if ($showHelp) { print $usage; exit 0 }
die $usage unless @ARGV == 1 && $genomeSize =~ /^\d+$/ && $genomeSize > 0 && $threadCount > 0;
die "Cannot use --stats and --fresh together.\n" if defined($statsFile) && $forceScan;

my ($listFile) = @ARGV;
my $cachedStats = "$listFile.stats.tsv";
$statsFile = $cachedStats if !$forceScan && !defined($statsFile) && -e $cachedStats;

# The sample name comes exclusively from the first column.
my (%sampleByPath, %pathsBySample, @sampleOrder, @fastqPaths);
open my $listHandle, '<', $listFile or die "Cannot open $listFile: $!\n";
while (<$listHandle>) {
    s/^\xEF\xBB\xBF// if $. == 1;
    s/[\r\n]+$//;
    next if /^\s*(?:#|$)/;
    s/^ +| +$//g;
    my @fields = /\t/ ? split(/\t/, $_, -1) : split(/ +/, $_, 2);
    s/^\s+|\s+$//g for @fields;
    die "$listFile line $.: expected Sample<TAB>/absolute/path/to/reads.fq.gz\n"
        unless @fields == 2 && length($fields[0]) && length($fields[1]);

    my ($sampleName, $fastqPath) = @fields;
    if (!@fastqPaths && $sampleName =~ /^sample(?:[ _-]?(?:id|name))?$/i) {
        my $pathLabel = lc $fastqPath;
        $pathLabel =~ s/[ _-]//g;
        next if $pathLabel =~ /^(?:absolute)?(?:(?:fq|fastq)(?:file|path|filepath)?|file|path|filepath)$/;
    }
    die "$listFile line $.: expected an absolute FASTQ path, got '$fastqPath'.\n"
        unless File::Spec->file_name_is_absolute($fastqPath);
    $fastqPath = File::Spec->canonpath($fastqPath);
    die "$listFile line $.: duplicate FASTQ '$fastqPath' for '$sampleByPath{$fastqPath}' and '$sampleName'.\n"
        if exists $sampleByPath{$fastqPath};

    $sampleByPath{$fastqPath} = $sampleName;
    push @sampleOrder, $sampleName unless exists $pathsBySample{$sampleName};
    push @{$pathsBySample{$sampleName}}, $fastqPath;
    push @fastqPaths, $fastqPath;
}
close $listHandle;
die "Empty FASTQ list: $listFile\n" unless @fastqPaths;

my %statsByPath;
if (defined $statsFile) {
    print STDERR "Using $statsFile (use --fresh if FASTQs changed)\n";
    open my $statsHandle, '<', $statsFile or die "Cannot open $statsFile: $!\n";
    readSeqKitStats($statsHandle);
    close $statsHandle;
} else {
    for my $fastqPath (@fastqPaths) {
        die "Missing or unreadable FASTQ: $fastqPath\n" unless -f $fastqPath && -r _;
    }
    if (grep { -x "$_/seqkit" } File::Spec->path) {
        runSeqKit($threadCount, \@fastqPaths);
    } else {
        print STDERR "SeqKit unavailable. Reading four-line FASTQ files in Perl (single thread).\n";
        for my $fastqPath (@fastqPaths) {
            $statsByPath{$fastqPath} = countFastq($fastqPath);
        }
    }
}

# Validate all files before writing the first output row.
for my $fastqPath (@fastqPaths) {
    die "Sample '$sampleByPath{$fastqPath}': missing stats for $fastqPath. Check the stats job or use --fresh.\n"
        unless exists $statsByPath{$fastqPath};
}

print join("\t", qw(Sample Files ReadsM BasesGb MeanDepthX)), "\n";
for my $sampleName (@sampleOrder) {
    my ($totalReads, $totalBases) = (0, 0);
    my $samplePaths = $pathsBySample{$sampleName};
    for my $fastqPath (@$samplePaths) {
        $totalReads += $statsByPath{$fastqPath}{readCount};
        $totalBases += $statsByPath{$fastqPath}{baseCount};
    }
    printf "%s\t%d\t%.6f\t%.9f\t%.2f\n", $sampleName, scalar(@$samplePaths),
        $totalReads / 1e6, $totalBases / 1e9, $totalBases / $genomeSize;
}

sub readSeqKitStats {
    my ($statsHandle) = @_;
    my $header = <$statsHandle> // die "Empty SeqKit table. Check the stats job or use --fresh.\n";
    $header =~ s/^\xEF\xBB\xBF//;
    $header =~ s/[\r\n]+$//;
    my @columnNames = split /\t/, $header;
    my %columnIndex = map { $columnNames[$_] => $_ } 0 .. $#columnNames;

    # These field names are defined by SeqKit's tabular output.
    my @requiredColumns = qw(file num_seqs sum_len);
    for my $columnName (@requiredColumns) {
        die "Missing column '$columnName'. Expected seqkit stats -T output.\n"
            unless exists $columnIndex{$columnName};
    }
    while (<$statsHandle>) {
        s/[\r\n]+$//;
        next unless length;
        my @fields = split /\t/;
        my ($fastqPath, $readCount, $baseCount) = @fields[@columnIndex{@requiredColumns}];
        die "Malformed stats row $.\n" unless defined $fastqPath;
        $fastqPath = File::Spec->canonpath($fastqPath);
        next unless exists $sampleByPath{$fastqPath};
        die "Duplicate stats for $fastqPath\n" if exists $statsByPath{$fastqPath};
        die "Invalid or empty FASTQ stats for $fastqPath\n"
            unless defined $readCount && defined $baseCount && $readCount =~ /^\d+$/
                && $baseCount =~ /^\d+$/ && $readCount > 0 && $baseCount >= $readCount;
        $statsByPath{$fastqPath} = { readCount => $readCount, baseCount => $baseCount };
    }
}

sub runSeqKit {
    my ($threads, $paths) = @_;
    print STDERR "Running seqkit stats with $threads threads\n";
    # SeqKit -X expects a one-column list of paths.
    my ($tempHandle, $tempPath) = tempfile(UNLINK => 1, TMPDIR => 1);
    print $tempHandle "$_\n" for @$paths;
    close $tempHandle or die "Cannot write temporary file list: $!\n";
    open my $statsHandle, '-|', 'seqkit', 'stats', '-j', $threads, '-T', '-X', $tempPath
        or die "Cannot start SeqKit: $!\n";
    readSeqKitStats($statsHandle);
    close $statsHandle or die "SeqKit failed (status $?).\n";
}

sub countFastq {
    my ($fastqPath) = @_;
    my $fastqHandle;
    if ($fastqPath =~ /\.gz$/i) {
        open $fastqHandle, '-|', 'gzip', '-dc', '--', $fastqPath or die "Cannot run gzip: $!\n";
    } else {
        open $fastqHandle, '<', $fastqPath or die "Cannot open $fastqPath: $!\n";
    }
    my ($readCount, $baseCount) = (0, 0);
    while (my $header = <$fastqHandle>) {
        my $sequence = <$fastqHandle>;
        my $separator = <$fastqHandle>;
        my $quality = <$fastqHandle>;
        die "Malformed FASTQ near line $. in $fastqPath\n"
            unless defined $quality && $header =~ /^\@/ && $separator =~ /^\+/;
        s/[\r\n]+$// for ($sequence, $quality);
        die "Invalid sequence or quality length in $fastqPath\n"
            unless length($sequence) && length($sequence) == length($quality);
        ++$readCount;
        $baseCount += length $sequence;
    }
    close $fastqHandle or die "Read or decompression failed: $fastqPath\n";
    die "Empty FASTQ: $fastqPath\n" unless $readCount;
    return { readCount => $readCount, baseCount => $baseCount };
}
