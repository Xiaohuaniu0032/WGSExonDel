#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""Rescue DEL-like split-read evidence from terminal soft clips."""

import argparse
import os
import re
import subprocess
import sys
import tempfile


CIGAR_PATTERN = re.compile(r"([1-9][0-9]*)([MIDNSHP=X])")
COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


ALIGNMENT_COLUMNS = [
    "SampleID", "Read_Name", "Flag", "Gene",
    "Clip_Type", "Clip_Length", "Clip_Sequence",
    "Primary_Chrom", "Primary_Start", "Primary_End",
    "Primary_CIGAR", "Primary_MAPQ", "Primary_Strand",
    "Primary_Aligned_Length",
    "Hit_Chrom", "Hit_Start", "Hit_End",
    "Hit_Orientation", "Hit_Strand", "Mismatch",
    "Hit_Count", "Valid_DEL_Hit_Count",
    "Candidate_Status", "Candidate_Reason",
    "DEL_Start", "DEL_End", "DEL_Length",
]


CANDIDATE_COLUMNS = [
    "SampleID", "Read_Name", "Flag", "Gene",
    "Clip_Type", "Clip_Length", "Clip_Sequence",
    "Primary_Chrom", "Primary_Start", "Primary_End",
    "Primary_CIGAR", "Primary_MAPQ", "Primary_Strand",
    "Primary_Aligned_Length",
    "Hit_Chrom", "Hit_Start", "Hit_End",
    "Hit_Orientation", "Hit_Strand", "Mismatch",
    "Hit_Count", "Valid_DEL_Hit_Count",
    "Candidate_Status",
    "DEL_Start", "DEL_End", "DEL_Length",
]


def log(message):
    print(message, file=sys.stderr)


# ============================================================
# Arguments and configuration
# ============================================================

def parse_args():

    parser = argparse.ArgumentParser()

    parser.add_argument("--Config", required=True)
    parser.add_argument("--Bam", required=True)
    parser.add_argument("--Sample", required=True)
    parser.add_argument("--GeneAnnotation", required=True)
    parser.add_argument("--GeneList", required=True)
    parser.add_argument("--OutDir", required=True)

    return parser.parse_args()


def read_config(path):

    config = {}

    with open(path) as handle:

        for line_no, line in enumerate(handle, 1):

            line = line.rstrip("\r\n")

            if not line.strip() or line.lstrip().startswith("#"):
                continue

            line = re.sub(r"\s+#.*$", "", line)

            match = re.match(
                r"^\s*([A-Z][A-Z0-9_]*)\s*=\s*(.*?)\s*$",
                line
            )

            if not match:
                raise ValueError(
                    f"Invalid config line {path}:{line_no}"
                )

            key, value = match.groups()

            if key in config:
                raise ValueError(
                    f"Duplicate config parameter: {key}"
                )

            value = value.strip().strip("\"'")

            if not value:
                raise ValueError(
                    f"Empty config value: {key}"
                )

            config[key] = value

    return config


def parse_bool(value, name):

    value = str(value).lower()

    if value in {"1", "yes", "true", "on"}:
        return True

    if value in {"0", "no", "false", "off"}:
        return False

    raise ValueError(f"Invalid boolean: {name}={value}")


def parse_int(config, key, default, minimum=0):

    value = config.get(key, str(default))

    if not re.fullmatch(r"\d+", value):
        raise ValueError(f"{key} must be an integer")

    value = int(value)

    if value < minimum:
        raise ValueError(f"{key} must be >= {minimum}")

    return value


# ============================================================
# Gene annotation
# ============================================================

def read_gene_list(path):

    genes = set()
    first_data_line = True

    with open(path) as handle:

        for line_no, line in enumerate(handle, 1):

            line = line.strip()

            if not line or line.startswith("#"):
                continue

            line = re.sub(r"\s+#.*$", "", line).strip()

            if not line:
                continue

            gene = re.split(r"\s+", line)[0]

            if first_data_line and gene.lower() in {
                "gene", "genesymbol", "gene_symbol"
            }:
                first_data_line = False
                continue

            first_data_line = False

            if not re.fullmatch(r"[A-Za-z0-9_.-]+", gene):
                raise ValueError(
                    f"Invalid gene symbol at {path}:{line_no}"
                )

            genes.add(gene)

    if not genes:
        raise ValueError("No genes found in gene list")

    return genes


def load_gene_regions(annotation_path, gene_list_path, flank):

    target_genes = read_gene_list(gene_list_path)

    with open(annotation_path) as handle:

        header = handle.readline().rstrip("\r\n").split("\t")

        index = {
            name: i
            for i, name in enumerate(header)
        }

        required = {
            "Gene", "Chrom", "Start", "End", "Strand"
        }

        missing = required - set(index)

        if missing:
            raise ValueError(
                f"Missing annotation columns: {missing}"
            )

        regions = {}

        for line_no, line in enumerate(handle, 2):

            line = line.rstrip("\r\n")

            if not line or line.startswith("#"):
                continue

            fields = line.split("\t")

            if len(fields) < len(header):
                raise ValueError(
                    f"Invalid annotation line: {line_no}"
                )

            gene = fields[index["Gene"]].strip()

            if gene not in target_genes:
                continue

            chrom = fields[index["Chrom"]].strip()
            strand = fields[index["Strand"]].strip()

            start = int(fields[index["Start"]])
            end = int(fields[index["End"]])

            if start < 1 or end < start:
                raise ValueError(
                    f"Invalid gene coordinates: {gene}"
                )

            if strand not in {"+", "-"}:
                raise ValueError(
                    f"Invalid gene strand: {gene}"
                )

            if gene not in regions:

                regions[gene] = {
                    "gene": gene,
                    "chrom": chrom,
                    "start": start,
                    "end": end,
                    "strand": strand,
                }

            else:

                old = regions[gene]

                if old["chrom"] != chrom:
                    raise ValueError(
                        f"Gene on multiple chromosomes: {gene}"
                    )

                if old["strand"] != strand:
                    raise ValueError(
                        f"Inconsistent gene strand: {gene}"
                    )

                old["start"] = min(old["start"], start)
                old["end"] = max(old["end"], end)

    missing_genes = target_genes - set(regions)

    if missing_genes:
        log(
            "[WARN] Genes missing from annotation: "
            + ",".join(sorted(missing_genes))
        )

    if not regions:
        raise ValueError(
            "No target genes found in gene annotation"
        )

    for region in regions.values():

        region["search_start"] = max(
            1,
            region["start"] - flank
        )

        region["search_end"] = (
            region["end"] + flank
        )

    return list(regions.values())


# ============================================================
# FASTA random access
# ============================================================

class IndexedFasta:

    def __init__(self, fasta_path, samtools):

        self.path = os.path.abspath(fasta_path)

        if not os.path.isfile(self.path):
            raise FileNotFoundError(self.path)

        if self.path.endswith((".gz", ".bgz", ".bgzip")):
            raise ValueError(
                "REFERENCE_FASTA must be uncompressed in this version"
            )

        self.fai_path = self.path + ".fai"

        if not os.path.isfile(self.fai_path):

            log("[INFO] Creating FASTA index")

            subprocess.run(
                [samtools, "faidx", self.path],
                check=True
            )

        self.index = {}

        with open(self.fai_path) as handle:

            for line_no, line in enumerate(handle, 1):

                fields = line.rstrip("\r\n").split("\t")

                if len(fields) < 5:
                    raise ValueError(
                        f"Invalid FAI line: {line_no}"
                    )

                self.index[fields[0]] = tuple(
                    map(int, fields[1:5])
                )

        self.handle = open(self.path, "rb")

        self.cache = {}

    def resolve_contig(self, name):

        if name in self.index:
            return name

        base = (
            name[3:]
            if name.lower().startswith("chr")
            else name
        )

        candidates = [
            base,
            "chr" + base
        ]

        if base.upper() in {"M", "MT"}:

            candidates.extend([
                "M", "MT", "chrM", "chrMT"
            ])

        for candidate in candidates:

            if candidate in self.index:
                return candidate

        return None

    def fetch(self, contig, start, end):

        key = (contig, start, end)

        if key in self.cache:
            return self.cache[key]

        length, offset, line_bases, line_width = (
            self.index[contig]
        )

        if start < 1 or end < start or end > length:
            raise ValueError(
                f"Invalid interval: {contig}:{start}-{end}"
            )

        pos0 = start - 1
        remaining = end - start + 1
        chunks = []

        while remaining:

            line_index, column = divmod(
                pos0, line_bases
            )

            count = min(
                remaining,
                line_bases - column
            )

            self.handle.seek(
                offset + line_index * line_width + column
            )

            chunk = self.handle.read(count)

            if len(chunk) != count:
                raise IOError("FASTA read failed")

            chunks.append(chunk)

            pos0 += count
            remaining -= count

        sequence = b"".join(chunks).decode(
            "ascii"
        ).upper()

        self.cache[key] = sequence

        return sequence

    def close(self):
        self.handle.close()


# ============================================================
# CIGAR parsing
# ============================================================

def parse_cigar(cigar):

    matches = list(CIGAR_PATTERN.finditer(cigar))

    if not matches:
        raise ValueError(f"Invalid CIGAR: {cigar}")

    if "".join(m.group(0) for m in matches) != cigar:
        raise ValueError(f"Malformed CIGAR: {cigar}")

    operations = [
        (int(m.group(1)), m.group(2))
        for m in matches
    ]

    first = 0

    while (
        first < len(operations)
        and operations[first][1] == "H"
    ):
        first += 1

    last = len(operations) - 1

    while (
        last >= 0
        and operations[last][1] == "H"
    ):
        last -= 1

    for i, (_, op) in enumerate(operations):

        if op == "H" and i not in {
            0, len(operations) - 1
        }:
            raise ValueError("Internal hard clipping")

        if op == "S" and i not in {first, last}:
            raise ValueError("Internal soft clipping")

    return operations


def cigar_metrics(operations):

    query_length = sum(
        n for n, op in operations
        if op in {"M", "I", "S", "=", "X"}
    )

    reference_length = sum(
        n for n, op in operations
        if op in {"M", "D", "N", "=", "X"}
    )

    aligned_length = sum(
        n for n, op in operations
        if op in {"M", "=", "X"}
    )

    return query_length, reference_length, aligned_length


def terminal_softclips(operations):

    left = 0

    while (
        left < len(operations)
        and operations[left][1] == "H"
    ):
        left += 1

    right = len(operations) - 1

    while (
        right >= 0
        and operations[right][1] == "H"
    ):
        right -= 1

    clips = []

    if (
        left <= right
        and operations[left][1] == "S"
    ):
        clips.append(
            ("Leading", operations[left][0])
        )

    if (
        left <= right
        and right != left
        and operations[right][1] == "S"
    ):
        clips.append(
            ("Trailing", operations[right][0])
        )

    return clips


# ============================================================
# Soft-clip sequence matching
# ============================================================

def reverse_complement(sequence):

    return sequence.translate(
        COMPLEMENT
    )[::-1].upper()


def mismatch_count(query, target):

    return sum(
        a != b or a == "N" or b == "N"
        for a, b in zip(query, target)
    )


def find_all_hits(reference, query, max_mismatches):

    """Return all ungapped hits on both orientations."""

    if len(query) > len(reference):
        return []

    orientations = [
        ("+", query),
        ("-", reverse_complement(query))
    ]

    hits = {}

    for orientation, oriented_query in orientations:

        if max_mismatches == 0:

            seeds = [(0, oriented_query)]

        else:

            split_at = len(oriented_query) // 2

            seeds = [
                (0, oriented_query[:split_at]),
                (
                    split_at,
                    oriented_query[split_at:]
                )
            ]

        for query_offset, seed in seeds:

            search_from = 0

            while True:

                seed_position = reference.find(
                    seed,
                    search_from
                )

                if seed_position < 0:
                    break

                start0 = seed_position - query_offset

                if (
                    0 <= start0
                    <= len(reference) - len(oriented_query)
                ):

                    target = reference[
                        start0:start0 + len(oriented_query)
                    ]

                    mismatches = mismatch_count(
                        oriented_query,
                        target
                    )

                    if mismatches <= max_mismatches:

                        hits[
                            (start0, orientation)
                        ] = mismatches

                search_from = seed_position + 1

    return [
        {
            "start0": start0,
            "orientation": orientation,
            "mismatch": mismatches
        }
        for (start0, orientation), mismatches
        in sorted(hits.items())
    ]


# ============================================================
# Output
# ============================================================

def write_tsv(path, columns, rows):

    os.makedirs(
        os.path.dirname(os.path.abspath(path)),
        exist_ok=True
    )

    fd, temp_path = tempfile.mkstemp(
        prefix=".tmp_softclip_",
        dir=os.path.dirname(os.path.abspath(path)),
        text=True
    )

    try:

        with os.fdopen(
            fd, "w", encoding="utf-8"
        ) as handle:

            handle.write(
                "\t".join(columns) + "\n"
            )

            for row in rows:

                values = []

                for column in columns:

                    value = row.get(column, "NA")

                    if value is None or value == "":
                        value = "NA"

                    values.append(str(value))

                handle.write(
                    "\t".join(values) + "\n"
                )

        os.replace(temp_path, path)

    except Exception:

        try:
            os.unlink(temp_path)
        except OSError:
            pass

        raise


def opposite_strand(strand):

    return "-" if strand == "+" else "+"


# ============================================================
# Main analysis
# ============================================================

def main():

    args = parse_args()

    for label, path in (
        ("Config", args.Config),
        ("Bam", args.Bam),
        ("GeneAnnotation", args.GeneAnnotation),
        ("GeneList", args.GeneList),
    ):

        if (
            not os.path.isabs(path)
            or not os.path.isfile(path)
            or not os.path.getsize(path)
        ):
            raise ValueError(
                f"{label} must be an existing absolute file: {path}"
            )

    if not os.path.isabs(args.OutDir):
        raise ValueError("OutDir must be absolute")

    if not re.fullmatch(
        r"[A-Za-z0-9_.-]+", args.Sample
    ):
        raise ValueError("Invalid Sample ID")

    os.makedirs(args.OutDir, exist_ok=True)

    config = read_config(args.Config)

    samtools = config.get("SAMTOOLS", "")
    reference_path = config.get("REFERENCE_FASTA", "")

    if not samtools:
        raise ValueError("Missing SAMTOOLS")

    if (
        not reference_path
        or not os.path.isabs(reference_path)
        or not os.path.isfile(reference_path)
    ):
        raise ValueError("Invalid REFERENCE_FASTA")

    # Parameters

    min_mapq = parse_int(config, "MIN_MAPQ", 20, 0)

    min_softclip = parse_int(
        config, "MIN_SOFTCLIP_LENGTH", 20, 1
    )

    min_primary = parse_int(
        config, "MIN_PRIMARY_ALIGNMENT_LENGTH", 20, 1
    )

    max_mismatches = parse_int(
        config, "MAX_SOFTCLIP_MISMATCHES", 1, 0
    )

    search_flank = parse_int(
        config, "SOFTCLIP_SEARCH_FLANK", 10000, 0
    )

    min_del_size = parse_int(
        config, "MIN_DEL_SIZE", 1, 1
    )

    exclude_duplicates = parse_bool(
        config.get("EXCLUDE_DUPLICATES", "1"),
        "EXCLUDE_DUPLICATES"
    )

    allow_insertion = parse_bool(
        config.get("ALLOW_SOFTCLIP_INSERTION", "false"),
        "ALLOW_SOFTCLIP_INSERTION"
    )

    allow_deletion = parse_bool(
        config.get("ALLOW_SOFTCLIP_DELETION", "false"),
        "ALLOW_SOFTCLIP_DELETION"
    )

    if max_mismatches > 1:
        raise ValueError(
            "MAX_SOFTCLIP_MISMATCHES supports 0 or 1"
        )

    if allow_insertion or allow_deletion:
        raise ValueError(
            "This version uses ungapped matching only. "
            "ALLOW_SOFTCLIP_INSERTION and "
            "ALLOW_SOFTCLIP_DELETION must be false."
        )

    # Load target gene regions

    gene_regions = load_gene_regions(
        args.GeneAnnotation,
        args.GeneList,
        search_flank
    )

    fasta = IndexedFasta(
        reference_path,
        samtools
    )

    prepared_regions = []

    for region in gene_regions:

        contig = fasta.resolve_contig(
            region["chrom"]
        )

        if contig is None:

            log(
                f"[WARN] Reference contig missing: "
                f"{region['gene']} {region['chrom']}"
            )

            continue

        contig_length = fasta.index[contig][0]

        start = max(
            1, region["search_start"]
        )

        end = min(
            contig_length, region["search_end"]
        )

        if start > end:
            continue

        prepared_regions.append(
            dict(
                region,
                fasta_contig=contig,
                search_start=start,
                search_end=end,
                sequence=fasta.fetch(
                    contig, start, end
                )
            )
        )

    if not prepared_regions:

        fasta.close()

        raise ValueError(
            "No target-gene reference regions found"
        )

    regions_by_chrom = {}

    for region in prepared_regions:

        regions_by_chrom.setdefault(
            region["chrom"], []
        ).append(region)

    # BAM filters:
    # unmapped + secondary + QC fail + supplementary
    # optionally duplicate

    flag_mask = (
        0x4 | 0x100 | 0x200 | 0x800
    )

    if exclude_duplicates:
        flag_mask |= 0x400

    command = [
        samtools,
        "view",
        "-F", str(flag_mask),
        args.Bam
    ]

    log("[CMD] " + " ".join(command))

    process = subprocess.Popen(
        command,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True
    )

    alignment_rows = []
    candidate_rows = []

    counters = {
        "primary_records": 0,
        "low_mapq_records": 0,
        "records_with_terminal_softclip": 0,
        "softclips_below_min_length": 0,
        "softclip_queries": 0,
        "reference_hits": 0,
        "valid_del_candidates": 0,
        "multi_hit_softclips": 0,
    }

    try:

        for line in process.stdout:

            fields = line.rstrip("\r\n").split("\t")

            if len(fields) < 11:
                continue

            (
                qname, flag_text, chrom,
                pos_text, mapq_text, cigar,
                _, _, _, seq, _
            ) = fields[:11]

            try:

                flag = int(flag_text)
                pos = int(pos_text)
                mapq = int(mapq_text)

                operations = parse_cigar(cigar)

                (
                    query_length,
                    reference_length,
                    aligned_length
                ) = cigar_metrics(operations)

            except (ValueError, TypeError):
                continue

            counters["primary_records"] += 1

            if mapq < min_mapq:

                counters["low_mapq_records"] += 1
                continue

            if chrom == "*" or pos < 1 or seq == "*":
                continue

            seq = seq.upper()

            if query_length != len(seq):
                continue

            if reference_length < 1:
                continue

            if aligned_length < min_primary:
                continue

            clips = terminal_softclips(operations)

            if not clips:
                continue

            counters["records_with_terminal_softclip"] += 1

            primary_end = (
                pos + reference_length - 1
            )

            primary_strand = (
                "-" if flag & 0x10 else "+"
            )

            # Associate primary alignment with target genes

            overlapping_regions = [
                region
                for region in regions_by_chrom.get(chrom, [])
                if (
                    primary_end >= region["search_start"]
                    and pos <= region["search_end"]
                )
            ]

            if not overlapping_regions:
                continue

            for clip_type, clip_length in clips:

                if clip_length < min_softclip:

                    counters["softclips_below_min_length"] += 1
                    continue

                if clip_type == "Leading":
                    clip_sequence = seq[:clip_length]
                else:
                    clip_sequence = seq[-clip_length:]

                if not re.fullmatch(
                    r"[ACGTN]+", clip_sequence
                ):
                    continue

                counters["softclip_queries"] += 1

                for region in overlapping_regions:

                    hits = find_all_hits(
                        region["sequence"],
                        clip_sequence,
                        max_mismatches
                    )

                    hit_count = len(hits)

                    counters["reference_hits"] += hit_count

                    hit_records = []

                    for hit in hits:

                        hit_start = (
                            region["search_start"]
                            + hit["start0"]
                        )

                        hit_end = (
                            hit_start + clip_length - 1
                        )

                        # BAM SEQ is reverse-complemented for
                        # FLAG 0x10. Therefore, a '+' search hit
                        # corresponds to the primary read strand.

                        hit_strand = (
                            primary_strand
                            if hit["orientation"] == "+"
                            else opposite_strand(primary_strand)
                        )

                        reason = "Valid_DEL"

                        del_start = "NA"
                        del_end = "NA"
                        del_length = "NA"

                        if hit_strand != primary_strand:

                            reason = "Opposite_Strand"

                        elif clip_type == "Leading":

                            if hit_end >= pos:

                                reason = "Not_Upstream"

                            else:

                                del_start = hit_end + 1
                                del_end = pos - 1

                                del_length = (
                                    del_end - del_start + 1
                                )

                        else:

                            if hit_start <= primary_end:

                                reason = "Not_Downstream"

                            else:

                                del_start = primary_end + 1
                                del_end = hit_start - 1

                                del_length = (
                                    del_end - del_start + 1
                                )

                        if (
                            reason == "Valid_DEL"
                            and int(del_length) < min_del_size
                        ):

                            reason = "DEL_Below_Minimum"

                            del_start = "NA"
                            del_end = "NA"
                            del_length = "NA"

                        hit_records.append({

                            "SampleID": args.Sample,
                            "Read_Name": qname,
                            "Flag": flag,
                            "Gene": region["gene"],

                            "Clip_Type": clip_type,
                            "Clip_Length": clip_length,
                            "Clip_Sequence": clip_sequence,

                            "Primary_Chrom": chrom,
                            "Primary_Start": pos,
                            "Primary_End": primary_end,
                            "Primary_CIGAR": cigar,
                            "Primary_MAPQ": mapq,
                            "Primary_Strand": primary_strand,
                            "Primary_Aligned_Length": aligned_length,

                            "Hit_Chrom": chrom,
                            "Hit_Start": hit_start,
                            "Hit_End": hit_end,
                            "Hit_Orientation": hit["orientation"],
                            "Hit_Strand": hit_strand,
                            "Mismatch": hit["mismatch"],

                            "Hit_Count": hit_count,
                            "Candidate_Reason": reason,

                            "DEL_Start": del_start,
                            "DEL_End": del_end,
                            "DEL_Length": del_length,
                        })

                    valid_count = sum(
                        row["Candidate_Reason"] == "Valid_DEL"
                        for row in hit_records
                    )

                    if valid_count > 1:
                        counters["multi_hit_softclips"] += 1

                    if valid_count == 0:
                        status = "NoCandidate"
                    elif valid_count == 1:
                        status = "Unique"
                    else:
                        status = "MultiHit"

                    # No matching reference position

                    if not hit_records:

                        alignment_rows.append({

                            "SampleID": args.Sample,
                            "Read_Name": qname,
                            "Flag": flag,
                            "Gene": region["gene"],

                            "Clip_Type": clip_type,
                            "Clip_Length": clip_length,
                            "Clip_Sequence": clip_sequence,

                            "Primary_Chrom": chrom,
                            "Primary_Start": pos,
                            "Primary_End": primary_end,
                            "Primary_CIGAR": cigar,
                            "Primary_MAPQ": mapq,
                            "Primary_Strand": primary_strand,
                            "Primary_Aligned_Length": aligned_length,

                            "Hit_Count": 0,
                            "Valid_DEL_Hit_Count": 0,
                            "Candidate_Status": "NoCandidate",
                            "Candidate_Reason": "No_Match",
                        })

                        continue

                    # Keep every hit, including multi-mapping hits

                    for row in hit_records:

                        row["Valid_DEL_Hit_Count"] = valid_count
                        row["Candidate_Status"] = status

                        alignment_rows.append(row)

                        if row["Candidate_Reason"] == "Valid_DEL":

                            candidate_rows.append({
                                key: row.get(key, "NA")
                                for key in CANDIDATE_COLUMNS
                            })

                            counters["valid_del_candidates"] += 1

        process.stdout.close()

        stderr_text = process.stderr.read()
        process.stderr.close()

        return_code = process.wait()

        if return_code != 0:

            raise RuntimeError(
                f"samtools view failed: {stderr_text.strip()}"
            )

    finally:

        fasta.close()

    # --------------------------------------------------------
    # Write output
    # --------------------------------------------------------

    out_alignments = os.path.join(
        args.OutDir,
        "softclip_alignments.tsv"
    )

    out_candidates = os.path.join(
        args.OutDir,
        "softclip_deletion_candidates.tsv"
    )

    write_tsv(
        out_alignments,
        ALIGNMENT_COLUMNS,
        alignment_rows
    )

    write_tsv(
        out_candidates,
        CANDIDATE_COLUMNS,
        candidate_rows
    )

    for key in sorted(counters):

        log(
            f"[INFO] {key}: {counters[key]}"
        )

    log(
        f"[INFO] Alignment results: {out_alignments}"
    )

    log(
        f"[INFO] DEL candidates: {out_candidates}"
    )

    log(
        "[INFO] All matching positions retained; "
        "multi-hit candidates were not discarded"
    )

    return 0


if __name__ == "__main__":

    try:
        raise SystemExit(main())

    except Exception as exc:

        log(f"[ERROR] {exc}")

        raise SystemExit(1)


