#!/usr/bin/env python3
"""Validate metagenomic FASTA/FASTQ reads and write a prefixed FASTA and QC table."""

import argparse
import gzip
import hashlib
import math
import os
import shutil
import sys
import tempfile
from collections import Counter

import Bio.SeqIO.QualityIO
from Bio.Data.IUPACData import ambiguous_dna_letters
from Bio.SeqIO.FastaIO import SimpleFastaParser
from Bio.SeqUtils import gc_fraction

VALID_BASES = frozenset(ambiguous_dna_letters.upper())
INVALID_BASES_TRANSLATION = str.maketrans("", "", "".join(VALID_BASES))
BAD_HEADER_CHARS = set(" \t\n\r>")
CHECKSUM_ALGORITHMS = ("md5", "sha1", "sha256", "sha384", "sha512")


def parse_args() -> argparse.Namespace:
    """2. Define las opciones de linea de comandos y devuelve los valores proporcionados."""
    parser = argparse.ArgumentParser(
        description="Validate metagenomic reads and produce a prefixed FASTA and QC table."
    )
    parser.add_argument("--input_file", required=True, help="Input FASTA/FASTQ file, optionally gzip-compressed")
    parser.add_argument("--nslots", type=int, default=12, help="Retained for pipeline compatibility")
    parser.add_argument(
        "--output_dir",
        default="mg-traits-out",
        help="Output root (default: mg-traits-out; creates module1/<sample_name>/)",
    )
    parser.add_argument("--overwrite", action="store_true", help="Replace an existing output directory")
    parser.add_argument("--sample_name", default="metagenomex", help="Sample identifier used in FASTA headers")
    parser.add_argument("--id_sep", default="|", help="Separator between sample name and original header")
    parser.add_argument(
        "--checksum",
        nargs="?",
        const="sha256",
        choices=CHECKSUM_ALGORITHMS,
        help="Also include the input checksum in the QC TSV; selects the algorithm logged for input and output (default: sha256)",
    )
    parser.add_argument("--out_stats", help="QC TSV path inside module1/<sample_name>/ (default: <sample_name>_filescheck.tsv)")
    parser.add_argument("--min_read_length", type=int, default=300, help="Count reads shorter than this (default: 300)")
    parser.add_argument("--max_read_length", type=int, default=450, help="Count reads longer than this (default: 450)")
    return parser.parse_args()


def open_text_input(path: str):
    """3. Abre el archivo como texto, detectando gzip por su firma binaria."""
    with open(path, "rb") as probe:
        compressed = probe.read(2) == b"\x1f\x8b"
    opener = gzip.open if compressed else open
    return opener(path, "rt", encoding="utf-8")


def detect_format(path: str, handle) -> str:
    """Determine format from the extension or the first non-empty line."""
    extension = os.path.basename(path).lower()
    if extension.endswith(".gz"):
        extension = extension[:-3]

    position = handle.tell()
    first = ""
    for line in handle:
        if line.strip():
            first = line.lstrip()[:1]
            break
    handle.seek(position)
    if extension.endswith((".fastq", ".fq")):
        if first != "@":
            raise ValueError("FASTQ input must start with a record header")
        return "fastq"
    if extension.endswith((".fasta", ".fa", ".fna", ".fas")):
        if first != ">":
            raise ValueError("FASTA input must start with a record header")
        return "fasta"
    if first == ">":
        return "fasta"
    if first == "@":
        return "fastq"
    raise ValueError("input format is not recognizable as FASTA or FASTQ")


def iter_fasta_records(handle):
    """Parse FASTA with Biopython's fast tuple parser and reject empty records."""
    found_record = False
    for header, sequence in SimpleFastaParser(handle):
        found_record = True
        header = header.strip()
        if not header:
            raise ValueError("empty FASTA header")
        sequence = sequence.upper()
        if not sequence:
            raise ValueError(f"FASTA record {header!r} has no sequence")
        yield header, sequence
    if not found_record:
        raise ValueError("input contains no FASTA records")


def iter_fastq_records(handle):
    """Parse FASTQ with Biopython's low-overhead iterator."""
    found_record = False
    for header, sequence, _ in Bio.SeqIO.QualityIO.FastqGeneralIterator(handle):
        found_record = True
        header = header.strip()
        sequence = sequence.upper()
        if not header:
            raise ValueError("empty FASTQ header")
        if not sequence:
            raise ValueError(f"FASTQ record {header!r} has no sequence")
        yield header, sequence
    if not found_record:
        raise ValueError("input contains no FASTQ records")


def calculate_metrics(
    length_counts: Counter,
    total_bases: int,
    below_min: int,
    above_max: int,
    gc_bases: float,
) -> dict:
    """Calculate read statistics from accumulated counts."""
    total_reads = sum(length_counts.values())
    if not total_reads:
        raise ValueError("input contains no reads")
    sorted_lengths = sorted(length_counts)

    def percentile_for_rank(rank: int) -> int:
        cumulative = 0
        for length in sorted_lengths:
            cumulative += length_counts[length]
            if cumulative >= rank:
                return length
        raise ValueError("cannot calculate a percentile for an empty input")

    first_middle = (total_reads + 1) // 2
    second_middle = (total_reads + 2) // 2
    median = (
        percentile_for_rank(first_middle) + percentile_for_rank(second_middle)
    ) / 2
    return {
        "total_reads": total_reads,
        "total_bases": total_bases,
        "gc_percent": round(gc_bases * 100 / total_bases, 6),
        "min_length": sorted_lengths[0],
        "max_length": sorted_lengths[-1],
        "mean_length": total_bases / total_reads,
        "median_length": median,
        "mode_length": min(length_counts, key=lambda length: (-length_counts[length], length)),
        "length_p5": percentile_for_rank(max(1, math.ceil(total_reads * 0.05))),
        "length_p25": percentile_for_rank(max(1, math.ceil(total_reads * 0.25))),
        "length_p50": percentile_for_rank(max(1, math.ceil(total_reads * 0.50))),
        "length_p75": percentile_for_rank(max(1, math.ceil(total_reads * 0.75))),
        "length_p95": percentile_for_rank(max(1, math.ceil(total_reads * 0.95))),
        "reads_below_min_length": below_min,
        "reads_above_max_length": above_max,
    }


def write_log(log_path: str, status: str, message: str) -> None:
    """Write a SUCCESS, ERROR, or WARNING message to the log."""
    try:
        os.makedirs(os.path.dirname(log_path), exist_ok=True)
        with open(log_path, "a", encoding="utf-8") as log:
            log.write(f"{status}: {message}\n")
    except OSError as exc:
        print(f"ERROR: cannot write log file {log_path}: {exc}", file=sys.stderr)


def file_checksum(path: str, algorithm: str = "sha256") -> str:
    """Calcula el checksum de un archivo leyendo bloques para limitar el uso de memoria."""
    digest = hashlib.new(algorithm)
    with open(path, "rb") as source:
        for block in iter(lambda: source.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main() -> int:
    """Validate input, write normalized FASTA, and report QC metrics."""
    args = parse_args()
    output_root = os.path.abspath(args.output_dir)
    safe_sample_name = (
        args.sample_name
        if args.sample_name
        and not (BAD_HEADER_CHARS & set(args.sample_name))
        and not (set('/\\<>:"|?*') & set(args.sample_name))
        and args.sample_name not in (".", "..")
        else "processing"
    )
    output_dir = os.path.join(output_root, "module1", safe_sample_name)
    log_path = os.path.join(output_dir, f"{safe_sample_name}.log")

    if args.nslots < 1:
        message = "--nslots must be at least 1"
        print(f"ERROR: {message}", file=sys.stderr)
        write_log(log_path, "ERROR", message)
        return 2
    if args.min_read_length < 0 or args.max_read_length < args.min_read_length:
        message = "read length limits must be non-negative and max >= min"
        print(f"ERROR: {message}", file=sys.stderr)
        write_log(log_path, "ERROR", message)
        return 2
    if (
        not args.sample_name
        or BAD_HEADER_CHARS & set(args.sample_name)
        or set('/\\<>:"|?*') & set(args.sample_name)
        or args.sample_name in (".", "..")
    ):
        message = "--sample_name must be a filename-safe identifier without whitespace"
        print(f"ERROR: {message}", file=sys.stderr)
        write_log(log_path, "ERROR", message)
        return 2
    if not args.id_sep or BAD_HEADER_CHARS & set(args.id_sep):
        message = "--id_sep must be non-empty and contain no whitespace or '>'"
        print(f"ERROR: {message}", file=sys.stderr)
        write_log(log_path, "ERROR", message)
        return 2

    input_path = os.path.abspath(args.input_file)
    if not os.path.isfile(input_path) or os.path.getsize(input_path) == 0:
        message = f"input file does not exist or is empty: {args.input_file}"
        print(f"ERROR: {message}", file=sys.stderr)
        write_log(log_path, "ERROR", message)
        return 1

    fasta_path = os.path.join(output_dir, f"{args.sample_name}.fasta")
    stats_path = os.path.abspath(
        args.out_stats or os.path.join(output_dir, f"{args.sample_name}_filescheck.tsv")
    )
    try:
        if os.path.commonpath([output_dir, stats_path]) != output_dir:
            message = "--out_stats must be inside the module1/sample output directory"
            print(f"ERROR: {message}", file=sys.stderr)
            write_log(log_path, "ERROR", message)
            return 1
    except ValueError:
        message = "--out_stats must be inside the module1/sample output directory"
        print(f"ERROR: {message}", file=sys.stderr)
        write_log(log_path, "ERROR", message)
        return 1
    normalized_stats = os.path.normcase(stats_path)
    normalized_fasta = os.path.normcase(fasta_path)
    normalized_input = os.path.normcase(input_path)
    if normalized_stats in (normalized_input, normalized_fasta) or normalized_fasta == normalized_input:
        message = "output paths must not overwrite each other or the input file"
        print(f"ERROR: {message}", file=sys.stderr)
        write_log(log_path, "ERROR", message)
        return 1
    if os.path.exists(output_dir) and not os.path.isdir(output_dir):
        message = f"output path exists and is not a directory: {output_dir}"
        print(f"ERROR: {message}", file=sys.stderr)
        write_log(log_path, "ERROR", message)
        return 1
    output_dir_created = not os.path.exists(output_dir)
    if os.path.isdir(output_dir):
        if not args.overwrite:
            message = f"{output_dir} already exists; use --overwrite to replace it"
            print(f"ERROR: {message}", file=sys.stderr)
            write_log(log_path, "ERROR", message)
            return 1
        try:
            if os.path.commonpath([input_path, output_dir]) == output_dir:
                message = "refusing to overwrite an output directory that contains the input file"
                print(f"ERROR: {message}", file=sys.stderr)
                write_log(log_path, "ERROR", message)
                return 1
        except ValueError:
            pass
        try:
            shutil.rmtree(output_dir)
        except OSError as exc:
            message = f"cannot replace output directory {output_dir}: {exc}"
            print(f"ERROR: {message}", file=sys.stderr)
            write_log(log_path, "ERROR", message)
            return 1
    try:
        os.makedirs(output_dir, exist_ok=True)
    except OSError as exc:
        message = f"cannot create output directory {output_dir}: {exc}"
        print(f"ERROR: {message}", file=sys.stderr)
        write_log(log_path, "ERROR", message)
        return 1
    try:
        os.makedirs(os.path.dirname(stats_path), exist_ok=True)
    except OSError as exc:
        message = f"cannot create statistics directory {os.path.dirname(stats_path)}: {exc}"
        print(f"ERROR: {message}", file=sys.stderr)
        write_log(log_path, "ERROR", message)
        return 1

    fasta_tmp = None
    stats_tmp = None
    completed = False
    try:
        with open_text_input(input_path) as source:
            file_format = detect_format(input_path, source)
            records = iter_fasta_records(source) if file_format == "fasta" else iter_fastq_records(source)
            length_counts = Counter()
            total_bases = 0
            gc_bases = 0.0
            below_min = 0
            above_max = 0

            with tempfile.NamedTemporaryFile(
                mode="w", encoding="utf-8", newline="\n", dir=output_dir,
                prefix=f".{args.sample_name}.", suffix=".fasta.tmp", delete=False
            ) as output:
                fasta_tmp = output.name
                for header, sequence in records:
                    invalid = sequence.translate(INVALID_BASES_TRANSLATION)
                    if invalid:
                        raise ValueError(
                            f"record {header!r} contains invalid nucleotide characters: "
                            f"{', '.join(sorted(set(invalid)))}"
                        )
                    if not header.startswith(f"{args.sample_name}{args.id_sep}"):
                        header = f"{args.sample_name}{args.id_sep}{header}"
                    output.write(f">{header}\n{sequence}\n")
                    length = len(sequence)
                    length_counts[length] += 1
                    total_bases += length
                    gc_bases += gc_fraction(sequence, ambiguous="ignore") * length
                    below_min += length < args.min_read_length
                    above_max += length > args.max_read_length

        metrics = calculate_metrics(
            length_counts, total_bases, below_min, above_max, gc_bases
        )
        checksum_algorithm = args.checksum or "sha256"
        input_checksum = file_checksum(input_path, checksum_algorithm)
        if args.checksum:
            metrics["input_checksum_" + args.checksum] = input_checksum

        with tempfile.NamedTemporaryFile(
            mode="w", encoding="utf-8", newline="", dir=os.path.dirname(stats_path),
            prefix=".filescheck.", suffix=".tmp", delete=False
        ) as stats:
            stats_tmp = stats.name
            stats.write("sample_id\tmetric\tvalue\n")
            for metric, value in metrics.items():
                stats.write(f"{args.sample_name}\t{metric}\t{value}\n")

        output_checksum = file_checksum(fasta_tmp, checksum_algorithm)
        os.replace(fasta_tmp, fasta_path)
        fasta_tmp = None
        os.replace(stats_tmp, stats_path)
        stats_tmp = None
        completed = True
    except (OSError, UnicodeError, EOFError, ValueError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        write_log(log_path, "ERROR", str(exc))
        return 1
    finally:
        for temporary_path in (fasta_tmp, stats_tmp):
            if temporary_path and os.path.exists(temporary_path):
                os.remove(temporary_path)
        if not completed and output_dir_created and os.path.isdir(output_dir):
            try:
                os.rmdir(output_dir)
            except OSError as cleanup_error:
                message = f"could not remove empty output directory: {cleanup_error}"
                print(f"WARNING: {message}", file=sys.stderr)
                write_log(log_path, "WARNING", message)

    success_message = f"Completed QC for {metrics['total_reads']} reads"
    print(f"{success_message}.")
    print(f"FASTA: {fasta_path}")
    print(f"Statistics: {stats_path}")
    write_log(
        log_path,
        "SUCCESS",
        f"{success_message}; FASTA: {fasta_path}; Statistics: {stats_path}",
    )
    write_log(
        log_path,
        "INFO",
        f"Input {file_format.upper()}: {input_path}; "
        f"{checksum_algorithm}: {input_checksum}",
    )
    write_log(
        log_path,
        "INFO",
        f"Output FASTA: {fasta_path}; {checksum_algorithm}: {output_checksum}",
    )
    if metrics["reads_below_min_length"] or metrics["reads_above_max_length"]:
        warning_message = (
            f"{metrics['reads_below_min_length']} reads shorter than "
            f"{args.min_read_length} bp; {metrics['reads_above_max_length']} reads longer than "
            f"{args.max_read_length} bp"
        )
        print(f"WARNING: {warning_message}.", file=sys.stderr)
        write_log(log_path, "WARNING", warning_message)
    return 0


if __name__ == "__main__":
    sys.exit(main())
