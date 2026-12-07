"""Extract one record from a four-line FASTQ file for teaching use.

Format reference: NCBI SRA File Format Guide, FASTQ files:
https://www.ncbi.nlm.nih.gov/sra/docs/submitformats/#fastq-files

This independent helper does not change the primer-design core. It accepts
unwrapped, four-line FASTQ only, optionally gzip-compressed. It drops quality
scores without filtering, trimming, correcting, assembling, or joining reads.
The selected read is a demonstration template, not an assembled reference.
"""

import argparse
import gzip
from pathlib import Path


def extract_record(input_path, record_number):
    """Return (name, DNA) for a one-based record number.

    Validate each record up to and including the selected record. Records
    after that point are not read or validated. Empty lines are not skipped:
    doing so could silently shift the four-line record boundaries.
    """
    if isinstance(record_number, bool) or not isinstance(record_number, int):
        raise ValueError("Record number must be an integer.")
    if record_number < 1:
        raise ValueError("Record number must be at least 1.")

    path = Path(input_path)
    opener = gzip.open if path.suffix.lower() == ".gz" else open
    with opener(path, "rt", encoding="ascii") as handle:
        for number in range(1, record_number + 1):
            header = handle.readline()
            if not header:
                raise ValueError(f"Record {record_number} was not found.")
            lines = [handle.readline() for _ in range(3)]
            if any(line == "" for line in lines):
                raise ValueError(f"Incomplete FASTQ record {number}.")

            header = header.rstrip("\r\n")
            sequence, separator, quality = (
                line.rstrip("\r\n") for line in lines
            )
            if not header.startswith("@") or not header[1:].strip():
                raise ValueError(f"Invalid header in record {number}.")
            if not separator.startswith("+"):
                raise ValueError(
                    f"Invalid separator in record {number}; "
                    "only unwrapped four-line FASTQ is supported."
                )
            # FASTQ permits a repeated identifier after '+'. When present,
            # require the identifier text to match the header text.
            if separator[1:] and separator[1:] != header[1:]:
                raise ValueError(f"Repeated header mismatch in record {number}.")
            if not sequence or len(sequence) != len(quality):
                raise ValueError(f"Sequence/quality length mismatch in record {number}.")
            if any(ord(char) < 33 or ord(char) > 126 for char in quality):
                raise ValueError(f"Invalid quality characters in record {number}.")

            if number == record_number:
                dna = sequence.upper()
                if any(base not in "ACGT" for base in dna):
                    raise ValueError(
                        "Selected read contains unsupported bases; "
                        "the primer core accepts A/C/G/T only."
                    )
                if len(dna) > 10000:
                    raise ValueError("Selected read exceeds the core's 10,000 bp limit.")
                return header[1:], dna


def convert(input_path, output_path, record_number):
    """Write exactly one FASTA record without overwriting existing files."""
    name, dna = extract_record(input_path, record_number)
    # Exclusive creation protects the input and existing output files.
    with Path(output_path).open("x", encoding="utf-8") as output:
        output.write(f">{name}\n")
        for start in range(0, len(dna), 80):
            output.write(dna[start:start + 80] + "\n")
    return name, len(dna)


def main():
    """Select a record explicitly; do not silently choose the first read."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--record", type=int, required=True)
    args = parser.parse_args()
    try:
        name, length = convert(args.input, args.output, args.record)
    except (OSError, ValueError, UnicodeError, EOFError) as error:
        parser.exit(2, f"Error: {error}\n")
    print(f"Extracted record {args.record}: {name} ({length} bp)")
    print("Quality scores discarded; no quality control or assembly performed.")
    print("Choose target coordinates within this read, with sufficient flanks.")


if __name__ == "__main__":
    main()
