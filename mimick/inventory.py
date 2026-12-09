#!/usr/bin/env python3
"""Summarize contiguous Mimick molecules from a four-line FASTQ."""

import argparse
import gzip
import sys
from contextlib import nullcontext


def summarize(handle):
    print("barcode\tmolecule\tinserts\tinsertLengths")
    current = None
    inserts = {}
    line_number = 0

    def write_molecule():
        barcode, _, molecule = current
        lengths = ", ".join(str(end - start + 1) for start, end in inserts)
        print(f"{barcode}\t{molecule}\t{len(inserts)}\t[{lengths}]")

    for line_number, line in enumerate(handle, 1):
        # Only inspect headers. Quality strings can also start with @.
        if (line_number - 1) % 4:
            continue
        if not line.startswith("@"):
            raise ValueError(f"line {line_number}: expected a FASTQ header")

        name, *tags = line.split()
        barcode = next((tag[5:] for tag in tags if tag.startswith("BX:Z:")), "")
        if not barcode:
            raise ValueError(f"line {line_number}: missing BX:Z barcode")
        try:
            chrom_hap, molecule, insert = name[1:].split("|")
            start, end = map(int, insert.split("/", 1)[0].split(":"))
        except ValueError:
            raise ValueError(f"line {line_number}: invalid Mimick header") from None
        if end < start:
            raise ValueError(f"line {line_number}: insert end precedes its start")

        key = (barcode, chrom_hap, molecule)
        if key != current:
            if current is not None:
                write_molecule()
            current = key
            inserts.clear()
        # The ordered dict counts both mates of a coordinate interval once.
        inserts[start, end] = None

    if line_number % 4:
        raise ValueError(f"line {line_number}: incomplete FASTQ record")
    if current is not None:
        write_molecule()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fastq", help="FASTQ path, gzip-compressed path, or - for stdin")
    path = parser.parse_args().fastq
    try:
        if path == "-":
            source = nullcontext(sys.stdin)
        elif path.lower().endswith((".gz", ".bgz", ".bgzf")):
            source = gzip.open(path, "rt", encoding="utf-8")
        else:
            source = open(path, encoding="utf-8")
        with source as handle:
            summarize(handle)
    except BrokenPipeError:
        return
    except (ValueError, OSError, EOFError) as error:
        parser.exit(2, f"{parser.prog}: {error}\n")


if __name__ == "__main__":
    main()
