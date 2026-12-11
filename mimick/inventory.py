#!/usr/bin/env python3
"""Summarize contiguous Mimick molecules from FASTQ headers."""

import argparse
import gzip
import sys
from contextlib import nullcontext

def summarize(handle):
    print("chromHap\tbarcode\tmolecule\tfragments\tfragmentLengths")
    current = None
    inserts = {}

    def write_molecule():
        barcode, _, molecule = current
        lengths = ", ".join(str(end - start + 1) for start, end in inserts)
        print(f"{chrom_hap}\t{barcode}\t{molecule}\t{len(inserts)}\t[{lengths}]")

    for line_number, line in enumerate(handle, 1):
        # Mimick writes I for every quality score, so only headers start with @.
        if not line.startswith("@"):
            continue

        name, *tags = line.split()
        barcode = next((tag[5:] for tag in tags if tag.startswith("BX:Z:")), "")
        try:
            fields = name[1:].split("|")
            if len(fields) not in (3, 4):
                raise ValueError

            chrom_hap, molecule, insert = fields[:3]
            tenx_barcode = fields[3] if len(fields) == 4 else ""
            coords, stlfr_marker, stlfr_barcode = insert.partition("#")
            start_text, end_text, *tellseq_barcode = coords.split(":", 2)
            start = int(start_text)
            end = int(end_text.split("/", 1)[0])
        except ValueError:
            raise ValueError(f"line {line_number}: invalid Mimick header") from None

        if not barcode:
            if tenx_barcode:
                barcode = tenx_barcode
            elif stlfr_marker:
                barcode = stlfr_barcode
            elif tellseq_barcode:
                barcode = tellseq_barcode[0]
        if not barcode:
            raise ValueError(
                f"line {line_number}: missing BX:Z, 10x, stLFR, or TELL-Seq barcode"
            )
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

