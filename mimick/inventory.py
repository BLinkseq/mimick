#!/usr/bin/env python3
"""Summarize contiguous Mimick molecules from one FASTQ, such as R1 or R2."""

import argparse
import gzip
import sys
from contextlib import nullcontext


def summarize(handle):
    print("chromHap\tbarcode\tmolecule\tfragments\tfragmentLengths")
    current = None
    insert_lengths = []
    molecule_count = 0
    total_molecule_length = 0
    total_molecule_coverage = 0.0
    non_singleton_count = 0
    total_non_singleton_coverage = 0.0
    total_insert_count = 0
    total_insert_length = 0

    def write_molecule():
        nonlocal molecule_count, total_molecule_length, total_molecule_coverage
        nonlocal non_singleton_count, total_non_singleton_coverage
        nonlocal total_insert_count, total_insert_length

        barcode, chrom_hap, molecule = current
        try:
            start, end = map(int, molecule.split(":"))
            molecule_length = end - start + 1
            if molecule_length <= 0:
                raise ValueError
        except ValueError:
            raise ValueError(f"invalid molecule interval: {molecule!r}") from None

        insert_count = len(insert_lengths)
        insert_bases = sum(insert_lengths)
        lengths = ", ".join(map(str, insert_lengths))
        print(f"{chrom_hap}\t{barcode}\t{molecule}\t{insert_count}\t[{lengths}]")

        molecule_count += 1
        total_molecule_length += molecule_length
        coverage = insert_bases / molecule_length
        total_molecule_coverage += coverage
        if insert_count > 1:
            non_singleton_count += 1
            total_non_singleton_coverage += coverage
        total_insert_count += insert_count
        total_insert_length += insert_bases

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
            insert_lengths.clear()
        insert_lengths.append(end - start + 1)

    if current is None:
        print("No molecules found. Averages unavailable.", file=sys.stderr)
        return

    write_molecule()
    mean_non_singleton_coverage = (
        f"{total_non_singleton_coverage / non_singleton_count:.2%}"
        if non_singleton_count
        else "n/a"
    )
    print(
        f"Mean molecule length: {total_molecule_length / molecule_count:.2f} bp",
        f"Mean molecule coverage (including singletons): {total_molecule_coverage / molecule_count:.2%}",
        f"Mean molecule coverage (excluding singletons): {mean_non_singleton_coverage}",
        f"Mean insert count per molecule: {total_insert_count / molecule_count:.2f}",
        f"Mean insert size: {total_insert_length / total_insert_count:.2f} bp",
        sep="\n",
        file=sys.stderr,
    )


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