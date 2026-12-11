#!/usr/bin/env python3
"""Prepare the controlled 19-genome marker-quality sensitivity dataset.

Read the original GToTree individual alignments and partition definitions.
Retain IPPT instead of its identical IPT block; exclude markers represented by
canonical amino acids in fewer than ten genomes. No alignment or inference runs.
"""

import argparse
import csv
import hashlib
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
AMINO_ACIDS = set("ACDEFGHIKLMNPQRSTVWY")
ALLOWED_CHARACTERS = AMINO_ACIDS | set("-X?.")
MINIMUM_OCCUPANCY = 10


def read_fasta(path):
    sequences = {}
    identifier = None
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            identifier = line[1:]
            if not identifier or identifier in sequences:
                raise ValueError(f"Empty or duplicate FASTA identifier in {path}")
            sequences[identifier] = ""
        elif line.strip():
            if identifier is None:
                raise ValueError(f"Sequence before FASTA header in {path}")
            sequences[identifier] += line.strip()
    if not sequences or any(not sequence for sequence in sequences.values()):
        raise ValueError(f"Empty FASTA record or file: {path}")
    return sequences


def read_partitions(path):
    partitions = []
    previous_end = 0
    names = set()
    for line in path.read_text().splitlines():
        if not line.strip():
            continue
        match = re.fullmatch(r"AA,\s+(\S+)\s*=\s*(\d+)-(\d+)\s*", line)
        if not match:
            raise ValueError(f"Unrecognized partition definition: {line}")
        name, start, end = match.groups()
        start, end = int(start), int(end)
        if name in names or start <= previous_end or end < start:
            raise ValueError(f"Duplicate or overlapping partition: {name}")
        names.add(name)
        partitions.append((name, start, end))
        previous_end = end
    if not partitions:
        raise ValueError(f"No partitions found in {path}")
    return partitions


def load_markers(source):
    original = read_fasta(source / "Aligned_SCGs.faa")
    with (ROOT / "data/genomes.tsv").open() as handle:
        metadata = list(csv.DictReader(handle, delimiter="\t"))
    expected_tips = {row["tip_id"] for row in metadata}
    if len(original) != 19 or set(original) != expected_tips:
        raise ValueError("Alignment tips must match the verified 19-genome manifest")
    if len({len(sequence) for sequence in original.values()}) != 1:
        raise ValueError("Original concatenated alignment has unequal sequence lengths")

    definitions = read_partitions(source / "run_files/Partitions.txt")
    markers = {}
    for name, start, end in definitions:
        path = source / "run_files/individual_alignments" / f"{name}_aln.faa"
        sequences = read_fasta(path)
        if set(sequences) != expected_tips:
            raise ValueError(f"Tip mismatch in marker {name}")
        for tip, sequence in sequences.items():
            if len(sequence) != end - start + 1:
                raise ValueError(f"Partition length mismatch: {name}, {tip}")
            if set(sequence) - ALLOWED_CHARACTERS:
                raise ValueError(f"Unexpected amino-acid characters: {name}, {tip}")
            if sequence != original[tip][start - 1:end]:
                raise ValueError(f"Marker differs from its original alignment slice: {name}, {tip}")
        markers[name] = sequences

    # Overlapping HMM definitions produced two identical blocks in this dataset.
    if "IPPT" not in markers or "IPT" not in markers or markers["IPPT"] != markers["IPT"]:
        raise ValueError("Expected exactly matching IPPT/IPT blocks; inspect the source dataset")
    return original, definitions, markers


def filter_markers(definitions, markers):
    retained, excluded = [], []
    for name, start, end in definitions:
        occupancy = sum(bool(set(sequence) & AMINO_ACIDS)
                        for sequence in markers[name].values())
        record = (name, end - start + 1, occupancy)
        if name == "IPT" or occupancy < MINIMUM_OCCUPANCY:
            excluded.append(record)
        else:
            retained.append(record)
    if not retained:
        raise ValueError("No markers retained")
    return retained, excluded


def concatenate_markers(tips, markers, retained):
    # Concatenating original blocks excludes GToTree's inter-marker separators.
    sequences = {tip: "".join(markers[name][tip] for name, _, _ in retained)
                 for tip in tips}
    length = sum(block_length for _, block_length, _ in retained)
    if {len(sequence) for sequence in sequences.values()} != {length}:
        raise ValueError("Filtered sequences have inconsistent lengths")
    if len(set(sequences.values())) != len(tips):
        raise ValueError("Filtered alignment contains identical genome sequences")
    if any(not any(sequence[column] in AMINO_ACIDS for sequence in sequences.values())
           for column in range(length)):
        raise ValueError("Filtered alignment contains a column without identifiable residues")

    fasta_text = "".join(
        f">{tip}\n" + "\n".join(sequence[i:i + 80] for i in range(0, length, 80)) + "\n"
        for tip, sequence in sequences.items())
    partitions = []
    start = 1
    for name, block_length, _ in retained:
        end = start + block_length - 1
        partitions.append(f"AA, {name} = {start}-{end}\n")
        start = end + 1
    return fasta_text, "".join(partitions), length


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True, help="Original GToTree output directory")
    parser.add_argument("--output", type=Path, required=True, help="New filtered-input directory")
    parser.add_argument("--check-only", action="store_true", help="Validate without writing outputs")
    args = parser.parse_args()
    if not args.check_only and args.output.exists():
        raise FileExistsError(f"Refusing to overwrite an existing dataset: {args.output}")

    original, definitions, markers = load_markers(args.source)
    retained, excluded = filter_markers(definitions, markers)
    fasta_text, partition_text, length = concatenate_markers(original, markers, retained)
    print(f"Verified: {len(original)} genomes, {len(retained)} markers, {length:,} positions")
    print("Excluded blocks: " + ", ".join(name for name, _, _ in excluded))
    if args.check_only:
        return

    args.output.mkdir(parents=True)
    (args.output / "filtered_markers.faa").write_text(fasta_text)
    (args.output / "partitions.txt").write_text(partition_text)
    validation = {
        "genomes": len(original), "markers": len(retained), "positions": length,
        "excluded": excluded, "fasta_sha256": hashlib.sha256(fasta_text.encode()).hexdigest(),
        "separator_sites": 0,
    }
    (args.output / "validation.json").write_text(json.dumps(validation, indent=2) + "\n")
    print(f"Filtered alignment and partitions written to {args.output}")


if __name__ == "__main__":
    main()
