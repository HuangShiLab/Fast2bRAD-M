#!/usr/bin/env python3
"""Deterministic end-to-end test for the integrated Meta2bMap confidence layer."""

from __future__ import annotations

import argparse
import csv
import os
from pathlib import Path


BCGI_FLANK_LEFT = "ACGTACGTAC"
BCGI_FLANK_RIGHT = "TGCTGCTGCT"
tags = []
for i in range(20):
    middle = "ACGTAC" if i < 16 else "GATCGA"
    tags.append(f"{BCGI_FLANK_LEFT}CGA{middle}TGC{BCGI_FLANK_RIGHT}")



def mutate_tag(tag: str, positions: set[int]) -> str:
    replacements = {"A": "C", "C": "G", "G": "T", "T": "A"}
    return "".join(replacements.get(base, base) if i in positions else base for i, base in enumerate(tag))


def write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    with path.open("w") as handle:
        for name, sequence in records:
            handle.write(f">{name}\n")
            for i in range(0, len(sequence), 80):
                handle.write(sequence[i : i + 80] + "\n")


def write_fastq(path: Path, records: list[tuple[str, str]]) -> None:
    with path.open("w") as handle:
        for name, sequence in records:
            handle.write(f"@{name}\n{sequence}\n+\n{'I' * len(sequence)}\n")


def run_integration(binary: Path, root: Path) -> int:
    root.mkdir(parents=True, exist_ok=True)
    inputs = root / "inputs"
    inputs.mkdir(exist_ok=True)
    genome_a = "".join(tag for tag in tags)
    genome_b = "".join(mutate_tag(tag, {10}) for tag in tags)
    write_fasta(inputs / "parent.fa", [("parent", genome_a)])
    write_fasta(inputs / "variant.fa", [("variant", genome_b)])
    write_fastq(
        inputs / "parent_reads.fastq",
        [(f"p{i}_{j}", tag) for i, tag in enumerate(tags) for j in range(3)],
    )
    write_fastq(
        inputs / "variant_reads.fastq",
        [(f"v{i}_{j}", mutate_tag(tag, {10})) for i, tag in enumerate(tags) for j in range(3)],
    )
    genome_list = inputs / "genomes.tsv"
    sample_list = inputs / "samples.tsv"
    genome_list.write_text(f"parent\t{inputs / 'parent.fa'}\nvariant\t{inputs / 'variant.fa'}\n")
    sample_list.write_text(f"parent_reads\t{inputs / 'parent_reads.fastq'}\nvariant_reads\t{inputs / 'variant_reads.fastq'}\n")
    result = root / "result"
    status = os.system(
        f"'{binary}' confidence -g '{genome_list}' -l '{sample_list}' -o '{result}' "
        "--minimum-ani 90 --warning-ani 98 --min-shared-tags 1 --min-tags-genome 1 "
        "--gscore 0 -j 1 --overwrite"
    )
    if status != 0:
        return 1
    output = result / "confidence.tsv"
    with output.open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    by_sample = {row["sample_id"]: row for row in rows}
    if set(by_sample) != {"parent_reads"}:
        print(f"FAIL: unexpected sample IDs {sorted(by_sample)}")
        return 1
    if by_sample["parent_reads"]["reference_id"] != "parent":
        print(f"FAIL: parent assigned to {by_sample['parent_reads']['reference_id']}")
        return 1
    if float(by_sample["parent_reads"]["estimated_ani"]) < 98.0:
        print("FAIL: parent ANI below warning threshold")
        return 1
    if float(by_sample["parent_reads"]["breadth"]) <= 0.5:
        print(f"FAIL: parent breadth is low: {by_sample['parent_reads']['breadth']}")
        return 1
    print(f"PASS: {len(rows)} calls; parent={by_sample['parent_reads']['estimated_ani']}%; breadth={by_sample['parent_reads']['breadth']}")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--binary", type=Path, default=Path("target/release/fast2bRAD-M"))
    parser.add_argument("--root", type=Path, default=Path("target/test_meta2bmap_integration"))
    args = parser.parse_args()
    return run_integration(args.binary.resolve(), args.root.resolve())


if __name__ == "__main__":
    raise SystemExit(main())
