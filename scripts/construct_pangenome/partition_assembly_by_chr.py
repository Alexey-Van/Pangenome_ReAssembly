#!/usr/bin/env python3
"""Partition assembled contigs by their strongest CHM13 chromosome alignment."""

from __future__ import annotations

import sys
from collections import defaultdict
from contextlib import ExitStack
from pathlib import Path

VALID_CHROMOSOMES = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY", "chrM"}


def read_fasta(path: Path) -> dict[str, tuple[str, str]]:
    """Return FASTA records keyed by the first header token."""
    records: dict[str, tuple[str, str]] = {}
    name: str | None = None
    header = ""
    sequence: list[str] = []
    with path.open() as handle:
        for line in handle:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                if name is not None:
                    records[name] = (header, "".join(sequence))
                header = line[1:]
                name = header.split()[0]
                sequence = []
            elif line:
                sequence.append(line.strip())
    if name is not None:
        records[name] = (header, "".join(sequence))
    return records


def best_chromosomes(paf_path: Path) -> dict[str, str]:
    """Choose one reference chromosome per contig by total aligned bases."""
    aligned: dict[str, dict[str, int]] = defaultdict(lambda: defaultdict(int))
    with paf_path.open() as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 12:
                continue
            query, target = fields[0], fields[5]
            chromosome = target.rsplit(".", 1)[-1]
            if chromosome not in VALID_CHROMOSOMES or int(fields[11]) == 0:
                continue
            query_start, query_end = int(fields[2]), int(fields[3])
            aligned[query][chromosome] += query_end - query_start
    return {
        query: max(chromosomes, key=chromosomes.get)
        for query, chromosomes in aligned.items()
        if chromosomes
    }


def main() -> None:
    """Write all chromosome FASTAs in one pass through the assembly."""
    if len(sys.argv) != 5:
        raise SystemExit(
            "Usage: partition_assembly_by_chr.py assembly.fasta alignments.paf output_dir assembly_id"
        )
    fasta_path = Path(sys.argv[1])
    paf_path = Path(sys.argv[2])
    output_dir = Path(sys.argv[3])
    assembly_id = sys.argv[4]
    records = read_fasta(fasta_path)
    assignments = best_chromosomes(paf_path)
    with ExitStack() as stack:
        handles = {}
        for chromosome in sorted(VALID_CHROMOSOMES):
            path = output_dir / chromosome / f"{assembly_id}.{chromosome}.fasta"
            path.parent.mkdir(parents=True, exist_ok=True)
            handles[chromosome] = stack.enter_context(path.open("w"))
        for name, (header, sequence) in records.items():
            chromosome = assignments.get(name)
            if chromosome not in handles:
                continue
            handle = handles[chromosome]
            handle.write(f">{header}\n")
            for offset in range(0, len(sequence), 80):
                handle.write(sequence[offset : offset + 80] + "\n")


if __name__ == "__main__":
    main()
