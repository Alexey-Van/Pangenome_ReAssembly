#!/usr/bin/env python3
"""Extract HPRC-style PanSN haplotype paths from a GBZ as assembly FASTAs."""

from __future__ import annotations

import argparse
import re
import subprocess
import sys
from contextlib import ExitStack
from pathlib import Path
from tempfile import NamedTemporaryFile

PANSN_PATH = re.compile(r"^(?P<sample>[^#]+)#(?P<haplotype>[12])#(?P<sequence>.+)$")
SAFE_NAME = re.compile(r"[^A-Za-z0-9_-]+")


def parse_args() -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description=(
            "Extract haplotype 1/2 paths from a vg-compatible GBZ into one FASTA "
            "per sample haplotype and write a PIGA external_assembly.list."
        )
    )
    parser.add_argument("gbz", type=Path, help="Input GBZ graph, e.g. HPRC CHM13 GBZ")
    parser.add_argument(
        "--out-dir", type=Path, required=True, help="Directory for extracted FASTAs"
    )
    parser.add_argument(
        "--manifest",
        type=Path,
        help="Output external_assembly.list (default: <out-dir>/external_assembly.list)",
    )
    parser.add_argument(
        "--samples",
        type=Path,
        help="Optional text file with one exact GBZ sample name per line",
    )
    parser.add_argument("--vg", default="vg", help="vg executable (default: vg on PATH)")
    return parser.parse_args()


def run_vg_paths(args: list[str], *, vg: str) -> subprocess.Popen[str]:
    """Start vg paths and convert launch failures into a useful error."""
    try:
        return subprocess.Popen(
            [vg, "paths", *args],
            stdout=subprocess.PIPE,
            stderr=None,
            text=True,
            encoding="utf-8",
        )
    except FileNotFoundError as exc:
        raise RuntimeError(f"Cannot find vg executable {vg!r}; install vg or pass --vg") from exc


def main() -> int:
    """Extract complete diploid samples and write the PIGA manifest."""
    args = parse_args()
    gbz = args.gbz.resolve()
    if not gbz.is_file():
        raise SystemExit(f"GBZ file does not exist: {gbz}")

    list_process = run_vg_paths(["-x", str(gbz), "-L"], vg=args.vg)
    assert list_process.stdout is not None
    paths = [line.strip() for line in list_process.stdout if line.strip()]
    if list_process.wait() != 0:
        raise SystemExit("vg paths -L failed; confirm the input is a readable GBZ file")

    sample_haplotype_paths: dict[str, dict[int, list[str]]] = {}
    for path in paths:
        match = PANSN_PATH.match(path)
        if not match:
            continue
        sample = match.group("sample")
        haplotype = int(match.group("haplotype"))
        sample_haplotype_paths.setdefault(sample, {1: [], 2: []})[haplotype].append(path)

    if args.samples:
        requested = {
            line.strip()
            for line in args.samples.read_text(encoding="utf-8").splitlines()
            if line.strip() and not line.lstrip().startswith("#")
        }
        unknown = requested - sample_haplotype_paths.keys()
        if unknown:
            raise SystemExit("Samples not found in GBZ paths: " + ", ".join(sorted(unknown)))
        sample_haplotype_paths = {
            sample: pair for sample, pair in sample_haplotype_paths.items() if sample in requested
        }

    complete_samples = {
        sample: pair
        for sample, pair in sample_haplotype_paths.items()
        if pair[1] and pair[2]
    }
    incomplete = sorted(set(sample_haplotype_paths) - set(complete_samples))
    if incomplete:
        print(
            "Skipping samples without paths for both haplotypes: " + ", ".join(incomplete),
            file=sys.stderr,
        )
    if not complete_samples:
        raise SystemExit(
            "No complete diploid PanSN samples found. Expected path names like SAMPLE#1#chr1."
        )

    output_names = {sample: "hprc_" + SAFE_NAME.sub("_", sample) for sample in complete_samples}
    if len(set(output_names.values())) != len(output_names):
        raise SystemExit("Sample names collide after conversion to safe PIGA assembly IDs")

    assemblies_dir = args.out_dir.resolve() / "assemblies"
    assemblies_dir.mkdir(parents=True, exist_ok=True)
    manifest = args.manifest.resolve() if args.manifest else args.out_dir.resolve() / "external_assembly.list"
    manifest.parent.mkdir(parents=True, exist_ok=True)

    records_by_name: dict[str, tuple[str, int]] = {}
    selected_paths: list[str] = []
    for sample, haplotypes in complete_samples.items():
        for haplotype in (1, 2):
            for path in sorted(haplotypes[haplotype]):
                records_by_name[path] = (sample, haplotype)
                selected_paths.append(path)

    manifest_rows: list[str] = []
    with NamedTemporaryFile("w", encoding="utf-8", suffix=".paths", delete=False) as path_file:
        path_file_path = Path(path_file.name)
        path_file.write("\n".join(selected_paths) + "\n")

    try:
        extract_process = run_vg_paths(
            ["-x", str(gbz), "-F", "-p", str(path_file_path)], vg=args.vg
        )
        assert extract_process.stdout is not None
        current_handle = None
        current_output = None
        current_path = None
        extracted_paths: set[str] = set()
        with ExitStack() as handles:
            fasta_handles = {}
            for line in extract_process.stdout:
                if line.startswith(">"):
                    current_path = line[1:].strip().split()[0]
                    if current_path not in records_by_name:
                        raise RuntimeError(f"vg returned an unrequested path: {current_path}")
                    sample, haplotype = records_by_name[current_path]
                    safe_sample = output_names[sample]
                    current_output = assemblies_dir / f"{safe_sample}.hap{haplotype}.fasta"
                    if current_output not in fasta_handles:
                        current_handle = handles.enter_context(
                            current_output.open("w", encoding="utf-8")
                        )
                        fasta_handles[current_output] = current_handle
                        manifest_rows.append(
                            f"{safe_sample}.hap{haplotype}\t{current_output}\n"
                        )
                    else:
                        current_handle = fasta_handles[current_output]
                    extracted_paths.add(current_path)
                    current_handle.write(f">{current_path}\n")
                elif current_handle is not None:
                    current_handle.write(line)

        if extract_process.wait() != 0:
            raise RuntimeError("vg paths FASTA extraction failed")
        missing_paths = set(selected_paths) - extracted_paths
        if missing_paths:
            raise RuntimeError(f"vg did not emit {len(missing_paths)} selected paths")
    finally:
        path_file_path.unlink(missing_ok=True)

    manifest.write_text("".join(manifest_rows), encoding="utf-8")
    print(f"Extracted {len(selected_paths)} paths from {len(complete_samples)} samples.")
    print(f"PIGA external assembly list: {manifest}")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (OSError, RuntimeError) as error:
        raise SystemExit(str(error)) from error
