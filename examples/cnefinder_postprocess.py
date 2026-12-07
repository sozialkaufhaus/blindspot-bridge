"""Minimal integration example: post-process CNEFinder / bedtools BED output with blindspot-bridge.

Usage:
    python examples/cnefinder_postprocess.py sample_cnefinder.bed --label CNEFINDER_DEMO --out cne_annotated.tsv
"""

from __future__ import annotations

import argparse
import csv

from blindspot_bridge.bridge import score_bed_file


def export_tsv(results: list[dict], out_path: str) -> None:
    """Write scored non-coding regions to a tab-separated summary file."""
    fields = [
        "coord",
        "length",
        "phylo_avg",
        "phylo_max",
        "encode_ccre",
        "ensembl_reg",
        "blindspot",
        "var_total",
        "clin_count",
        "motifs",
    ]
    with open(out_path, "w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        for row in results:
            writer.writerow(
                {
                    "coord": row["coord"],
                    "length": row["length"],
                    "phylo_avg": row["phylo_avg"],
                    "phylo_max": row["phylo_max"],
                    "encode_ccre": row["encode_ccre"],
                    "ensembl_reg": row["ensembl_reg"],
                    "blindspot": row["blindspot"],
                    "var_total": row["var_total"],
                    "clin_count": row["clin_count"],
                    "motifs": ",".join(row.get("motifs", [])),
                }
            )


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Annotate CNEFinder/bedtools BED intervals via Ensembl + UCSC phyloP100way + ENCODE cCREs."
    )
    parser.add_argument("bed", help="Input BED file (hg38, 0-based)")
    parser.add_argument("--label", default=None, help="Optional label for the run")
    parser.add_argument("--out", default="cne_annotated.tsv", help="Output TSV file")
    args = parser.parse_args()

    results = score_bed_file(args.bed, label=args.label)
    export_tsv(results, args.out)
    print(f"TSV exported: {args.out} ({len(results)} non-coding regions)")


if __name__ == "__main__":
    main()
