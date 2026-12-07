"""Build the public Blindspot-Bridge dataset catalog from cached scan results."""

from __future__ import annotations

import csv
import json
import re
from pathlib import Path

CACHE_DIR = Path("bridge_cache")
OUT_DIR = Path("data")
SKIP_PREFIXES = {"CNEFINDER_DEMO", "GBX2_SPACED_TOP", "SHH_TETRAPOD_ONLY"}


def parse_coord(coord: str) -> tuple[str, int, int]:
    match = re.match(r"^([^:]+):(\d+)\.\.(\d+)$", coord)
    if not match:
        raise ValueError(f"Unexpected coordinate format: {coord}")
    return match.group(1), int(match.group(2)), int(match.group(3))


def vista_annotation(gene: str, chrom: str, start: int, end: int) -> dict[str, str]:
    """Attach manually verified VISTA Enhancer Browser results."""
    if gene == "EBF3" and chrom == "chr10" and start >= 129892826 and end <= 129894584:
        return {
            "vista_status": "VISTA_POSITIVE",
            "vista_element_id": "hs232.0",
            "vista_coord_hg38": "chr10:129892826-129894584",
            "vista_tissues": "e11.5 Hindbrain (5/5); e12.5 Midbrain (2/2), Hindbrain (2/2)",
        }
    if gene == "ZEB2" and chrom == "chr2" and start >= 144403770 and end <= 144403855:
        return {
            "vista_status": "VISTA_NO_OVERLAP",
            "vista_element_id": "",
            "vista_coord_hg38": "",
            "vista_tissues": "",
        }
    return {
        "vista_status": "UNCHECKED",
        "vista_element_id": "",
        "vista_coord_hg38": "",
        "vista_tissues": "",
    }


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    genes_summary: list[dict[str, object]] = []
    all_islands: list[dict[str, object]] = []
    blindspot_items: list[dict[str, object]] = []

    for path in sorted(CACHE_DIR.glob("*_blindspots.json")):
        gene = path.name.replace("_blindspots.json", "")
        if gene in SKIP_PREFIXES:
            continue

        items = json.loads(path.read_text(encoding="utf-8"))
        blindspots = [item for item in items if item.get("blindspot")]
        genes_summary.append(
            {
                "gene": gene,
                "genome": "hg38",
                "conserved_islands": len(items),
                "blindspots": len(blindspots),
            }
        )

        for item in items:
            chrom, start, end = parse_coord(item["coord"])
            vista = vista_annotation(gene, chrom, start, end)
            row = {
                "gene": gene,
                "genome": item.get("genome", "hg38"),
                "chrom": chrom,
                "start_1based": start,
                "end_1based": end,
                "coord": item["coord"],
                "length_bp": item["length"],
                "blindspot": bool(item.get("blindspot", False)),
                "ensembl_reg": bool(item.get("ensembl_reg", False)),
                "encode_ccre": int(item.get("encode_ccre", 0)),
                "rmsk_count": int(item.get("rmsk_count", 0)),
                "phylo_avg": item.get("phylo_avg"),
                "phylo_max": item.get("phylo_max"),
                "var_total": int(item.get("var_total", 0)),
                "clin_count": int(item.get("clin_count", 0)),
                "motifs": "; ".join(item.get("motifs", [])),
                "seq": item.get("seq", ""),
                "ucsc_url": item.get("ucsc_url", ""),
                **vista,
            }
            all_islands.append(row)
            if row["blindspot"]:
                blindspot_items.append(row)

    by_gene: dict[str, list[dict[str, object]]] = {}
    for item in blindspot_items:
        by_gene.setdefault(str(item["gene"]), []).append(item)

    clusters: list[dict[str, object]] = []
    for gene, items in sorted(by_gene.items()):
        items_sorted = sorted(items, key=lambda r: (str(r["chrom"]), int(r["start_1based"])))
        current: dict[str, object] | None = None
        for item in items_sorted:
            if (
                current is None
                or item["chrom"] != current["chrom"]
                or int(item["start_1based"]) - int(current["end_1based"]) > 500
            ):
                if current is not None:
                    clusters.append(current)
                current = {
                    "gene": gene,
                    "chrom": item["chrom"],
                    "start_1based": int(item["start_1based"]),
                    "end_1based": int(item["end_1based"]),
                    "members": [item],
                }
            else:
                current["end_1based"] = max(int(current["end_1based"]), int(item["end_1based"]))
                current["members"].append(item)  # type: ignore[union-attr]
        if current is not None:
            clusters.append(current)

    cluster_rows: list[dict[str, object]] = []
    for cluster in clusters:
        members: list[dict[str, object]] = cluster["members"]  # type: ignore[assignment]
        total_bp = sum(int(m["length_bp"]) for m in members)
        phylo_vals = [float(m["phylo_avg"]) for m in members if m["phylo_avg"] is not None]
        phylo_maxs = [float(m["phylo_max"]) for m in members if m["phylo_max"] is not None]
        weighted_avg = (
            round(
                sum(float(m["phylo_avg"]) * int(m["length_bp"]) for m in members if m["phylo_avg"] is not None)
                / total_bp,
                2,
            )
            if phylo_vals
            else None
        )
        max_score = max(phylo_maxs) if phylo_maxs else None
        motifs = sorted(
            {mt.strip() for m in members for mt in str(m["motifs"]).split("; ") if mt.strip()}
        )
        vista = vista_annotation(
            str(cluster["gene"]),
            str(cluster["chrom"]),
            int(cluster["start_1based"]),
            int(cluster["end_1based"]),
        )
        cluster_rows.append(
            {
                "gene": cluster["gene"],
                "cluster_coord": f"{cluster['chrom']}:{cluster['start_1based']}..{cluster['end_1based']}",
                "chrom": cluster["chrom"],
                "start_1based": cluster["start_1based"],
                "end_1based": cluster["end_1based"],
                "span_bp": int(cluster["end_1based"]) - int(cluster["start_1based"]) + 1,
                "core_count": len(members),
                "total_conserved_bp": total_bp,
                "phylo_avg_weighted": weighted_avg,
                "phylo_max": max_score,
                "clin_count": sum(int(m["clin_count"]) for m in members),
                "motifs": "; ".join(motifs),
                **vista,
            }
        )

    cluster_rows.sort(
        key=lambda r: (int(r["total_conserved_bp"]), float(r["phylo_avg_weighted"] or 0.0)),
        reverse=True,
    )

    with (OUT_DIR / "scanned_genes.tsv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=["gene", "genome", "conserved_islands", "blindspots"],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(genes_summary)

    island_fields = list(all_islands[0].keys())
    with (OUT_DIR / "blindspot_islands.tsv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=island_fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(all_islands)

    with (OUT_DIR / "blindspot_islands.jsonl").open("w", encoding="utf-8") as f:
        for row in all_islands:
            f.write(json.dumps(row, ensure_ascii=False) + "\n")

    cluster_fields = list(cluster_rows[0].keys())
    with (OUT_DIR / "blindspot_clusters.tsv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=cluster_fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(cluster_rows)

    (OUT_DIR / "blindspot_clusters.json").write_text(
        json.dumps(cluster_rows, indent=2, ensure_ascii=False),
        encoding="utf-8",
    )

    with (OUT_DIR / "blindspot_cores.bed").open("w", encoding="utf-8") as f:
        f.write(
            'track name="BlindspotBridge_Cores" '
            'description="450Myr conserved non-coding blindspots (Ensembl=0, ENCODE_cCRE=0, hg38)" '
            "useScore=1\n"
        )
        for item in sorted(blindspot_items, key=lambda r: (str(r["chrom"]), int(r["start_1based"]))):
            score = min(1000, int(float(item["phylo_avg"] or 0.0) * 100))
            label = f"{item['gene']}_{item['vista_element_id'] or item['vista_status']}_{item['length_bp']}bp"
            f.write(
                f"{item['chrom']}\t{int(item['start_1based']) - 1}\t{item['end_1based']}\t{label}\t{score}\t.\n"
            )

    print(
        f"Wrote {len(genes_summary)} genes, {len(all_islands)} islands, "
        f"{len(blindspot_items)} blindspots, {len(cluster_rows)} clusters"
    )
    print("Top 10 clusters:")
    for idx, c in enumerate(cluster_rows[:10], 1):
        print(
            f"{idx:2d}. {c['gene']:6s} {c['cluster_coord']:28s} "
            f"cores={c['core_count']:2d} bp={c['total_conserved_bp']:3d} "
            f"phylo={c['phylo_avg_weighted']} vista={c['vista_status']} {c['vista_element_id']}"
        )


if __name__ == "__main__":
    main()
