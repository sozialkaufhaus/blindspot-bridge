"""Build the public Blindspot-Bridge dataset catalog from cached scan results."""

from __future__ import annotations

import csv
import json
import re
from pathlib import Path

from blindspot_bridge.sieve import dna_shape_profile, is_helix_phased, min_aperiodicity, upstream_window_hint

CACHE_DIR = Path("bridge_cache")
OUT_DIR = Path("data")
SKIP_PREFIXES = {"CNEFINDER_DEMO", "GBX2_SPACED_TOP", "SHH_TETRAPOD_ONLY"}
MIN_APERIODICITY = 0.30
MIN_PHYLOP = 5.0


def parse_coord(coord: str) -> tuple[str, int, int]:
    match = re.match(r"^([^:]+):(\d+)\.\.(\d+)$", coord)
    if not match:
        raise ValueError(f"Unexpected coordinate format: {coord}")
    return match.group(1), int(match.group(2)), int(match.group(3))


def vista_annotation(gene: str, chrom: str, start: int, end: int) -> dict[str, str]:
    """Attach manually verified VISTA Enhancer Browser results (hg38)."""
    if gene == "EBF3" and chrom == "chr10" and start >= 129892826 and end <= 129894584:
        return {
            "vista_status": "VISTA_POSITIVE",
            "vista_element_id": "hs232.0",
            "vista_coord_hg38": "chr10:129892826-129894584",
            "vista_tissues": "e11.5 Hindbrain (5/5); e12.5 Midbrain (2/2), Hindbrain (2/2)",
        }
    if gene == "DACH1" and chrom == "chr13" and start >= 71771848 and end <= 71774098:
        return {
            "vista_status": "VISTA_POSITIVE",
            "vista_element_id": "hs188.0",
            "vista_coord_hg38": "chr13:71771848-71774098",
            "vista_tissues": "e11.5 Eye (3/23)",
        }
    if gene == "DACH1" and chrom == "chr13" and start >= 71726717 and end <= 71728802:
        return {
            "vista_status": "VISTA_POSITIVE",
            "vista_element_id": "hs137.0",
            "vista_coord_hg38": "chr13:71726717-71728802",
            "vista_tissues": "e12.5 Hindbrain (3/3) [note: short hs2950.0 sub-fragment negative at e12.5]",
        }
    if gene == "FOXP4" and chrom == "chr6" and start >= 41555488 and end <= 41555939:
        return {
            "vista_status": "VISTA_POSITIVE",
            "vista_element_id": "hs281.0; hs2834.0",
            "vista_coord_hg38": "chr6:41555488-41555939",
            "vista_tissues": "e11.5 Forebrain (7/12; 4/8), Midbrain (4/12)",
        }
    if gene == "ASCL1" and chrom == "chr12" and start >= 102951489 and end <= 102952902:
        return {
            "vista_status": "VISTA_POSITIVE",
            "vista_element_id": "hs1122.0",
            "vista_coord_hg38": "chr12:102951489-102952902",
            "vista_tissues": "e11.5 Eye (6/7)",
        }
    if gene == "BHLHE22" and chrom == "chr8" and start >= 64584011 and end <= 64585029:
        return {
            "vista_status": "VISTA_NEGATIVE",
            "vista_element_id": "hs223.0",
            "vista_coord_hg38": "chr8:64584011-64585029",
            "vista_tissues": "e11.5 negative",
        }
    if gene == "MEF2C" and chrom == "chr5" and start >= 88815242 and end <= 88815285:
        return {
            "vista_status": "VISTA_NEGATIVE",
            "vista_element_id": "hs2984.0",
            "vista_coord_hg38": "chr5:88815242-88815285",
            "vista_tissues": "e9.5 & e11.5 negative (44bp targeted)",
        }
    if gene == "PAX2" and chrom == "chr10" and start >= 100786835 and end <= 100788338:
        return {
            "vista_status": "VISTA_POSITIVE",
            "vista_element_id": "hs229.0",
            "vista_coord_hg38": "chr10:100786835-100788338",
            "vista_tissues": "e11.5 Heart",
        }
    if gene == "PAX2" and chrom == "chr10" and start >= 100766477 and end <= 100768753:
        return {
            "vista_status": "VISTA_NEGATIVE",
            "vista_element_id": "hs2985.0",
            "vista_coord_hg38": "chr10:100766477-100768753",
            "vista_tissues": "e11.5 negative",
        }
    no_overlap = [
        ("ZEB2", "chr2", 144403770, 144403855),
        ("DACH1", "chr13", 71546818, 71547272),
        ("NPAS3", "chr14", 33237500, 33237614),
        ("NPAS3", "chr14", 33250220, 33250563),
        ("MEIS2", "chr15", 37037622, 37037746),
        ("SOX5", "chr12", 23810475, 23810532),
        ("SOX5", "chr12", 23703163, 23703226),
        ("BCL11B", "chr14", 99199179, 99199331),
        ("PAX2", "chr10", 100808048, 100808403),
    ]
    for g, c, s, e in no_overlap:
        if gene == g and chrom == c and start >= s and end <= e:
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
    filtered_repeats = 0

    for path in sorted(CACHE_DIR.glob("*_blindspots.json")):
        gene = path.name.replace("_blindspots.json", "")
        if gene in SKIP_PREFIXES:
            continue

        items = json.loads(path.read_text(encoding="utf-8"))
        gene_clean_bs = 0

        for item in items:
            chrom, start, end = parse_coord(item["coord"])
            seq = str(item.get("seq", ""))
            aperiod = round(min_aperiodicity(seq), 3)
            raw_bs = bool(item.get("blindspot", False))
            phylo_avg = item.get("phylo_avg")
            clean_bs = (
                raw_bs
                and (aperiod >= MIN_APERIODICITY)
                and (phylo_avg is not None and float(phylo_avg) >= MIN_PHYLOP)
            )
            if raw_bs and not clean_bs:
                filtered_repeats += 1
            if clean_bs:
                gene_clean_bs += 1

            vista = vista_annotation(gene, chrom, start, end)
            shape = dna_shape_profile(seq)
            row = {
                "gene": gene,
                "genome": item.get("genome", "hg38"),
                "chrom": chrom,
                "start_1based": start,
                "end_1based": end,
                "coord": item["coord"],
                "length_bp": item["length"],
                "aperiodicity": aperiod,
                "has_atract": shape["has_atract"],
                "at_ta_ratio": shape["at_ta_ratio"],
                "max_30bp_at_ta": shape["max_30bp_at_ta"],
                "edge_gc_diff": shape["edge_gc_diff"],
                "upstream_window_hint": upstream_window_hint(list(item.get("motifs", []))),
                "blindspot": clean_bs,
                "ensembl_reg": bool(item.get("ensembl_reg", False)),
                "encode_ccre": int(item.get("encode_ccre", 0)),
                "rmsk_count": int(item.get("rmsk_count", 0)),
                "phylo_avg": item.get("phylo_avg"),
                "phylo_max": item.get("phylo_max"),
                "var_total": int(item.get("var_total", 0)),
                "clin_count": int(item.get("clin_count", 0)),
                "motifs": "; ".join(item.get("motifs", [])),
                "seq": seq,
                "ucsc_url": item.get("ucsc_url", ""),
                **vista,
            }
            all_islands.append(row)
            if clean_bs:
                blindspot_items.append(row)

        genes_summary.append(
            {
                "gene": gene,
                "genome": "hg38",
                "conserved_islands": len(items),
                "blindspots": gene_clean_bs,
            }
        )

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
        aperiod_min = min(float(m["aperiodicity"]) for m in members)
        inter_pairs = max(0, len(members) - 1)
        helix_phased_pairs = 0
        for a, b in zip(members, members[1:]):
            ca = 0.5 * (int(a["start_1based"]) + int(a["end_1based"]))
            cb = 0.5 * (int(b["start_1based"]) + int(b["end_1based"]))
            if is_helix_phased(cb - ca):
                helix_phased_pairs += 1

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
                "aperiodicity_min": aperiod_min,
                "inter_core_pairs": inter_pairs,
                "helix_phased_pairs": helix_phased_pairs,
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
            'description="450Myr conserved non-coding blindspots (Ensembl=0, ENCODE_cCRE=0, aperiod>=0.30, hg38)" '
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
        f"{len(blindspot_items)} clean blindspots ({filtered_repeats} low-aperiodicity repeats filtered), "
        f"{len(cluster_rows)} clusters"
    )


if __name__ == "__main__":
    main()
