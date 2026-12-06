"""Automatisierte Batch- & Super-Cluster-Pipeline (batch_discovery.py).

Scannt eine Liste von Gehirn- und Entwicklungs-Genen über blindspot_bridge.py,
gruppiert nahe Blind Spots (<= 500 bp) automatisch zu Super-Clustern,
filtert nach hoher evolutionärer Konservierung (phyloP >= 6.0) und erzeugt
einen priorisierten Master-Katalog (MASTER_BLINDSPOT_CATALOG.md).
"""

from __future__ import annotations

import json
import os
import re
from collections import defaultdict

from blindspot_bridge import CACHE_DIR, run_bridge

DEFAULT_GENE_PANEL = [
    "MEIS2",
    "FOXP2",
    "DACH1",
    "PAX6",
    "SOX2",
    "OTX2",
    "SIX3",
    "EMX2",
    "LHX2",
    "TBR1",
    "AUTS2",
    "NPAS3",
    "FOXP1",
    "CHD8",
    "SCN2A",
    "ARX",
    "RELN",
    "DCX",
]


def parse_coord(coord: str) -> tuple[str, int, int]:
    m = re.match(r"^(chr[^:]+):(\d+)\.\.(\d+)$", coord)
    if not m:
        raise ValueError(f"Ungültige Koordinate: {coord}")
    return m.group(1), int(m.group(2)), int(m.group(3))


def cluster_blindspots(spots: list[dict], max_gap: int = 500) -> list[dict]:
    """Gruppiert Blind Spots desselben Gens innerhalb von `max_gap` bp zu Super-Clustern."""
    by_gene: dict[str, list[dict]] = defaultdict(list)
    for sp in spots:
        if not sp.get("blindspot"):
            continue
        if sp.get("phylo_avg", 0.0) < 6.0:
            continue
        chrom, s, e = parse_coord(sp["coord"])
        item = dict(sp)
        item["_chrom"] = chrom
        item["_start"] = s
        item["_end"] = e
        by_gene[sp["gene"]].append(item)

    clusters: list[dict] = []
    for gene, items in by_gene.items():
        items.sort(key=lambda x: x["_start"])
        cur_group = [items[0]]
        for nxt in items[1:]:
            if nxt["_start"] - cur_group[-1]["_end"] <= max_gap:
                cur_group.append(nxt)
            else:
                clusters.append(_summarize_cluster(gene, cur_group))
                cur_group = [nxt]
        clusters.append(_summarize_cluster(gene, cur_group))

    clusters.sort(key=lambda c: (-c["count"], -c["total_conserved_bp"], -c["phylo_avg"]))
    return clusters


def _summarize_cluster(gene: str, group: list[dict]) -> dict:
    chrom = group[0]["_chrom"]
    c_start = min(x["_start"] for x in group)
    c_end = max(x["_end"] for x in group)
    total_bp = sum(x["length"] for x in group)
    avg_phylo = sum(x["phylo_avg"] * x["length"] for x in group) / max(1, total_bp)
    max_phylo = max(x["phylo_max"] for x in group)
    motifs = sorted({m for x in group for m in x.get("motifs", [])})
    clin_count = sum(int(x.get("clin_count", 0)) for x in group)
    clin_details = [d for x in group for d in x.get("clin_details", [])][:5]
    return {
        "gene": gene,
        "cluster_coord": f"{chrom}:{c_start}..{c_end}",
        "span_bp": c_end - c_start + 1,
        "count": len(group),
        "total_conserved_bp": total_bp,
        "phylo_avg": round(avg_phylo, 2),
        "phylo_max": round(max_phylo, 2),
        "clin_count": clin_count,
        "clin_details": clin_details,
        "motifs": motifs,
        "members": [
            {"coord": x["coord"], "length": x["length"], "phylo_avg": x["phylo_avg"], "seq": x["seq"]}
            for x in group
        ],
    }


def write_master_catalog(clusters: list[dict], scanned_genes: list[str]) -> None:
    os.makedirs(CACHE_DIR, exist_ok=True)
    json_path = os.path.join(CACHE_DIR, "master_catalog.json")
    with open(json_path, "w", encoding="utf-8") as f:
        json.dump({"genes": scanned_genes, "clusters": clusters}, f, indent=2)

    lines = [
        "# Master-Katalog: Automatisierter 450-Mio.-Jahre-Blindspot-Scan",
        "",
        f"Gescannte Gene ({len(scanned_genes)}): `{', '.join(scanned_genes)}`",
        "",
        "Filterkriterien: **100 % identisch (Mensch, Maus, Huhn, Zebrafisch)** | **Exons = 0** | **Ensembl Reg. = 0** | **ENCODE cCRE = 0** | **UCSC `phyloP100way` Ø >= 6,0** | Cluster-Abstand <= `500 bp`.",
        "",
        "| Rang | Gen | Cluster-Koordinate (`hg38`) | Kerne | Konserviert gesamt | Spanne | `phyloP` Ø (Max) | ClinVar | Erkannte Motive / Palindrome |",
        "| :---: | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :--- |",
    ]
    for idx, c in enumerate(clusters, start=1):
        m_str = ", ".join(c["motifs"]) if c["motifs"] else "—"
        clin_str = f"**{c['clin_count']}**" if c.get("clin_count") else "0"
        lines.append(
            f"| **{idx}** | `{c['gene']}` | `{c['cluster_coord']}` | {c['count']} | {c['total_conserved_bp']} bp | {c['span_bp']} bp | **{c['phylo_avg']}** ({c['phylo_max']}) | {clin_str} | {m_str} |"
        )

    with open("MASTER_BLINDSPOT_CATALOG.md", "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")


def main(genes: list[str] | None = None) -> None:
    panel = genes or DEFAULT_GENE_PANEL
    all_spots: list[dict] = []
    scanned: list[str] = []

    for gene in panel:
        try:
            res = run_bridge(gene, k=18, flank=10000)
            all_spots.extend(res)
            scanned.append(gene)
        except Exception as exc:
            print(f"[WARN] Gen {gene} übersprungen wegen Fehler: {exc}")

    clusters = cluster_blindspots(all_spots, max_gap=500)
    write_master_catalog(clusters, scanned)
    print(f"\n=== BATCH ABGESCHLOSSEN: {len(scanned)} Gene -> {len(clusters)} priorisierte Blindspot-Cluster ===")
    print("Gespeichert in MASTER_BLINDSPOT_CATALOG.md")


if __name__ == "__main__":
    main()
