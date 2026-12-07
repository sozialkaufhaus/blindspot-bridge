"""2-Bit-Scanner in der 'dunklen' menschlichen Kern-DNA: Mensch vs. Maus (HOXA-Cluster, 110 kb).

Vergleicht 110.001 Basenpaare des menschlichen HOXA-Clusters (Chromosom 7) mit dem
homologen Maus-Locus (Chromosom 6, ~90 Mio. Jahre Evolution) über 25-mer-Anker (50-Bit)
und trennt Treffer in:
- Bekannte kodierende Exons (Proteine)
- Nicht-kodierende 'dunkle' Kern-DNA (Introns & intergenische Regulatoren)
"""

from __future__ import annotations

import json
import os
import urllib.request

from .primate_mt_study import extract_2bit_kmers, merge_positions_to_islands

CACHE_DIR = "nuclear_cache"
HUMAN_URL = "https://rest.ensembl.org/sequence/region/human/7:27090000..27200000:1?content-type=text/plain"
MOUSE_URL = "https://rest.ensembl.org/sequence/region/mus_musculus/6:52150000..52260000:1?content-type=text/plain"
EXON_URL = "https://rest.ensembl.org/overlap/region/human/7:27090000..27200000?feature=exon;content-type=application/json"
GENE_URL = "https://rest.ensembl.org/overlap/region/human/7:27090000..27200000?feature=gene;content-type=application/json"

REGION_START = 27090000


def fetch_cached(url: str, filename: str, is_json: bool = False) -> object:
    os.makedirs(CACHE_DIR, exist_ok=True)
    path = os.path.join(CACHE_DIR, filename)
    if os.path.exists(path):
        with open(path, "r", encoding="utf-8") as f:
            return json.load(f) if is_json else f.read().strip().upper()

    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=20) as resp:
        text = resp.read().decode("utf-8").strip()

    with open(path, "w", encoding="utf-8") as f:
        f.write(text)
    return json.loads(text) if is_json else text.upper()


def classify_region(abs_start: int, abs_end: int, exons: list[dict], genes: list[dict]) -> str:
    in_exon = any(not (abs_end < int(e["start"]) or abs_start > int(e["end"])) for e in exons)
    gene_names = sorted(
        {
            str(g.get("external_name") or g.get("id"))
            for g in genes
            if not (abs_end < int(g["start"]) or abs_start > int(g["end"]))
        }
    )
    gene_str = ", ".join(gene_names) if gene_names else "Intergenisch"
    if in_exon:
        return f"EXON ({gene_str})"
    if gene_names:
        return f"DUNKLE DNA / Intron ({gene_str})"
    return "DUNKLE DNA / Intergenischer Regulator"


def main() -> None:
    k = 25
    human_seq = str(fetch_cached(HUMAN_URL, "human_hoxa.txt"))
    mouse_seq = str(fetch_cached(MOUSE_URL, "mouse_hoxa.txt"))
    exons = fetch_cached(EXON_URL, "human_hoxa_exons.json", is_json=True)
    genes = fetch_cached(GENE_URL, "human_hoxa_genes.json", is_json=True)

    h_kmers = extract_2bit_kmers(human_seq, k=k)
    m_kmers = extract_2bit_kmers(mouse_seq, k=k)

    common_keys = set(h_kmers.keys()) & set(m_kmers.keys())
    h_starts = [pos for key in common_keys for pos in h_kmers[key]]
    islands = merge_positions_to_islands(human_seq, h_starts, k=k)

    dark_islands = []
    exon_islands = []
    for s, e, seq in islands:
        abs_s = REGION_START + s
        abs_e = REGION_START + e - 1
        cat = classify_region(abs_s, abs_e, exons, genes)
        item = (e - s, abs_s, abs_e, cat, seq)
        if cat.startswith("EXON"):
            exon_islands.append(item)
        else:
            dark_islands.append(item)

    print(f"=== Kern-DNA-Scan: Mensch vs. Maus (HOXA-Cluster, {len(human_seq):,} bp, k={k}) ===")
    print(f"100% identische {k}-mere über ~90 Mio. Jahre Evolution: {len(common_keys)}")
    print(f"Ultra-konservierte Inseln gesamt: {len(islands)}")
    print(f"  -> Davon in bekannten Exons:                {len(exon_islands)}")
    print(f"  -> Davon in 'DUNKLE' nicht-kodierende DNA:  {len(dark_islands)}\n")

    print("Top 10 längste ultra-konservierte Inseln in der DUNKLEN (nicht-kodierenden) Kern-DNA:")
    for idx, (length, abs_s, abs_e, cat, seq) in enumerate(sorted(dark_islands, reverse=True)[:10], start=1):
        print(f"  {idx:2d}. chr7:{abs_s}..{abs_e} ({length:3d} bp) | {cat}")
        print(f"      {seq[:70]}{'…' if len(seq) > 70 else ''}")


if __name__ == "__main__":
    main()
