"""Neuland-Scanner: Sucht unmarkierte 450-Mio.-Jahre-Schalter im gesamten MEIS2-Gen.

Scannt das komplette MEIS2-Gen (Mensch ~213 kb, Maus ~203 kb, Huhn ~169 kb, Zebrafisch ~99 kb)
per 2-Bit-18-mer-Anker und filtert gezielt nach komplexen, 100 % konservierten Inseln,
die:
- in KEINEM Protein-Exon liegen und
- in Ensembls offizieller Regulator-Datenbank noch 0 Einträge haben.
"""

from __future__ import annotations

import json
import os
import urllib.request

from .pax6_discovery_scan import is_low_complexity
from .primate_mt_study import extract_2bit_kmers, merge_positions_to_islands

CACHE_DIR = "nuclear_cache"


def fetch_region_chunked(species: str, chrom: str, start: int, end: int, strand: int, tag: str) -> str:
    os.makedirs(CACHE_DIR, exist_ok=True)
    path = os.path.join(CACHE_DIR, f"{tag}.txt")
    if os.path.exists(path):
        with open(path, "r", encoding="utf-8") as f:
            return f.read().strip().upper()

    chunks: list[str] = []
    pos = start
    while pos <= end:
        chunk_end = min(end, pos + 99999)
        url = (
            f"https://rest.ensembl.org/sequence/region/{species}/"
            f"{chrom}:{pos}..{chunk_end}:{strand}?content-type=text/plain"
        )
        req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(req, timeout=25) as resp:
            chunks.append(resp.read().decode("utf-8").strip().upper())
        pos = chunk_end + 1

    # Bei Minus-Strang müssen die Chunks in umgekehrter Reihenfolge zusammengesetzt werden
    if strand == -1:
        chunks.reverse()
    full_seq = "".join(chunks)
    with open(path, "w", encoding="utf-8") as f:
        f.write(full_seq)
    return full_seq


def fetch_features_chunked(chrom: str, start: int, end: int, feature: str, tag: str) -> list[dict]:
    os.makedirs(CACHE_DIR, exist_ok=True)
    path = os.path.join(CACHE_DIR, f"{tag}.json")
    if os.path.exists(path):
        with open(path, "r", encoding="utf-8") as f:
            return json.load(f)

    all_items: list[dict] = []
    pos = start
    while pos <= end:
        chunk_end = min(end, pos + 99999)
        url = (
            f"https://rest.ensembl.org/overlap/region/human/"
            f"{chrom}:{pos}..{chunk_end}?feature={feature};content-type=application/json"
        )
        req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(req, timeout=25) as resp:
            all_items.extend(json.loads(resp.read().decode("utf-8")))
        pos = chunk_end + 1

    with open(path, "w", encoding="utf-8") as f:
        json.dump(all_items, f)
    return all_items


def main() -> None:
    h_start, h_end = 36889204, 37102646
    human_seq = fetch_region_chunked("homo_sapiens", "15", h_start, h_end, -1, "meis2_human")
    mouse_seq = fetch_region_chunked("mus_musculus", "2", 115693062, 115896341, -1, "meis2_mouse")
    chicken_seq = fetch_region_chunked("gallus_gallus", "5", 30722846, 30891985, 1, "meis2_chicken")
    zebra_seq = fetch_region_chunked("danio_rerio", "17", 52822422, 52921236, 1, "meis2_zebra")

    exons = fetch_features_chunked("15", h_start, h_end, "exon", "meis2_human_exons")
    regs = fetch_features_chunked("15", h_start, h_end, "regulatory", "meis2_human_reg")

    k = 18
    h_kmers = extract_2bit_kmers(human_seq, k=k)
    common = set(h_kmers.keys())
    for seq in (mouse_seq, chicken_seq, zebra_seq):
        common &= set(extract_2bit_kmers(seq, k=k).keys())

    starts = [pos for key in common for pos in h_kmers[key]]
    islands = merge_positions_to_islands(human_seq, starts, k=k)

    ex_hits, known_reg, uncharted = [], [], []
    for s, e, seq in islands:
        if is_low_complexity(seq):
            continue
        # Strang -1 -> Chromosom-15-Koordinaten
        abs_e = h_end - s
        abs_s = h_end - e + 1

        in_exon = any(not (abs_e < int(ex["start"]) or abs_s > int(ex["end"])) for ex in exons)
        reg_hits = [
            f"{r.get('description', 'reg')} ({r.get('id')})"
            for r in regs
            if not (abs_e < int(r["start"]) or abs_s > int(r["end"]))
        ]
        item = (e - s, abs_s, abs_e, reg_hits, seq)
        if in_exon:
            ex_hits.append(item)
        elif reg_hits:
            known_reg.append(item)
        else:
            uncharted.append(item)

    print(f"=== Neuland-Scan: MEIS2 (213 kb Mensch vs. Maus, Huhn, Zebrafisch | k={k}) ===")
    print(f"Komplexe 450-Mio.-Jahre-Inseln gesamt: {len(ex_hits) + len(known_reg) + len(uncharted)}")
    print(f"  -> In Protein-Exons:                    {len(ex_hits)}")
    print(f"  -> In bekannten Ensembl-Regulatoren:    {len(known_reg)}")
    print(f"  -> UNMARKIERT / NEULAND (0 Einträge!):  {len(uncharted)}\n")

    for idx, (length, abs_s, abs_e, _, seq) in enumerate(sorted(uncharted, reverse=True), start=1):
        print(f"  NEULAND #{idx}: chr15:{abs_s}..{abs_e} ({length} bp) | 0 Exons, 0 Ensembl-Regulatoren")
        print(f"             Sequenz: {seq}")


if __name__ == "__main__":
    main()
