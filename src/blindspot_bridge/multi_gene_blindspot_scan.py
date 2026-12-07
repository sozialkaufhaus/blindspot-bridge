"""Massen-Scan über mehrere Entwicklungs-Gene (SOX2 & SHH, je ~80 kb Umgebung)
über 4 Wirbeltiere (Mensch, Maus, Huhn, Zebrafisch, ~450 Mio. Jahre)
+ automatischer Abgleich gegen Ensembl Exons/Regulatoren & UCSC phyloP100way/ENCODE cCREs.
"""

from __future__ import annotations

import json
import urllib.request

from .pax6_discovery_scan import is_low_complexity
from .primate_mt_study import extract_2bit_kmers, merge_positions_to_islands
from .uncharted_meis2_scan import fetch_features_chunked, fetch_region_chunked


def ucsc_check(chrom: str, s: int, e: int) -> tuple[float, float, int]:
    """Fragt UCSC phyloP100way (Avg, Max) und ENCODE cCRE-Anzahl ab."""
    url_p = f"https://api.genome.ucsc.edu/getData/track?genome=hg38;track=phyloP100way;chrom={chrom};start={s-1};end={e}"
    req_p = urllib.request.Request(url_p, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req_p, timeout=15) as r:
        dp = json.loads(r.read().decode("utf-8"))
    vals = [x["value"] for x in dp.get("phyloP100way", [])]
    avg_p = sum(vals) / len(vals) if vals else 0.0
    max_p = max(vals) if vals else 0.0

    url_c = f"https://api.genome.ucsc.edu/getData/track?genome=hg38;track=encodeCcreCombined;chrom={chrom};start={s-1};end={e}"
    req_c = urllib.request.Request(url_c, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req_c, timeout=15) as r:
        dc = json.loads(r.read().decode("utf-8"))
    ccre_count = len(dc.get("encodeCcreCombined", []))
    return avg_p, max_p, ccre_count


def scan_locus(
    name: str,
    h_chrom: str,
    h_start: int,
    h_end: int,
    h_strand: int,
    species_regions: list[tuple[str, str, int, int, int, str]],
    k: int = 18,
) -> list[dict]:
    human_seq = fetch_region_chunked("homo_sapiens", h_chrom, h_start, h_end, h_strand, f"{name}_human")
    exons = fetch_features_chunked(h_chrom, h_start, h_end, "exon", f"{name}_exons")
    regs = fetch_features_chunked(h_chrom, h_start, h_end, "regulatory", f"{name}_reg")

    h_kmers = extract_2bit_kmers(human_seq, k=k)
    common = set(h_kmers.keys())
    for sp, ch, st, en, strd, tag in species_regions:
        seq = fetch_region_chunked(sp, ch, st, en, strd, tag)
        common &= set(extract_2bit_kmers(seq, k=k).keys())

    starts = [pos for key in common for pos in h_kmers[key]]
    islands = merge_positions_to_islands(human_seq, starts, k=k)

    blindspots: list[dict] = []
    for s, e, seq in islands:
        if is_low_complexity(seq):
            continue
        if h_strand == 1:
            abs_s = h_start + s
            abs_e = h_start + e - 1
        else:
            abs_e = h_end - s
            abs_s = h_end - e + 1

        in_exon = any(not (abs_e < int(ex["start"]) or abs_s > int(ex["end"])) for ex in exons)
        in_reg = any(not (abs_e < int(r["start"]) or abs_s > int(r["end"])) for r in regs)
        if not in_exon and not in_reg:
            avg_p, max_p, ccre = ucsc_check(f"chr{h_chrom}", abs_s, abs_e)
            blindspots.append(
                {
                    "locus": name,
                    "chrom": f"chr{h_chrom}",
                    "start": abs_s,
                    "end": abs_e,
                    "length": e - s,
                    "phylo_avg": avg_p,
                    "phylo_max": max_p,
                    "ccre": ccre,
                    "seq": seq,
                }
            )
    return blindspots


def main() -> None:
    all_spots: list[dict] = []

    # SOX2 (+/- 40 kb)
    all_spots.extend(
        scan_locus(
            "SOX2",
            "3",
            181672000,
            181754000,
            1,
            [
                ("mus_musculus", "3", 34665000, 34746000, 1, "sox2_mouse"),
                ("gallus_gallus", "9", 16528000, 16610000, -1, "sox2_chicken"),
                ("danio_rerio", "22", 37308000, 37390000, -1, "sox2_zebra"),
            ],
        )
    )

    # SHH (+/- 40 kb)
    all_spots.extend(
        scan_locus(
            "SHH",
            "7",
            155760000,
            155852000,
            -1,
            [
                ("mus_musculus", "5", 28622000, 28712000, -1, "shh_mouse"),
                ("gallus_gallus", "2", 8044000, 8137000, -1, "shh_chicken"),
                ("danio_rerio", "7", 40844000, 40933000, 1, "shh_zebra"),
            ],
        )
    )

    print(f"=== Massen-Scan (SOX2 + SHH, je ~80-90 kb über 4 Wirbeltiere) ===")
    print(f"Gefundene unmarkierte 450-Mio.-Jahre-Kerne (0 Exons, 0 Ensembl-Reg.): {len(all_spots)}\n")
    for idx, sp in enumerate(sorted(all_spots, key=lambda x: -x["length"]), start=1):
        print(
            f"  #{idx:2d} [{sp['locus']}] {sp['chrom']}:{sp['start']}..{sp['end']} ({sp['length']} bp) | "
            f"phyloP Ø={sp['phylo_avg']:.2f} (Max {sp['phylo_max']:.2f}) | ENCODE cCRE={sp['ccre']}"
        )
        print(f"      {sp['seq']}")


if __name__ == "__main__":
    main()
