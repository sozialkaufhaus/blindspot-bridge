"""Tiefenscan der Wirbeltier-Evolution (~450 Mio. Jahre): Mensch, Maus, Huhn & Zebrafisch (HOXA).

Prüft mit dem 2-Bit-k-mer-Scanner, welche Abschnitte des HOXA-Clusters
- über 310 Mio. Jahre (Mensch + Maus + Huhn) und
- über 450 Mio. Jahre (Mensch + Maus + Huhn + Zebrafisch)
zu 100 % identisch geblieben sind – getrennt nach Protein-Exons und DUNKLER nicht-kodierender DNA.
"""

from __future__ import annotations

from nuclear_dark_dna_scan import (
    EXON_URL,
    GENE_URL,
    HUMAN_URL,
    MOUSE_URL,
    REGION_START,
    classify_region,
    fetch_cached,
)
from primate_mt_study import extract_2bit_kmers, merge_positions_to_islands

CHICKEN_URL = "https://rest.ensembl.org/sequence/region/gallus_gallus/2:32450000..32590000:1?content-type=text/plain"
ZEBRAFISH_URL = "https://rest.ensembl.org/sequence/region/danio_rerio/19:19700000..19820000:-1?content-type=text/plain"


def scan_species_set(
    human_seq: str,
    other_seqs: list[str],
    exons: list[dict],
    genes: list[dict],
    k: int,
    label: str,
) -> None:
    h_kmers = extract_2bit_kmers(human_seq, k=k)
    common = set(h_kmers.keys())
    for seq in other_seqs:
        common &= set(extract_2bit_kmers(seq, k=k).keys())

    starts = [pos for key in common for pos in h_kmers[key]]
    islands = merge_positions_to_islands(human_seq, starts, k=k)

    dark, ex = [], []
    for s, e, seq in islands:
        abs_s = REGION_START + s
        abs_e = REGION_START + e - 1
        cat = classify_region(abs_s, abs_e, exons, genes)
        item = (e - s, abs_s, abs_e, cat, seq)
        if cat.startswith("EXON"):
            ex.append(item)
        else:
            dark.append(item)

    print(f"=== {label} (k={k}) ===")
    print(f"  100% identische {k}-mere: {len(common)} | Inseln: {len(islands)} (Exons: {len(ex)} | DUNKLE DNA: {len(dark)})")
    for idx, (length, abs_s, abs_e, cat, seq) in enumerate(sorted(dark, reverse=True)[:8], start=1):
        print(f"    DUNKEL #{idx}: chr7:{abs_s}..{abs_e} ({length} bp) | {cat}")
        print(f"              {seq}")
    if not dark and ex:
        for idx, (length, abs_s, abs_e, cat, seq) in enumerate(sorted(ex, reverse=True)[:5], start=1):
            print(f"    EXON   #{idx}: chr7:{abs_s}..{abs_e} ({length} bp) | {cat}")
            print(f"              {seq}")
    print()


def main() -> None:
    human_seq = str(fetch_cached(HUMAN_URL, "human_hoxa.txt"))
    mouse_seq = str(fetch_cached(MOUSE_URL, "mouse_hoxa.txt"))
    chicken_seq = str(fetch_cached(CHICKEN_URL, "chicken_hoxa.txt"))
    zebrafish_seq = str(fetch_cached(ZEBRAFISH_URL, "zebrafish_hoxa_rev.txt"))

    exons = fetch_cached(EXON_URL, "human_hoxa_exons.json", is_json=True)
    genes = fetch_cached(GENE_URL, "human_hoxa_genes.json", is_json=True)

    scan_species_set(
        human_seq,
        [mouse_seq, chicken_seq],
        exons,
        genes,
        k=20,
        label="Mensch + Maus + Huhn (~310 Mio. Jahre)",
    )
    scan_species_set(
        human_seq,
        [mouse_seq, chicken_seq, zebrafish_seq],
        exons,
        genes,
        k=16,
        label="Mensch + Maus + Huhn + Zebrafisch (~450 Mio. Jahre)",
    )


if __name__ == "__main__":
    main()
