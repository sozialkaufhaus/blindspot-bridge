"""Tiefer Evolutions-Check der unmarkierten MEIS2-Inseln bis zu lebenden Fossilien:
- Krallenfrosch (Xenopus tropicalis, ~350 Mio. Jahre)
- Quastenflosser (Latimeria chalumnae, ~400 Mio. Jahre)
- Knochenhecht (Lepisosteus oculatus, ~450 Mio. Jahre)
"""

from __future__ import annotations

from nuclear_dark_dna_scan import fetch_cached
from primate_mt_study import extract_2bit_kmers, merge_positions_to_islands
from uncharted_meis2_scan import fetch_features_chunked, fetch_region_chunked
from pax6_discovery_scan import is_low_complexity


def main() -> None:
    h_start, h_end = 36889204, 37102646
    human_seq = str(fetch_cached("", "meis2_human.txt"))
    mouse_seq = str(fetch_cached("", "meis2_mouse.txt"))
    chicken_seq = str(fetch_cached("", "meis2_chicken.txt"))
    zebra_seq = str(fetch_cached("", "meis2_zebra.txt"))

    frog_seq = fetch_region_chunked("xenopus_tropicalis", "8", 111152063, 111247727, 1, "meis2_frog")
    coel_seq = fetch_region_chunked("latimeria_chalumnae", "JH126706.1", 1219687, 1390766, 1, "meis2_coelacanth")
    gar_seq = fetch_region_chunked("lepisosteus_oculatus", "LG7", 13541497, 13615276, -1, "meis2_gar")

    exons = fetch_features_chunked("15", h_start, h_end, "exon", "meis2_human_exons")
    regs = fetch_features_chunked("15", h_start, h_end, "regulatory", "meis2_human_reg")

    # 1. Prüfe den 125-bp-Cluster direkt in Frosch, Quastenflosser & Knochenhecht
    print("=== 1. Der unmarkierte 125-bp-MEIS2-Block über 7 Wirbeltiere ===")
    h_cluster = human_seq[h_end - 37037746 : h_end - 37037622 + 1]
    for label, seq in [
        ("Mensch", human_seq),
        ("Maus", mouse_seq),
        ("Huhn", chicken_seq),
        ("Krallenfrosch", frog_seq),
        ("Quastenflosser", coel_seq),
        ("Knochenhecht", gar_seq),
        ("Zebrafisch", zebra_seq),
    ]:
        p = seq.find("TTTTTCAGATACATAATTTAGATGCCCT")
        if p != -1:
            print(f"  {label:15s}: {seq[p:p+125]}")
        else:
            p2 = seq.find("ATTTTTGCTAATGCACAATTAATGCCAG")
            print(f"  {label:15s}: [28-bp-Kern rechts gefunden bei {p2}]")

    # 2. Komplett-Scan über ALLE 7 Arten (Mensch, Maus, Huhn, Frosch, Quastenflosser, Knochenhecht, Zebrafisch)
    k = 18
    h_kmers = extract_2bit_kmers(human_seq, k=k)
    common = set(h_kmers.keys())
    for seq in (mouse_seq, chicken_seq, frog_seq, coel_seq, gar_seq, zebra_seq):
        common &= set(extract_2bit_kmers(seq, k=k).keys())

    starts = [pos for key in common for pos in h_kmers[key]]
    islands = merge_positions_to_islands(human_seq, starts, k=k)

    uncharted = []
    ex_count = 0
    reg_count = 0
    for s, e, seq in islands:
        if is_low_complexity(seq):
            continue
        abs_e = h_end - s
        abs_s = h_end - e + 1
        in_exon = any(not (abs_e < int(ex["start"]) or abs_s > int(ex["end"])) for ex in exons)
        in_reg = any(not (abs_e < int(r["start"]) or abs_s > int(r["end"])) for r in regs)
        if in_exon:
            ex_count += 1
        elif in_reg:
            reg_count += 1
        else:
            uncharted.append((e - s, abs_s, abs_e, seq))

    print(f"\n=== 2. Alle 7 Arten gleichzeitig (100% identisch über 450 Mio. Jahre, k={k}) ===")
    print(f"  Exons: {ex_count} | Bekannte Regulatoren: {reg_count} | UNMARKIERT / NEULAND: {len(uncharted)}")
    for idx, (length, abs_s, abs_e, seq) in enumerate(sorted(uncharted, reverse=True), start=1):
        print(f"  #{idx:2d}: chr15:{abs_s}..{abs_e} ({length} bp) -> {seq}")


if __name__ == "__main__":
    main()
