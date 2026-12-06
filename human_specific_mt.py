"""Findet Mensch-exklusive Einzelbasen-Änderungen in hochkonservierten MT-Regionen.

Sucht nach 21-Basen-Fenstern (10 bp links + 1 Mitte + 10 bp rechts), bei denen:
- beide 10-bp-Flanken bei allen 10 Primaten zu 100 % identisch sind,
- alle 9 nicht-menschlichen Primaten (Schimpanse bis Mausmaki) in der Mitte
  exakt dieselbe Base tragen,
- und NUR der Mensch (Homo sapiens) dort eine andere Base besitzt.
"""

from __future__ import annotations

from primate_mt_study import (
    SPECIES,
    annotate_island,
    fetch_human_mt_genes,
    fetch_species_mt,
)


def find_human_specific_sites(flank: int = 10) -> None:
    genomes = {sp_id: fetch_species_mt(sp_id) for sp_id, _ in SPECIES}
    genes = fetch_human_mt_genes()
    human = genomes["homo_sapiens"]
    others = [genomes[sp_id] for sp_id, _ in SPECIES[1:]]

    # Für jedes 21-mer des Menschen: prüfe, ob linke + rechte Flanke mit 1-Basen-Abweichung
    # in allen 9 anderen Primaten genau so vorkommen (mit identischer Mittelbase bei allen 9)
    win_len = 2 * flank + 1
    hits: list[tuple[int, str, str, str, str]] = []

    for i in range(len(human) - win_len + 1):
        h_win = human[i : i + win_len]
        if "N" in h_win:
            continue
        left = h_win[:flank]
        h_mid = h_win[flank]
        right = h_win[flank + 1 :]

        primate_mids: set[str] = set()
        valid_in_all = True

        for other_seq in others:
            # Suche linke Flanke in other_seq (da MT klein ist, geht direkte Suche schnell)
            matched = False
            start_search = 0
            while True:
                pos = other_seq.find(left, start_search)
                if pos == -1 or pos + win_len > len(other_seq):
                    break
                if other_seq[pos + flank + 1 : pos + win_len] == right:
                    mid = other_seq[pos + flank]
                    if mid != h_mid and mid != "N":
                        primate_mids.add(mid)
                        matched = True
                        break
                start_search = pos + 1
            if not matched or len(primate_mids) > 1:
                valid_in_all = False
                break

        if valid_in_all and len(primate_mids) == 1:
            p_mid = next(iter(primate_mids))
            ann = annotate_island(i, i + win_len, genes)
            hits.append((i + flank + 1, h_mid, p_mid, h_win, ann))

    print(f"=== Mensch-exklusive Stellen (alle 9 Primaten identisch, nur Mensch anders | Flanke={flank} bp) ===")
    print(f"Gefunden: {len(hits)} Stellen\n")
    for pos1, h_mid, p_mid, win, ann in hits:
        print(f"  Pos {pos1:5d}: Mensch = {h_mid} | Alle 9 Primaten = {p_mid} | Gen: {ann}")
        print(f"             Kontext: {win[:flank]} [{h_mid}/{p_mid}] {win[flank+1:]}")


if __name__ == "__main__":
    find_human_specific_sites(flank=8)
