"""Neuer 450-Mio.-Jahre-2-Bit-Scan auf PAX6 (Auge & Gehirn): Mensch, Maus, Huhn, Zebrafisch.

Filtert simple Repeats heraus, trennt Exons von 'dunkler' nicht-kodierender DNA
und prüft jede 450-Mio.-Jahre-Insel gegen Ensembls offizielle Regulator-Datenbank.
"""

from __future__ import annotations

import json
import urllib.request

from .nuclear_dark_dna_scan import fetch_cached
from .primate_mt_study import extract_2bit_kmers, merge_positions_to_islands

HUMAN_START = 31770000
HUMAN_END = 31830000

URLS = {
    "human": f"https://rest.ensembl.org/sequence/region/human/11:{HUMAN_START}..{HUMAN_END}:-1?content-type=text/plain",
    "mouse": "https://rest.ensembl.org/sequence/region/mus_musculus/2:105485000..105545000:1?content-type=text/plain",
    "chicken": "https://rest.ensembl.org/sequence/region/gallus_gallus/5:5385000..5430000:-1?content-type=text/plain",
    "zebrafish": "https://rest.ensembl.org/sequence/region/danio_rerio/25:15015000..15065000:-1?content-type=text/plain",
    "exons": f"https://rest.ensembl.org/overlap/region/human/11:{HUMAN_START}..{HUMAN_END}?feature=exon;content-type=application/json",
    "reg": f"https://rest.ensembl.org/overlap/region/human/11:{HUMAN_START}..{HUMAN_END}?feature=regulatory;content-type=application/json",
}


def is_low_complexity(seq: str) -> bool:
    """Filtert einfache Wiederholungen (z.B. AAAA, ATAT, AGAG) heraus."""
    if len(set(seq)) <= 2:
        return True
    # Prüfe 2-bp- und 3-bp-Periodizität
    for p in (1, 2, 3):
        unit = seq[:p]
        if unit * (len(seq) // p) == seq[: (len(seq) // p) * p]:
            return True
    return False


def main() -> None:
    human_seq = str(fetch_cached(URLS["human"], "pax6_human.txt"))
    mouse_seq = str(fetch_cached(URLS["mouse"], "pax6_mouse.txt"))
    chicken_seq = str(fetch_cached(URLS["chicken"], "pax6_chicken.txt"))
    zebra_seq = str(fetch_cached(URLS["zebrafish"], "pax6_zebra.txt"))

    exons = fetch_cached(URLS["exons"], "pax6_human_exons.json", is_json=True)
    regs = fetch_cached(URLS["reg"], "pax6_human_reg.json", is_json=True)

    k = 18
    h_kmers = extract_2bit_kmers(human_seq, k=k)
    common = set(h_kmers.keys())
    for seq in (mouse_seq, chicken_seq, zebra_seq):
        common &= set(extract_2bit_kmers(seq, k=k).keys())

    starts = [pos for key in common for pos in h_kmers[key]]
    islands = merge_positions_to_islands(human_seq, starts, k=k)

    dark_complex = []
    exon_complex = []
    for s, e, seq in islands:
        if is_low_complexity(seq):
            continue
        # Da human_seq auf Strang -1 geladen wurde: Position s..e umrechnen in Chromosom-11-Koordinaten
        abs_e = HUMAN_END - s
        abs_s = HUMAN_END - e + 1

        in_exon = any(not (abs_e < int(ex["start"]) or abs_s > int(ex["end"])) for ex in exons)
        reg_hits = [
            f"{r.get('description', 'reg')} ({r.get('id')})"
            for r in regs
            if not (abs_e < int(r["start"]) or abs_s > int(r["end"]))
        ]
        item = (e - s, abs_s, abs_e, reg_hits, seq)
        if in_exon:
            exon_complex.append(item)
        else:
            dark_complex.append(item)

    print(f"=== PAX6 (Auge & Gehirn) 450-Mio.-Jahre-Scan (Mensch, Maus, Huhn, Zebrafisch | k={k}) ===")
    print(f"Komplexe (nicht-repetitive) 100%-Inseln gesamt: {len(exon_complex) + len(dark_complex)}")
    print(f"  -> In Protein-Exons:               {len(exon_complex)}")
    print(f"  -> In DUNKLER nicht-kod. DNA:      {len(dark_complex)}\n")

    print("Entdeckte komplexe PAX6-Inseln in der DUNKLEN DNA:")
    for idx, (length, abs_s, abs_e, reg_hits, seq) in enumerate(sorted(dark_complex, reverse=True), start=1):
        reg_str = ", ".join(reg_hits) if reg_hits else "KEIN Ensembl-Regulator-Eintrag (UNMARKIERT!)"
        print(f"  {idx:2d}. chr11:{abs_s}..{abs_e} ({length:2d} bp) | {reg_str}")
        print(f"      {seq}")


if __name__ == "__main__":
    main()
