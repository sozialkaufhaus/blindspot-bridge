"""Tiefer Check bis ~600 Mio. Jahre (Seescheide Ciona & Fruchtfliege Drosophila hth)
sowie Palindrom- & Motiv-Analyse der 4 unmarkierten MEIS2-Kerne.
"""

from __future__ import annotations

from .uncharted_meis2_scan import fetch_region_chunked

FOUR_ISLANDS = [
    ("#1 (28 bp)", "chr15:37037622..37037649", "ATTTTTGCTAATGCACAATTAATGCCAG"),
    ("#2 (18 bp)", "chr15:37087450..37087467", "GCTTTTATATTAATTACA"),
    ("#3 (18 bp)", "chr15:37037729..37037746", "TTTTTCAGATACATAATT"),
    ("#4 (18 bp)", "chr15:36925896..36925913", "GAATAGCAATTTTATTAC"),
]

COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}


def revcomp(s: str) -> str:
    return "".join(COMP.get(c, "N") for c in reversed(s))


def find_longest_match(needle: str, haystack: str) -> tuple[int, str, str]:
    """Findet das längste exakte Teilwort (auf + oder - Strang) in haystack."""
    best_len = 0
    best_sub = ""
    best_strand = "+"
    n = len(needle)
    for k in range(n, 9, -1):
        for i in range(n - k + 1):
            sub = needle[i : i + k]
            if sub in haystack:
                return k, sub, "+"
            rc = revcomp(sub)
            if rc in haystack:
                return k, sub, "-"
    return best_len, best_sub, best_strand


def find_palindromes(seq: str, min_len: int = 6) -> list[str]:
    pals = []
    for k in range(len(seq), min_len - 1, -1):
        for i in range(len(seq) - k + 1):
            sub = seq[i : i + k]
            if sub == revcomp(sub):
                pals.append(sub)
    # Behalte nur maximale Palindrome
    unique = []
    for p in pals:
        if not any(p in u and p != u for u in unique):
            unique.append(p)
    return unique


def main() -> None:
    ciona = fetch_region_chunked("ciona_intestinalis", "10", 3142855, 3170029, 1, "meis_ciona")
    fly = fetch_region_chunked("drosophila_melanogaster", "3R", 10507561, 10639568, -1, "hth_fly")

    print(f"Geladen: Ciona MEIS ({len(ciona):,} bp) | Drosophila hth ({len(fly):,} bp)\n")

    for name, coord, seq in FOUR_ISLANDS:
        kc, subc, sc = find_longest_match(seq, ciona)
        kf, subf, sf = find_longest_match(seq, fly)
        pals = find_palindromes(seq, min_len=6)
        print(f"=== {name} | {coord} | {seq} ===")
        print(f"  Palindrom-Symmetrien (>=6 bp): {pals if pals else 'keine'}")
        print(f"  Längster exakter Kern in Seescheide (~550 Mio. J.): {kc} bp -> {subc} (Strang {sc})")
        print(f"  Längster exakter Kern in Fruchtfliege (~600 Mio. J.): {kf} bp -> {subf} (Strang {sf})")
        print()


if __name__ == "__main__":
    main()
