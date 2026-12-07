"""3-Stufen-Trichter (fast_genome_sieve.py): 2-Bit-Minimizer-Schnittmenge + Entropie-/Symmetrie-Vorfilter.

Stufe 1: Schneidet beliebige Vergleichs-Arten (--refs huhn.fa.gz zebrafisch.fa.gz maus.fa.gz ...)
         über kanonische 2-Bit-Minimizer (inkl. Reverse-Complement).
Stufe 2: Filtert Ziel-Kandidaten lokal per Shannon-Entropie (H >= 1.65) & 2-Bit-Palindrom-/Motiv-Check,
         bevor irgendeine Web-API angefragt wird.
Stufe 3: Exportiert überlebende Kandidaten als BED-Datei für blindspot_bridge.py.
"""

from __future__ import annotations

import argparse
import gzip
import math
from collections import deque
from typing import Iterator

BASE_TO_2BIT = {"A": 0b00, "C": 0b01, "G": 0b10, "T": 0b11}

DEV_MOTIFS = {
    "MEIS (TGACAG)": ("TGACAG", "CTGTCA"),
    "DLX/HOX (ATTAAT/TAATTA)": ("ATTAAT", "TAATTA"),
    "HOX-Kern (ATTA/TAAT)": ("ATTA", "TAAT"),
    "SOX/TCF (CTTTGTT)": ("CTTTGTT", "AACAAAG"),
    "TATA-Box (TATAAAA)": ("TATAAAA", "TTTTATA"),
}


def iter_fasta_records(path: str) -> Iterator[tuple[str, str]]:
    """Liest FASTA-Records streaming-fähig aus .fa/.fna oder .fa.gz/.fna.gz."""
    opener = gzip.open if path.endswith(".gz") else open
    name = ""
    chunks: list[str] = []
    with opener(path, "rt", encoding="utf-8", errors="ignore") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name:
                    yield name, "".join(chunks).upper()
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line)
        if name:
            yield name, "".join(chunks).upper()


def shannon_entropy(seq: str) -> float:
    """Berechnet die Shannon-Entropie H (Bits/Base, max 2.0) über A/C/G/T."""
    counts = [seq.count(b) for b in ("A", "C", "G", "T")]
    total = sum(counts)
    if total == 0:
        return 0.0
    h = 0.0
    for c in counts:
        if c > 0:
            p = c / total
            h -= p * math.log2(p)
    return h


def has_2bit_palindrome(seq: str, min_len: int = 6) -> bool:
    """Prüft bitweise über 2-Bit-Reverse-Complement, ob ein DNA-Palindrom >= min_len existiert."""
    comp = {"A": "T", "T": "A", "C": "G", "G": "C"}
    n = len(seq)
    for i in range(n - min_len + 1):
        sub = seq[i : i + min_len]
        if any(ch not in comp for ch in sub):
            continue
        rc = "".join(comp[ch] for ch in reversed(sub))
        if sub == rc:
            return True
    return False


def _kmer_hash(val: int, mask: int) -> int:
    """Schnelle SplitMix-artige 64-Bit-Mischung für gleichmäßig verteilte Minimizer."""
    x = (val ^ (val >> 30)) * 0xBF58476D1CE4E5B9 & 0xFFFFFFFFFFFFFFFF
    x = (x ^ (x >> 27)) * 0x94D049BB133111EB & 0xFFFFFFFFFFFFFFFF
    return (x ^ (x >> 31)) & mask


def extract_canonical_minimizers(seq: str, k: int = 18, w: int = 8) -> dict[int, list[int]]:
    """Extrahiert kanonische 2-Bit-Minimizer (Hash -> Liste von 0-basierten Startpositionen)."""
    if len(seq) < k:
        return {}
    mask = (1 << (2 * k)) - 1
    shift = 2 * (k - 1)
    fwd = 0
    rev = 0
    valid = 0
    window: deque[tuple[int, int]] = deque()
    minimizers: dict[int, list[int]] = {}
    last_added: tuple[int, int] | None = None

    for i, ch in enumerate(seq):
        b = BASE_TO_2BIT.get(ch)
        if b is None:
            fwd = 0
            rev = 0
            valid = 0
            window.clear()
            continue

        fwd = ((fwd << 2) | b) & mask
        rev = (rev >> 2) | (((~b) & 0b11) << shift)
        valid += 1
        if valid < k:
            continue

        pos = i - k + 1
        canon = fwd if fwd < rev else rev
        h = _kmer_hash(canon, 0xFFFFFFFFFFFFFFFF)

        while window and window[-1][0] >= h:
            window.pop()
        window.append((h, pos))
        if window[0][1] <= pos - w:
            window.popleft()

        if valid >= k + w - 1 or i == len(seq) - 1:
            mh, mp = window[0]
            if last_added != (mh, mp):
                minimizers.setdefault(mh, []).append(mp)
                last_added = (mh, mp)
    return minimizers


def extract_ref_hash_set(fasta_path: str, k: int = 18, w: int = 8) -> set[int]:
    """Sammelt alle kanonischen 2-Bit-Minimizer-Hashes einer Referenz-FASTA."""
    hashes: set[int] = set()
    for _name, seq in iter_fasta_records(fasta_path):
        hashes.update(extract_canonical_minimizers(seq, k=k, w=w).keys())
    return hashes


def sieve_fastas(
    target_fasta: str,
    ref_fastas: list[str],
    out_bed: str = "sieve_candidates.bed",
    k: int = 18,
    w: int = 8,
    min_entropy: float = 1.65,
    max_gap: int = 5,
) -> tuple[str, list[dict]]:
    """Führt den 3-Stufen-Trichter über Target + beliebige Vergleichs-FASTAs aus."""
    if not ref_fastas:
        raise ValueError("Mindestens eine Vergleichs-FASTA (--refs) erforderlich.")

    common_hashes = extract_ref_hash_set(ref_fastas[0], k=k, w=w)
    for ref in ref_fastas[1:]:
        common_hashes &= extract_ref_hash_set(ref, k=k, w=w)

    candidates: list[dict] = []
    for chrom, seq in iter_fasta_records(target_fasta):
        mins = extract_canonical_minimizers(seq, k=k, w=w)
        hit_starts = sorted({pos for h in (set(mins.keys()) & common_hashes) for pos in mins[h]})
        if not hit_starts:
            continue

        # Überlappende/nahe Anker zu Inseln verschmelzen
        cur_s, cur_e = hit_starts[0], hit_starts[0] + k
        spans: list[tuple[int, int]] = []
        for p in hit_starts[1:]:
            if p <= cur_e + max_gap:
                cur_e = max(cur_e, p + k)
            else:
                spans.append((cur_s, cur_e))
                cur_s, cur_e = p, p + k
        spans.append((cur_s, cur_e))

        for s, e in spans:
            sub = seq[s:e]
            ent = shannon_entropy(sub)
            if ent < min_entropy:
                continue
            pal = has_2bit_palindrome(sub, min_len=6)
            motifs = [m for m, (f, r) in DEV_MOTIFS.items() if f in sub or r in sub]
            candidates.append(
                {
                    "chrom": chrom,
                    "start": s,
                    "end": e,
                    "length": e - s,
                    "entropy": round(ent, 3),
                    "palindrome": pal,
                    "motifs": motifs,
                }
            )

    with open(out_bed, "w", encoding="utf-8") as bf:
        for idx, c in enumerate(candidates, start=1):
            score = min(1000, int(round(c["entropy"] * 500)))
            bf.write(f"{c['chrom']}\t{c['start']}\t{c['end']}\tSIEVE_{idx}_H{c['entropy']}\t{score}\t.\n")

    print(
        f"3-Stufen-Trichter: {len(common_hashes)} gemeinsame Minimizer aus {len(ref_fastas)} Refs | "
        f"{len(candidates)} komplexe Kandidaten (H >= {min_entropy}) -> {out_bed}"
    )
    return out_bed, candidates


def main() -> None:
    parser = argparse.ArgumentParser(description="3-Stufen-Trichter: Multi-Spezies 2-Bit-Minimizer + Entropie-Vorfilter")
    parser.add_argument("--target", required=True, help="Ziel-FASTA (.fa / .fa.gz)")
    parser.add_argument("--refs", nargs="+", required=True, help="Vergleichs-FASTAs (z.B. huhn.fa.gz zebrafisch.fa.gz maus.fa.gz)")
    parser.add_argument("--out", default="sieve_candidates.bed", help="Ausgabe-BED-Datei")
    parser.add_argument("--k", type=int, default=18, help="k-mer-Länge (Standard: 18)")
    parser.add_argument("--w", type=int, default=8, help="Minimizer-Fenster (Standard: 8)")
    parser.add_argument("--min-entropy", type=float, default=1.65, help="Minimale Shannon-Entropie (Standard: 1.65)")
    args = parser.parse_args()
    sieve_fastas(args.target, args.refs, out_bed=args.out, k=args.k, w=args.w, min_entropy=args.min_entropy)


if __name__ == "__main__":
    main()
