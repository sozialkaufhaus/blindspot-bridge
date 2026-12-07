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
    "CTCF-Isolator (CCACTAG)": ("CCACTAG", "CTAGTGG"),
    "RBFOX-Spleiß (TGCATG)": ("TGCATG", "CATGCA"),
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


def min_aperiodicity(seq: str, max_d: int = 6) -> float:
    """Minimale Abweichungsrate gegenüber Verschiebungen d=1..max_d (0.0 = reines Repeat)."""
    s = seq.upper()
    n = len(s)
    if n <= max_d:
        return 1.0
    best = 1.0
    for d in range(1, min(max_d, n // 2) + 1):
        mismatches = sum(1 for i in range(n - d) if s[i] != s[i + d])
        frac = mismatches / (n - d)
        if frac < best:
            best = frac
    return best


def is_helix_phased(dist_bp: float, turn_bp: float = 10.5, tol: float = 0.15) -> bool:
    """Prüft, ob ein Abstand innerhalb ±tol um ein ganzzahliges Vielfaches von 10,5 bp liegt."""
    if dist_bp <= 0:
        return False
    phase = (dist_bp % turn_bp) / turn_bp
    return phase <= tol or phase >= (1.0 - tol)


_ATRACT_MOTIFS = ("AAAA", "AAAT", "AATT", "ATTT", "TTTT")


def max_sliding_at_ta(seq: str, win: int = 30) -> float:
    """Maximales AT/TA-Verhältnis über ein gleitendes 30-bp-Fenster (längenunabhängiges 3D-Shape-Maß)."""
    s = seq.upper()
    n = len(s)
    if n < 2:
        return 0.0
    if n <= win:
        at = sum(1 for i in range(n - 1) if s[i : i + 2] == "AT")
        ta = sum(1 for i in range(n - 1) if s[i : i + 2] == "TA")
        return round(at / max(1, ta), 2)
    best = 0.0
    for i in range(n - win + 1):
        sub = s[i : i + win]
        at = sum(1 for j in range(win - 1) if sub[j : j + 2] == "AT")
        ta = sum(1 for j in range(win - 1) if sub[j : j + 2] == "TA")
        best = max(best, at / max(1, ta))
    return round(best, 2)


def upstream_window_hint(motifs: list[str]) -> str:
    """Ordnet erkannte Motive ihrer typischen embryonalen Vorläufer-Kaskade zu."""
    joined = " ".join(motifs)
    if any(k in joined for k in ("HOX", "DLX", "MEIS")):
        return "HOX/DLX/MEIS cascade (mouse neural onset ~e8.5-e10.5, upstream of e11.5 readout)"
    if "SOX/TCF" in joined:
        return "SOX/TCF-Wnt cascade (early neural crest/plate ~e8.0-e10.5)"
    if "RBFOX" in joined:
        return "RBFOX post-transcriptional splicing motif"
    if "CTCF" in joined:
        return "CTCF 3D chromatin loop anchor"
    return ""


def dna_shape_profile(seq: str) -> dict[str, object]:
    """Berechnet einfache 2-Bit-nahe 3D-DNA-Form-Kennzahlen (Rohs et al.)."""
    s = seq.upper()
    has_atract = any(m in s for m in _ATRACT_MOTIFS)
    at_cnt = sum(1 for i in range(len(s) - 1) if s[i : i + 2] == "AT")
    ta_cnt = sum(1 for i in range(len(s) - 1) if s[i : i + 2] == "TA")
    at_ta_ratio = round(at_cnt / max(1, ta_cnt), 2)
    edge_gc_diff: float | None = None
    if len(s) >= 12:
        edge = s[:3] + s[-3:]
        mid = s[3:-3]
        edge_gc = sum(1 for c in edge if c in "GC") / len(edge)
        mid_gc = sum(1 for c in mid if c in "GC") / len(mid)
        edge_gc_diff = round(edge_gc - mid_gc, 3)
    return {
        "has_atract": has_atract,
        "at_ta_ratio": at_ta_ratio,
        "max_30bp_at_ta": max_sliding_at_ta(s, win=30),
        "edge_gc_diff": edge_gc_diff,
    }


def _kmer_hash(val: int, mask: int) -> int:
    """Schnelle SplitMix-artige 64-Bit-Mischung für gleichmäßig verteilte Minimizer."""
    x = (val ^ (val >> 30)) * 0xBF58476D1CE4E5B9 & 0xFFFFFFFFFFFFFFFF
    x = (x ^ (x >> 27)) * 0x94D049BB133111EB & 0xFFFFFFFFFFFFFFFF
    return (x ^ (x >> 31)) & mask


DEFAULT_SPACED_PATTERN = "1110110110110111"  # Symmetrische 16-bp-Maske (12 Treffer = 75 % Ähnlichkeit)


def spaced_mask_from_pattern(pattern: str) -> int:
    """Wandelt ein Bitmuster aus '1' (exakt) und '0' (Don't-Care) in eine 2-Bit-Maske um."""
    mask = 0
    for ch in pattern:
        mask = (mask << 2) | (0b11 if ch == "1" else 0b00)
    return mask


def gaussian_cluster_score(hit_starts: list[int], center: float, sigma: float = 25.0) -> float:
    """Gauß-geglättete Ankerdichte exp(-d^2 / (2*sigma^2)) um ein Cluster-Zentrum."""
    cutoff = 3.0 * sigma
    denom = 2.0 * sigma * sigma
    return sum(math.exp(-((p - center) ** 2) / denom) for p in hit_starts if abs(p - center) <= cutoff)


def extract_canonical_minimizers(
    seq: str, k: int = 18, w: int = 8, spaced_mask: int | None = None
) -> dict[int, list[int]]:
    """Extrahiert kanonische 2-Bit-Minimizer (optional mit 2-Bit-Spaced-Seed-Maske)."""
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
        f_val = (fwd & spaced_mask) if spaced_mask is not None else fwd
        r_val = (rev & spaced_mask) if spaced_mask is not None else rev
        canon = f_val if f_val < r_val else r_val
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


def extract_ref_hash_set(
    fasta_path: str, k: int = 18, w: int = 8, spaced_mask: int | None = None
) -> set[int]:
    """Sammelt alle kanonischen 2-Bit-Minimizer-Hashes einer Referenz-FASTA."""
    hashes: set[int] = set()
    for _name, seq in iter_fasta_records(fasta_path):
        hashes.update(extract_canonical_minimizers(seq, k=k, w=w, spaced_mask=spaced_mask).keys())
    return hashes


def sieve_fastas(
    target_fasta: str,
    ref_fastas: list[str] | None = None,
    out_bed: str = "sieve_candidates.bed",
    k: int = 18,
    w: int = 8,
    min_entropy: float = 1.65,
    max_gap: int = 5,
    exclude_fastas: list[str] | None = None,
    spaced: bool = False,
    spaced_pattern: str = DEFAULT_SPACED_PATTERN,
    sigma: float = 25.0,
    min_aperiod: float = 0.30,
    structure_rescue: bool = True,
) -> tuple[str, list[dict]]:
    """Führt den 3-Stufen-Trichter aus (exakt oder mit 2-Bit-Spaced-Seeds + Aperiodizität + Gauß-Dichte)."""
    refs = list(ref_fastas or [])
    excludes = list(exclude_fastas or [])
    if not refs and not excludes:
        raise ValueError("Mindestens eine Vergleichs-FASTA (--refs oder --exclude-refs) erforderlich.")

    spaced_mask = spaced_mask_from_pattern(spaced_pattern) if spaced else None
    k_eff = len(spaced_pattern) if spaced else k
    gap_eff = max(max_gap, 20) if spaced else max_gap

    keep_hashes: set[int] | None = None
    if refs:
        keep_hashes = extract_ref_hash_set(refs[0], k=k_eff, w=w, spaced_mask=spaced_mask)
        for ref in refs[1:]:
            keep_hashes &= extract_ref_hash_set(ref, k=k_eff, w=w, spaced_mask=spaced_mask)

    exclude_hashes: set[int] = set()
    for ex in excludes:
        exclude_hashes |= extract_ref_hash_set(ex, k=k_eff, w=w, spaced_mask=spaced_mask)
    if keep_hashes is not None:
        keep_hashes -= exclude_hashes

    candidates: list[dict] = []
    for chrom, seq in iter_fasta_records(target_fasta):
        mins = extract_canonical_minimizers(seq, k=k_eff, w=w, spaced_mask=spaced_mask)
        matched_hashes = (set(mins.keys()) & keep_hashes) if keep_hashes is not None else (set(mins.keys()) - exclude_hashes)
        hit_starts = sorted({pos for h in matched_hashes for pos in mins[h]})
        if not hit_starts:
            continue

        # Überlappende/nahe Anker zu Inseln verschmelzen
        cur_s, cur_e = hit_starts[0], hit_starts[0] + k_eff
        spans: list[tuple[int, int]] = []
        for p in hit_starts[1:]:
            if p <= cur_e + gap_eff:
                cur_e = max(cur_e, p + k_eff)
            else:
                spans.append((cur_s, cur_e))
                cur_s, cur_e = p, p + k_eff
        spans.append((cur_s, cur_e))

        prev_center: float | None = None
        for s, e in spans:
            sub = seq[s:e]
            aperiod = min_aperiodicity(sub)
            if aperiod < min_aperiod:
                continue
            ent = shannon_entropy(sub)
            pal = has_2bit_palindrome(sub, min_len=6)
            motifs = [m for m, (f, r) in DEV_MOTIFS.items() if f in sub or r in sub]
            if ent >= min_entropy:
                filter_reason = "entropy"
            elif structure_rescue and ent >= 1.20 and (pal or motifs):
                filter_reason = "structure_rescue"
            else:
                continue
            center = 0.5 * (s + e)
            helix_phased = (
                prev_center is not None
                and (center - prev_center) <= 500.0
                and is_helix_phased(center - prev_center)
            )
            prev_center = center
            g_score = gaussian_cluster_score(hit_starts, center, sigma=sigma)
            shape = dna_shape_profile(sub)
            candidates.append(
                {
                    "chrom": chrom,
                    "start": s,
                    "end": e,
                    "length": e - s,
                    "entropy": round(ent, 3),
                    "aperiodicity": round(aperiod, 3),
                    "gaussian_score": round(g_score, 3),
                    "palindrome": pal,
                    "motifs": motifs,
                    "helix_phased_prev": helix_phased,
                    "has_atract": shape["has_atract"],
                    "at_ta_ratio": shape["at_ta_ratio"],
                    "max_30bp_at_ta": shape["max_30bp_at_ta"],
                    "edge_gc_diff": shape["edge_gc_diff"],
                    "upstream_window_hint": upstream_window_hint(motifs),
                    "filter_reason": filter_reason,
                }
            )

    with open(out_bed, "w", encoding="utf-8") as bf:
        for idx, c in enumerate(candidates, start=1):
            score = min(1000, int(round(c["entropy"] * 500)))
            bf.write(f"{c['chrom']}\t{c['start']}\t{c['end']}\tSIEVE_{idx}_H{c['entropy']}_G{c['gaussian_score']}\t{score}\t.\n")

    mode_info = f"keep={len(refs)} / exclude={len(excludes)}, spaced={spaced}"
    print(
        f"3-Stufen-Trichter ({mode_info}): {len(candidates)} komplexe Kandidaten "
        f"(H >= {min_entropy}) -> {out_bed}"
    )
    return out_bed, candidates


def main() -> None:
    parser = argparse.ArgumentParser(description="3-Stufen-Trichter: Multi-Spezies 2-Bit-Minimizer + Entropie-/Unschärfefilter")
    parser.add_argument("--target", required=True, help="Ziel-FASTA (.fa / .fa.gz)")
    parser.add_argument("--refs", nargs="+", default=None, help="Arten, in denen der Kern vorkommen muss (Schnittmenge)")
    parser.add_argument("--exclude-refs", nargs="+", default=None, help="Arten, in denen der Kern FEHLEN muss (Mengendifferenz / Verlust-Modus)")
    parser.add_argument("--out", default="sieve_candidates.bed", help="Ausgabe-BED-Datei")
    parser.add_argument("--k", type=int, default=18, help="k-mer-Länge (Standard: 18)")
    parser.add_argument("--w", type=int, default=8, help="Minimizer-Fenster (Standard: 8)")
    parser.add_argument("--min-entropy", type=float, default=1.65, help="Minimale Shannon-Entropie (Standard: 1.65)")
    parser.add_argument("--min-aperiod", type=float, default=0.30, help="Minimale 2-Bit-Shift-Aperiodizität (Standard: 0.30)")
    parser.add_argument("--spaced", action="store_true", help="Unschärfe-Modus: 2-Bit-Spaced-Seeds (75%% Toleranz) + Gauß-Dichte")
    args = parser.parse_args()
    if not args.refs and not args.exclude_refs:
        parser.error("Mindestens --refs oder --exclude-refs erforderlich.")
    sieve_fastas(
        args.target,
        args.refs,
        out_bed=args.out,
        k=args.k,
        w=args.w,
        min_entropy=args.min_entropy,
        exclude_fastas=args.exclude_refs,
        spaced=args.spaced,
        min_aperiod=args.min_aperiod,
    )


if __name__ == "__main__":
    main()
