"""RNA 2-bit layer-parity (Ebenen-Parität) and stem-loop folding support."""

from __future__ import annotations

from dataclasses import dataclass

from .sieve import min_aperiodicity, shannon_entropy

RNA_BASE_TO_2BIT = {"A": 0b00, "C": 0b01, "G": 0b10, "U": 0b11}
RNA_2BIT_TO_BASE = ("A", "C", "G", "U")
DNA_TO_RNA_TRANS = str.maketrans({"T": "U", "t": "U", "a": "A", "c": "C", "g": "G", "u": "U"})
RNA_TO_DNA_TRANS = str.maketrans({"U": "T", "u": "T", "a": "A", "c": "C", "g": "G", "t": "T"})


@dataclass(frozen=True)
class RnaHairpin:
    """Represents a folded RNA stem-loop candidate."""

    start: int
    end: int
    stem_len: int
    loop_len: int
    wobble_pairs: int
    stem_5p: str
    loop_seq: str
    stem_3p: str


def transcribe_to_rna(seq: str) -> str:
    """Convert DNA or mixed sequence to uppercase RNA alphabet (A, C, G, U)."""
    return seq.strip().upper().translate(DNA_TO_RNA_TRANS)


def reverse_transcribe_to_dna(seq: str) -> str:
    """Convert RNA sequence back to archive DNA alphabet (A, C, G, T)."""
    return seq.strip().upper().translate(RNA_TO_DNA_TRANS)


def encode_rna_2bit(seq: str) -> int:
    """Encode an RNA string (A=00, C=01, G=10, U=11) into a 2-bit integer."""
    rna = transcribe_to_rna(seq)
    val = 0
    for ch in rna:
        if ch not in RNA_BASE_TO_2BIT:
            raise ValueError(f"Unsupported RNA base {ch!r}; expected A/C/G/U.")
        val = (val << 2) | RNA_BASE_TO_2BIT[ch]
    return val


def decode_rna_2bit(val: int, length: int) -> str:
    """Decode a 2-bit integer back into an RNA string of given length."""
    chars = []
    for shift in range(2 * (length - 1), -1, -2):
        chars.append(RNA_2BIT_TO_BASE[(val >> shift) & 0b11])
    return "".join(chars)


def rna_wc_complement(seq: str) -> str:
    """Exact 2-bit Watson-Crick RNA reverse-complement (A<->U, C<->G via XOR 0b11)."""
    rna = transcribe_to_rna(seq)
    comp = {"A": "U", "U": "A", "C": "G", "G": "C"}
    return "".join(comp[ch] for ch in reversed(rna) if ch in comp)


def rna_can_pair(b1: str, b2: str, allow_wobble: bool = True) -> bool:
    """Check whether two RNA bases can pair (Watson-Crick A-U/G-C, plus optional G-U wobble)."""
    pair = (b1, b2)
    if pair in {("A", "U"), ("U", "A"), ("C", "G"), ("G", "C")}:
        return True
    if allow_wobble and pair in {("G", "U"), ("U", "G")}:
        return True
    return False


def find_rna_hairpins(
    seq: str,
    min_stem: int = 5,
    min_loop: int = 3,
    max_loop: int = 10,
    allow_wobble: bool = True,
) -> list[RnaHairpin]:
    """Scan an RNA sequence for folded stem-loop hairpins using WC + G-U wobble pairing."""
    rna = transcribe_to_rna(seq)
    n = len(rna)
    hits: list[RnaHairpin] = []
    for start in range(n):
        for loop_len in range(min_loop, max_loop + 1):
            l_start = start + min_stem
            l_end = l_start + loop_len
            if l_end + min_stem > n:
                break
            ok = True
            wob = 0
            for offset in range(min_stem):
                b_left = rna[l_start - 1 - offset]
                b_right = rna[l_end + offset]
                if not rna_can_pair(b_left, b_right, allow_wobble=allow_wobble):
                    ok = False
                    break
                if (b_left, b_right) in {("G", "U"), ("U", "G")}:
                    wob += 1
            if ok:
                hits.append(
                    RnaHairpin(
                        start=start,
                        end=l_end + min_stem,
                        stem_len=min_stem,
                        loop_len=loop_len,
                        wobble_pairs=wob,
                        stem_5p=rna[start:l_start],
                        loop_seq=rna[l_start:l_end],
                        stem_3p=rna[l_end : l_end + min_stem],
                    )
                )
    return hits


def analyze_conserved_ncrna(seq: str, min_stem: int = 5) -> dict[str, object]:
    """Analyze a conserved ncRNA sequence using 2-bit layer parity, aperiodicity, and folding."""
    rna = transcribe_to_rna(seq)
    dna_roundtrip = reverse_transcribe_to_dna(rna)
    hairpins = find_rna_hairpins(rna, min_stem=min_stem)
    best_hp = max(hairpins, key=lambda h: (h.stem_len, -h.wobble_pairs), default=None)
    return {
        "rna_seq": rna,
        "length": len(rna),
        "layer_parity_dna": dna_roundtrip,
        "shannon_entropy": round(shannon_entropy(dna_roundtrip), 3),
        "aperiodicity": round(min_aperiodicity(dna_roundtrip), 3),
        "hairpin_count": len(hairpins),
        "best_hairpin": best_hp.__dict__ if best_hp else None,
    }
