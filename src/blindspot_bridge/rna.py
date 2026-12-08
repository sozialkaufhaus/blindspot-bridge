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


# ---------------------------------------------------------------------------
# Ebenen-Paritäts-Bit e ∈ {0, 1}, Bit-XOR-Projektionen & 4-Zustands-Fibonacci
# ---------------------------------------------------------------------------

LAYER_DNA: int = 0
LAYER_RNA: int = 1


def pack_layer_state(base_2bit: int, parity_bit: int) -> int:
    """Pack 2-bit base (0..3) and layer parity bit e in {0, 1} into a 3-bit word (e << 2 | b)."""
    return ((parity_bit & 0b1) << 2) | (base_2bit & 0b11)


def unpack_layer_state(state_3bit: int) -> tuple[int, int]:
    """Unpack 3-bit layer word into (base_2bit, parity_bit e)."""
    return (state_3bit & 0b11), ((state_3bit >> 2) & 0b1)


def xor_toggle_layer(state_3bit: int) -> int:
    """Toggle layer parity bit e via XOR 0b100 (DNA e=0 <-> RNA e=1), preserving base bits."""
    return state_3bit ^ 0b100


def xor_complement_2bit(base_2bit: int) -> int:
    """Watson-Crick complement via 2-bit XOR 0b11 (A<->T/U, C<->G)."""
    return (base_2bit & 0b11) ^ 0b11


def project_to_dna_layer(state_3bit: int) -> int:
    """Project a 3-bit layer state onto the stable DNA archive layer (e = 0)."""
    return state_3bit & 0b011


def project_to_rna_layer(state_3bit: int) -> int:
    """Project a 3-bit layer state onto the folded RNA working layer (e = 1)."""
    return (state_3bit & 0b011) | 0b100


def layer_base_symbol(state_3bit: int) -> str:
    """Decode a 3-bit layer state to 'A/C/G/T' (e=0) or 'A/C/G/U' (e=1)."""
    base_2bit, e = unpack_layer_state(state_3bit)
    if e == LAYER_DNA:
        return ("A", "C", "G", "T")[base_2bit]
    return ("A", "C", "G", "U")[base_2bit]


def fib4_step(state: tuple[int, int]) -> tuple[int, int]:
    """Single 4-state Fibonacci transition on Fin 4 x Fin 4: (a, b) -> (b, (a + b) mod 4)."""
    a, b = state
    return (b & 0b11, (a + b) & 0b11)


def fib4_inverse_step(state: tuple[int, int]) -> tuple[int, int]:
    """Exact inverse of fib4_step on Fin 4 x Fin 4: (b, c) -> ((c - b) mod 4, b)."""
    b, c = state
    return ((c - b) & 0b11, b & 0b11)


def fib4_trajectory(steps: int, seed: tuple[int, int] = (0, 1)) -> list[int]:
    """Generate a sequence of `steps` 2-bit states from the 4-state Fibonacci engine (Pisano period 6)."""
    if steps <= 0:
        return []
    cur = (seed[0] & 0b11, seed[1] & 0b11)
    out = [cur[0]]
    for _ in range(steps - 1):
        cur = fib4_step(cur)
        out.append(cur[0])
    return out


def fib4_xor_modulate(seq: str, parity_bit: int = LAYER_RNA, seed: tuple[int, int] = (0, 1)) -> list[int]:
    """Modulate a sequence's 2-bit bases with the 4-state Fibonacci trajectory via XOR and tag layer e."""
    rna = transcribe_to_rna(seq)
    traj = fib4_trajectory(len(rna), seed=seed)
    return [
        pack_layer_state(RNA_BASE_TO_2BIT[ch] ^ f_state, parity_bit)
        for ch, f_state in zip(rna, traj)
        if ch in RNA_BASE_TO_2BIT
    ]
