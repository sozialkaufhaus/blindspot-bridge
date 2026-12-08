"""Tests for RNA 2-bit layer parity (Ebenen-Parität) and stem-loop folding."""

from __future__ import annotations

from blindspot_bridge.rna import (
    LAYER_DNA,
    LAYER_RNA,
    RNA_BASE_TO_2BIT,
    analyze_conserved_ncrna,
    decode_rna_2bit,
    encode_rna_2bit,
    fib4_inverse_step,
    fib4_step,
    fib4_trajectory,
    fib4_xor_modulate,
    find_rna_hairpins,
    layer_base_symbol,
    pack_layer_state,
    project_to_dna_layer,
    project_to_rna_layer,
    reverse_transcribe_to_dna,
    rna_can_pair,
    rna_wc_complement,
    transcribe_to_rna,
    unpack_layer_state,
    xor_complement_2bit,
    xor_toggle_layer,
)
from blindspot_bridge.sieve import BASE_TO_2BIT


def test_rna_2bit_layer_parity_and_involution():
    dna_seq = "ATGACAGATTAAT"
    rna_seq = transcribe_to_rna(dna_seq)
    assert rna_seq == "AUGACAGAUUAAU"
    assert reverse_transcribe_to_dna(rna_seq) == dna_seq

    # Bit-level layer parity: DNA T (0b11) == RNA U (0b11)
    assert BASE_TO_2BIT["T"] == RNA_BASE_TO_2BIT["U"] == 0b11
    assert encode_rna_2bit(rna_seq) == encode_rna_2bit(dna_seq)
    assert decode_rna_2bit(encode_rna_2bit(rna_seq), len(rna_seq)) == rna_seq

    # Watson-Crick involution on RNA
    assert rna_wc_complement(rna_wc_complement(rna_seq)) == rna_seq


def test_rna_wobble_pairing_and_hairpin_folding():
    assert rna_can_pair("A", "U")
    assert rna_can_pair("G", "C")
    assert rna_can_pair("G", "U", allow_wobble=True)
    assert not rna_can_pair("G", "U", allow_wobble=False)

    # Stem with G-U wobble: 5'-GGGUA-3' pairs with 5'-UGCCC-3' around 4-nt loop 'AAUU'
    hairpin_seq = "AAAGGGUAAAUUUGCCCAAA"
    wc_only = find_rna_hairpins(hairpin_seq, min_stem=5, min_loop=4, max_loop=4, allow_wobble=False)
    with_wobble = find_rna_hairpins(hairpin_seq, min_stem=5, min_loop=4, max_loop=4, allow_wobble=True)
    assert wc_only == []
    assert len(with_wobble) >= 1
    assert with_wobble[0].wobble_pairs >= 1

    report = analyze_conserved_ncrna(hairpin_seq, min_stem=5)
    assert report["hairpin_count"] >= 1
    assert report["layer_parity_dna"] == reverse_transcribe_to_dna(hairpin_seq)
    assert report["aperiodicity"] >= 0.30


def test_explicit_parity_bit_xor_projections_and_fib4():
    # e=0 (DNA T) <-> e=1 (RNA U) via XOR 0b100 while preserving base 0b11
    dna_t = pack_layer_state(0b11, LAYER_DNA)
    rna_u = xor_toggle_layer(dna_t)
    assert unpack_layer_state(dna_t) == (0b11, 0)
    assert unpack_layer_state(rna_u) == (0b11, 1)
    assert layer_base_symbol(dna_t) == "T"
    assert layer_base_symbol(rna_u) == "U"
    assert xor_toggle_layer(rna_u) == dna_t

    # Projections are idempotent and preserve 2-bit base
    assert project_to_dna_layer(rna_u) == dna_t
    assert project_to_rna_layer(dna_t) == rna_u
    assert project_to_dna_layer(dna_t) == dna_t

    # 2-bit XOR Watson-Crick complement involution (0b00 <-> 0b11, 0b01 <-> 0b10)
    for b in range(4):
        assert xor_complement_2bit(xor_complement_2bit(b)) == b

    # 4-state Fibonacci engine: exact invertibility and Pisano period pi(4) = 6
    s = (0, 1)
    for _ in range(6):
        nxt = fib4_step(s)
        assert fib4_inverse_step(nxt) == s
        s = nxt
    assert s == (0, 1)
    assert fib4_trajectory(7, seed=(0, 1)) == [0, 1, 1, 2, 3, 1, 0]

    modulated = fib4_xor_modulate("AUGU", parity_bit=LAYER_RNA)
    assert len(modulated) == 4
    assert all(unpack_layer_state(w)[1] == LAYER_RNA for w in modulated)
