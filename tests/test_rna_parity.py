"""Tests for RNA 2-bit layer parity (Ebenen-Parität) and stem-loop folding."""

from __future__ import annotations

from blindspot_bridge.rna import (
    RNA_BASE_TO_2BIT,
    analyze_conserved_ncrna,
    decode_rna_2bit,
    encode_rna_2bit,
    find_rna_hairpins,
    reverse_transcribe_to_dna,
    rna_can_pair,
    rna_wc_complement,
    transcribe_to_rna,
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
