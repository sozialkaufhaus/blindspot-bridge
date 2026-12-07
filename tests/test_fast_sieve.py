"""Tests for the 3-stage fast_genome_sieve pipeline and --sieve-fastas bridge integration."""

from __future__ import annotations

import gzip
from unittest import mock

import blindspot_bridge.bridge as bb
from blindspot_bridge.sieve import (
    dna_shape_profile,
    has_2bit_palindrome,
    is_helix_phased,
    min_aperiodicity,
    shannon_entropy,
    sieve_fastas,
)


def _rev_comp(seq: str) -> str:
    comp = {"A": "T", "T": "A", "C": "G", "G": "C"}
    return "".join(comp[ch] for ch in reversed(seq))


def test_entropy_and_palindrome():
    assert shannon_entropy("AAAAAAAAAAAAAAAAAAAA") == 0.0
    assert shannon_entropy("ATATATATATATATATATAT") == 1.0
    assert shannon_entropy("TGACAGATTAATGCCATTAA") >= 1.65
    assert has_2bit_palindrome("GGATTAATGG", min_len=6)
    assert not has_2bit_palindrome("AAACCCAAACCC", min_len=6)


def test_multi_species_gzip_sieve_and_entropy_filter(tmp_path):
    """Conserved complex anchor across target + 2 refs (one reverse-complemented) survives; repeat is filtered."""
    complex_core = "TGACAGATTAATGCCATTAAGGCCTTAGA"
    repeat_core = "ATATATATATATATATATATATATATATAT"

    target = tmp_path / "human.fa"
    ref1 = tmp_path / "mouse.fa.gz"
    ref2 = tmp_path / "chicken.fa.gz"

    target.write_text(
        f">chr15\nGGGGGGGGGG{complex_core}TTTTTTTTTT{repeat_core}CCCCCCCCCC\n",
        encoding="utf-8",
    )
    with gzip.open(ref1, "wt", encoding="utf-8") as f:
        f.write(f">chr2\nACGTACGTAC{complex_core}ACGTACGTAC{repeat_core}\n")
    with gzip.open(ref2, "wt", encoding="utf-8") as f:
        # Reverse-complemented in chicken!
        f.write(f">chr1\nTTTTT{_rev_comp(complex_core)}GGGG{_rev_comp(repeat_core)}\n")

    out_bed = tmp_path / "out.bed"
    bed_path, candidates = sieve_fastas(
        str(target),
        [str(ref1), str(ref2)],
        out_bed=str(out_bed),
        k=14,
        w=4,
        min_entropy=1.65,
    )
    assert bed_path == str(out_bed)
    assert len(candidates) == 1
    assert candidates[0]["chrom"] == "chr15"
    assert candidates[0]["entropy"] >= 1.65
    assert "DLX/HOX (ATTAAT/TAATTA)" in candidates[0]["motifs"]
    assert "SIEVE_1_H" in out_bed.read_text(encoding="utf-8")


def test_bridge_sieve_and_score_integration(tmp_path, monkeypatch):
    monkeypatch.setattr(bb, "CACHE_DIR", str(tmp_path))
    core = "TGACAGATTAATGCCATTAAGGCCTTAGA"
    t_fa = tmp_path / "t.fa"
    r_fa = tmp_path / "r.fa"
    t_fa.write_text(f">chr15\n{core}\n", encoding="utf-8")
    r_fa.write_text(f">chr1\n{core}\n", encoding="utf-8")

    with mock.patch.object(bb, "score_bed_file", return_value=[{"blindspot": True}]) as m:
        res = bb.sieve_and_score(str(t_fa), [str(r_fa)], label="TEST_SIEVE", genome="hg38", k=14)
    assert res == [{"blindspot": True}]
    m.assert_called_once()


def test_lineage_loss_exclude_refs_mode(tmp_path):
    """Verify (target ∩ keep_refs) - exclude_refs finds fish-retained elements lost in tetrapods."""
    fish_only_cne = "CTTTGTTGGCCATTAAGTGACAGCCAG"
    shared_cne = "TGACAGATTAATGCCATTAAGGCCTTAGA"

    zebrafish = tmp_path / "zebrafish.fa"
    gar = tmp_path / "gar.fa"
    mouse = tmp_path / "mouse.fa"

    zebrafish.write_text(f">chr1\nAAAA{fish_only_cne}TTTT{shared_cne}CCCC\n", encoding="utf-8")
    gar.write_text(f">chr2\nGGGG{fish_only_cne}AAAA{shared_cne}TTTT\n", encoding="utf-8")
    mouse.write_text(f">chr3\nCCCC{shared_cne}GGGG\n", encoding="utf-8")

    out_bed = tmp_path / "fish_lost_in_tetrapods.bed"
    _bed, candidates = sieve_fastas(
        str(zebrafish),
        ref_fastas=[str(gar)],
        exclude_fastas=[str(mouse)],
        out_bed=str(out_bed),
        k=14,
        w=4,
        min_entropy=1.65,
    )
    assert len(candidates) == 1
    assert candidates[0]["start"] < 35
    assert "SOX/TCF (CTTTGTT)" in candidates[0]["motifs"] or "MEIS (TGACAG)" in candidates[0]["motifs"]


def test_spaced_seed_and_gaussian_density(tmp_path):
    """Verify 2-bit spaced seeds catch mutated (~75% identity) enhancers missed by exact k-mers."""
    # Mutate exact don't-care positions (indices 3, 6, 9, 12 of DEFAULT_SPACED_PATTERN '1110110110110111')
    target_core = "TGACAGATTAATGCCATTAA"
    # Mutate ONLY indices 3, 6, 9, 12 inside the first 16 bases: C->T, A->C, A->G, G->A
    mutated_core = "TGATAGCTTGATACCATTAA"

    t_fa = tmp_path / "target.fa"
    r_fa = tmp_path / "ref.fa"
    t_fa.write_text(f">chr15\nAAAA{target_core}TTTT\n", encoding="utf-8")
    r_fa.write_text(f">chr1\nGGGG{mutated_core}CCCC\n", encoding="utf-8")

    # Exact mode (k=16) finds 0 hits due to the 4 point mutations
    _b1, exact_cands = sieve_fastas(str(t_fa), [str(r_fa)], out_bed=str(tmp_path / "exact.bed"), k=16, w=1, spaced=False)
    assert exact_cands == []

    # Spaced mode (75% tolerance) catches the mutated enhancer + computes Gaussian density
    _b2, spaced_cands = sieve_fastas(str(t_fa), [str(r_fa)], out_bed=str(tmp_path / "spaced.bed"), w=1, spaced=True)
    assert len(spaced_cands) == 1
    assert spaced_cands[0]["gaussian_score"] > 0.9


def test_aperiodicity_structure_rescue_and_helix_phasing(tmp_path):
    """ACGT repeat (H=2.0) is rejected by aperiodicity; AT-rich DACH1 core (H<1.65) is rescued."""
    assert min_aperiodicity("ACGTACGTACGTACGTACGTACGT") == 0.0
    assert min_aperiodicity("CATTAGATTAATAAAATAA") >= 0.30
    assert is_helix_phased(21.0)
    assert is_helix_phased(84.0)
    assert is_helix_phased(105.5)
    assert not is_helix_phased(5.0)
    assert not is_helix_phased(15.5)

    acgt_repeat = "ACGTACGTACGTACGTACGTACGT"
    at_rich_core = "CATTAGATTAATAAAATAA"

    t_fa = tmp_path / "t.fa"
    r_fa = tmp_path / "r.fa"
    t_fa.write_text(f">chr13\nGGGGGGGGGGGG{acgt_repeat}CCCCCCCCCCCC{at_rich_core}GGGGGGGGGGGG\n", encoding="utf-8")
    r_fa.write_text(f">chr1\nTTTTTTTTTTTT{acgt_repeat}AAAAAAAAAAAA{at_rich_core}TTTTTTTTTTTT\n", encoding="utf-8")

    _b, cands = sieve_fastas(
        str(t_fa),
        [str(r_fa)],
        out_bed=str(tmp_path / "aperiod.bed"),
        k=14,
        w=1,
        min_entropy=1.65,
        min_aperiod=0.30,
    )
    assert len(cands) == 1
    assert cands[0]["filter_reason"] == "structure_rescue"
    assert cands[0]["aperiodicity"] >= 0.30
    assert cands[0]["entropy"] < 1.65
    assert cands[0]["has_atract"] is True
    assert cands[0]["at_ta_ratio"] >= 1.0
    assert cands[0]["max_30bp_at_ta"] >= 1.0
    assert "e8.5-e10.5" in cands[0]["upstream_window_hint"]
    shape = dna_shape_profile("GCGAAATTCGCG")
    assert shape["has_atract"] is True
    assert shape["edge_gc_diff"] is not None and shape["edge_gc_diff"] > 0.5
