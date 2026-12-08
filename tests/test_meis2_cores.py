"""Automated unit & regression tests for blindspot-bridge (2-bit logic, cache, exports, MEIS2 cores)."""

from __future__ import annotations

import io
import json
import os
import urllib.error
from pathlib import Path
from unittest import mock

import blindspot_bridge.bridge as bb
from blindspot_bridge.deep_600m_meis2 import find_palindromes
from blindspot_bridge.pax6_discovery_scan import is_low_complexity
from blindspot_bridge.primate_mt_study import extract_2bit_kmers, merge_positions_to_islands
from blindspot_bridge.scanner_2bit import BASE_TO_2BIT, pack_dna_2bit

ROOT = Path(__file__).resolve().parent.parent


def test_2bit_bijection_and_complement_involution():
    """Verify lossless 2-bit encoding, bit-complement symmetry, and reverse-complement involution."""
    idx_to_base = {v: k for k, v in BASE_TO_2BIT.items()}
    assert len(idx_to_base) == 4
    wc = {"A": "T", "T": "A", "C": "G", "G": "C"}

    for b, code in BASE_TO_2BIT.items():
        assert idx_to_base[code] == b
        comp_code = (~code) & 0b11
        assert idx_to_base[comp_code] == wc[b]

    seq = "TGACAGATTAATGCCATTAA"
    registers, length, n_mask = pack_dna_2bit(seq)
    assert length == len(seq)
    assert len(registers) == 1
    assert n_mask == []

    def rev_comp(s: str) -> str:
        return "".join(idx_to_base[(~BASE_TO_2BIT[ch]) & 0b11] for ch in reversed(s))

    assert rev_comp(rev_comp(seq)) == seq


def test_kmer_merge_complexity_and_motifs():
    """Verify 2-bit k-mer extraction, island merging, low-complexity filter, and motif detection."""
    seq = "ATGCATGCATGCTGACAGATTAATTTTT"
    kmers = extract_2bit_kmers(seq, k=18)
    assert len(kmers) > 0

    islands = merge_positions_to_islands(seq, [0, 1, 2], k=18)
    assert len(islands) == 1
    assert islands[0][0] == 0 and islands[0][1] == 20

    assert is_low_complexity("AAAAAAAAAAAAAAAAAAAA")
    assert not is_low_complexity("TGACAGATTAATGCCATTAA")

    motifs = bb.detect_motifs("GGTGACAGCCATTAATTTTCCACTAGTGCATGTTAATTAA")
    assert "MEIS (TGACAG)" in motifs
    assert "DLX/HOX (ATTAAT/TAATTA)" in motifs
    assert "CTCF-Isolator (CCACTAG)" in motifs
    assert "RBFOX-Spleiß (TGCATG)" in motifs
    assert "Hairpin-RNA-Kandidat" in motifs
    assert len(find_palindromes("TTTAATTAAA", min_len=6)) >= 1


def test_sqlite_cache_and_429_backoff(tmp_path, monkeypatch):
    """Verify SQLite HTTP cache avoids repeat network calls and retries on HTTP 429."""
    monkeypatch.setattr(bb, "CACHE_DIR", str(tmp_path))
    monkeypatch.setattr(bb, "API_CACHE_DB", str(tmp_path / "api_cache.sqlite"))
    monkeypatch.setattr(bb.time, "sleep", lambda _s: None)

    calls = {"n": 0}

    class FakeResp:
        def __init__(self, payload: str):
            self._payload = payload.encode("utf-8")

        def read(self) -> bytes:
            return self._payload

        def __enter__(self):
            return self

        def __exit__(self, *args):
            return False

    def fake_urlopen(req, timeout=45):
        calls["n"] += 1
        if calls["n"] == 1:
            raise urllib.error.HTTPError(req.full_url, 429, "Too Many Requests", {"Retry-After": "0"}, io.BytesIO(b""))
        return FakeResp('{"ok": true}')

    with mock.patch("urllib.request.urlopen", side_effect=fake_urlopen):
        first = bb.get_json("https://example.org/test_429")
        second = bb.get_json("https://example.org/test_429")

    assert first == {"ok": True}
    assert second == {"ok": True}
    assert calls["n"] == 2  # 1 failed 429 + 1 succeeded; third call served from SQLite cache


def test_export_reports_and_ucsc_url(tmp_path, monkeypatch):
    """Verify JSON, TSV (with rmsk_count), BED, and UCSC Genome Browser URL generation."""
    monkeypatch.setattr(bb, "CACHE_DIR", str(tmp_path))
    sample = [
        {
            "gene": "MEIS2",
            "genome": "hg38",
            "coord": "chr15:37037622..37037649",
            "length": 28,
            "ensembl_reg": False,
            "encode_ccre": 0,
            "rmsk_count": 0,
            "phylo_avg": 8.92,
            "phylo_max": 9.96,
            "var_total": 3,
            "clin_count": 0,
            "motifs": ["MEIS (TGACAG)"],
            "blindspot": True,
            "ucsc_url": bb.ucsc_browser_url("hg38", "chr15", 37037622, 37037649),
        }
    ]
    out_json, out_tsv, out_bed = bb.export_blindspot_reports(sample, "MEIS2_TEST", genome="hg38")
    assert os.path.exists(out_json)
    assert "rmsk_count" in Path(out_tsv).read_text(encoding="utf-8")
    assert "chr15\t37037621\t37037649\tMEIS2_TEST_BLINDSPOT_1" in Path(out_bed).read_text(encoding="utf-8")


def test_meis2_reference_cores_documented():
    """Verify the 3 MEIS2 reference blindspot coordinates are documented in README.md & MASTER_BLINDSPOT_CATALOG.md."""
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    for coord in ("chr15:37037622..37037649", "chr15:37087450..37087467", "chr15:37037729..37037746"):
        assert coord in readme
    catalog = (ROOT / "MASTER_BLINDSPOT_CATALOG.md").read_text(encoding="utf-8")
    assert "chr15:37037622..37037746" in catalog


def test_mcp_server_tools_and_list_cached(tmp_path, monkeypatch):
    """Verify all 8 MCP tools, prompts, math explanation, family ranking, and citation footer."""
    import blindspot_bridge.mcp_server as mcp

    monkeypatch.setattr(mcp, "CACHE_DIR", str(tmp_path))
    (tmp_path / "MEIS2_blindspots.json").write_text(
        json.dumps([{"coord": "chr15:37087450..37087467", "length": 18, "phylo_avg": 8.28, "phylo_max": 9.96, "blindspot": True}]),
        encoding="utf-8",
    )

    tools_resp = mcp.handle_request({"jsonrpc": "2.0", "id": 1, "method": "tools/list", "params": {}})
    names = {t["name"] for t in tools_resp["result"]["tools"]}
    assert names == {
        "scan_gene_blindspots",
        "inspect_region_context",
        "compare_gene_family",
        "explain_blindspot_math",
        "score_bed_regions",
        "extract_encode_region",
        "list_cached_genes",
        "sieve_fastas",
    }

    call_resp = mcp.handle_request(
        {"jsonrpc": "2.0", "id": 2, "method": "tools/call", "params": {"name": "list_cached_genes", "arguments": {}}}
    )
    payload = json.loads(call_resp["result"]["content"][0]["text"])
    assert payload["cached_count"] == 1
    assert payload["genes"] == ["MEIS2"]
    assert "10.5281/zenodo.24942190" in payload["citation"]

    math_resp = mcp.handle_request(
        {"jsonrpc": "2.0", "id": 3, "method": "tools/call", "params": {"name": "explain_blindspot_math", "arguments": {"sequence": "TGACAGATTAATGCCATTAA"}}}
    )
    math_data = json.loads(math_resp["result"]["content"][0]["text"])
    assert math_data["revcomp_involution_holds"] is True
    assert math_data["registers_64bit_count"] == 1

    fam_resp = mcp.handle_request(
        {"jsonrpc": "2.0", "id": 4, "method": "tools/call", "params": {"name": "compare_gene_family", "arguments": {"genes": ["MEIS2"]}}}
    )
    fam_data = json.loads(fam_resp["result"]["content"][0]["text"])
    assert fam_data["ranked_genes"][0]["blindspot_count"] == 1
    assert "next_suggested_step" in fam_data

    prompts_resp = mcp.handle_request({"jsonrpc": "2.0", "id": 5, "method": "prompts/list", "params": {}})
    assert {p["name"] for p in prompts_resp["result"]["prompts"]} == {
        "discover_unannotated_enhancers",
        "triage_clinical_bed_variants",
    }
    p_get = mcp.handle_request(
        {"jsonrpc": "2.0", "id": 6, "method": "prompts/get", "params": {"name": "discover_unannotated_enhancers", "arguments": {"gene": "MEIS2"}}}
    )
    assert "MEIS2" in p_get["result"]["messages"][0]["content"]["text"]


def test_ensembl_synonym_fallback_mtss1l_to_mtss2(monkeypatch):
    """Verify MTSS1L -> MTSS2 fallback via /xrefs/symbol + /lookup/id and clean error on unknown symbols."""
    import urllib.error
    from email.message import Message
    import pytest

    calls = []

    def fake_get_json(url: str):
        calls.append(url)
        if "/lookup/symbol/homo_sapiens/MTSS1L" in url:
            raise urllib.error.HTTPError(url, 400, "Bad Request", Message(), None)
        if "/xrefs/symbol/homo_sapiens/MTSS1L" in url:
            return [{"type": "gene", "id": "ENSG00000132613"}]
        if "/lookup/id/ENSG00000132613" in url:
            return {
                "id": "ENSG00000132613",
                "display_name": "MTSS2",
                "seq_region_name": "16",
                "start": 70658483,
                "end": 70775592,
                "strand": -1,
            }
        if "/lookup/symbol/homo_sapiens/NO_SUCH_GENE" in url:
            raise urllib.error.HTTPError(url, 404, "Not Found", Message(), None)
        if "/xrefs/symbol/homo_sapiens/NO_SUCH_GENE" in url:
            return []
        raise AssertionError(f"Unexpected URL: {url}")

    monkeypatch.setattr(bb, "get_json", fake_get_json)

    resolved = bb.lookup_gene("homo_sapiens", "MTSS1L")
    assert resolved["id"] == "ENSG00000132613"
    assert resolved["display_name"] == "MTSS2"
    assert resolved["resolved_from_synonym"] == "MTSS1L"
    assert any("/xrefs/symbol/homo_sapiens/MTSS1L" in u for u in calls)
    assert any("/lookup/id/ENSG00000132613?expand=1" in u for u in calls)

    with pytest.raises(ValueError, match="NO_SUCH_GENE"):
        bb.lookup_gene("homo_sapiens", "NO_SUCH_GENE")
