"""Lightweight zero-dependency stdio MCP server for blindspot-bridge.

Exposes three MCP tools over JSON-RPC 2.0 (stdin/stdout):
- scan_gene_blindspots: 4-vertebrate 2-bit k-mer scan + Ensembl/UCSC/ENCODE/ClinVar annotation
- score_bed_regions: Annotate BED intervals (e.g. from CNEFinder/bedtools)
- extract_encode_region: Query ENCODE cCRE, DNase, TF ChIP-seq & Ensembl Regulatory for a region
"""

from __future__ import annotations

import contextlib
import json
import os
import sys

from .bridge import CACHE_DIR, extract_encode_region, run_bridge, score_bed_file
from .sieve import sieve_fastas

SERVER_INFO = {"name": "blindspot-bridge", "version": "0.2.0"}
PROTOCOL_VERSION = "2024-11-05"

TOOLS = [
    {
        "name": "scan_gene_blindspots",
        "description": "Scan a human gene locus for 450M-year conserved non-coding blindspots across Ensembl, UCSC phyloP100way, ENCODE cCREs, and ClinVar.",
        "inputSchema": {
            "type": "object",
            "properties": {
                "gene": {"type": "string", "description": "Human gene symbol (e.g. MEIS2, FOXP2, DACH1)"},
                "k": {"type": "integer", "default": 18, "description": "k-mer length (default 18)"},
                "flank": {"type": "integer", "default": 10000, "description": "Flank size in bp (default 10000)"},
            },
            "required": ["gene"],
        },
    },
    {
        "name": "score_bed_regions",
        "description": "Annotate hg38 BED regions (e.g. from CNEFinder or bedtools) against Ensembl, UCSC phyloP100way, ENCODE cCREs, and ClinVar.",
        "inputSchema": {
            "type": "object",
            "properties": {
                "bed_path": {"type": "string", "description": "Path to hg38 BED file"},
                "label": {"type": "string", "description": "Optional label for the BED run"},
            },
            "required": ["bed_path"],
        },
    },
    {
        "name": "extract_encode_region",
        "description": "Extract ENCODE cCREs, DNase, TF ChIP-seq clusters, and Ensembl Regulatory features for an hg38 coordinate via UCSC/Ensembl REST APIs.",
        "inputSchema": {
            "type": "object",
            "properties": {
                "region": {"type": "string", "description": "hg38 region (e.g. chr8:79254007-79386806)"},
            },
            "required": ["region"],
        },
    },
    {
        "name": "list_cached_genes",
        "description": "List all genes and BED sets already cached locally in bridge_cache/ for instant zero-latency lookup.",
        "inputSchema": {
            "type": "object",
            "properties": {},
        },
    },
    {
        "name": "sieve_fastas",
        "description": "Run the 3-stage 2-bit minimizer + Shannon entropy (H >= 1.65) sieve across local FASTA/FASTA.GZ files, supporting both intersection (ref_fastas) and lineage-loss subtraction (exclude_fastas).",
        "inputSchema": {
            "type": "object",
            "properties": {
                "target_fasta": {"type": "string", "description": "Path to target .fa/.fa.gz file"},
                "ref_fastas": {"type": "array", "items": {"type": "string"}, "description": "Reference FASTAs where anchors must be present"},
                "exclude_fastas": {"type": "array", "items": {"type": "string"}, "description": "Optional FASTAs where anchors must be absent (lineage loss)"},
                "k": {"type": "integer", "default": 18, "description": "k-mer length (default 18)"},
                "min_entropy": {"type": "number", "default": 1.65, "description": "Minimum Shannon entropy (default 1.65)"},
            },
            "required": ["target_fasta"],
        },
    },
]


def _summarize_for_llm(name: str, res: object) -> object:
    """Keep MCP tool responses compact so local 9B models never overflow context."""
    if name == "extract_encode_region" and isinstance(res, dict):
        ccres = res.get("encodeCcreCombined") or []
        return {
            "genome": res.get("genome"),
            "region": res.get("region"),
            "ucsc_url": res.get("ucsc_url"),
            "counts": {
                "encodeCcreCombined": len(ccres),
                "wgEncodeRegDnaseClustered": len(res.get("wgEncodeRegDnaseClustered") or []),
                "encRegTfbsClustered": len(res.get("encRegTfbsClustered") or []),
                "ensembl_regulatory": len(res.get("ensembl_regulatory") or []),
            },
            "tf_factors": (res.get("tf_factors") or [])[:40],
            "top_ccres": [
                {
                    "name": c.get("name"),
                    "chrom": c.get("chrom"),
                    "start": c.get("chromStart"),
                    "end": c.get("chromEnd"),
                    "ccre": c.get("ccre"),
                    "zScore": c.get("zScore"),
                }
                for c in ccres[:15]
            ],
        }
    if name in ("scan_gene_blindspots", "score_bed_regions") and isinstance(res, list):
        blind = [r for r in res if r.get("blindspot")]
        annotated = [r for r in res if not r.get("blindspot")]
        top = sorted(blind, key=lambda x: (-x.get("phylo_avg", 0), -x.get("length", 0)))[:20]
        top_ann = sorted(annotated, key=lambda x: (-x.get("phylo_avg", 0), -x.get("length", 0)))[:5]

        def _fmt_island(r: dict) -> dict:
            return {
                "coord": r.get("coord"),
                "length": r.get("length"),
                "phylo_avg": r.get("phylo_avg"),
                "phylo_max": r.get("phylo_max"),
                "encode_ccre": r.get("encode_ccre"),
                "ensembl_reg": r.get("ensembl_reg"),
                "clin_count": r.get("clin_count"),
                "motifs": r.get("motifs"),
                "ucsc_url": r.get("ucsc_url"),
            }

        return {
            "total_noncoding_islands": len(res),
            "blindspot_count": len(blind),
            "top_blindspots": [_fmt_island(r) for r in top],
            "annotated_islands": [_fmt_island(r) for r in top_ann],
        }
    return res


def _call_tool(name: str, args: dict) -> dict:
    # Redirect bridge stdout logs to stderr so JSON-RPC stdout stays clean.
    with contextlib.redirect_stdout(sys.stderr):
        if name == "scan_gene_blindspots":
            gene = str(args.get("gene", "")).strip().upper()
            if not gene:
                return {"isError": True, "content": [{"type": "text", "text": "Missing required argument 'gene' (e.g. 'PBX1')."}]}
            cached_path = os.path.join(CACHE_DIR, f"{gene}_blindspots.json")
            if os.path.exists(cached_path) and int(args.get("k", 18)) == 18 and int(args.get("flank", 10000)) == 10000:
                with open(cached_path, "r", encoding="utf-8") as cf:
                    res = json.load(cf)
            else:
                res = run_bridge(
                    gene,
                    k=int(args.get("k", 18)),
                    flank=int(args.get("flank", 10000)),
                )
        elif name == "score_bed_regions":
            bed_path = str(args.get("bed_path", "")).strip()
            if not bed_path:
                return {"isError": True, "content": [{"type": "text", "text": "Missing required argument 'bed_path'."}]}
            res = score_bed_file(bed_path, label=args.get("label"))
        elif name == "extract_encode_region":
            region = str(args.get("region", "")).strip()
            if not region:
                return {"isError": True, "content": [{"type": "text", "text": "Missing required argument 'region' (e.g. 'chr8:79254007-79386806')."}]}
            res = extract_encode_region(region)
        elif name == "list_cached_genes":
            os.makedirs(CACHE_DIR, exist_ok=True)
            genes = sorted(
                f.replace("_blindspots.json", "")
                for f in os.listdir(CACHE_DIR)
                if f.endswith("_blindspots.json")
            )
            res = {"cached_count": len(genes), "genes": genes}
        elif name == "sieve_fastas":
            target = str(args.get("target_fasta", "")).strip()
            refs = args.get("ref_fastas") or []
            excludes = args.get("exclude_fastas") or []
            if not target or (not refs and not excludes):
                return {"isError": True, "content": [{"type": "text", "text": "Provide 'target_fasta' and at least one of 'ref_fastas' or 'exclude_fastas'."}]}
            out_bed = os.path.join(CACHE_DIR, "mcp_sieve_candidates.bed")
            bed_path, candidates = sieve_fastas(
                target,
                ref_fastas=refs,
                exclude_fastas=excludes,
                out_bed=out_bed,
                k=int(args.get("k", 18)),
                min_entropy=float(args.get("min_entropy", 1.65)),
            )
            res = {
                "out_bed": bed_path,
                "candidate_count": len(candidates),
                "top_candidates": candidates[:20],
            }
        else:
            raise ValueError(f"Unknown tool: {name}")
    compact = _summarize_for_llm(name, res)
    return {"content": [{"type": "text", "text": json.dumps(compact, indent=2)}]}


def handle_request(req: dict) -> dict | None:
    """Process one JSON-RPC 2.0 request and return a response dict (or None for notifications)."""
    method = req.get("method", "")
    req_id = req.get("id")
    params = req.get("params") or {}

    if method.startswith("notifications/"):
        return None

    try:
        if method == "initialize":
            result = {
                "protocolVersion": PROTOCOL_VERSION,
                "capabilities": {"tools": {}},
                "serverInfo": SERVER_INFO,
            }
        elif method == "tools/list":
            result = {"tools": TOOLS}
        elif method == "tools/call":
            result = _call_tool(params["name"], params.get("arguments") or {})
        elif method == "ping":
            result = {}
        else:
            return {"jsonrpc": "2.0", "id": req_id, "error": {"code": -32601, "message": f"Method not found: {method}"}}
        return {"jsonrpc": "2.0", "id": req_id, "result": result}
    except Exception as exc:
        return {"jsonrpc": "2.0", "id": req_id, "error": {"code": -32000, "message": str(exc)}}


def main() -> None:
    for line in sys.stdin:
        line = line.strip()
        if not line:
            continue
        req = json.loads(line)
        resp = handle_request(req)
        if resp is not None:
            sys.stdout.write(json.dumps(resp) + "\n")
            sys.stdout.flush()


if __name__ == "__main__":
    main()
