"""Lightweight zero-dependency stdio MCP server for blindspot-bridge.

Exposes three MCP tools over JSON-RPC 2.0 (stdin/stdout):
- scan_gene_blindspots: 4-vertebrate 2-bit k-mer scan + Ensembl/UCSC/ENCODE/ClinVar annotation
- score_bed_regions: Annotate BED intervals (e.g. from CNEFinder/bedtools)
- extract_encode_region: Query ENCODE cCRE, DNase, TF ChIP-seq & Ensembl Regulatory for a region
"""

from __future__ import annotations

import contextlib
import json
import sys

from blindspot_bridge import extract_encode_region, run_bridge, score_bed_file

SERVER_INFO = {"name": "blindspot-bridge", "version": "0.1.0"}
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
]


def _call_tool(name: str, args: dict) -> dict:
    # Redirect bridge stdout logs to stderr so JSON-RPC stdout stays clean.
    with contextlib.redirect_stdout(sys.stderr):
        if name == "scan_gene_blindspots":
            res = run_bridge(
                args["gene"].upper(),
                k=int(args.get("k", 18)),
                flank=int(args.get("flank", 10000)),
            )
        elif name == "score_bed_regions":
            res = score_bed_file(args["bed_path"], label=args.get("label"))
        elif name == "extract_encode_region":
            res = extract_encode_region(args["region"])
        else:
            raise ValueError(f"Unknown tool: {name}")
    return {"content": [{"type": "text", "text": json.dumps(res, indent=2)}]}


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
