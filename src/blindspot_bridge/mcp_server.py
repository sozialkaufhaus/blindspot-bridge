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
import urllib.request

from .bridge import (
    CACHE_DIR,
    GENOME_CONFIG,
    detect_motifs,
    ensembl_variation_check,
    extract_encode_region,
    get_json,
    run_bridge,
    score_bed_file,
    ucsc_browser_url,
    ucsc_check_safe,
)
from .scanner_2bit import BASE_TO_2BIT, pack_dna_2bit
from .sieve import extract_canonical_minimizers, has_2bit_palindrome, shannon_entropy, sieve_fastas

SERVER_INFO = {"name": "blindspot-bridge", "version": "0.2.0"}
PROTOCOL_VERSION = "2024-11-05"
CITATION_FOOTER = "blindspot-bridge v0.2.0 | DOI: 10.5281/zenodo.24942190 | Lean-4 verified 2-bit core (proofs/BlindspotCore.lean)"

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
                "min_phylop": {"type": "number", "default": 0.0, "description": "Optional minimum phyloP average filter (e.g. 7.0)"},
            },
            "required": ["gene"],
        },
    },
    {
        "name": "inspect_region_context",
        "description": "Zoom into a genomic coordinate: checks nearby genes, ClinVar variants, phyloP, ENCODE cCREs, 2-bit Shannon entropy, and palindromes.",
        "inputSchema": {
            "type": "object",
            "properties": {
                "chrom": {"type": "string", "description": "Chromosome (e.g. chr15 or 15)"},
                "start": {"type": "integer", "description": "1-based start coordinate"},
                "end": {"type": "integer", "description": "1-based end coordinate"},
                "genome": {"type": "string", "default": "hg38", "description": "Reference genome (hg38, hg19, mm39, mm10)"},
            },
            "required": ["chrom", "start", "end"],
        },
    },
    {
        "name": "compare_gene_family",
        "description": "Compare multiple genes (e.g. ['MEIS2', 'DACH1', 'PAX6']) and rank them by unmarked regulatory blindspot count and phyloP conservation.",
        "inputSchema": {
            "type": "object",
            "properties": {
                "genes": {"type": "array", "items": {"type": "string"}, "description": "List of human gene symbols"},
                "min_phylop": {"type": "number", "default": 0.0, "description": "Minimum phyloP average threshold"},
            },
            "required": ["genes"],
        },
    },
    {
        "name": "explain_blindspot_math",
        "description": "Return exact 2-bit encoding (00,01,10,11), 64-bit register packing, canonical minimizer hashes, Shannon entropy, and reverse-complement involution check.",
        "inputSchema": {
            "type": "object",
            "properties": {
                "sequence": {"type": "string", "description": "DNA sequence (A/C/G/T)"},
            },
            "required": ["sequence"],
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
                "spaced": {"type": "boolean", "default": False, "description": "Enable 2-bit spaced seeds (75% tolerance) + Gaussian cluster density"},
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
            "next_suggested_step": (
                f"Call inspect_region_context for {top[0]['coord']} to check nearby genes, ClinVar variants, and 2-bit entropy."
                if top
                else "No unmarked blindspots found; inspect annotated_islands if you need known ENCODE/Ensembl elements."
            ),
            "citation": CITATION_FOOTER,
        }
    if isinstance(res, dict) and "citation" not in res:
        res = {**res, "citation": CITATION_FOOTER}
    return res


PROMPTS = [
    {
        "name": "discover_unannotated_enhancers",
        "description": "Scan a gene for 450M-year conserved non-coding blindspots (phyloP >= 7.5, ENCODE=0), zoom into the top candidate, and summarize embryonic motifs.",
        "arguments": [{"name": "gene", "description": "Human gene symbol (default: MEIS2)", "required": False}],
    },
    {
        "name": "triage_clinical_bed_variants",
        "description": "Annotate a BED file of candidate/clinical regions against 450M-year conservation, ENCODE cCREs, RepeatMasker, and ClinVar.",
        "arguments": [{"name": "bed_path", "description": "Path to hg38 BED file", "required": True}],
    },
]


def _get_prompt(name: str, args: dict) -> dict:
    if name == "discover_unannotated_enhancers":
        gene = str(args.get("gene") or "MEIS2").strip().upper()
        text = (
            f"1. Call scan_gene_blindspots(gene='{gene}', min_phylop=7.5).\n"
            f"2. If blindspots exist, call inspect_region_context on the top candidate.\n"
            f"3. Summarize coordinates, phyloP scores, embryonic motifs (MEIS/DLX/HOX), ClinVar hits, and include the Zenodo DOI citation."
        )
        return {"description": f"Discover unannotated enhancers for {gene}", "messages": [{"role": "user", "content": {"type": "text", "text": text}}]}
    if name == "triage_clinical_bed_variants":
        bed_path = str(args.get("bed_path") or "sample_cnefinder.bed").strip()
        text = (
            f"1. Call score_bed_regions(bed_path='{bed_path}').\n"
            f"2. Highlight any blindspot regions with high phyloP or ClinVar hits.\n"
            f"3. Include UCSC links and the Zenodo DOI citation."
        )
        return {"description": f"Triage clinical BED variants in {bed_path}", "messages": [{"role": "user", "content": {"type": "text", "text": text}}]}
    raise ValueError(f"Unknown prompt: {name}")


def _inspect_region_context(chrom: str, start: int, end: int, genome: str = "hg38") -> dict:
    cfg = GENOME_CONFIG.get(genome, GENOME_CONFIG["hg38"])
    chrom_bare = str(chrom).replace("chr", "")
    chrom_ucsc = f"chr{chrom_bare}"
    s, e = int(start), int(end)

    seq = ""
    try:
        req = urllib.request.Request(
            f"{cfg['ensembl_base']}/sequence/region/{cfg['ensembl_species']}/{chrom_bare}:{s}..{e}:1?content-type=text/plain",
            headers={"User-Agent": "blindspot-bridge/0.2"},
        )
        with urllib.request.urlopen(req, timeout=25) as resp:
            seq = resp.read().decode("utf-8").strip().upper()
    except Exception:
        pass

    genes_raw = get_json(
        f"{cfg['ensembl_base']}/overlap/region/{cfg['ensembl_species']}/{chrom_bare}:{s}..{e}?feature=gene;content-type=application/json"
    )
    nearby_genes = sorted({g.get("external_name") or g.get("id", "?") for g in (genes_raw if isinstance(genes_raw, list) else [])})
    avg_p, max_p, ccre = ucsc_check_safe(chrom_ucsc, s, e, genome=genome)
    var_total, clin_count, clin_details = ensembl_variation_check(chrom_bare, s, e) if genome == "hg38" else (0, 0, [])

    return {
        "coord": f"{chrom_ucsc}:{s}..{e}",
        "genome": genome,
        "length": max(0, e - s + 1),
        "nearby_genes": nearby_genes[:10],
        "phylo_avg": round(avg_p, 2),
        "phylo_max": round(max_p, 2),
        "encode_ccre": ccre,
        "var_total": var_total,
        "clin_count": clin_count,
        "clin_details": clin_details,
        "shannon_entropy": round(shannon_entropy(seq), 3) if seq else None,
        "has_palindrome": has_2bit_palindrome(seq, min_len=6) if seq else None,
        "motifs": detect_motifs(seq) if seq else [],
        "ucsc_url": ucsc_browser_url(genome, chrom_ucsc, s, e),
        "next_suggested_step": f"Call extract_encode_region('{chrom_ucsc}:{s}-{e}') for detailed DNase/TF ChIP-seq clusters.",
    }


def _explain_blindspot_math(sequence: str) -> dict:
    seq = "".join(ch for ch in sequence.upper() if ch in BASE_TO_2BIT)
    if not seq:
        return {"error": "No valid A/C/G/T bases provided."}
    idx_to_base = {v: k for k, v in BASE_TO_2BIT.items()}
    codes = [f"{ch}={BASE_TO_2BIT[ch]:02b}" for ch in seq[:16]]
    registers, length, _n_mask = pack_dna_2bit(seq)
    rc = "".join(idx_to_base[(~BASE_TO_2BIT[ch]) & 0b11] for ch in reversed(seq))
    rc_rc = "".join(idx_to_base[(~BASE_TO_2BIT[ch]) & 0b11] for ch in reversed(rc))
    mins = extract_canonical_minimizers(seq, k=min(18, len(seq)), w=min(4, max(1, len(seq))))
    return {
        "length": length,
        "registers_64bit_count": len(registers),
        "first_16_bases_2bit": codes,
        "shannon_entropy": round(shannon_entropy(seq), 3),
        "has_palindrome_ge6": has_2bit_palindrome(seq, min_len=6),
        "canonical_minimizer_count": len(mins),
        "revcomp_involution_holds": (rc_rc == seq),
        "lean4_proof": "proofs/BlindspotCore.lean (decode_encode, bit_complement_symmetry, revComp_involutive)",
    }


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
            min_p = float(args.get("min_phylop", 0.0))
            if min_p > 0 and isinstance(res, list):
                res = [r for r in res if float(r.get("phylo_avg", 0)) >= min_p]
        elif name == "inspect_region_context":
            chrom = str(args.get("chrom", "")).strip()
            if not chrom or "start" not in args or "end" not in args:
                return {"isError": True, "content": [{"type": "text", "text": "Provide chrom, start, and end."}]}
            res = _inspect_region_context(chrom, int(args["start"]), int(args["end"]), genome=str(args.get("genome", "hg38")))
        elif name == "compare_gene_family":
            genes = [str(g).strip().upper() for g in (args.get("genes") or []) if str(g).strip()]
            if not genes:
                return {"isError": True, "content": [{"type": "text", "text": "Provide a non-empty 'genes' list."}]}
            min_p = float(args.get("min_phylop", 0.0))
            ranking = []
            for g in genes:
                cp = os.path.join(CACHE_DIR, f"{g}_blindspots.json")
                if os.path.exists(cp):
                    with open(cp, "r", encoding="utf-8") as cf:
                        rows = json.load(cf)
                else:
                    rows = run_bridge(g)
                blind = [r for r in rows if r.get("blindspot") and float(r.get("phylo_avg", 0)) >= min_p]
                max_p = max((float(r.get("phylo_avg", 0)) for r in blind), default=0.0)
                ranking.append({"gene": g, "total_islands": len(rows), "blindspot_count": len(blind), "max_phylo_avg": max_p})
            ranking.sort(key=lambda x: (-x["blindspot_count"], -x["max_phylo_avg"]))
            res = {
                "ranked_genes": ranking,
                "next_suggested_step": f"Call scan_gene_blindspots('{ranking[0]['gene']}') for detailed coordinates." if ranking else "",
            }
        elif name == "explain_blindspot_math":
            seq = str(args.get("sequence", "")).strip()
            if not seq:
                return {"isError": True, "content": [{"type": "text", "text": "Provide a DNA 'sequence' string."}]}
            res = _explain_blindspot_math(seq)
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
                spaced=bool(args.get("spaced", False)),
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
                "capabilities": {"tools": {}, "prompts": {}},
                "serverInfo": SERVER_INFO,
            }
        elif method == "tools/list":
            result = {"tools": TOOLS}
        elif method == "tools/call":
            result = _call_tool(params["name"], params.get("arguments") or {})
        elif method == "prompts/list":
            result = {"prompts": PROMPTS}
        elif method == "prompts/get":
            result = _get_prompt(params["name"], params.get("arguments") or {})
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
