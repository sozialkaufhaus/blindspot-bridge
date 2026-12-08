"""Blindspot-Bridge: Die fehlende Schnittstelle zwischen Evolution, Ensembl, ENCODE & Motiv-Scan.

Nimmt ein beliebiges menschliches Gen-Symbol (z. B. MEIS2, PAX6, FOXP2, DACH1) und:
1. Löst automatisch die Orthologen in Maus, Huhn & Zebrafisch über die Ensembl-Homology-API auf.
2. Findet per 2-Bit-k-mer-Scanner alle 100 % über ~450 Mio. Jahre konservierten komplexen Inseln.
3. Kreuzt jede Insel automatisch gegen:
   - Ensembl Exons & Ensembl Regulatory
   - UCSC phyloP100way & ENCODE cCREs
   - Entwicklungs-Motive (MEIS/DLX/HOX/SOX/TATA) & Palindrome
4. Gibt die priorisierten 'Blind Spots' (Exon=0, EnsemblReg=0, ENCODE=0, hohes phyloP) aus.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import sqlite3
import time
import urllib.error
import urllib.request

from .deep_600m_meis2 import find_palindromes
from .multi_gene_blindspot_scan import ucsc_check
from .pax6_discovery_scan import is_low_complexity
from .primate_mt_study import extract_2bit_kmers, merge_positions_to_islands
from .uncharted_meis2_scan import fetch_features_chunked, fetch_region_chunked

GENOME_CONFIG = {
    "hg38": {
        "ensembl_base": "https://rest.ensembl.org",
        "ensembl_species": "human",
        "phylo_track": "phyloP100way",
        "ccre_track": "encodeCcreCombined",
        "dnase_track": "wgEncodeRegDnaseClustered",
        "tf_track": "encRegTfbsClustered",
    },
    "hg19": {
        "ensembl_base": "https://grch37.rest.ensembl.org",
        "ensembl_species": "human",
        "phylo_track": "phyloP100way",
        "ccre_track": None,
        "dnase_track": "wgEncodeRegDnaseClusteredV3",
        "tf_track": "wgEncodeRegTfbsClusteredV3",
    },
    "mm39": {
        "ensembl_base": "https://rest.ensembl.org",
        "ensembl_species": "mouse",
        "phylo_track": "phyloP35way",
        "ccre_track": "encodeCcreCombined",
        "dnase_track": None,
        "tf_track": None,
    },
    "mm10": {
        "ensembl_base": "https://rest.ensembl.org",
        "ensembl_species": "mouse",
        "phylo_track": "phyloP60way",
        "ccre_track": "encodeCcreCombined",
        "dnase_track": None,
        "tf_track": None,
    },
}


def ucsc_browser_url(genome: str, chrom_ucsc: str, s: int, e: int) -> str:
    """Erzeugt einen direkten Klick-Link in den UCSC Genome Browser."""
    return f"https://genome.ucsc.edu/cgi-bin/hgTracks?db={genome}&position={chrom_ucsc}%3A{s}-{e}"


def export_blindspot_reports(results: list[dict], base_name: str, genome: str = "hg38") -> tuple[str, str, str]:
    """Speichert Ergebnisse einheitlich als JSON, TSV (Excel/R) und BED (IGV/UCSC)."""
    os.makedirs(CACHE_DIR, exist_ok=True)
    out_json = os.path.join(CACHE_DIR, f"{base_name}_blindspots.json")
    out_tsv = os.path.join(CACHE_DIR, f"{base_name}_blindspots.tsv")
    out_bed = os.path.join(CACHE_DIR, f"{base_name}_blindspots.bed")

    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)

    tsv_fields = [
        "gene", "genome", "coord", "length", "phylo_avg", "phylo_max",
        "encode_ccre", "ensembl_reg", "rmsk_count", "blindspot",
        "var_total", "clin_count", "motifs", "ucsc_url",
    ]
    with open(out_tsv, "w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=tsv_fields, delimiter="\t")
        writer.writeheader()
        for r in results:
            writer.writerow({
                "gene": r.get("gene", base_name),
                "genome": r.get("genome", genome),
                "coord": r["coord"],
                "length": r["length"],
                "phylo_avg": r["phylo_avg"],
                "phylo_max": r["phylo_max"],
                "encode_ccre": r["encode_ccre"],
                "ensembl_reg": r["ensembl_reg"],
                "rmsk_count": r.get("rmsk_count", 0),
                "blindspot": r["blindspot"],
                "var_total": r.get("var_total", 0),
                "clin_count": r.get("clin_count", 0),
                "motifs": ",".join(r.get("motifs", [])),
                "ucsc_url": r.get("ucsc_url", ""),
            })

    bed_rows = [r for r in results if r.get("blindspot")] or results
    with open(out_bed, "w", encoding="utf-8") as f:
        f.write(f"track name=\"{base_name}_blindspots\" description=\"Blindspot-Bridge ({genome})\"\n")
        for idx, r in enumerate(bed_rows, start=1):
            chrom_p, span_p = r["coord"].split(":")
            s_str, e_str = span_p.split("..")
            bed_s = max(0, int(s_str) - 1)
            bed_e = int(e_str)
            score = min(1000, max(0, int(round(float(r.get("phylo_avg", 0)) * 100))))
            tag = "BLINDSPOT" if r.get("blindspot") else "ANNOTATED"
            f.write(f"{chrom_p}\t{bed_s}\t{bed_e}\t{base_name}_{tag}_{idx}\t{score}\t.\n")

    return out_json, out_tsv, out_bed


def ucsc_check_safe(chrom: str, s: int, e: int, genome: str = "hg38") -> tuple[float, float, int]:
    """Fragt UCSC phyloP + ENCODE cCREs mit Retry-Schutz ab."""
    cfg = GENOME_CONFIG.get(genome, GENOME_CONFIG["hg38"])
    for attempt in range(3):
        try:
            if genome == "hg38":
                return ucsc_check(chrom, s, e)
            phylo_url = (
                f"https://api.genome.ucsc.edu/getData/track?"
                f"genome={genome};track={cfg['phylo_track']};chrom={chrom};start={s - 1};end={e}"
            )
            pd = get_json(phylo_url)
            vals = [float(it["value"]) for it in (pd.get(chrom, []) if isinstance(pd, dict) else []) if "value" in it]
            avg_p = (sum(vals) / len(vals)) if vals else 0.0
            max_p = max(vals) if vals else 0.0
            ccre = 0
            if cfg["ccre_track"]:
                cd = get_json(
                    f"https://api.genome.ucsc.edu/getData/track?"
                    f"genome={genome};track={cfg['ccre_track']};chrom={chrom};start={s - 1};end={e}"
                )
                ccre = len(cd.get(cfg["ccre_track"], [])) if isinstance(cd, dict) else 0
            return avg_p, max_p, ccre
        except Exception:
            if attempt < 2:
                time.sleep(1.5)
    return 0.0, 0.0, -1


def ensembl_variation_check(chrom_bare: str, s: int, e: int) -> tuple[int, int, list[str]]:
    """Prüft bekannte menschliche Varianten & ClinVar-Einstufungen über Ensembl."""
    url = (
        f"https://rest.ensembl.org/overlap/region/human/"
        f"{chrom_bare}:{s}..{e}?feature=variation;content-type=application/json"
    )
    try:
        data = get_json(url)
        if not isinstance(data, list):
            return 0, 0, []
        clin_list = []
        for v in data:
            sigs = v.get("clinical_significance") or []
            if sigs:
                vid = v.get("id", "?")
                clin_list.append(f"{vid} ({'/'.join(sigs)})")
        return len(data), len(clin_list), clin_list[:5]
    except Exception:
        return 0, 0, []

CACHE_DIR = "bridge_cache"
API_CACHE_DB = os.path.join(CACHE_DIR, "api_cache.sqlite")

MOTIFS = {
    "MEIS (TGACAG)": ("TGACAG", "CTGTCA"),
    "DLX/HOX (ATTAAT/TAATTA)": ("ATTAAT", "TAATTA"),
    "HOX-Kern (ATTA/TAAT)": ("ATTA", "TAAT"),
    "SOX/TCF (CTTTGTT)": ("CTTTGTT", "AACAAAG"),
    "TATA-Box (TATAAAA)": ("TATAAAA", "TTTTATA"),
    "CTCF-Isolator (CCACTAG)": ("CCACTAG", "CTAGTGG"),
    "CTCF-3D (CCAGCAG)": ("CCAGCAG", "CTGCTGG"),
    "RBFOX-Spleiß (TGCATG)": ("TGCATG", "CATGCA"),
}


def _cache_conn() -> sqlite3.Connection:
    os.makedirs(CACHE_DIR, exist_ok=True)
    conn = sqlite3.connect(API_CACHE_DB)
    conn.execute(
        "CREATE TABLE IF NOT EXISTS http_cache (url TEXT PRIMARY KEY, payload TEXT NOT NULL, fetched_at REAL NOT NULL)"
    )
    return conn


def get_json(url: str, max_retries: int = 5, use_cache: bool = True) -> dict | list:
    """Fragt JSON-APIs mit lokalem SQLite-Cache & Exponential-Backoff (HTTP 429/5xx) ab."""
    if use_cache:
        with _cache_conn() as conn:
            row = conn.execute("SELECT payload FROM http_cache WHERE url = ?", (url,)).fetchone()
            if row:
                return json.loads(row[0])

    for attempt in range(max_retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "blindspot-bridge/0.1"})
            with urllib.request.urlopen(req, timeout=45) as resp:
                raw = resp.read().decode("utf-8")
                data = json.loads(raw)
                if use_cache:
                    with _cache_conn() as conn:
                        conn.execute(
                            "INSERT OR REPLACE INTO http_cache (url, payload, fetched_at) VALUES (?, ?, ?)",
                            (url, raw, time.time()),
                        )
                return data
        except urllib.error.HTTPError as err:
            if attempt == max_retries - 1 or err.code not in (429, 500, 502, 503, 504):
                raise
            retry_after = err.headers.get("Retry-After") if err.headers else None
            wait = float(retry_after) if retry_after and retry_after.isdigit() else (2.0 ** attempt)
            time.sleep(min(wait, 30.0))
        except Exception:
            if attempt == max_retries - 1:
                raise
            time.sleep(min(2.0 ** attempt, 16.0))
    return {}


def ucsc_rmsk_check(chrom: str, s: int, e: int, genome: str = "hg38") -> list[str]:
    """Prüft per UCSC RepeatMasker (rmsk), ob eine Region bekannte Repeats enthält."""
    try:
        data = get_json(
            f"https://api.genome.ucsc.edu/getData/track?genome={genome};track=rmsk;chrom={chrom};start={s - 1};end={e}"
        )
        items = data.get("rmsk", []) if isinstance(data, dict) else []
        return sorted({f"{it.get('repName', '?')}({it.get('repClass', '?')})" for it in items})
    except Exception:
        return []


def lookup_gene(species: str, symbol: str) -> dict:
    """Resolve an Ensembl gene record by symbol, falling back to /xrefs/symbol for legacy synonyms."""
    try:
        return get_json(
            f"https://rest.ensembl.org/lookup/symbol/{species}/{symbol}?content-type=application/json"
        )
    except urllib.error.HTTPError as exc:
        if exc.code not in (400, 404):
            raise
    except ValueError:
        pass

    xrefs = get_json(
        f"https://rest.ensembl.org/xrefs/symbol/{species}/{symbol}?content-type=application/json"
    )
    gene_hits = [
        item for item in (xrefs if isinstance(xrefs, list) else [])
        if item.get("type") == "gene" or str(item.get("id", "")).startswith("ENSG")
    ]
    if not gene_hits:
        raise ValueError(
            f"Gen-Symbol '{symbol}' konnte in Ensembl ({species}) weder direkt noch über Synonyme aufgelöst werden."
        )

    ens_id = str(gene_hits[0]["id"])
    resolved = get_json(
        f"https://rest.ensembl.org/lookup/id/{ens_id}?expand=1;content-type=application/json"
    )
    if not isinstance(resolved, dict) or "id" not in resolved:
        raise ValueError(
            f"Ensembl-ID '{ens_id}' (Synonym '{symbol}') konnte über /lookup/id nicht aufgelöst werden."
        )
    resolved = dict(resolved)
    resolved["resolved_from_synonym"] = symbol
    return resolved


def lookup_id(ensembl_id: str) -> dict:
    return get_json(f"https://rest.ensembl.org/lookup/id/{ensembl_id}?content-type=application/json")


def resolve_orthologs(human_symbol: str) -> dict[str, dict]:
    """Findet automatisch die Koordinaten in Mensch, Maus, Huhn und Zebrafisch."""
    os.makedirs(CACHE_DIR, exist_ok=True)
    cache_path = os.path.join(CACHE_DIR, f"{human_symbol}_orthologs.json")
    if os.path.exists(cache_path):
        with open(cache_path, "r", encoding="utf-8") as f:
            return json.load(f)

    human_info = lookup_gene("homo_sapiens", human_symbol)
    resolved_symbol = str(human_info.get("display_name") or human_symbol)
    if "resolved_from_synonym" in human_info:
        print(
            f"Hinweis: Synonym '{human_info['resolved_from_synonym']}' -> "
            f"offizielles Symbol '{resolved_symbol}' ({human_info['id']})"
        )
    hom_url = (
        f"https://rest.ensembl.org/homology/symbol/human/{resolved_symbol}"
        "?target_species=mus_musculus;target_species=gallus_gallus;target_species=danio_rerio"
        ";type=orthologues;content-type=application/json"
    )
    hom_data = get_json(hom_url)

    targets: dict[str, dict] = {
        "homo_sapiens": {
            "id": human_info["id"],
            "display_name": resolved_symbol,
            "chrom": str(human_info["seq_region_name"]),
            "start": int(human_info["start"]),
            "end": int(human_info["end"]),
            "strand": int(human_info["strand"]),
        }
    }
    if "resolved_from_synonym" in human_info:
        targets["homo_sapiens"]["resolved_from_synonym"] = human_info["resolved_from_synonym"]

    homologies = hom_data.get("data", [{}])[0].get("homologies", [])
    for h in homologies:
        t = h.get("target", {})
        sp = t.get("species")
        if sp in ("mus_musculus", "gallus_gallus", "danio_rerio") and sp not in targets:
            info = lookup_id(t["id"])
            targets[sp] = {
                "id": t["id"],
                "chrom": str(info["seq_region_name"]),
                "start": int(info["start"]),
                "end": int(info["end"]),
                "strand": int(info["strand"]),
            }

    with open(cache_path, "w", encoding="utf-8") as f:
        json.dump(targets, f, indent=2)
    return targets


def is_complex_island(seq: str) -> bool:
    """Filtert einfache Wiederholungen sowie Poly-A/T/G/C-Ausläufer heraus."""
    if is_low_complexity(seq):
        return False
    n = len(seq)
    if max(seq.count(b) for b in "ACGT") / n > 0.68:
        return False
    dinucs = {seq[i : i + 2] for i in range(n - 1)}
    return len(dinucs) > 4


def detect_motifs(seq: str) -> list[str]:
    found = []
    for label, (fwd, rev) in MOTIFS.items():
        if fwd in seq or rev in seq:
            found.append(label)
    pals = find_palindromes(seq, min_len=6)
    if pals:
        found.append(f"Palindrom({','.join(pals)})")
        if any(len(p) >= 8 for p in pals):
            found.append("Hairpin-RNA-Kandidat")
    return found


def run_bridge(
    gene: str,
    k: int = 18,
    flank: int = 10000,
    max_span: int = 350000,
    min_species: int = 3,
) -> list[dict]:
    print(f"=== Blindspot-Bridge für Gen: {gene} (k={k}, Flanke=±{flank} bp, min_species={min_species}) ===")
    ortho = resolve_orthologs(gene)
    for sp, info in ortho.items():
        span = info["end"] - info["start"]
        print(f"  {sp:16s}: Chr {info['chrom']}:{info['start']}..{info['end']} (Strang {info['strand']}, {span:,} bp)")

    if "homo_sapiens" not in ortho or len(ortho) < min_species:
        print(f"Warnung: Nur {len(ortho)} Wirbeltier-Orthologen gefunden (benötigt >= {min_species}) – breche ab.")
        return []
    if len(ortho) < 4:
        print(f"Hinweis: {len(ortho)}/4 Wirbeltier-Orthologen gefunden – Fallback aktiv ({', '.join(ortho.keys())}).")

    h_info = ortho["homo_sapiens"]
    h_start = max(1, h_info["start"] - flank)
    h_end = min(h_info["end"] + flank, h_start + max_span)
    h_strand = h_info["strand"]

    human_seq = fetch_region_chunked("homo_sapiens", h_info["chrom"], h_start, h_end, h_strand, f"bridge_{gene}_human")
    exons = fetch_features_chunked(h_info["chrom"], h_start, h_end, "exon", f"bridge_{gene}_exons")
    regs = fetch_features_chunked(h_info["chrom"], h_start, h_end, "regulatory", f"bridge_{gene}_reg")

    h_kmers = extract_2bit_kmers(human_seq, k=k)
    common = set(h_kmers.keys())
    for sp in ("mus_musculus", "gallus_gallus", "danio_rerio"):
        if sp not in ortho:
            continue
        info = ortho[sp]
        st = max(1, info["start"] - flank)
        en = min(info["end"] + flank, st + max_span)
        seq = fetch_region_chunked(sp, info["chrom"], st, en, info["strand"], f"bridge_{gene}_{sp}")
        common &= set(extract_2bit_kmers(seq, k=k).keys())

    starts = [pos for key in common for pos in h_kmers[key]]
    islands = merge_positions_to_islands(human_seq, starts, k=k)

    results: list[dict] = []
    for s, e, seq in islands:
        if not is_complex_island(seq):
            continue
        if h_strand == 1:
            abs_s, abs_e = h_start + s, h_start + e - 1
        else:
            abs_e, abs_s = h_end - s, h_end - e + 1

        in_exon = any(not (abs_e < int(ex["start"]) or abs_s > int(ex["end"])) for ex in exons)
        in_reg = any(not (abs_e < int(r["start"]) or abs_s > int(r["end"])) for r in regs)
        if in_exon:
            continue

        avg_p, max_p, ccre = ucsc_check_safe(f"chr{h_info['chrom']}", abs_s, abs_e)
        rmsk = ucsc_rmsk_check(f"chr{h_info['chrom']}", abs_s, abs_e, genome="hg38")
        is_blind = (not in_reg and ccre == 0 and len(rmsk) == 0)
        var_total, clin_count, clin_details = (
            ensembl_variation_check(h_info["chrom"], abs_s, abs_e) if is_blind else (0, 0, [])
        )
        motifs = detect_motifs(seq)
        results.append(
            {
                "gene": gene,
                "genome": "hg38",
                "coord": f"chr{h_info['chrom']}:{abs_s}..{abs_e}",
                "length": e - s,
                "ensembl_reg": in_reg,
                "encode_ccre": ccre,
                "rmsk_count": len(rmsk),
                "rmsk_repeats": rmsk,
                "phylo_avg": round(avg_p, 2),
                "phylo_max": round(max_p, 2),
                "var_total": var_total,
                "clin_count": clin_count,
                "clin_details": clin_details,
                "motifs": motifs,
                "seq": seq,
                "blindspot": is_blind,
                "ucsc_url": ucsc_browser_url("hg38", f"chr{h_info['chrom']}", abs_s, abs_e),
                **(
                    {
                        "resolved_from_synonym": h_info["resolved_from_synonym"],
                        "display_name": h_info.get("display_name", gene),
                    }
                    if "resolved_from_synonym" in h_info
                    else {}
                ),
            }
        )

    blindspots = [r for r in results if r["blindspot"]]
    print(f"\nErgebnis: {len(results)} nicht-kodierende 450M-Inseln | Davon echte BLIND SPOTS (Ensembl=0 & ENCODE=0): {len(blindspots)}\n")
    for idx, r in enumerate(sorted(blindspots, key=lambda x: (-x["phylo_avg"], -x["length"])), start=1):
        m_str = ", ".join(r["motifs"]) if r["motifs"] else "keine Standard-Motive"
        clin_str = f" | ClinVar: {r['clin_count']} ({', '.join(r['clin_details'])})" if r["clin_count"] else f" | Varianten: {r['var_total']} (ClinVar: 0)"
        print(f"  BLIND SPOT #{idx:2d}: {r['coord']} ({r['length']} bp) | phyloP Ø={r['phylo_avg']} (Max {r['phylo_max']}){clin_str} | {m_str}")
        print(f"                  UCSC: {r['ucsc_url']}")
        print(f"                  {r['seq']}")

    out_json, out_tsv, out_bed = export_blindspot_reports(results, gene, genome="hg38")
    print(f"\nReports gespeichert:\n  JSON: {out_json}\n  TSV:  {out_tsv}\n  BED:  {out_bed}")
    return results


def score_bed_file(bed_path: str, label: str | None = None, genome: str = "hg38") -> list[dict]:
    """Liest eine BED-Datei (z.B. aus CNEFinder oder bedtools) ein und prüft jede Region
    gegen Ensembl Exons/Regulatory, UCSC phyloP, ENCODE cCREs, ClinVar & Motive.
    """
    cfg = GENOME_CONFIG.get(genome, GENOME_CONFIG["hg38"])
    ens_base = cfg["ensembl_base"]
    ens_species = cfg["ensembl_species"]
    os.makedirs(CACHE_DIR, exist_ok=True)
    base_label = (label or os.path.splitext(os.path.basename(bed_path))[0]).upper()
    results: list[dict] = []

    print(f"=== BED-Import ({genome} | CNEFinder / bedtools Bridge): {bed_path} -> Label {base_label} ===")
    with open(bed_path, "r", encoding="utf-8") as f:
        lines = [ln.strip() for ln in f if ln.strip() and not ln.startswith(("#", "track", "browser"))]

    for ln in lines:
        parts = ln.split()
        if len(parts) < 3:
            continue
        chrom_raw = parts[0]
        chrom_bare = chrom_raw.replace("chr", "")
        chrom_ucsc = f"chr{chrom_bare}"
        bed_start = int(parts[1])
        bed_end = int(parts[2])
        abs_s = bed_start + 1  # BED ist 0-basiert halboffen [start, end)
        abs_e = bed_end
        if abs_e < abs_s:
            continue

        seq_url = f"{ens_base}/sequence/region/{ens_species}/{chrom_bare}:{abs_s}..{abs_e}:1?content-type=text/plain"
        try:
            req = urllib.request.Request(seq_url, headers={"User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(req, timeout=25) as r:
                seq = r.read().decode("utf-8").strip().upper()
        except Exception:
            seq = ""

        exons = get_json(
            f"{ens_base}/overlap/region/{ens_species}/{chrom_bare}:{abs_s}..{abs_e}?feature=exon;content-type=application/json"
        )
        regs = get_json(
            f"{ens_base}/overlap/region/{ens_species}/{chrom_bare}:{abs_s}..{abs_e}?feature=regulatory;content-type=application/json"
        )
        if isinstance(exons, list) and len(exons) > 0:
            continue

        in_reg = isinstance(regs, list) and len(regs) > 0
        avg_p, max_p, ccre = ucsc_check_safe(chrom_ucsc, abs_s, abs_e, genome=genome)
        rmsk = ucsc_rmsk_check(chrom_ucsc, abs_s, abs_e, genome=genome)
        is_blind = (not in_reg and ccre == 0 and len(rmsk) == 0)
        var_total, clin_count, clin_details = (
            ensembl_variation_check(chrom_bare, abs_s, abs_e) if (is_blind and genome == "hg38") else (0, 0, [])
        )
        motifs = detect_motifs(seq) if seq else []
        results.append(
            {
                "gene": base_label,
                "genome": genome,
                "coord": f"{chrom_ucsc}:{abs_s}..{abs_e}",
                "length": abs_e - abs_s + 1,
                "ensembl_reg": in_reg,
                "encode_ccre": ccre,
                "rmsk_count": len(rmsk),
                "rmsk_repeats": rmsk,
                "phylo_avg": round(avg_p, 2),
                "phylo_max": round(max_p, 2),
                "var_total": var_total,
                "clin_count": clin_count,
                "clin_details": clin_details,
                "motifs": motifs,
                "seq": seq,
                "blindspot": is_blind,
                "ucsc_url": ucsc_browser_url(genome, chrom_ucsc, abs_s, abs_e),
            }
        )

    blindspots = [r for r in results if r["blindspot"]]
    print(f"Geprüfte nicht-kodierende BED-Regionen: {len(results)} | Echte Blind Spots: {len(blindspots)}")
    for idx, r in enumerate(sorted(blindspots, key=lambda x: (-x["phylo_avg"], -x["length"])), start=1):
        m_str = ", ".join(r["motifs"]) if r["motifs"] else "keine Standard-Motive"
        print(f"  BED BLIND SPOT #{idx:2d}: {r['coord']} ({r['length']} bp) | phyloP Ø={r['phylo_avg']} (Max {r['phylo_max']}) | {m_str}")
        print(f"                      UCSC: {r['ucsc_url']}")

    out_json, out_tsv, out_bed = export_blindspot_reports(results, base_label, genome=genome)
    print(f"Reports gespeichert:\n  JSON: {out_json}\n  TSV:  {out_tsv}\n  BED:  {out_bed}")
    return results


def extract_encode_region(region_str: str, genome: str = "hg38") -> dict:
    """Lädt für eine beliebige Region (z. B. chr8:79254007-79386806) alle
    ENCODE-cCRE-, DNase-, ChIP-seq-TF-Spuren sowie Ensembl-Regulatory-Einträge per REST-API.
    """
    cfg = GENOME_CONFIG.get(genome, GENOME_CONFIG["hg38"])
    os.makedirs(CACHE_DIR, exist_ok=True)
    clean = region_str.replace("..", "-").replace(",", "").strip()
    chrom_part, coords = clean.split(":")
    chrom_bare = chrom_part.replace("chr", "")
    chrom_ucsc = f"chr{chrom_bare}"
    s_str, e_str = coords.split("-")
    s, e = int(s_str), int(e_str)

    tracks: dict[str, list] = {
        "encodeCcreCombined": [],
        "wgEncodeRegDnaseClustered": [],
        "encRegTfbsClustered": [],
        "geneHancerRegElementsDoubleElite": [],
    }
    track_pairs = [
        ("encodeCcreCombined", cfg["ccre_track"]),
        ("wgEncodeRegDnaseClustered", cfg["dnase_track"]),
        ("encRegTfbsClustered", cfg["tf_track"]),
    ]
    if genome == "hg38":
        track_pairs.append(("geneHancerRegElementsDoubleElite", "geneHancerRegElementsDoubleElite"))
    for key_out, track_name in track_pairs:
        if not track_name:
            continue
        url = f"https://api.genome.ucsc.edu/getData/track?genome={genome};track={track_name};chrom={chrom_ucsc};start={s};end={e}"
        d = get_json(url)
        tracks[key_out] = d.get(track_name, []) if isinstance(d, dict) else []

    ens_reg = get_json(
        f"{cfg['ensembl_base']}/overlap/region/{cfg['ensembl_species']}/{chrom_bare}:{s}..{e}?feature=regulatory;content-type=application/json"
    )
    if not isinstance(ens_reg, list):
        ens_reg = []

    tfs = sorted({str(it.get("name", "")) for it in tracks["encRegTfbsClustered"] if it.get("name")})
    ucsc_link = ucsc_browser_url(genome, chrom_ucsc, s, e)
    print(f"=== ENCODE & Regulator Region-Extract ({genome}): {chrom_ucsc}:{s}-{e} ===")
    print(f"  UCSC Browser:                             {ucsc_link}")
    print(f"  ENCODE cCREs (encodeCcreCombined):        {len(tracks['encodeCcreCombined'])} Treffer")
    print(f"  ENCODE DNase (DNaseClustered):            {len(tracks['wgEncodeRegDnaseClustered'])} Treffer")
    print(f"  ENCODE ChIP-seq TFs (TfbsClustered):      {len(tracks['encRegTfbsClustered'])} Treffer ({len(tfs)} Faktoren)")
    if tfs:
        print(f"    Faktoren (Auswahl): {', '.join(tfs[:18])}{'…' if len(tfs) > 18 else ''}")
    if genome == "hg38":
        print(f"  GeneHancer Double Elite:                  {len(tracks['geneHancerRegElementsDoubleElite'])} Treffer")
    print(f"  Ensembl Regulatory:                       {len(ens_reg)} Treffer")

    safe_name = f"{genome}_{chrom_ucsc}_{s}_{e}_encode_region.json"
    out_path = os.path.join(CACHE_DIR, safe_name)
    payload = {
        "genome": genome,
        "region": f"{chrom_ucsc}:{s}-{e}",
        "ucsc_url": ucsc_link,
        "encodeCcreCombined": tracks["encodeCcreCombined"],
        "wgEncodeRegDnaseClustered": tracks["wgEncodeRegDnaseClustered"],
        "encRegTfbsClustered": tracks["encRegTfbsClustered"],
        "geneHancerRegElementsDoubleElite": tracks["geneHancerRegElementsDoubleElite"],
        "ensembl_regulatory": ens_reg,
        "tf_factors": tfs,
    }
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)
    print(f"Gespeichert: {out_path}")
    return payload


def sieve_and_score(
    target_fasta: str,
    ref_fastas: list[str] | None = None,
    label: str | None = None,
    genome: str = "hg38",
    k: int = 18,
    exclude_fastas: list[str] | None = None,
    spaced: bool = False,
) -> list[dict]:
    """Startet den 3-Stufen-Trichter (sieve) und bewertet die Kandidaten direkt."""
    from .sieve import sieve_fastas

    os.makedirs(CACHE_DIR, exist_ok=True)
    bed_out = os.path.join(CACHE_DIR, f"{(label or 'SIEVE').upper()}_sieve.bed")
    out_bed, candidates = sieve_fastas(
        target_fasta, ref_fastas, out_bed=bed_out, k=k, exclude_fastas=exclude_fastas, spaced=spaced
    )
    if not candidates:
        print("Keine komplexen Multi-Spezies-Kandidaten im Trichter gefunden.")
        return []
    return score_bed_file(out_bed, label=label or "SIEVE", genome=genome)


def main() -> None:
    parser = argparse.ArgumentParser(description="Blindspot-Bridge für 450-Mio.-Jahre-DNA-Schalter & ENCODE-Region-Extract")
    parser.add_argument("gene", nargs="?", default="MEIS2", help="Menschliches Gen-Symbol (z.B. MEIS2, FOXP1, DACH1)")
    parser.add_argument("--k", type=int, default=18, help="k-mer-Länge (Standard: 18)")
    parser.add_argument("--flank", type=int, default=10000, help="Flanke in bp (Standard: 10000)")
    parser.add_argument("--bed", type=str, default=None, help="Optional: BED-Datei aus CNEFinder/bedtools importieren")
    parser.add_argument("--label", type=str, default=None, help="Optionales Label für den BED-Import im Explorer")
    parser.add_argument("--region", type=str, default=None, help="Optional: Region für ENCODE cCRE/DNase/ChIP-seq-Extract (z.B. chr8:79254007-79386806)")
    parser.add_argument("--genome", choices=list(GENOME_CONFIG.keys()), default="hg38", help="Referenzgenom für --bed/--region (Standard: hg38)")
    parser.add_argument("--sieve-fastas", type=str, default=None, help="Optional: Ziel-FASTA (.fa/.fa.gz) für den 3-Stufen-Minimizer-Trichter")
    parser.add_argument("--refs", nargs="+", default=None, help="Vergleichs-FASTAs (Schnittmenge) für --sieve-fastas")
    parser.add_argument("--exclude-refs", nargs="+", default=None, help="Ausschluss-FASTAs (Mengendifferenz / Linien-Verlust) für --sieve-fastas")
    parser.add_argument("--spaced", action="store_true", help="Unschärfe-Modus für --sieve-fastas (2-Bit-Spaced-Seeds + Gauß-Dichte)")
    parser.add_argument("--min-species", type=int, default=3, help="Minimale Wirbeltier-Artenzahl für Gen-Scan (Standard: 3, Fallback ohne Zebrafisch)")
    args = parser.parse_args()
    if args.sieve_fastas:
        if not args.refs and not args.exclude_refs:
            parser.error("--sieve-fastas benötigt --refs und/oder --exclude-refs")
        sieve_and_score(
            args.sieve_fastas,
            args.refs,
            label=args.label,
            genome=args.genome,
            k=args.k,
            exclude_fastas=args.exclude_refs,
            spaced=args.spaced,
        )
    elif args.region:
        extract_encode_region(args.region, genome=args.genome)
    elif args.bed:
        score_bed_file(args.bed, label=args.label, genome=args.genome)
    else:
        run_bridge(args.gene.upper(), k=args.k, flank=args.flank, min_species=args.min_species)


if __name__ == "__main__":
    main()
