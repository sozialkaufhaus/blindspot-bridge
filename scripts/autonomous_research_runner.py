"""Non-interactive autonomous benchmark & validation runner for local LLM workflows."""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

from blindspot_bridge.rna import (
    LAYER_DNA,
    LAYER_RNA,
    RNA_BASE_TO_2BIT,
    analyze_conserved_ncrna,
    pack_layer_state,
    xor_toggle_layer,
)
from blindspot_bridge.sieve import dna_shape_profile, min_aperiodicity

DEFAULT_GENES = ["MEIS2", "FOXP2", "DACH1", "PAX6", "SOX9", "TBX5"]
CACHE_DIR = Path("bridge_cache")
REPORT_PATH = Path("reports/autonomous_scan_summary.md")


def gc_content_pct(seq: str) -> float:
    """Compute GC percentage (0..100) for a DNA/RNA sequence."""
    s = seq.upper()
    valid = [ch for ch in s if ch in {"A", "C", "G", "T", "U"}]
    if not valid:
        return 0.0
    gc = sum(1 for ch in valid if ch in {"G", "C"})
    return round(100.0 * gc / len(valid), 1)


def gc_regime_label(gc_pct: float) -> str:
    """Flag extreme GC OOD regimes where deep-learning models often suffer distribution shift."""
    if gc_pct < 35.0:
        return "Low-GC (<35% OOD)"
    if gc_pct > 65.0:
        return "High-GC (>65% OOD)"
    return "Normal-GC (35-65%)"


def load_or_scan_gene(gene: str, refresh: bool = False) -> list[dict]:
    """Load cached blindspot JSON or invoke blindspot-bridge non-interactively."""
    cache_file = CACHE_DIR / f"{gene}_blindspots.json"
    if refresh or not cache_file.exists():
        try:
            subprocess.run(
                [sys.executable, "-m", "blindspot_bridge.bridge", gene],
                check=True,
            )
        except subprocess.CalledProcessError as exc:
            print(f"[WARN] Live scan for {gene} failed (exit {exc.returncode}); continuing.")
    if not cache_file.exists():
        return []
    data = json.loads(cache_file.read_text(encoding="utf-8"))
    return data if isinstance(data, list) else []


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Autonomous GC-OOD & RNA-layer-parity blindspot benchmark runner"
    )
    parser.add_argument(
        "--genes",
        nargs="+",
        default=DEFAULT_GENES,
        help="Genes to scan (default: MEIS2 FOXP2 DACH1 PAX6 SOX9 TBX5)",
    )
    parser.add_argument(
        "--refresh",
        action="store_true",
        help="Force live re-scan even if bridge_cache/<GENE>_blindspots.json exists",
    )
    parser.add_argument(
        "--out",
        default=str(REPORT_PATH),
        help="Output Markdown report path",
    )
    args = parser.parse_args()

    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    rows: list[dict[str, object]] = []
    gene_stats: list[tuple[str, int, int, int]] = []

    for gene in args.genes:
        items = load_or_scan_gene(gene, refresh=args.refresh)
        blindspots = [it for it in items if it.get("blindspot")]
        ood_count = 0
        for bs in blindspots:
            seq = str(bs.get("seq", ""))
            gc = gc_content_pct(seq)
            regime = gc_regime_label(gc)
            if regime != "Normal-GC (35-65%)":
                ood_count += 1

            ncrna = analyze_conserved_ncrna(seq, min_stem=5)
            # Verify explicit e=0 <-> e=1 XOR layer parity across all bases in seq
            rna_seq = str(ncrna["rna_seq"])
            parity_ok = all(
                xor_toggle_layer(pack_layer_state(RNA_BASE_TO_2BIT[ch], LAYER_DNA))
                == pack_layer_state(RNA_BASE_TO_2BIT[ch], LAYER_RNA)
                for ch in rna_seq
                if ch in RNA_BASE_TO_2BIT
            )
            shape = dna_shape_profile(seq)
            rows.append(
                {
                    "gene": gene,
                    "coord": bs.get("coord", ""),
                    "length": bs.get("length", len(seq)),
                    "phylo_avg": bs.get("phylo_avg", 0.0),
                    "gc_pct": gc,
                    "gc_regime": regime,
                    "aperiodicity": round(min_aperiodicity(seq), 3),
                    "at_ta_ratio": shape["at_ta_ratio"],
                    "rna_parity_ok": parity_ok,
                    "hairpins": ncrna["hairpin_count"],
                }
            )
        gene_stats.append((gene, len(items), len(blindspots), ood_count))

    rows.sort(
        key=lambda r: (
            0 if r["gc_regime"] != "Normal-GC (35-65%)" else 1,
            -(float(r["phylo_avg"] or 0.0)),
        )
    )

    lines = [
        "# Autonomous Blindspot Research Runner Summary",
        "",
        f"Scanned genes ({len(args.genes)}): `{', '.join(args.genes)}`",
        "",
        "## Per-Gene Overview",
        "",
        "| Gene | Conserved Islands | Blindspots (`Ensembl=0 & ENCODE=0`) | Extreme GC OOD (`<35%` or `>65%`) |",
        "| :--- | :---: | :---: | :---: |",
    ]
    for g, n_isl, n_bs, n_ood in gene_stats:
        lines.append(f"| `{g}` | {n_isl} | **{n_bs}** | {n_ood} |")

    lines.extend(
        [
            "",
            "## Blindspot Details (Extreme GC OOD & RNA Layer Parity `e=1`)",
            "",
            "| Gene | Coordinate (`hg38`) | Len | `phyloP` Ø | GC % | Regime | Aperiod | `AT/TA` | RNA Parity (`e=1`) | Hairpins (`>=5bp`) |",
            "| :--- | :--- | :---: | :---: | :---: | :--- | :---: | :---: | :---: | :---: |",
        ]
    )
    for r in rows:
        lines.append(
            f"| `{r['gene']}` | `{r['coord']}` | {r['length']} | {r['phylo_avg']} | "
            f"{r['gc_pct']}% | {r['gc_regime']} | {r['aperiodicity']} | {r['at_ta_ratio']} | "
            f"{'OK' if r['rna_parity_ok'] else 'FAIL'} | {r['hairpins']} |"
        )

    out_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Wrote {out_path} ({len(rows)} blindspots across {len(args.genes)} genes)")


if __name__ == "__main__":
    main()
