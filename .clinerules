# AGENTS.md — Autonomous Coding & Research Rules for `blindspot-bridge`

This file guides local LLM agents (e.g., VS Code Cline / Continue with Ollama + `blindspot-mcp`) working in `sozialkaufhaus/blindspot-bridge`.

## 1. Branch & Release Discipline
- **Do NOT modify `main`** while external registry PRs (e.g., `biocontext-ai/registry` PR #90) are under review.
- Always work on feature branches (`feat/...`, `fix/...`, e.g., `feat/rna-support`).
- Preserve all package entry points in `pyproject.toml` (`blindspot-mcp`, `blindspot-bridge`, `fast-genome-sieve`, `blindspot-web`) and existing import paths.

## 2. Mandatory Verification
- Run **`pytest -v`** after every code change and ensure all tests pass before committing.
- Keep 2-bit math in Python (`src/blindspot_bridge/scanner_2bit.py`, `src/blindspot_bridge/sieve.py`, `src/blindspot_bridge/rna.py`) strictly consistent with the formal Lean 4 proofs:
  - `proofs/BlindspotCore.lean` (DNA 2-bit bijection `Fin 4`, bit-complement symmetry, reverse-complement involution)
  - `proofs/RnaParity.lean` (DNA/RNA layer parity bit $e \in \{0, 1\}$, XOR projections, wobble symmetry, 4-state Fibonacci `Fin 4` invertibility & Pisano period $\pi(4) = 6$)
- Pushing a feature branch configured in `.github/workflows/ci.yml` automatically runs both `pytest` and `lean4` in GitHub Actions.

## 3. MCP-First Biological Analysis (`blindspot-mcp`)
Prefer the 8 MCP tools exposed by `blindspot-mcp` (`src/blindspot_bridge/mcp_server.py`) for biological queries:
1. `scan_gene_blindspots` — Scan a human gene for 450M-year conserved non-coding blindspots (`Ensembl`, `phyloP100way`, `ENCODE cCRE`, `ClinVar`).
2. `inspect_region_context` — Zoom into an `hg38`/`hg19`/`mm39`/`mm10` coordinate (nearby genes, ClinVar, `phyloP`, `ENCODE cCRE`, entropy, palindromes).
3. `compare_gene_family` — Compare and rank multiple genes by unmarked blindspot count and `phyloP`.
4. `explain_blindspot_math` — Inspect exact 2-bit encoding (`00,01,10,11`), 64-bit register packing, minimizers, entropy, and reverse-complement involution.
5. `score_bed_regions` — Annotate `hg38` BED regions (`CNEFinder`, `bedtools`, `MPRA`, `STARR-seq`) against `Ensembl`, `phyloP100way`, `ENCODE cCRE`, and `ClinVar`.
6. `extract_encode_region` — Extract `ENCODE cCRE`, `DNaseClustered`, `TFBS ChIP`, `GeneHancer Double Elite`, and `Ensembl Regulatory` features.
7. `list_cached_genes` — List genes and BED sets cached in `bridge_cache/`.
8. `sieve_fastas` — Run the 2-bit minimizer + aperiodicity + DNA-shape + entropy sieve on local `.fa`/`.fa.gz` files.

## 4. Key Paths
- Core package: `src/blindspot_bridge/` (`bridge.py`, `sieve.py`, `scanner_2bit.py`, `rna.py`, `mcp_server.py`, `web_server.py`)
- Formal proofs: `proofs/BlindspotCore.lean`, `proofs/RnaParity.lean`
- Tests: `tests/test_meis2_cores.py`, `tests/test_fast_sieve.py`, `tests/test_rna_parity.py`
- Autonomous benchmark: `scripts/autonomous_research_runner.py` -> outputs `reports/autonomous_scan_summary.md`
