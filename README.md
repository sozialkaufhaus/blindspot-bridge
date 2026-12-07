# 2-Bit Comparative Genomics & Blindspot-Bridge

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/sozialkaufhaus/blindspot-bridge/blob/main/notebooks/blindspot_bridge_colab.ipynb)
[![DOI](https://zenodo.org/badge/github/1486122375.svg)](https://doi.org/10.5281/zenodo.24942189)
[![Hugging Face Spaces](https://img.shields.io/badge/%F0%9F%A4%97%20Hugging%20Face-Live%20Web%20App-blue)](https://huggingface.co/spaces/ssnycmachtauge/blindspot-bridge)

A lightweight, zero-download Python tool (Windows/Linux/macOS & Colab) that queries **Ensembl REST**, **UCSC `phyloP`**, **ENCODE cCRE / DNase / TF ChIP-seq**, and **ClinVar** live for any gene locus, region, or BED file — without downloading multi-GB BigWig/BigBed files or compiling `pyBigWig`.

### Quickstart (English)
```bash
pip install git+https://github.com/sozialkaufhaus/blindspot-bridge.git

# 1. Scan a gene for 450M-year conserved non-coding blindspots (outputs JSON + TSV + BED + UCSC links)
blindspot-bridge MEIS2

# 2. Extract ENCODE cCRE, DNase, TF ChIP-seq & Ensembl Regulatory for any region
blindspot-bridge --region chr8:79254007-79386806 --genome hg38

# 3. Annotate a BED file (CNEFinder, bedtools, scATAC) across hg38 / hg19 / mm39 / mm10
blindspot-bridge --bed sample_cnefinder.bed --label CNEFINDER_DEMO --genome hg38

# 4. Launch the local Web UI (http://localhost:8766) or stdio MCP server
blindspot-web
blindspot-mcp
```

---

Ein leichtgewichtiges Python-Werkzeug, das DNA-Sequenzen per **2-Bit-4-Zustands-Packing** (`A=00, C=01, G=10, T=11` — 32 Basen pro 64-Bit-Register) komprimiert und über mehrere Wirbeltier-Arten (~450 Millionen Jahre Evolution) hinweg nach **unmarkierten regulatorischen Kernen („Blind Spots“)** sucht.

## Hauptwerkzeug: `blindspot_bridge.py`
Nimmt ein beliebiges menschliches Gen-Symbol und kreuzt automatisch:
1. **Ensembl Homology & Sequence API:** Automatische Auflösung der Orthologen in Mensch, Maus, Huhn und Zebrafisch.
2. **2-Bit-k-mer-Scanner:** Extrahiert 100 % identische nicht-repetitive Sequenzkerne über ~450 Mio. Jahre Evolution.
3. **Ensembl Exons & Regulatory:** Filtert bekannte Protein-Exons und Ensembl-Regulatoren heraus.
4. **UCSC `phyloP100way` & ENCODE cCREs:** Prüft den evolutionären Druck über 100 Wirbeltiere gegen fehlende ENCODE-cCRE-Markierungen.
5. **Motiv- & Palindrom-Analyse:** Erkennt entwicklungsbiologische Kernmotive (`TGACAG`, `ATTAAT`, `TAATTA`, `CTTTGTT`, `TATAAAA`).

### Schnellstart
```bash
pip install -r requirements.txt
python blindspot_bridge.py MEIS2
```

### Verknüpfung mit `CNEFinder` / `bedtools` (BED-Import)
Ausgaben aus `CNEFinder` (`lorrainea/CNEFinder`) oder `bedtools` lassen sich direkt als `.bed`-Datei einspeisen und automatisch auf `Ensembl=0`, `ENCODE cCRE=0`, `phyloP100way`, `ClinVar` und Motive prüfen:
```bash
python blindspot_bridge.py --bed sample_cnefinder.bed --label CNEFINDER_DEMO
```
Alle Ergebnisse erscheinen danach direkt im lokalen **Blindspot-Explorer** (`python bridge_server.py` $\rightarrow$ `http://localhost:8766`).

## Dokumentierte Funde
Siehe [docs/Forschungsdossier_MEIS2_und_450M_Kerne.md](docs/Forschungsdossier_MEIS2_und_450M_Kerne.md):
- **3 komplett unmarkierte `MEIS2`-Intron-Kerne** (`chr15:37037622..37037649`, `chr15:37087450..37087467`, `chr15:37037729..37037746`) mit `phyloP100way` zwischen `7,49` und `9,96`, die in **Ensembl Regulatory (`0`)**, **ENCODE cCREs (`0`)** und **VISTA Enhancer Browser (`0`)** noch nicht erfasst sind.

## Background & Formal Proofs
- **Formal Verification (Lean 4):** [`proofs/BlindspotCore.lean`](proofs/BlindspotCore.lean)
- **Mathematical Origin:** [`docs/ORIGIN_AND_MATHEMATICS.md`](docs/ORIGIN_AND_MATHEMATICS.md)
- **Theory & 4D Geometry Repo:** [`sozialkaufhaus/4state-nature-geometry`](https://github.com/sozialkaufhaus/4state-nature-geometry) — separates the mathematical-philosophical scripts, 4D torus visualizations, and manifests from this bioinformatics tool.

## MCP Server (`blindspot-mcp`)
Zero-dependency stdio MCP server (compatible with LM Studio, Claude Desktop, VS Code Cline/Continue, and BioContextAI/MCPmed registries):
- **Tools (8):** `scan_gene_blindspots`, `inspect_region_context`, `compare_gene_family`, `explain_blindspot_math`, `score_bed_regions`, `extract_encode_region`, `list_cached_genes`, `sieve_fastas`
- **Prompts (2):** `discover_unannotated_enhancers`, `triage_clinical_bed_variants`
- **Registry Metadata:** [`docs/MCP_REGISTRY_SUBMISSION.md`](docs/MCP_REGISTRY_SUBMISSION.md)
