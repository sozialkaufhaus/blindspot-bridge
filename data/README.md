---
license: mit
task_categories:
- tabular-classification
- other
tags:
- genomics
- bioinformatics
- enhancers
- conserved-noncoding-elements
- hg38
- encode
- ensembl
- vista-enhancer-browser
pretty_name: Blindspot-Bridge Verified Human Non-Coding Blindspot Catalog (hg38)
size_categories:
- n<1K
---

# Blindspot-Bridge Dataset: 450-Myr Conserved Non-Coding Blindspots (`hg38`)

Curated catalog of ultra-conserved non-coding DNA islands and regulatory "blindspots" discovered across **65 human genes** (`hg38`) using [`blindspot-bridge`](https://github.com/sozialkaufhaus/blindspot-bridge) (2-bit exact sequence matching across Human, Mouse, Chicken, and Zebrafish, followed by Ensembl, ENCODE cCRE, RepeatMasker, UCSC `phyloP100way`, ClinVar, and motif checks).

## Summary Statistics

| Metric | Count |
| :--- | :---: |
| Scanned human genes (`hg38`) | **65** |
| Genes with 450-Myr conserved non-coding islands | **24** |
| Total conserved non-coding islands (`>= 18 bp`, 100% 4-species identity, Exons = 0) | **276** |
| Clean Regulatory **Blindspots** (`Ensembl = false`, `ENCODE cCRE = 0`, `aperiodicity >= 0.30`, `phyloP >= 5.0`; 10 low-complexity/low-phyloP outliers filtered) | **123** |
| Clustered Blindspot Loci (`<= 500 bp` clustering) | **62** |

## Files in `data/`

- [`blindspot_islands.tsv`](blindspot_islands.tsv) / [`blindspot_islands.jsonl`](blindspot_islands.jsonl) — All **276** conserved non-coding islands across the 65 scanned genes, including `aperiodicity` (2-bit shift mismatch rate, `d=1..6`), `has_atract`, `at_ta_ratio`, `edge_gc_diff`, `blindspot` flag, `hg38` coordinates, `phyloP100way` avg/max, `ensembl_reg`, `encode_ccre`, `rmsk_count`, `var_total`, `clin_count`, `motifs`, DNA sequence (`seq`), UCSC link, and VISTA Enhancer Browser verification status.
- [`blindspot_clusters.tsv`](blindspot_clusters.tsv) / [`blindspot_clusters.json`](blindspot_clusters.json) — All **62** clean blindspot clusters (`<= 500 bp` gap), ranked by total conserved base pairs and weighted `phyloP100way`, including `aperiodicity_min`, `inter_core_pairs`, and `10.5-bp` DNA `helix_phased_pairs`.
- [`blindspot_cores.bed`](blindspot_cores.bed) — Standard `hg38` BED6 track of the **123** clean blindspot cores for direct upload to the UCSC Genome Browser or IGV.
- [`scanned_genes.tsv`](scanned_genes.tsv) — Per-gene summary across all **65** scanned genes.

## Highlighted VISTA Enhancer Browser Verification

| Gene | Blindspot Cluster (`hg38`) | Ensembl Reg | ENCODE cCRE | VISTA Enhancer Browser Status |
| :--- | :--- | :---: | :---: | :--- |
| `EBF3` | `chr10:129893073..129893641` (7 cores, 370 bp conserved) | `0` | `0` | **Confirmed Positive (`hs232.0`, `chr10:129892826-129894584`)**: active in mouse embryonic `e11.5` Hindbrain (`5/5`) and `e12.5` Midbrain (`2/2`) + Hindbrain (`2/2`) |
| `ZEB2` | `chr2:144403770..144403855` (2 cores, 69 bp conserved) | `0` | `0` | **Tested (`0` overlaps in VISTA)** — novel unvalidated candidate |

## Reproducibility

Regenerate all dataset files from `bridge_cache/*_blindspots.json`:

```bash
python scripts/build_dataset.py
```

## Citation

- GitHub: [sozialkaufhaus/blindspot-bridge](https://github.com/sozialkaufhaus/blindspot-bridge)
- Zenodo DOI: `10.5281/zenodo.24942190`
- Hugging Face Space: [ssnycmachtauge/blindspot-bridge](https://huggingface.co/spaces/ssnycmachtauge/blindspot-bridge)
