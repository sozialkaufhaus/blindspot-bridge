# Blindspot-Bridge Technical Report: 450-Myr Conserved Non-Coding Blindspots (`hg38`)

**Repository:** https://github.com/sozialkaufhaus/blindspot-bridge  
**Zenodo DOI:** `10.5281/zenodo.24942190`  
**Hugging Face Dataset:** https://huggingface.co/datasets/ssnycmachtauge/blindspot-bridge-catalog  
**Hugging Face Space:** https://huggingface.co/spaces/ssnycmachtauge/blindspot-bridge  

---

## 1. Summary

`blindspot-bridge` combines fast 2-bit sequence matching across vertebrate genomes (Human, Mouse, Chicken, Zebrafish) with automated regulatory cross-checks (`Ensembl Regulatory`, `ENCODE cCRE`, `RepeatMasker`, `UCSC phyloP100way`, `ClinVar`, `GeneHancer Double Elite`, `ENCODE DNaseClustered`, `ENCODE TFBS ChIP`, and `VISTA Enhancer Browser`).

Across **65 human genes** in the expanded curated catalog ([`data/`](data/)), the pipeline identified:
- **276** conserved non-coding islands (`>= 18 bp`, `Exons = 0`),
- **123** clean high-conservation regulatory **blindspots** (`Ensembl Regulatory = false`, `ENCODE cCRE = 0`, `aperiodicity >= 0.30`, `phyloP >= 5.0`; 10 low-complexity or low-`phyloP` outliers filtered, including the weak `FOXG1` `0.09–0.37`, `LHX5` `4.29`, and `ETV5` `3.93` hits),
- **62** clustered blindspot loci (`<= 500 bp` gap), including newly discovered clusters in **`SOX5`** (`chr12:23810475..23810532`, `57 bp`, `phyloP 7.14`, `DLX/HOX + MEIS`), **`BHLHE22`** (`chr8:64584730..64584807`, `49 bp`, `phyloP 6.50`, `HOX-Kern`), **`BCL11B`** (`chr14:99199179..99199331`, `49 bp`, `phyloP 6.84`), **`ASCL1`** (`chr12:102951995..102952219`, `39 bp`, `phyloP 7.07`, `DLX/HOX`), and **`MEF2C`** (`chr5:88815264..88815283`, `20 bp`, `phyloP 6.94`, `MEIS`).

*(Note: Sequence-rule & ClinVar summary statistics below were measured on the 39-gene / 114-blindspot core set prior to adding the final 10-gene TF batch.)*

---

## 2. Biological Validation in the VISTA Enhancer Browser (`hg38`)

Out of **9** top blindspot clusters cross-checked manually in the **VISTA Enhancer Browser** (`https://enhancer.lbl.gov/vista/`), **4** are experimentally confirmed active embryonic enhancers in living mouse embryos — even though both `Ensembl Regulatory` and `ENCODE cCRE` reported `0` at the conserved core coordinates:

| Gene / Cluster | `hg38` Coordinate | Cores (`bp`) | VISTA Element & Activity |
| :--- | :--- | :---: | :--- |
| **`EBF3` #1** | `chr10:129893073..129893641` | 7 (`370 bp`) | **Positive (`hs232.0`)**: `e11.5` Hindbrain (`5/5`); `e12.5` Midbrain (`2/2`), Hindbrain (`2/2`) |
| **`DACH1` #2** | `chr13:71772360..71772595` | 6 (`204 bp`) | **Positive (`hs188.0`)**: `e11.5` Eye (`3/23`) |
| **`DACH1` #3** | `chr13:71727120..71727282` | 1 (`163 bp`) | **Positive (`hs137.0`)**: `e12.5` Hindbrain (`3/3`) *(short core-only `hs2950.0` negative at `e12.5`)* |
| **`FOXP4` #1** | `chr6:41555895..41555912` | 1 (`18 bp`) | **Positive (`hs281.0`, `hs2834.0`)**: `e11.5` Forebrain (`7/12`; `4/8`), Midbrain (`4/12`) |

### Unvalidated ("Dark") Multi-Atlas Candidates (`VISTA = 0`)

| Gene / Cluster | `hg38` Coordinate | Cores (`bp`) | `ENCODE DNase` | `ENCODE TFBS ChIP` | `GeneHancer` |
| :--- | :--- | :---: | :---: | :---: | :---: |
| **`DACH1` #1** | `chr13:71546818..71547272` | 9 (`357 bp`) | `1` (`Score 149`) | `0` | `0` |
| **`MEIS2` #1** | `chr15:37037622..37037746` | 3 (`77 bp`) | `1` (`Score 129`) | `1` (`GATA2`) | `0` |
| **`NPAS3` #1** | `chr14:33237500..33237614` | 2 (`107 bp`) | `0` | `1` (`ETV4`) | `0` |
| **`ZEB2` #1** | `chr2:144403770..144403855` | 2 (`69 bp`) | `0` | `2` (`RBM22`, `ZBTB33`) | `0` |
| **`NPAS3` #2** | `chr14:33250220..33250563` | 4 (`85 bp`) | **`0`** | **`0`** | **`0`** |

`NPAS3 #2` (`chr14:33250220..33250563`, located between `2xHAR142` and `HAR202`) is `0` across all 6 queried atlases (`ENCODE cCRE`, `ENCODE DNaseClustered`, `ENCODE TFBS ChIP`, `Ensembl Regulatory`, `GeneHancer Double Elite`, and `VISTA`) while retaining `phyloP` avg `6.50` (`max 7.96`), `HOX-Kern` motifs, `3/4` A-tracts, and `2/3` `10.5-bp` helix-phased core pairs.

---

## 3. Sequence Rules & Empirical Controls

1. **2-Bit Shift Aperiodicity (`min_aperiodicity >= 0.30`) & Structure Rescue (`sieve.py`):**
   - Replaces naive 0th-order Shannon entropy (`H >= 1.65`) as the primary repeat filter, rejecting `ACGTACGT...` (`H = 2.0`, `aperiod = 0.0`) and 4 hidden simple-repeat outliers while rescuing AT-rich homeodomain enhancers (`DACH1` `H = 1.429`, `hs232.0` `H = 1.644`).
2. **10.5-bp DNA Helical Phasing (`is_helix_phased`):**
   - Observed in **`28 / 57` (`49.1%`)** inter-core center-to-center distances across the 26 multi-core clusters.
   - Against **1,000 length- and span-preserving random placement permutations** (mean **`37.0%`**), the observed phasing remains significant (**`p = 0.0300`**).
   - Excluding `1-bp` hinge gaps (`n = 45` gaps `> 1 bp`), center-to-center phasing remains **`20 / 45` (`44.4%`, `p = 0.0283`)**, whereas edge-to-edge gaps are unphased (`11 / 45`, `24.4%`).
3. **3D DNA Shape (`dna_shape_profile`, Rohs et al.):**
   - **A-tract (`>= 4 bp` without `TA` interruption):** **`86.0%`** in all 114 blindspots (**`87.5%`** in VISTA-positive cores) vs. **`72.0%`** mean across 200 composition-matched shuffles (**`0 / 200`**, `p < 0.005`).
   - **`AT / TA` dinucleotide ratio:** **`1.36`** in all 114 blindspots (**`1.32`** in VISTA-positive cores) vs. **`1.01`** in 200 composition-matched shuffles (**`0 / 200`**, `p < 0.005`).
   - **Refuted artifact check:** An initial `H2 = 3.183` (`≈ 10/π`) value observed on a single shuffle (`seed=42`) was tested across 200 shuffles (`mean = 3.1929`, `std = 0.0120`; `23.0%` within `±0.005` of `10/π`) and confirmed to be pure sampling chance.
4. **ClinVar Variant Gap:**
   - All **`114 / 114`** clean blindspots overlap known human variants (`var_total > 0`, up to `57` in `DACH1` and `48` in `EBF3 hs232.0`), yet **`0 / 114`** have any ClinVar clinical significance entry (`clin_count = 0`).

---

## 4. Reproducibility

```bash
pytest -q
python scripts/build_dataset.py
```
