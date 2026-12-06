# Forschungs-Dossier: Unmarkierte 450-Millionen-Jahre-DNA-Kerne im 2-Bit-Scanner

## 1. Zusammenfassung & Methode
Ausgehend von einem leichtgewichtigen **2-Bit-4-Zustands-Scanner** (`A=00, C=01, G=10, T=11`, 32 Basen pro 64-Bit-Register) wurden offene Genom-Datenbanken (**Ensembl** & **UCSC Genome Browser**) über bis zu **7 Wirbeltier-Arten** (~450 Millionen Jahre Evolution) hinweg gescannt.

**Prüfkette für jeden Kandidaten:**
1. **100 % Sequenz-Identität** über mindestens `18 bp` (bzw. `20 bp`) vom Fisch bis zum Menschen.
2. **Low-Complexity-Filter:** Ausschluss simpler Wiederholungen (`AAAA`, `AGAG`, `ACAC`).
3. **Abgleich gegen Ensembl (`hg38`):** Ausschluss aller bekannten Protein-Exons und Ensembl-Regulatoren.
4. **Abgleich gegen UCSC (`hg38`):** Prüfung auf evolutionären Druck (`phyloP100way`) und vorhandene **ENCODE cCREs**.

---

## 2. Hauptfund: Die 4 unmarkierten `MEIS2`-Kerne (7 Wirbeltiere, ~450 Mio. Jahre)
Im gesamten `MEIS2`-Gen (`213.443 bp` beim Menschen, Chromosom 15) überlebten über **alle 7 Arten** (Mensch, Maus, Huhn, Krallenfrosch, Quastenflosser, Knochenhecht, Zebrafisch) neben `4` Exons genau **4 unmarkierte nicht-kodierende Kerne** mit `0` Ensembl-Regulatoren und `0` ENCODE cCREs:

| Nr. | `hg38`-Koordinate | Länge | Sequenz | Besonderheit / Motiv | UCSC `phyloP100way` | ENCODE cCRE | Ensembl Reg. | VISTA Enhancer |
| :--- | :--- | :---: | :--- | :--- | :---: | :---: | :---: | :---: |
| **#1** | `chr15:37037622..37037649` | `28 bp` | `ATTTTTGCTAATGCACAATTAATGCCAG` | Palindrom **`ATTAAT`** + `TAATGC` | Ø **`7,49`** (Max **`9,60`**) | `0` | `0` | **`0`** |
| **#2** | `chr15:37087450..37087467` | `18 bp` | `GCTTTTATATTAATTACA` | Doppel-Palindrom **`ATTAAT`** / **`TAATTA`** | Ø **`8,28`** (Max **`9,96`**) | `0` | `0` | **`0`** |
| **#3** | `chr15:37037729..37037746` | `18 bp` | `TTTTTCAGATACATAATT` | Teil des `125-bp`-Clusters | Ø **`8,26`** (Max **`9,60`**) | `0` | `0` | **`0`** |
| **#4** | `chr15:36925896..36925913` | `18 bp` | `GAATAGCAATTTTATTAC` | AT-Homeodomain-Anker | Ø **`8,18`** (Max **`9,54`**) | `0` | `0` | `hs1129.0` (`e11.5 neg.`) |

### Der `125-bp`-Cluster (`chr15:37037622..37037746`)
Die Kerne **#1** und **#3** bilden zusammen mit einer mittleren `21-bp`-Insel (`AGGCTTTCAAGGCATTTTTGC`) einen geschlossenen `125-bp`-Block, in dem Mensch und Huhn (~310 Mio. Jahre) **99,2 % identisch** (`124/125` Basen) sind und selbst der **Quastenflosser** (~400 Mio. Jahre) und **Knochenhecht** (~450 Mio. Jahre) die volle Länge ohne Lücke bewahren. Auf diesem Block liegen `47` menschliche `rs`-Varianten, bisher jedoch **`0`** klinisch bewertete Varianten.

### Evolutionäre Entstehungsgrenze
* In **Seescheide** (`Ciona intestinalis`, ~550 Mio. Jahre) und **Fruchtfliege** (`Drosophila hth`, ~600 Mio. Jahre) treten nur noch `10–12 bp`-Bruchstücke nahe dem Zufallsbereich auf.
* **Einordnung:** Diese 4 Kerne sind eine **Wirbeltier-spezifische Erfindung (~450 Mio. Jahre alt)**.

---

## 3. Abgleich mit Fachliteratur (Web-Check)
* In der Evo-Devo-Fachliteratur sind introne `MEIS2`-CNEs (*Conserved Non-Coding Elements*, oft mit *Pbx-Hox*- und *Meis*-Motiven für die embryonale Gehirn-/Neuralleisten-Entwicklung) als Klasse beschrieben.
* Dass alle 4 hier gefundenen Kerne dennoch **`0` Einträge** in **Ensembl Regulatory** und **`0` Einträge** in **ENCODE cCREs** aufweisen, zeigt die bekannte Lücke zwischen rein evolutionär nachgewiesenen Schaltern (`phyloP = 7,5–9,96`) und Standard-Zellkultur-Annotationen.

---

## 4. Vergleichs-Scan über weitere Entwicklungs-Gene (`HOXA`, `PAX6`, `SOX2`, `SHH`)
* **`HOXA` (`110 kb`, 4 Wirbeltiere):** `10` komplexe dunkle Inseln; vier exemplarische Kerne (`19–23 bp`) treffen `4/4` exakt in bekannte Ensembl-Enhancer/Promotoren (`ENSR7_C4NNS`, `ENSR7_9DRBT`, `ENSR7_9DQT5`), hatten dort jedoch noch `0` automatische Ensembl-Motiv-Einträge (u. a. `TGACAG` für `MEIS1` und `CTTTGTT` für `SOX/TCF`).
* **`PAX6` (`60 kb`, 4 Wirbeltiere):** Exakt **`1`** komplexe dunkle Insel (`chr11:31798023..31798042`, `20 bp`: `AGGAATGATTTTATTTCCCA`), exakt im Enhancer `ENSR11_C5678`.
* **`SOX2` & `SHH` (`~170 kb`, 4 Wirbeltiere):** Genau **`1`** in Ensembl unmarkierte Insel in `SOX2` (`chr3:181692882..181692900`, `19 bp`: `CAGTAATCCCAAACAAAAG`, `phyloP Ø=7,06`), die jedoch in **ENCODE cCREs (`1`)** bereits erfasst ist.

---

## 5. Erweiterter Blindspot-Scan auf `FOXP2` & `DACH1` (`blindspot_bridge.py`)
Mit der automatischen Schnittstelle (`Ensembl Orthologen + 2-Bit-450M-Scan + ENCODE cCRE=0 + Ensembl Reg=0`) wurden zwei weitere zentrale Gehirn-/Entwicklungs-Gene gescannt:

* **`FOXP2` (Sprach- & Gehirn-Gen, Chr. 7):** `11` komplexe Blind Spots (`phyloP Ø` `6,04–8,31`, Max `9,94`), darunter eine **`36-bp`-Insel** (`chr7:114424572..114424607`) und eine **`21-bp`-Insel** (`chr7:114417538..114417558`, `phyloP Ø=8,31`).
* **`DACH1` (Entwicklungs-Gen, Chr. 13):** **`22` komplexe Blind Spots** (alle `phyloP Ø` `7,09–8,50`, Max `9,60`), darunter:
  * **`163 bp` am Stück** (`chr13:71727120..71727282`, `phyloP Ø=7,83`) mit **`MEIS (TGACAG)` + `DLX/HOX (ATTAAT)` + Palindrom `TTTAATTAAA`** bei `ENCODE=0` und `Ensembl=0`.
  * **`455-bp`-Super-Cluster** (`chr13:71546818..71547272`, u. a. `130 bp` + `64 bp` + `33 bp`) und **`236-bp`-Super-Cluster** (`chr13:71772360..71772595`, u. a. `60 bp` + `47 bp`).

---

## 6. Reproduzierbarkeit (Skripte im Workspace)
* `dna_2bit_scanner.py` — 2-Bit-Packing & bitweiser Motiv-Scan (Mensch MT)
* `primate_mt_study.py` — 10-Primaten-MT-Scan + Null-Modell
* `nuclear_dark_dna_scan.py` — Mensch vs. Maus `HOXA`-Scan
* `deep_vertebrate_hoxa.py` — 450-Mio.-Jahre-Scan `HOXA`
* `pax6_discovery_scan.py` — 450-Mio.-Jahre-Scan `PAX6`
* `uncharted_meis2_scan.py` & `deep_meis2_fossils.py` — `MEIS2`-Neuland-Scan über 7 Wirbeltiere
* `deep_600m_meis2.py` — Tiefen-Check gegen Seescheide & Fruchtfliege + Palindrome
* `multi_gene_blindspot_scan.py` — Automatisierter Massen-Scan (`SOX2`, `SHH`) inkl. UCSC-Abgleich
