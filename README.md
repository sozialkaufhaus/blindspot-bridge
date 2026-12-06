# 2-Bit Comparative Genomics & Blindspot-Bridge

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
Siehe [Forschungsdossier_MEIS2_und_450M_Kerne.md](Forschungsdossier_MEIS2_und_450M_Kerne.md):
- **3 komplett unmarkierte `MEIS2`-Intron-Kerne** (`chr15:37037622..37037649`, `chr15:37087450..37087467`, `chr15:37037729..37037746`) mit `phyloP100way` zwischen `7,49` und `9,96`, die in **Ensembl Regulatory (`0`)**, **ENCODE cCREs (`0`)** und **VISTA Enhancer Browser (`0`)** noch nicht erfasst sind.
- Weitere Skripte im Projekt: `primate_mt_study.py`, `deep_vertebrate_hoxa.py`, `pax6_discovery_scan.py`, `uncharted_meis2_scan.py`, `deep_meis2_fossils.py`, `deep_600m_meis2.py`, `multi_gene_blindspot_scan.py`, sowie die interaktiven Visualisierungen (`index.html`, `torus_3d.html`, `hoxa_circuit_sim.html`).
