# Anleitung: `blindspot-bridge` mit lokalem LLM & MCP steuern

Mit `blindspot-mcp` kann ein lokales Sprachmodell (z. B. in **LM Studio** oder **VS Code Cline/Continue**) direkt auf alle 8 Bioinformatik-Tools und 2 Forschungs-Workflows zugreifen.

---

## 1. Empfohlener System-Prompt (verhindert Raten / Halluzinationen)

Kleine lokale Modelle (7B–9B) neigen bei langen Doppel-Fragen dazu, Ergebnisse zu „simulieren“ statt das MCP-Tool aufzurufen. Trage deshalb **genau diesen System-Prompt** in LM Studio ein und stelle **Temperature auf `0.0 – 0.2`**:

```text
Du bist ein strikt datenbasierter Bioinformatik-Assistent.
Du darfst NIEMALS Gen-Ergebnisse, Koordinaten, phyloP-Werte, Motive oder Tool-Ausgaben erraten oder simulieren.
Wenn du nach einem Gen, einer Region oder einer Sequenz gefragt wirst, MUSST du zuerst das passende MCP-Tool von blindspot-bridge aufrufen.
Wenn du kein Tool-Ergebnis hast, antworte exakt: "Ich habe dazu kein Tool-Ergebnis."
Gib nur Zahlen und Koordinaten wieder, die wörtlich im Tool-Output stehen, und übernimm am Ende die Zenodo-DOI aus dem Feld "citation".
```

---

## 2. Konfiguration (`mcp.json` für LM Studio / VS Code)

```json
{
  "mcpServers": {
    "blindspot-bridge": {
      "command": "python",
      "args": ["-m", "blindspot_bridge.mcp_server"],
      "cwd": "C:/Pfad/zu/deinem/blindspot-bridge",
      "env": {
        "PYTHONUNBUFFERED": "1"
      }
    }
  }
}
```
*(Wenn `cwd` auf dein Projektverzeichnis zeigt, nutzt das LLM automatisch den schnellen lokalen `bridge_cache/`.)*

---

## 3. Die besten Prompt-Beispiele (Einzel-Schritte funktionieren am besten!)

1. **Bereits bekannte Gene prüfen:**
   > *"Rufe `list_cached_genes` auf."*
2. **Gen-Familie / Paper-Liste vergleichen:**
   > *"Nutze `compare_gene_family` für `["MEIS2", "DACH1", "FOXP2", "TWIST1"]`."*
3. **In einen Treffer hineinzoomen (ClinVar, Nachbargene, Entropie):**
   > *"Rufe `inspect_region_context` für `chrom="chr15"`, `start=37037622`, `end=37037649` auf."*
4. **ENCODE-Region ohne GB-Downloads prüfen (`hg38`, `hg19`, `mm39`, `mm10`):**
   > *"Nutze `extract_encode_region` für `chr8:79254007-79386806`."*
5. **2-Bit-Mathematik & Lean-4-Kern prüfen:**
   > *"Nutze `explain_blindspot_math` für `TGACAGATTAATGCCATTAA`."*
6. **FASTA-Trichter (`--refs` / `--exclude-refs`):**
   > *"Nutze `sieve_fastas` mit `target_fasta="zebrafish.fa.gz"`, `ref_fastas=["gar.fa.gz"]` und `exclude_fastas=["mouse.fa.gz"]`."*
