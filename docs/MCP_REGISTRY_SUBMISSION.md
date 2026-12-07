# MCP Registry Metadata (BioContextAI / MCPmed)

- **Name:** `blindspot-bridge` (`blindspot-mcp`)
- **Repository:** `https://github.com/sozialkaufhaus/blindspot-bridge`
- **DOI:** `10.5281/zenodo.24942190` (Concept DOI: `10.5281/zenodo.24942189`)
- **License:** MIT
- **Transport:** `stdio` (JSON-RPC 2.0, zero extra dependencies)
- **Install & Run:**
  ```bash
  pip install git+https://github.com/sozialkaufhaus/blindspot-bridge.git
  blindspot-mcp
  ```

## Capabilities
Unlike single-database wrappers (`ensembl-mcp`, `ucsc-genome-mcp`), `blindspot-bridge` combines multi-species 2-bit k-mer/minimizer comparison with live Ensembl, UCSC `phyloP`, ENCODE cCRE / DNase / TF ChIP-seq, RepeatMasker (`rmsk`), and ClinVar annotations:

- **Tools:** `scan_gene_blindspots`, `inspect_region_context`, `compare_gene_family`, `explain_blindspot_math`, `score_bed_regions`, `extract_encode_region`, `list_cached_genes`, `sieve_fastas`
- **Prompts:** `discover_unannotated_enhancers`, `triage_clinical_bed_variants`

## Example Client Config (`mcp.json`)
```json
{
  "mcpServers": {
    "blindspot-bridge": {
      "command": "blindspot-mcp",
      "env": {
        "PYTHONUNBUFFERED": "1"
      }
    }
  }
}
```
