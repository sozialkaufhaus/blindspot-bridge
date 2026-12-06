"""Medizinischer Abgleich (Ensembl Variation API) für unsere Fundstellen.

Prüft bekannte menschliche Varianten & klinische Bewertungen (ClinVar/Ensembl) auf:
1. Den 4 Mensch-exklusiven MT-Stellen (Pos 3174, 8176, 12312, 14025).
2. Den 4 komplexen 450-Mio.-Jahre-Meisterschaltern in der dunklen HOXA-Kern-DNA.
"""

from __future__ import annotations

import json
import urllib.request


def query_variations(region: str) -> list[dict]:
    url = f"https://rest.ensembl.org/overlap/region/human/{region}?feature=variation;content-type=application/json"
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=20) as resp:
        return json.loads(resp.read().decode("utf-8"))


def summarize_variants(label: str, region: str) -> None:
    try:
        variants = query_variations(region)
    except Exception as exc:
        print(f"=== {label} ({region}) ===\n  Fehler beim Abruf: {exc}\n")
        return

    clinical = [v for v in variants if v.get("clinical_significance")]
    print(f"=== {label} ({region}) ===")
    print(f"  Bekannte Varianten gesamt: {len(variants)} | Mit klinischer Bewertung: {len(clinical)}")

    for v in clinical[:8]:
        vid = v.get("id", "?")
        pos = v.get("start", "?")
        alleles = "/".join(v.get("alleles", []))
        sig = ", ".join(v.get("clinical_significance", []))
        print(f"    [KLINISCH] {vid} @ {pos} ({alleles}) -> {sig}")

    if not clinical and variants:
        for v in variants[:5]:
            vid = v.get("id", "?")
            pos = v.get("start", "?")
            alleles = "/".join(v.get("alleles", []))
            conseq = v.get("consequence_type", "")
            print(f"    [Variante] {vid} @ {pos} ({alleles}) | {conseq}")
    print()


def main() -> None:
    print("Abgleich gegen Ensembl Variation / ClinVar-Datenbank...\n")

    # 1. Die 4 Mensch-exklusiven MT-Stellen
    for pos, gene in [
        (3174, "MT-RNR2 (16S rRNA)"),
        (8176, "MT-CO2"),
        (12312, "MT-TL2 (tRNA)"),
        (14025, "MT-ND5"),
    ]:
        summarize_variants(f"MT Pos {pos} ({gene})", f"MT:{pos}..{pos}")

    # 2. Die 4 komplexen 450-Mio.-Jahre-Meisterschalter in HOXA
    for region, desc in [
        ("7:27133878..27133900", "HOXA-AS2/AS3/HOXA3 (23 bp Meisterschalter)"),
        ("7:27184342..27184363", "HOXA11 Intron (22 bp Meisterschalter)"),
        ("7:27140258..27140278", "HOXA-AS3/HOXA3 (21 bp Meisterschalter)"),
        ("7:27133833..27133851", "HOXA-AS2/AS3/HOXA3 (19 bp Meisterschalter)"),
    ]:
        summarize_variants(desc, region)


if __name__ == "__main__":
    main()
