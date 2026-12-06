"""Wissenschaftlicher Multi-Arten-Durchlauf: 10 Primaten-MT-Genome im 2-Bit-Scanner.

Phasen:
A. Lädt 10 echte Primaten-Mitochondrien-Genome (Mensch bis Mausmaki) von Ensembl.
B. Scannt alle 20-mere als 40-Bit-Zahlen und findet 100 % ultra-konservierte Inseln,
   die über alle 10 Arten (~65 Mio. Jahre Evolution) exakt identisch geblieben sind.
C. Berechnet ein Null-Modell (Zufallskontrolle) zur statistischen Absicherung.
D. Lädt die offizielle menschliche Ensembl-Genkarte (MT) und ordnet jede gefundene
   Insel den realen Genen zu.
"""

from __future__ import annotations

import json
import os
import random
import urllib.request

import matplotlib.pyplot as plt
import numpy as np

from dna_2bit_scanner import BASE_TO_2BIT, pack_dna_2bit

CACHE_DIR = "primate_mt_cache"

SPECIES = [
    ("homo_sapiens", "Mensch"),
    ("pan_troglodytes", "Schimpanse"),
    ("pan_paniscus", "Bonobo"),
    ("gorilla_gorilla", "Gorilla"),
    ("pongo_abelii", "Orang-Utan"),
    ("macaca_mulatta", "Rhesusaffe"),
    ("macaca_fascicularis", "Javaneraffe"),
    ("papio_anubis", "Anubis-Pavian"),
    ("chlorocebus_sabaeus", "Grüne Meerkatze"),
    ("microcebus_murinus", "Mausmaki"),
]


def fetch_species_mt(species_id: str) -> str:
    os.makedirs(CACHE_DIR, exist_ok=True)
    path = os.path.join(CACHE_DIR, f"{species_id}_mt.txt")
    if os.path.exists(path):
        with open(path, "r", encoding="utf-8") as f:
            return f.read().strip().upper()

    url = f"https://rest.ensembl.org/sequence/region/{species_id}/MT:1..17000:1?content-type=text/plain"
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=15) as resp:
        seq = resp.read().decode("utf-8").strip().upper()

    with open(path, "w", encoding="utf-8") as f:
        f.write(seq)
    return seq


def fetch_human_mt_genes() -> list[dict[str, object]]:
    os.makedirs(CACHE_DIR, exist_ok=True)
    path = os.path.join(CACHE_DIR, "human_mt_genes.json")
    if os.path.exists(path):
        with open(path, "r", encoding="utf-8") as f:
            return json.load(f)

    url = "https://rest.ensembl.org/overlap/region/human/MT:1..16569?feature=gene;content-type=application/json"
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=15) as resp:
        data = json.loads(resp.read().decode("utf-8"))

    with open(path, "w", encoding="utf-8") as f:
        json.dump(data, f, indent=2)
    return data


def extract_2bit_kmers(seq: str, k: int = 20) -> dict[int, list[int]]:
    """Extrahiert alle k-mere als 2k-Bit-Zahlen (ohne N-Basen) mit Startpositionen."""
    registers, length, n_positions = pack_dna_2bit(seq)
    n_set = set(n_positions)
    mask = (1 << (2 * k)) - 1
    kmers: dict[int, list[int]] = {}

    window = 0
    clean_run = 0
    for idx in range(length):
        if idx in n_set:
            clean_run = 0
            window = 0
            continue
        code = (registers[idx >> 5] >> ((idx & 31) * 2)) & 0b11
        window = ((window >> 2) | (code << ((k - 1) * 2))) & mask
        clean_run += 1
        if clean_run >= k:
            start = idx - k + 1
            kmers.setdefault(window, []).append(start)

    return kmers


def merge_positions_to_islands(human_seq: str, starts: list[int], k: int = 20) -> list[tuple[int, int, str]]:
    """Verschmilzt überlappende 20-mer-Treffer zu zusammenhängenden konservierten Inseln."""
    if not starts:
        return []
    sorted_starts = sorted(set(starts))
    islands: list[tuple[int, int, str]] = []
    cur_start = sorted_starts[0]
    cur_end = cur_start + k

    for s in sorted_starts[1:]:
        if s <= cur_end:
            cur_end = max(cur_end, s + k)
        else:
            islands.append((cur_start, cur_end, human_seq[cur_start:cur_end]))
            cur_start = s
            cur_end = s + k

    islands.append((cur_start, cur_end, human_seq[cur_start:cur_end]))
    return islands


def annotate_island(start: int, end: int, genes: list[dict[str, object]]) -> str:
    hits = []
    # Ensembl nutzt 1-basierte Koordinaten
    s1, e1 = start + 1, end
    for g in genes:
        gs = int(g["start"])
        ge = int(g["end"])
        if not (e1 < gs or s1 > ge):
            name = g.get("external_name") or g.get("id") or "unbekannt"
            biotype = g.get("biotype", "")
            hits.append(f"{name} ({biotype})")
    return ", ".join(hits) if hits else "Intergenisch / nicht-kodierend"


def null_model_test(human_seq: str, num_species: int, k: int = 20, trials: int = 50) -> int:
    """Prüft im Zufalls-Nullmodell, wie viele k-mere über `num_species` gemischte Genome geteilt werden."""
    bases = list(human_seq)
    shared_total = 0
    for _ in range(trials):
        common = set(extract_2bit_kmers("".join(random.sample(bases, len(bases))), k=k).keys())
        for _ in range(num_species - 1):
            shuffled = "".join(random.sample(bases, len(bases)))
            common &= set(extract_2bit_kmers(shuffled, k=k).keys())
            if not common:
                break
        shared_total += len(common)
    return shared_total


def render_islands_plot(
    human_len: int,
    islands: list[tuple[int, int, str]],
    genes: list[dict[str, object]],
    output_path: str = "primate_mt_conserved_islands.png",
) -> None:
    plt.style.use("dark_background")
    fig, ax = plt.subplots(figsize=(14, 4.5), dpi=180)
    fig.patch.set_facecolor("#0b0f17")
    ax.set_facecolor("#0b0f17")

    # Gen-Hintergrundband
    for g in genes:
        gs, ge = int(g["start"]), int(g["end"])
        biotype = str(g.get("biotype", ""))
        color = "#1e293b" if "protein" in biotype else ("#0f3b2e" if "rRNA" in biotype else "#312e81")
        ax.axvspan(gs, ge, ymin=0.1, ymax=0.45, color=color, alpha=0.8)

    # Ultra-konservierte Inseln als leuchtende Balken
    for start, end, _ in islands:
        length = end - start
        ax.bar(start, length, width=max(45, length), align="edge", color="#38bdf8", edgecolor="#e0f2fe", linewidth=0.6)

    ax.set_title(
        f"100 % ultra-konservierte DNA-Inseln über 10 Primaten-Arten (mind. 20 bp identisch, {len(islands)} Inseln)",
        fontsize=12,
        color="#e6edf7",
        pad=10,
    )
    ax.set_xlabel("Position im menschlichen Mitochondrien-Genom (bp) — unten: rRNA (grün), tRNA (violett), Proteine (grau)", color="#94a3b8")
    ax.set_ylabel("Insel-Länge (bp)", color="#94a3b8")
    ax.set_xlim(0, human_len)
    ax.tick_params(colors="#94a3b8")
    for spine in ax.spines.values():
        spine.set_edgecolor("#334155")

    plt.tight_layout()
    plt.savefig(output_path, facecolor=fig.get_facecolor(), dpi=180)
    plt.close(fig)


def main() -> None:
    k = 20
    genomes: dict[str, str] = {}
    for sp_id, label in SPECIES:
        genomes[sp_id] = fetch_species_mt(sp_id)

    genes = fetch_human_mt_genes()

    # 2-Bit-40-Bit-Schnittmenge über alle 10 Primaten-Arten
    human_kmers = extract_2bit_kmers(genomes["homo_sapiens"], k=k)
    common_keys = set(human_kmers.keys())
    for sp_id, _ in SPECIES[1:]:
        sp_kmers = extract_2bit_kmers(genomes[sp_id], k=k)
        common_keys &= set(sp_kmers.keys())

    human_starts = [pos for key in common_keys for pos in human_kmers[key]]
    islands = merge_positions_to_islands(genomes["homo_sapiens"], human_starts, k=k)

    # Null-Modell (Zufallskontrolle)
    null_hits = null_model_test(genomes["homo_sapiens"], len(SPECIES), k=k, trials=30)

    render_islands_plot(len(genomes["homo_sapiens"]), islands, genes)

    print(f"=== Wissenschaftlicher Multi-Arten-Durchlauf ({len(SPECIES)} Primaten, k={k}) ===")
    print(f"Gemeinsame 100%-identische {k}-mere über ALLE {len(SPECIES)} Arten: {len(common_keys)}")
    print(f"Null-Modell (30 Zufalls-Durchläufe mit gleicher Basenverteilung): {null_hits} Treffer")
    print(f"Zusammengefasste ultra-konservierte Inseln: {len(islands)}\n")

    for idx, (s, e, seq) in enumerate(sorted(islands, key=lambda x: -(x[1] - x[0])), start=1):
        ann = annotate_island(s, e, genes)
        print(f"  {idx:2d}. Pos {s+1:5d}..{e:5d} ({e-s:2d} bp) | Gen: {ann}")
        print(f"      Sequenz: {seq}")


if __name__ == "__main__":
    main()
