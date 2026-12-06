"""Echter 2-Bit-4-Zustands-Scanner auf menschlicher DNA (Ensembl GRCh38 MT-Genom).

Lädt das komplette menschliche Mitochondrien-Genom (16.569 Basenpaare) aus
der freien Ensembl-Datenbank, packt die 4 Basen (A=00, C=01, G=10, T=11)
in 64-Bit-Blöcke (32 Basen pro 64-Bit-Zahl), scannt biologische Motive
rein per Bit-Operationen und erzeugt eine 4-Farben-Heatmap.
"""

from __future__ import annotations

import os
import urllib.request

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

ENSEMBL_MT_URL = "https://rest.ensembl.org/sequence/region/human/MT:1..16569:1?content-type=text/plain"
CACHE_FILE = "human_mt_grch38.txt"

BASE_TO_2BIT = {"A": 0b00, "C": 0b01, "G": 0b10, "T": 0b11}
BIT2_TO_BASE = {0b00: "A", 0b01: "C", 0b10: "G", 0b11: "T"}


def fetch_human_mt_dna(cache_path: str = CACHE_FILE) -> str:
    """Lädt die menschliche MT-DNA von Ensembl (oder aus lokalem Cache)."""
    if os.path.exists(cache_path):
        with open(cache_path, "r", encoding="utf-8") as f:
            seq = f.read().strip().upper()
        if len(seq) == 16569:
            return seq

    req = urllib.request.Request(ENSEMBL_MT_URL, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=15) as resp:
        seq = resp.read().decode("utf-8").strip().upper()

    with open(cache_path, "w", encoding="utf-8") as f:
        f.write(seq)
    return seq


def pack_dna_2bit(seq: str) -> tuple[list[int], int, list[int]]:
    """Packt eine DNA-Sequenz in 64-Bit-Register (32 Basen pro Register) + N-Maske."""
    registers: list[int] = []
    n_positions: list[int] = []
    valid_len = 0
    reg = 0
    slot = 0

    for idx, ch in enumerate(seq):
        if ch not in BASE_TO_2BIT:
            n_positions.append(idx)
            code = 0b00
        else:
            code = BASE_TO_2BIT[ch]
        reg |= code << (slot * 2)
        slot += 1
        valid_len += 1
        if slot == 32:
            registers.append(reg)
            reg = 0
            slot = 0

    if slot > 0:
        registers.append(reg)

    return registers, valid_len, n_positions


def unpack_dna_2bit(registers: list[int], length: int, n_positions: list[int] | None = None) -> str:
    """Entpackt die 2-Bit-Register (inkl. N-Positionen) zurück in Basenbuchstaben."""
    n_set = set(n_positions or ())
    chars: list[str] = []
    for idx in range(length):
        if idx in n_set:
            chars.append("N")
            continue
        reg = registers[idx >> 5]
        slot = idx & 31
        code = (reg >> (slot * 2)) & 0b11
        chars.append(BIT2_TO_BASE[code])
    return "".join(chars)


def pack_motif_code(motif: str) -> tuple[int, int]:
    """Kodiert ein DNA-Motiv (z. B. 'ATG') als 2-Bit-Zahl + Bitmaske."""
    target = 0
    for idx, ch in enumerate(motif):
        target |= BASE_TO_2BIT[ch] << (idx * 2)
    mask = (1 << (len(motif) * 2)) - 1
    return target, mask


def scan_motif_bitwise(registers: list[int], length: int, motif: str) -> list[int]:
    """Findet alle Positionen eines Motivs rein über 2-Bit-Bitshifts und Masken."""
    target, mask = pack_motif_code(motif)
    k = len(motif)
    hits: list[int] = []

    window = 0
    for idx in range(length):
        reg = registers[idx >> 5]
        code = (reg >> ((idx & 31) * 2)) & 0b11
        # Schiebe neue 2-Bit-Base links ein (höchste Position)
        window = ((window >> 2) | (code << ((k - 1) * 2))) & mask
        if idx >= k - 1 and window == target:
            hits.append(idx - k + 1)

    return hits


def render_dna_heatmap(
    registers: list[int],
    length: int,
    atg_hits: list[int],
    output_path: str = "human_mt_dna_2bit.png",
) -> None:
    """Erstellt eine 4-Farben-Heatmap des kompletten Genoms + ATG-Dichte."""
    cols = 128
    rows = (length + cols - 1) // cols
    grid = np.zeros((rows, cols), dtype=np.uint8)

    base_counts = [0, 0, 0, 0]
    for idx in range(length):
        code = (registers[idx >> 5] >> ((idx & 31) * 2)) & 0b11
        grid[idx // cols, idx % cols] = code
        base_counts[code] += 1

    plt.style.use("dark_background")
    fig, (ax1, ax2) = plt.subplots(
        2, 1, figsize=(14, 9), dpi=180, gridspec_kw={"height_ratios": [3.2, 1]}
    )
    fig.patch.set_facecolor("#0b0f17")

    cmap = ListedColormap(["#38bdf8", "#10b981", "#f59e0b", "#f43f5e"])
    ax1.imshow(grid, cmap=cmap, aspect="auto", interpolation="nearest", vmin=0, vmax=3)
    ax1.set_title(
        f"Menschliches Mitochondrien-Genom (GRCh38 MT, {length:,} Basenpaare) im 2-Bit-4-Zustands-Raster",
        fontsize=12,
        pad=10,
        color="#e6edf7",
    )
    ax1.set_xlabel("Position im Block (0..127)", color="#94a3b8")
    ax1.set_ylabel("Zeile (je 128 Basen)", color="#94a3b8")

    legend_elements = [
        Patch(facecolor="#38bdf8", label=f"00 A ({base_counts[0]:,})"),
        Patch(facecolor="#10b981", label=f"01 C ({base_counts[1]:,})"),
        Patch(facecolor="#f59e0b", label=f"10 G ({base_counts[2]:,})"),
        Patch(facecolor="#f43f5e", label=f"11 T ({base_counts[3]:,})"),
    ]
    ax1.legend(
        handles=legend_elements,
        loc="upper right",
        ncol=4,
        facecolor="#0e1420",
        edgecolor="#334155",
        fontsize=9,
    )

    # Untere Kurve: ATG-Startcodons pro 250-Basen-Fenster
    bin_size = 250
    bins = np.arange(0, length + bin_size, bin_size)
    hist, _ = np.histogram(atg_hits, bins=bins)
    ax2.bar(bins[:-1], hist, width=bin_size * 0.85, align="edge", color="#38bdf8", alpha=0.85)
    ax2.set_title(f"Bitwise gescannte 'ATG'-Startcodons entlang der Sequenz (Gesamt: {len(atg_hits)} Treffer)", fontsize=11, color="#e6edf7")
    ax2.set_xlabel("Genom-Position (Basenpaare)", color="#94a3b8")
    ax2.set_ylabel("ATG / 250 bp", color="#94a3b8")
    ax2.set_xlim(0, length)

    for ax in (ax1, ax2):
        ax.set_facecolor("#0b0f17")
        ax.tick_params(colors="#94a3b8")
        for spine in ax.spines.values():
            spine.set_edgecolor("#334155")

    plt.tight_layout()
    plt.savefig(output_path, facecolor=fig.get_facecolor(), dpi=180)
    plt.close(fig)


def main() -> None:
    seq = fetch_human_mt_dna()
    registers, length, n_positions = pack_dna_2bit(seq)
    roundtrip_ok = unpack_dna_2bit(registers, length, n_positions) == seq

    raw_bytes = len(seq)
    packed_bytes = (length * 2 + 7) // 8

    atg_hits = scan_motif_bitwise(registers, length, "ATG")
    cg_hits = scan_motif_bitwise(registers, length, "CG")
    tata_hits = scan_motif_bitwise(registers, length, "TATA")

    render_dna_heatmap(registers, length, atg_hits)

    print("=== Echte Menschliche DNA im 2-Bit-4-Zustands-System ===")
    print(f"Quelle: Ensembl GRCh38 (Homo sapiens Mitochondrien-Genom MT)")
    print(f"Länge: {length:,} Basenpaare | Verlustfreier Rücktest: {roundtrip_ok}")
    print(f"Speicher: {raw_bytes:,} Bytes (ASCII) -> {packed_bytes:,} Bytes (2-Bit) in {len(registers)} 64-Bit-Registern (4x kompakter)")
    print(f"Bitwise Motiv-Scan:")
    print(f"  - 'ATG' (Startcodon):  {len(atg_hits)} Treffer (erste 5 bei Position: {atg_hits[:5]})")
    print(f"  - 'CG'  (CpG-Dinukl.): {len(cg_hits)} Treffer")
    print(f"  - 'TATA'-Motive:       {len(tata_hits)} Treffer")
    print("Heatmap gespeichert: human_mt_dna_2bit.png")


if __name__ == "__main__":
    main()
