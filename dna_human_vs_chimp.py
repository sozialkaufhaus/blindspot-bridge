"""Mensch vs. Schimpanse (Mitochondrien-Genom MT) im 2-Bit-4-Zustands-Vergleich.

1. Lädt die echte Schimpansen-MT-DNA (Pan troglodytes) von Ensembl.
2. Findet per 2-Bit-Motiv-Scan die zirkuläre Ring-Verschiebung gegenüber der
   menschlichen MT-DNA (GRCh38).
3. Vergleicht beide Genome im 4-Zustands-System:
   - 0 = Identisch
   - 1 = Nur Mensch (Insertion)
   - 2 = Nur Schimpanse (Insertion)
   - 3 = Punktmutation (Basen-Austausch)
4. Speichert eine 4-Farben-Mutations-Heatmap (human_vs_chimp_mt.png).
"""

from __future__ import annotations

import difflib
import os
import urllib.request

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

from dna_2bit_scanner import fetch_human_mt_dna, pack_dna_2bit, scan_motif_bitwise

ENSEMBL_CHIMP_URL = (
    "https://rest.ensembl.org/sequence/region/pan_troglodytes/MT:1..16600:1?content-type=text/plain"
)
CHIMP_CACHE = "chimp_mt.txt"


def fetch_chimp_mt_dna(cache_path: str = CHIMP_CACHE) -> str:
    if os.path.exists(cache_path):
        with open(cache_path, "r", encoding="utf-8") as f:
            seq = f.read().strip().upper()
        if len(seq) > 16000:
            return seq

    req = urllib.request.Request(ENSEMBL_CHIMP_URL, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=15) as resp:
        seq = resp.read().decode("utf-8").strip().upper()

    with open(cache_path, "w", encoding="utf-8") as f:
        f.write(seq)
    return seq


def xor_window_example(seq_a: str, seq_b: str) -> tuple[int, int, int]:
    """Zeigt einen direkten 2-Bit-XOR-Vergleich auf einem 32-Basen-Register."""
    reg_a, _, _ = pack_dna_2bit(seq_a[:32])
    reg_b, _, _ = pack_dna_2bit(seq_b[:32])
    xor_val = reg_a[0] ^ reg_b[0]
    diffs = sum(1 for i in range(32) if ((xor_val >> (i * 2)) & 0b11) != 0)
    return reg_a[0], reg_b[0], diffs


def align_4state(human_rot: str, chimp: str) -> tuple[list[int], dict[str, int]]:
    """Erzeugt die 4-Zustands-Differenzspur über beide Genome."""
    sm = difflib.SequenceMatcher(None, human_rot, chimp, autojunk=False)
    states: list[int] = []
    counts = {"identisch": 0, "nur_mensch": 0, "nur_schimpanse": 0, "mutation": 0}

    for tag, i1, i2, j1, j2 in sm.get_opcodes():
        if tag == "equal":
            n = i2 - i1
            states.extend([0] * n)
            counts["identisch"] += n
        elif tag == "delete":
            n = i2 - i1
            states.extend([1] * n)
            counts["nur_mensch"] += n
        elif tag == "insert":
            n = j2 - j1
            states.extend([2] * n)
            counts["nur_schimpanse"] += n
        elif tag == "replace":
            len_h = i2 - i1
            len_c = j2 - j1
            common = min(len_h, len_c)
            for k in range(common):
                if human_rot[i1 + k] == chimp[j1 + k]:
                    states.append(0)
                    counts["identisch"] += 1
                else:
                    states.append(3)
                    counts["mutation"] += 1
            if len_h > common:
                extra = len_h - common
                states.extend([1] * extra)
                counts["nur_mensch"] += extra
            if len_c > common:
                extra = len_c - common
                states.extend([2] * extra)
                counts["nur_schimpanse"] += extra

    return states, counts


def render_comparison(
    states: list[int],
    counts: dict[str, int],
    output_path: str = "human_vs_chimp_mt.png",
) -> None:
    cols = 128
    length = len(states)
    rows = (length + cols - 1) // cols
    grid = np.zeros((rows, cols), dtype=np.uint8)
    for idx, s in enumerate(states):
        grid[idx // cols, idx % cols] = s

    plt.style.use("dark_background")
    fig, (ax1, ax2) = plt.subplots(
        2, 1, figsize=(14, 9), dpi=180, gridspec_kw={"height_ratios": [3.2, 1]}
    )
    fig.patch.set_facecolor("#0b0f17")

    # 0=Identisch (dunkel), 1=Nur Mensch (cyan), 2=Nur Schimpanse (gold), 3=Mutation (rot)
    cmap = ListedColormap(["#111827", "#38bdf8", "#f59e0b", "#f43f5e"])
    ax1.imshow(grid, cmap=cmap, aspect="auto", interpolation="nearest", vmin=0, vmax=3)
    ax1.set_title(
        "Mensch vs. Schimpanse (Mitochondrien-Genom MT) im 4-Zustands-Abgleich",
        fontsize=12,
        pad=10,
        color="#e6edf7",
    )
    ax1.set_xlabel("Position im Block (0..127)", color="#94a3b8")
    ax1.set_ylabel("Zeile (je 128 Positionen)", color="#94a3b8")

    legend_elements = [
        Patch(facecolor="#111827", edgecolor="#475569", label=f"0 Identisch ({counts['identisch']:,})"),
        Patch(facecolor="#38bdf8", label=f"1 Nur Mensch ({counts['nur_mensch']:,})"),
        Patch(facecolor="#f59e0b", label=f"2 Nur Schimpanse ({counts['nur_schimpanse']:,})"),
        Patch(facecolor="#f43f5e", label=f"3 Punktmutation ({counts['mutation']:,})"),
    ]
    ax1.legend(
        handles=legend_elements,
        loc="upper right",
        ncol=4,
        facecolor="#0e1420",
        edgecolor="#334155",
        fontsize=9,
    )

    # Mutationsdichte pro 250-Basen-Fenster
    mut_pos = [idx for idx, s in enumerate(states) if s != 0]
    bins = np.arange(0, length + 250, 250)
    hist, _ = np.histogram(mut_pos, bins=bins)
    ax2.bar(bins[:-1], hist, width=215, align="edge", color="#f43f5e", alpha=0.85)
    ax2.set_title("Abweichungen (Mutationen + Indels) je 250 Basenpaare", fontsize=11, color="#e6edf7")
    ax2.set_xlabel("Ausgerichtete Genom-Position", color="#94a3b8")
    ax2.set_ylabel("Abweichungen", color="#94a3b8")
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
    human = fetch_human_mt_dna()
    chimp = fetch_chimp_mt_dna()

    # 2-Bit-Seed-Scan: Finde die zirkuläre Ring-Verschiebung anhand der ersten 16 Basen des Schimpansen
    h_regs, h_len, _ = pack_dna_2bit(human)
    seed = chimp[:16]
    offsets = scan_motif_bitwise(h_regs, h_len, seed)
    shift = offsets[0] if offsets else 0
    human_rot = human[shift:] + human[:shift]

    reg_h0, reg_c0, xor_diffs = xor_window_example(human_rot, chimp)
    states, counts = align_4state(human_rot, chimp)
    total = len(states)
    similarity = (counts["identisch"] / total) * 100.0

    render_comparison(states, counts)

    print("=== Mensch vs. Schimpanse (MT-Genom) ===")
    print(f"Mensch: {len(human):,} bp | Schimpanse: {len(chimp):,} bp")
    print(f"2-Bit-Ring-Versatz gefunden bei Position: {shift} bp")
    print(f"Erstes 32-bp-Register per 2-Bit-XOR: {xor_diffs} Abweichungen (von 32 Basen)")
    print(f"Gesamt-Abgleich ({total:,} Positionen):")
    print(f"  - Identisch (0):       {counts['identisch']:,} ({similarity:.2f} %)")
    print(f"  - Punktmutation (3):   {counts['mutation']:,}")
    print(f"  - Nur Mensch (1):      {counts['nur_mensch']:,}")
    print(f"  - Nur Schimpanse (2):  {counts['nur_schimpanse']:,}")
    print("Grafik gespeichert: human_vs_chimp_mt.png")


if __name__ == "__main__":
    main()
