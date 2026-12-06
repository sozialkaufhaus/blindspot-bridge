"""Erzeugt eine hochauflösende Binär- & 4-Zustands-Heatmap für fib_0(0..199) vs fib_1(0..199)."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

from kompass_4d import fib_fast


def build_grids(n_count: int = 200) -> tuple[np.ndarray, np.ndarray, int]:
    """Erstellt die Binär-Matrix (fib_0) und die 4-Zustands-Matrix (fib_0 vs fib_1)."""
    fibs = [fib_fast(i) for i in range(n_count + 1)]
    max_bits = max(fibs[-1].bit_length(), 1)

    binary_grid = np.zeros((n_count, max_bits), dtype=np.uint8)
    state_grid = np.zeros((n_count, max_bits), dtype=np.uint8)

    for n in range(n_count):
        fa = fibs[n]
        fb = fibs[n + 1]  # fib_1(n) = fib_0(n + 1)
        for bit in range(max_bits):
            col = max_bits - 1 - bit  # Bit 0 ganz rechts
            ba = (fa >> bit) & 1
            bb = (fb >> bit) & 1
            binary_grid[n, col] = ba
            state_grid[n, col] = ba | (bb << 1)  # 0=VOID, 1=A, 2=B, 3=KOLLAPS

    return binary_grid, state_grid, max_bits


def render_heatmap(output_path: str = "fibonacci_200_heatmap.png", n_count: int = 200) -> None:
    """Rendert beide Matrizen nebeneinander als hochauflösendes PNG."""
    binary_grid, state_grid, max_bits = build_grids(n_count=n_count)

    plt.style.use("dark_background")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 10), dpi=200)
    fig.patch.set_facecolor("#0b0f17")

    # Panel 1: Reines Binär-Muster von fib_0
    cmap_bin = ListedColormap(["#111827", "#38bdf8"])
    ax1.imshow(binary_grid, cmap=cmap_bin, aspect="auto", interpolation="nearest")
    ax1.set_title("1. Binär-Muster fib_0(0..199)\n(Links: φ-Wachstum | Rechts: 0er-Taktwerk)", fontsize=12, pad=10, color="#e6edf7")
    ax1.set_xlabel("Bit-Position (links = höchstes Bit, rechts = Bit 0 / 2⁰)", color="#94a3b8")
    ax1.set_ylabel("Fibonacci-Index n", color="#94a3b8")
    ax1.set_xticks([0, max_bits // 2, max_bits - 1])
    ax1.set_xticklabels([f"Bit {max_bits - 1}", f"Bit {max_bits // 2}", "Bit 0"])

    # Panel 2: 4-Zustands-Überlagerung fib_0 vs fib_1
    cmap_4 = ListedColormap(["#111827", "#38bdf8", "#f59e0b", "#f43f5e"])
    ax2.imshow(state_grid, cmap=cmap_4, aspect="auto", interpolation="nearest", vmin=0, vmax=3)
    ax2.set_title("2. 4-Zustands-Überlagerung (fib_0 vs fib_1)\n(VOID, WELT A, WELT B, KOLLAPS)", fontsize=12, pad=10, color="#e6edf7")
    ax2.set_xlabel("Bit-Position (links = höchstes Bit, rechts = Bit 0 / 2⁰)", color="#94a3b8")
    ax2.set_xticks([0, max_bits // 2, max_bits - 1])
    ax2.set_xticklabels([f"Bit {max_bits - 1}", f"Bit {max_bits // 2}", "Bit 0"])

    legend_elements = [
        Patch(facecolor="#111827", edgecolor="#475569", label="0 (00) VOID"),
        Patch(facecolor="#38bdf8", label="1 (01) WELT A (fib_0)"),
        Patch(facecolor="#f59e0b", label="2 (10) WELT B (fib_1)"),
        Patch(facecolor="#f43f5e", label="3 (11) KOLLAPS"),
    ]
    ax2.legend(
        handles=legend_elements,
        loc="lower left",
        facecolor="#0e1420",
        edgecolor="#334155",
        fontsize=9,
    )

    for ax in (ax1, ax2):
        ax.set_facecolor("#0b0f17")
        ax.tick_params(colors="#94a3b8")
        for spine in ax.spines.values():
            spine.set_edgecolor("#334155")

    plt.tight_layout()
    plt.savefig(output_path, facecolor=fig.get_facecolor(), dpi=200)
    plt.close(fig)
    print(f"Heatmap gespeichert: {output_path} ({n_count} Zeilen x {max_bits} Bits)")


if __name__ == "__main__":
    render_heatmap()
