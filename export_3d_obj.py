"""Exportiert die 4-Zustands-Überlagerung (fib_0 vs fib_1) als echtes 3D-OBJ-Modell.

Geometrie:
- Großer Ring (Theta): Fibonacci-Index n = 0 .. N-1
- Kleiner Ring (Phi):   Bit-Position 0 .. BITS-1
- Höhe (Radius-Relief): 4-Zustand (0=VOID, 1=WELT A, 2=WELT B, 3=KOLLAPS)
"""

from __future__ import annotations

import math
from kompass_4d import fib_fast


def export_torus_obj(
    output_path: str = "fibonacci_4state_torus.obj",
    n_count: int = 120,
    bit_count: int = 48,
    major_r: float = 4.0,
    minor_r: float = 1.4,
    relief_step: float = 0.14,
) -> None:
    fibs = [fib_fast(i) for i in range(n_count + 1)]

    vertices: list[tuple[float, float, float]] = []
    faces: list[tuple[int, int, int, int]] = []

    # Für jedes (n, bit) einen Vertex auf dem Torus mit 4-Zustands-Reliefhöhe erzeugen
    for n in range(n_count):
        theta = (n / n_count) * 2.0 * math.pi
        cos_t = math.cos(theta)
        sin_t = math.sin(theta)
        fa = fibs[n]
        fb = fibs[n + 1]

        for b in range(bit_count):
            phi = (b / bit_count) * 2.0 * math.pi
            ba = (fa >> b) & 1
            bb = (fb >> b) & 1
            state = ba | (bb << 1)  # 0..3

            r_local = minor_r + state * relief_step
            x = (major_r + r_local * math.cos(phi)) * cos_t
            y = r_local * math.sin(phi)
            z = (major_r + r_local * math.cos(phi)) * sin_t
            vertices.append((x, y, z))

    # Geschlossene Quad-Flächen über den gesamten Torus verbinden
    for n in range(n_count):
        n_next = (n + 1) % n_count
        for b in range(bit_count):
            b_next = (b + 1) % bit_count
            v1 = n * bit_count + b + 1
            v2 = n_next * bit_count + b + 1
            v3 = n_next * bit_count + b_next + 1
            v4 = n * bit_count + b_next + 1
            faces.append((v1, v2, v3, v4))

    with open(output_path, "w", encoding="utf-8") as f:
        f.write("# 4-Zustands-Fibonacci-Torus (VOID / WELT A / WELT B / KOLLAPS)\n")
        f.write(f"# {len(vertices)} Vertices, {len(faces)} Quads\n")
        for x, y, z in vertices:
            f.write(f"v {x:.5f} {y:.5f} {z:.5f}\n")
        for v1, v2, v3, v4 in faces:
            f.write(f"f {v1} {v2} {v3} {v4}\n")

    print(f"3D-Objekt gespeichert: {output_path} ({len(vertices)} Punkte, {len(faces)} Flächen)")


if __name__ == "__main__":
    export_torus_obj()
