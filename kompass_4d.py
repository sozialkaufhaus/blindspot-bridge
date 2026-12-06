"""Kompass-Geometrie, Eintrittskarten-Regel & 4D-Navigation auf dem 4-Zustands-Register.

Verbindet drei Bausteine:
1. Einspeisen echter fib_0 / fib_1 Werte ins 2-Bit-4-Zustands-Register (fib_4_state.py).
2. Eintrittskarten-Regel (Rank of Apparition) & Pisano-Kompassrosen (0..360 Grad).
3. 4-Kompass-Navigationsmodell (4-Torus): 3 Raum-/Primzahl-Kompasse + 4. Kompass
   als Zustands-/Ebenenwechsel am selben Punkt (0/90/180/270 Grad).
"""

from __future__ import annotations

from fib_4_state import (
    KOLLAPS,
    MAX_CELLS_64BIT,
    VOID,
    WELT_A,
    WELT_B,
    format_register,
    get_cell,
    pack_cells,
    run_cascade,
    set_cell,
)


def fib_fast(n: int) -> int:
    """Berechnet fib_0(n) exakt via Fast-Doubling in O(log n)."""
    def _doubling(k: int) -> tuple[int, int]:
        if k == 0:
            return (0, 1)
        a, b = _doubling(k >> 1)
        c = a * ((b << 1) - a)
        d = a * a + b * b
        if k & 1:
            return (d, c + d)
        return (c, d)

    return _doubling(n)[0]


def fib_mod(n: int, mod: int) -> int:
    """Berechnet fib_0(n) mod `mod` in O(log n) ohne riesige Zahlen im RAM."""
    if mod == 1:
        return 0

    def _doubling_mod(k: int) -> tuple[int, int]:
        if k == 0:
            return (0, 1)
        a, b = _doubling_mod(k >> 1)
        c = (a * ((2 * b - a) % mod)) % mod
        d = (a * a + b * b) % mod
        if k & 1:
            return (d, (c + d) % mod)
        return (c, d)

    return _doubling_mod(n)[0]


def rank_of_apparition(p: int, max_steps: int = 10000) -> int | None:
    """Eintrittskarten-Regel: kleinster Index k >= 1, sodass p | fib_0(k)."""
    a, b = 0, 1
    for k in range(1, max_steps + 1):
        a, b = b, (a + b) % p
        if a == 0:
            return k
    return None


def pisano_period(mod: int, max_steps: int = 50000) -> int | None:
    """Berechnet den Kompass-Umfang (Pisano-Periode) für Modulo `mod`."""
    if mod <= 1:
        return 1
    a, b = 0, 1
    for step in range(1, max_steps + 1):
        a, b = b, (a + b) % mod
        if a == 0 and b == 1:
            return step
    return None


def compass_angle(value_mod: int, mod: int) -> float:
    """Wandelt einen modularen Rest in einen 360-Grad-Kompasswinkel um."""
    return (value_mod / mod) * 360.0


def encode_fib_pair_to_4state(n: int, width: int = 16) -> int:
    """Speist die unteren `width` Bits von fib_0(n) und fib_1(n) ins 4-Zustands-Register."""
    if width > MAX_CELLS_64BIT:
        raise ValueError(f"Maximal {MAX_CELLS_64BIT} Zellen im 64-Bit-Register")
    f_a = fib_fast(n)
    f_b = fib_fast(n + 1)  # fib_1(n) = fib_0(n + 1)

    states: list[int] = []
    for bit in range(width):
        a_bit = (f_a >> bit) & 1
        b_bit = (f_b >> bit) & 1
        if a_bit == 0 and b_bit == 0:
            states.append(VOID)
        elif a_bit == 1 and b_bit == 0:
            states.append(WELT_A)
        elif a_bit == 0 and b_bit == 1:
            states.append(WELT_B)
        else:
            states.append(KOLLAPS)
    return pack_cells(states)


def cell_state_to_4d_angle(state: int) -> float:
    """Ordnet einem 4-Zustands-Wert einen 4D-Kompasswinkel (0/90/180/270 Grad) zu."""
    return state * 90.0


def four_compass_coordinates(
    n: int,
    primes: tuple[int, int, int] = (3, 5, 7),
    cell_index: int = 0,
) -> dict[str, object]:
    """Berechnet die 4-Kompass-Position (3D-Primzahl-Torus + 4. Zustands-Kompass) bei Index `n`."""
    reg = encode_fib_pair_to_4state(n, width=16)
    cell_state = get_cell(reg, cell_index)

    torus_angles = {}
    for p in primes:
        rem = fib_mod(n, p)
        torus_angles[p] = {
            "rest": rem,
            "winkel": compass_angle(rem, p),
            "norden_treffer": rem == 0,
        }

    return {
        "index_n": n,
        "register": reg,
        "kompasse_xyz": torus_angles,
        "kompass_4d_zelle": cell_index,
        "kompass_4d_zustand": cell_state,
        "kompass_4d_winkel": cell_state_to_4d_angle(cell_state),
    }


def rotate_4d_state_at_spot(register: int, cell_index: int, quarter_turns: int = 1) -> int:
    """Dreht am selben Ort (Zelle `cell_index`) nur den 4. Kompass um k*90 Grad."""
    current = get_cell(register, cell_index)
    rotated = (current + quarter_turns) & 0b11
    return set_cell(register, cell_index, rotated)


def check_level_tickets(start_n: int, test_primes: tuple[int, ...] = (2, 3, 5, 7, 11, 13)) -> None:
    """Prüft für Ebene 1..3 per Kompass/Eintrittskarte, ob ein Primteiler auf Norden (0 Grad) landet."""
    print(f"\n=== Ebenen-Check ab Startzahl n = {start_n} (Kompass-Norden = teilbar) ===")
    idx = start_n
    for level in range(1, 4):
        hits = []
        for p in test_primes:
            rem = fib_mod(idx, p)
            if rem == 0:
                hits.append(f"p={p} (0.0°)")
        status = "TREFFER -> zusammengesetzt: " + ", ".join(hits) if hits else "kein Treffer in Test-Kompassen"
        print(f"  Ebene {level} (Index {idx}): {status}")
        if level < 3:
            idx = fib_fast(idx)


def run_demo() -> None:
    print("=== 1. Eintrittskarten-Regel & Pisano-Kompasse ===")
    for p in (2, 3, 5, 7, 11, 13):
        ticket = rank_of_apparition(p)
        period = pisano_period(p)
        print(f"  Primzahl p={p:2d} | Eintrittskarte k={ticket:2d} | Kompass-Umfang (Pisano)={period:2d}")

    print("\n=== 2. Echte fib_0 / fib_1 Einspeisung ins 4-Zustands-Register (n=10: 55 vs 89) ===")
    width = 10
    reg_10 = encode_fib_pair_to_4state(10, width=width)
    print("  Roh-Überlagerung (n=10): ", format_register(reg_10, width=width))
    history = run_cascade(reg_10, width=width)
    for step, r in enumerate(history[1:], start=1):
        print(f"  Kollaps-Takt {step:2d}:         ", format_register(r, width=width))

    print("\n=== 3. 4-Kompass-Navigationsmodell (3D-Torus + 4. Dimension) ===")
    for n in (10, 11, 12):
        coords = four_compass_coordinates(n, primes=(3, 5, 7), cell_index=0)
        xyz = coords["kompasse_xyz"]
        xyz_str = " | ".join(
            f"p={p}: {info['winkel']:6.1f}° (Rest {info['rest']})"
            for p, info in xyz.items()
        )
        print(
            f"  n={n:2d} -> Torus [{xyz_str}] || 4D-Kompass (Zelle 0): "
            f"{coords['kompass_4d_winkel']:5.1f}° (Zustand {coords['kompass_4d_zustand']})"
        )

    print("\n=== 4. Bewegung in der 4. Dimension am selben Ort (n=11, Zelle 0) ===")
    reg_11 = encode_fib_pair_to_4state(11, width=8)
    print("  Start (0°/90°/180°/270°-Basis):", format_register(reg_11, width=8))
    cur = reg_11
    for turn in range(1, 5):
        cur = rotate_4d_state_at_spot(cur, cell_index=0, quarter_turns=1)
        angle = cell_state_to_4d_angle(get_cell(cur, 0))
        print(f"  +{turn * 90:3d}° Drehung in 4D (Zelle 0={angle:5.1f}°):", format_register(cur, width=8))

    check_level_tickets(10)
    check_level_tickets(11)


if __name__ == "__main__":
    run_demo()
