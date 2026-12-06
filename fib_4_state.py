"""4-Zustands-Logik (2-Bit-Architektur) mit Bit-Packing.

Zustände je 2-Bit-Zelle:
    0 (00) = VOID    (Leer / Zwischenraum)
    1 (01) = WELT_A  (fib_0-Spur)
    2 (10) = WELT_B  (fib_1-Spur / verschobene Welt)
    3 (11) = KOLLAPS (Kollision von Welt A + Welt B -> Übertrag nach links)

In einem 64-Bit-Register lassen sich 32 solcher 4-Zustands-Zellen
gleichzeitig speichern (Zelle 0 = niedrigste 2 Bits, Zelle 31 = höchste 2 Bits).
"""

from __future__ import annotations

VOID = 0b00
WELT_A = 0b01
WELT_B = 0b10
KOLLAPS = 0b11

STATE_NAMES = {
    VOID: "VOID (0)",
    WELT_A: "WELT_A (1)",
    WELT_B: "WELT_B (2)",
    KOLLAPS: "KOLLAPS (3)",
}

STATE_SYMBOLS = {
    VOID: ".",
    WELT_A: "A",
    WELT_B: "B",
    KOLLAPS: "X",
}

MAX_CELLS_64BIT = 32
MASK_64BIT = (1 << 64) - 1


def get_cell(register: int, index: int) -> int:
    """Liest den 2-Bit-Zustand (0..3) an Zellen-Position `index`."""
    if not 0 <= index < MAX_CELLS_64BIT:
        raise ValueError(f"Index {index} außerhalb von 0..{MAX_CELLS_64BIT - 1}")
    return (register >> (index * 2)) & 0b11


def set_cell(register: int, index: int, state: int) -> int:
    """Schreibt den 2-Bit-Zustand (0..3) an Zellen-Position `index`."""
    if not 0 <= index < MAX_CELLS_64BIT:
        raise ValueError(f"Index {index} außerhalb von 0..{MAX_CELLS_64BIT - 1}")
    if state not in STATE_NAMES:
        raise ValueError(f"Ungültiger Zustand {state}; erlaubt sind 0..3")
    shift = index * 2
    cleared = register & ~(0b11 << shift)
    return (cleared | (state << shift)) & MASK_64BIT


def pack_cells(states: list[int]) -> int:
    """Packt eine Liste von Zuständen (Index 0 = rechts) in ein 64-Bit-Register."""
    if len(states) > MAX_CELLS_64BIT:
        raise ValueError(f"Maximal {MAX_CELLS_64BIT} Zellen im 64-Bit-Register möglich")
    reg = 0
    for idx, state in enumerate(states):
        reg = set_cell(reg, idx, state)
    return reg


def unpack_cells(register: int, width: int = 12) -> list[int]:
    """Entpackt `width` Zellen (Index 0..width-1) aus dem Register."""
    return [get_cell(register, i) for i in range(width)]


def format_register(register: int, width: int = 12) -> str:
    """Formatiert ein Register lesbar (höchste Zelle links, Zelle 0 rechts)."""
    cells = unpack_cells(register, width)
    symbols = " ".join(STATE_SYMBOLS[c] for c in reversed(cells))
    bits = " ".join(f"{c:02b}" for c in reversed(cells))
    return f"[{symbols}]  |  2-Bit: {bits}  |  Int: {register}"


def combine_cell(state_a: int, state_b: int) -> int:
    """Kombiniert zwei Einzelzustände per 4-Zustands-Regel.

    - VOID + X      -> X
    - WELT_A + B    -> KOLLAPS (3)
    - gleiche Welt  -> KOLLAPS (3), da doppelte Besetzung überläuft
    """
    if state_a == VOID:
        return state_b
    if state_b == VOID:
        return state_a
    if (state_a == WELT_A and state_b == WELT_B) or (
        state_a == WELT_B and state_b == WELT_A
    ):
        return KOLLAPS
    return KOLLAPS


def combine_registers(reg_a: int, reg_b: int, width: int = 12) -> int:
    """Überlagert zwei 64-Bit-Register zellenweise (noch ohne Kollaps-Auflösung)."""
    result = 0
    for i in range(width):
        merged = combine_cell(get_cell(reg_a, i), get_cell(reg_b, i))
        result = set_cell(result, i, merged)
    return result


def collapse_step(register: int, width: int = 12) -> tuple[int, bool]:
    """Führt einen einzelnen, synchronen Kollaps-Takt aus.

    Jede Zelle mit Zustand KOLLAPS (3) fällt auf VOID (0) zurück und
    schiebt einen Übertrag (+1) in die nächsthöhere Zelle.
    Bei benachbarten Kollapsen bleibt der ankommende Übertrag erhalten.
    """
    next_reg = 0
    changed = False
    carry_in = 0

    for i in range(width):
        current = get_cell(register, i)
        if current == KOLLAPS:
            changed = True
            new_state = carry_in  # 0 (VOID) oder 1 (WELT_A), falls von rechts ein Übertrag kam
            carry_out = 1
        else:
            total = current + carry_in
            if total >= KOLLAPS:
                changed = True
                new_state = total - KOLLAPS
                carry_out = 1
            else:
                new_state = total
                carry_out = 0

        next_reg = set_cell(next_reg, i, new_state)
        carry_in = carry_out

    if carry_in and width < MAX_CELLS_64BIT:
        next_reg = set_cell(next_reg, width, carry_in)
        changed = True

    return next_reg, changed


def run_cascade(register: int, width: int = 12, max_steps: int = 64) -> list[int]:
    """Löst alle Kollapse schrittweise auf und gibt die Historie der Takte zurück."""
    history = [register]
    current = register
    for _ in range(max_steps):
        nxt, changed = collapse_step(current, width=width)
        if not changed:
            break
        history.append(nxt)
        current = nxt
    return history


def run_demo() -> None:
    """Zeigt Bit-Packing, Überlagerung von Welt A & B sowie den Kollaps-Takt."""
    width = 10
    # Beispiel: Zelle 0 ist rechts, Zelle 9 ist links
    reg_a = pack_cells([WELT_A, VOID, WELT_A, VOID, WELT_A, VOID, VOID, VOID, VOID, VOID])
    reg_b = pack_cells([WELT_B, VOID, VOID, WELT_B, WELT_B, VOID, VOID, VOID, VOID, VOID])

    print("=== 4-Zustands-Logik (2-Bit-Packing im 64-Bit-Register) ===")
    print("Legende: . = VOID (00) | A = WELT_A (01) | B = WELT_B (10) | X = KOLLAPS (11)\n")
    print("Welt A (fib_0): ", format_register(reg_a, width))
    print("Welt B (fib_1): ", format_register(reg_b, width))

    combined = combine_registers(reg_a, reg_b, width)
    print("\nÜberlagerung:   ", format_register(combined, width))

    history = run_cascade(combined, width=width)
    for step_idx, state_reg in enumerate(history[1:], start=1):
        print(f"Takt {step_idx:2d}:        ", format_register(state_reg, width))


if __name__ == "__main__":
    run_demo()
