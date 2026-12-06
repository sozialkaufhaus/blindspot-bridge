"""Echtes Ebene-5-Kandidaten-Sieb mit Pisano-Staffelstab-Kompassen.

Berechnet F^(L)(n) mod p für Ebene L = 1..5 ohne riesige Zahlen im RAM,
indem jede Ebene über den Turm aus iterierten Pisano-Perioden
[p, pi(p), pi(pi(p)), ...] heruntergebrochen wird.
"""

from __future__ import annotations

import math
from kompass_4d import fib_fast, fib_mod


def is_prime_small(n: int) -> bool:
    if n < 2:
        return False
    if n in (2, 3):
        return True
    if n % 2 == 0 or n % 3 == 0:
        return False
    d = 5
    while d * d <= n:
        if n % d == 0 or n % (d + 2) == 0:
            return False
        d += 6
    return True


def first_n_primes(limit: int = 100) -> list[int]:
    return [x for x in range(2, limit + 1) if is_prime_small(x)]


def pisano_prime_power(p: int, e: int) -> int:
    """Pisano-Periode für p^e."""
    mod = p ** e
    a, b = 0, 1
    limit = mod * 6 + 10
    for step in range(1, limit):
        a, b = b, (a + b) % mod
        if a == 0 and b == 1:
            return step
    raise RuntimeError(f"Pisano-Periode für {p}^{e} nicht im Limit gefunden")


def pisano_fast(m: int) -> int:
    """Berechnet pi(m) über Primfaktorzerlegung von m."""
    if m <= 1:
        return 1
    res = 1
    temp = m
    d = 2
    while d * d <= temp:
        if temp % d == 0:
            e = 0
            while temp % d == 0:
                temp //= d
                e += 1
            res = math.lcm(res, pisano_prime_power(d, e))
        d += 1 if d == 2 else 2
    if temp > 1:
        res = math.lcm(res, pisano_prime_power(temp, 1))
    return res


def build_pisano_tower(p: int, max_level: int = 5) -> list[int]:
    """Erstellt den Staffelstab-Turm [p, pi(p), pi(pi(p)), ...] für max_level Ebenen."""
    tower = [p]
    for _ in range(max_level - 1):
        tower.append(pisano_fast(tower[-1]))
    return tower


def iterated_fib_mod(n: int, level: int, tower: list[int]) -> int:
    """Berechnet F^(level)(n) mod tower[0] über den Pisano-Turm in O(log n)."""
    # Staffelstab von oben (tower[level-1]) nach unten (tower[0]) durchreichen
    val = n % tower[level - 1] if level - 1 > 0 else n
    for depth in range(level - 1, -1, -1):
        mod = tower[depth]
        val = fib_mod(val, mod)
    return val


def exact_small_fib_tower(n: int, level: int) -> int | None:
    """Gibt F^(level)(n) exakt zurück, falls der Index klein genug ist (<= 200)."""
    cur = n
    for _ in range(level):
        if cur > 200:
            return None
        cur = fib_fast(cur)
    return cur


def evaluate_candidate(
    n: int,
    towers: dict[int, list[int]],
    max_level: int = 5,
) -> tuple[int, tuple[int, int] | None]:
    """Prüft Startzahl n von Ebene 1 bis max_level gegen alle Primzahl-Kompasse.

    Rückgabe:
        (höchste_überlebte_ebene, (stopp_ebene, stopp_primzahl) oder None)
    """
    highest_clear = 0
    for level in range(1, max_level + 1):
        exact_val = exact_small_fib_tower(n, level)
        for p, tower in towers.items():
            # Wenn F^(level)(n) exakt gleich p ist, ist es selbst die Primzahl p!
            if exact_val is not None and exact_val == p:
                continue
            rem = iterated_fib_mod(n, level, tower)
            if rem == 0:
                return highest_clear, (level, p)
        highest_clear = level
    return highest_clear, None


def run_sieve(max_candidate: int = 500, prime_limit: int = 2000, max_level: int = 5) -> None:
    test_primes = first_n_primes(prime_limit)
    towers = {p: build_pisano_tower(p, max_level=max_level) for p in test_primes}

    print(f"=== Ebene-5-Kandidaten-Sieb (Kandidaten n <= {max_candidate}, {len(test_primes)} Kompasse bis p={test_primes[-1]}) ===\n")
    print("Beispiel-Staffelstab-Türme [p, pi(p), pi^2(p), pi^3(p), pi^4(p)]:")
    for p in (2, 3, 5, 7, 11, 13, 17, 19):
        if p in towers:
            print(f"  p={p:2d}: {towers[p]}")

    print("\nDetail-Check für bekannte Startwerte (n = 4, 5, 7, 11, 13):")
    for n in (4, 5, 7, 11, 13):
        survived, stopped = evaluate_candidate(n, towers, max_level=max_level)
        if stopped is None:
            print(f"  n={n:2d}: Überlebt ALLE {max_level} Ebenen gegen alle {len(test_primes)} Kompasse!")
        else:
            lvl, p = stopped
            print(f"  n={n:2d}: Überlebt bis Ebene {survived} | Gestoppt auf Ebene {lvl} von Kompass p={p} (0°)")

    # Nur prime Startindizes (plus n=4) können auf Ebene 1 eine Fibonacci-Primzahl liefern
    candidates = [4] + first_n_primes(max_candidate)
    survivors_by_level: dict[int, list[int]] = {lvl: [] for lvl in range(max_level + 1)}

    for n in candidates:
        survived, _ = evaluate_candidate(n, towers, max_level=max_level)
        survivors_by_level[survived].append(n)

    print(f"\n=== Ergebnis über {len(candidates)} prime Startkandidaten (n <= {max_candidate}) ===")
    for lvl in range(max_level + 1):
        items = survivors_by_level[lvl]
        preview = ", ".join(str(x) for x in items[:15])
        if len(items) > 15:
            preview += f", … (+{len(items) - 15} weitere)"
        print(f"  Stopp nach Ebene {lvl}: {len(items):3d} Kandidaten | {preview}")


if __name__ == "__main__":
    run_sieve()
