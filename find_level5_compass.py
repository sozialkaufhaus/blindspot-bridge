"""Gezielter Jäger für prim-kompatible Ebene-5-Kompasse (p > 12.000).

Sucht Primzahlen p, deren Pisano-Turm [p, pi(p), ..., pi^4(p)] mindestens einen
Rest r mit ggT(r, pi^4(p)) == 1 besitzt, bei dem:
- E1..E4 != 0 (mod p)
- E5 == 0 (mod p)
und prüft anschließend die kleinste prime Startzahl n = r + k * pi^4(p),
ob sie auch alle kleineren Kompasse überlebt.
"""

from __future__ import annotations

import math
import time
from functools import lru_cache

from kompass_4d import fib_mod
from level5_sieve import build_pisano_tower, first_n_primes, is_prime_small

fib_m = lru_cache(maxsize=None)(fib_mod)


def hunt_level5_compasses(p_start: int = 12000, p_end: int = 40000, max_hits: int = 5) -> None:
    t0 = time.time()
    all_primes = first_n_primes(p_end)
    search_primes = [p for p in all_primes if p > p_start]
    print(f"Durchsuche {len(search_primes)} Primzahl-Kompasse ({p_start}..{p_end}) nach prim-kompatiblen E5-Treffern...")

    found: list[tuple[int, int, list[int]]] = []
    for p in search_primes:
        tower = build_pisano_tower(p, max_level=5)
        t4 = tower[4]
        # Nur Reste r prüfen, die teilerfremd zu t4 sind (damit n prim sein kann)
        for r in range(1, t4):
            if math.gcd(r, t4) != 1:
                continue

            # E5 berechnen
            v = r
            for d in range(4, -1, -1):
                v = fib_m(v, tower[d])
            if v != 0:
                continue

            # Prüfen, ob E1..E4 != 0 (mod p)
            early = False
            for lvl in range(1, 5):
                val = r % tower[lvl - 1] if lvl > 1 else r
                for d in range(lvl - 1, -1, -1):
                    val = fib_m(val, tower[d])
                if val == 0:
                    early = True
                    break
            if not early:
                found.append((p, r, tower))
                print(f"  TREFFER Kompass p={p} | Rest r={r} (mod {t4}) | Turm={tower}")
                break

        if len(found) >= max_hits:
            break

    print(f"Kompass-Suche fertig in {time.time() - t0:.2f}s | Gefunden: {len(found)}")

    if not found:
        print("Im Bereich noch kein prim-kompatibler E5-Kompass gefunden.")
        return

    # Für den ersten gefundenen Kompass eine passende prime Startzahl n suchen,
    # die durch kleinere Kompasse bis 2000 auf E1..E4 durchkommt
    small_primes = first_n_primes(2000)
    small_towers = [(sp, build_pisano_tower(sp, max_level=5)) for sp in small_primes]

    for p, r, tower in found:
        t4 = tower[4]
        checked = 0
        for k in range(0, 500):
            n = r + k * t4
            if n < 2 or not is_prime_small(n):
                continue
            checked += 1
            blocked = False
            for sp, st in small_towers:
                for lvl in range(1, 5):
                    val = n % st[lvl - 1] if lvl > 1 else n
                    for d in range(lvl - 1, -1, -1):
                        val = fib_m(val, st[d])
                    if val == 0:
                        blocked = True
                        break
                if blocked:
                    break
            if not blocked:
                print(
                    f"\n>>> ECHTER EBENE-5-KANDIDAT GEFUNDEN: n = {n} "
                    f"(überlebt alle Kompasse <= 2000 auf E1..E4, gestoppt auf E5 von p = {p})!"
                )
                break
            if checked >= 30:
                break


if __name__ == "__main__":
    hunt_level5_compasses()
