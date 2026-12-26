"""Benchmark tables for lowautocorr-lab.  Run: python3 -m benchmarks.bench"""

import math
import random
import time
from fractions import Fraction

from lowautocorr.core import (
    BARKER13, anneal, autocorrelations, branch_and_bound, census_minima,
    census_optima, census_residues_mod8, census_sidelobe, energy,
    energy_residues_mod8, first_improvement, legendre_sequence,
    local_minima_census, merit_factor, parity_lower_bound, random_moments,
    rudin_shapiro, runs,
)

KNOWN_MINIMA = {}


def table1_census():
    print("== 1. Census minima N=2..20 (a0=+1 fixed) ==")
    print(f"{'N':>3} {'Emin':>5} {'#opt':>5} {'merit':>7} {'parLB':>5} {'Emin/LB':>8}")
    for n in range(2, 21):
        e_min, count, _ = census_minima(n)
        KNOWN_MINIMA[n] = e_min
        print(f"{n:>3} {e_min:>5} {count:>5} {n*n/(2*e_min):>7.3f} "
              f"{parity_lower_bound(n):>5} "
              f"{e_min/parity_lower_bound(n):>8.3f}")


def table2_congruences():
    print("\n== 2. Energy residues mod 8: census vs formula, N=2..16 ==")
    for n in range(2, 17):
        census = census_residues_mod8(n)
        formula = energy_residues_mod8(n)
        assert census == formula
        print(f"N={n:>2} residues={sorted(census)} "
              f"{'single (N=2 mod 4)' if len(census) == 1 else 'pair'}")
    print("E mod 4 = floor(N/2) mod 4 in every case (odd C_k count).")


def table3_bnb():
    print("\n== 3. Branch-and-bound (ends order + mod-8 rounding) ==")
    print(f"{'N':>3} {'Emin':>5} {'nodes':>9} {'brute 2^(N-1)':>13} "
          f"{'nodes/brute':>11} {'growth/N':>8} {'time':>6}")
    prev = None
    for n, incumbent in ((14, 19), (16, 24), (18, 25), (20, 26),
                         (22, 39), (24, 52)):
        t = time.time()
        best, nodes = branch_and_bound(n, incumbent)
        dt = time.time() - t
        KNOWN_MINIMA[n] = best
        growth = (nodes / prev) ** (1 / 2) if prev else float("nan")
        print(f"{n:>3} {best:>5} {nodes:>9} {1 << (n-1):>13} "
              f"{nodes/(1 << (n-1)):>11.4f} {growth:>8.3f} {dt:>5.1f}s")
        prev = nodes
    print("N=24 incumbent 52 came from local search; B&B found/proved 36.")


def table4_ablation():
    print("\n== 4. Ablation: order / mod-8 rounding / parity-only bound ==")
    for n, inc in ((18, 25), (20, 26), (22, 39)):
        _, ends = branch_and_bound(n, inc, order="ends", use_mod8=True)
        _, ends_plain = branch_and_bound(n, inc, order="ends",
                                         use_mod8=False)
        _, seq = branch_and_bound(n, inc, order="seq", use_mod8=True)
        print(f"N={n} ends+mod8={ends} ends={ends_plain} seq+mod8={seq}")
    _, parity = branch_and_bound(16, 24, bound="parity")
    _, partial = branch_and_bound(16, 24, bound="partial")
    print(f"N=16 parity-only bound nodes={parity} (= full tree 2^16), "
          f"partial bound nodes={partial}")


def table5_heuristics():
    print("\n== 5. Heuristics vs proven optimum ==")
    for n, opt in ((16, 24), (18, 25), (20, 26), (22, 39), (24, 36)):
        rng = random.Random(n)
        results = [first_improvement(n, rng)[0] for _ in range(200)]
        hits = sum(1 for e in results if e == opt)
        print(f"first-improvement N={n} opt={opt} hit={hits}/200 "
              f"mean={sum(results)/len(results):.1f} min={min(results)}")
    for n, opt in ((20, 26), (24, 36), (32, None), (48, None)):
        results = [anneal(n, 60000, random.Random(s))[0]
                   for s in range(5)]
        print(f"anneal 60k steps  N={n} opt={opt} runs={results} "
              f"best merit={n*n/(2*min(results)):.3f}")


def table6_landscape():
    print("\n== 6. Single-flip local minima census ==")
    for n in (14, 16):
        counter = local_minima_census(n)
        total = sum(counter.values())
        glob = min(counter)
        print(f"N={n} local minima={total}/{1 << n} "
              f"({total/(1 << n):.2%}), global E={glob} count="
              f"{counter[glob]}, energies={sorted(counter.items())}")


def table7_moments():
    print("\n== 7. Random sequences: exact mean/variance vs optimum ==")
    for n in (12, 16, 20, 24):
        mean, var = random_moments(n)
        e_min = KNOWN_MINIMA.get(n)
        z = (float(mean) - e_min) / math.sqrt(float(var)) if e_min else 0
        print(f"N={n} mean={mean} var={var} sd={math.sqrt(float(var)):.1f} "
              f"Emin={e_min} Emin/mean={e_min/float(mean):.3f} "
              f"z={z:.2f}")


def table8_constructions():
    print("\n== 8. Classical constructions vs optimum ==")
    print(f"Barker13 E={energy(BARKER13)} merit="
          f"{float(merit_factor(BARKER13)):.3f} (optimal, parity bound)")
    for p in (11, 13, 17, 19, 23, 29, 31):
        a = legendre_sequence(p)
        print(f"Legendre p={p} E={energy(a)} merit="
              f"{float(merit_factor(a)):.3f} Emin={KNOWN_MINIMA.get(p)}")
    for m in range(3, 9):
        a = rudin_shapiro(m)
        print(f"Rudin-Shapiro N={len(a)} E={energy(a)} merit="
              f"{float(merit_factor(a)):.3f} Emin={KNOWN_MINIMA.get(len(a))}")


def table9_sidelobe():
    print("\n== 9. Energy vs peak sidelobe max|C_k| (census) ==")
    for n in (14, 16, 18):
        e_min, peak_e, peak_min, e_peak = census_sidelobe(n)
        print(f"N={n} Emin={e_min} (its peak {peak_e}); "
              f"min peak={peak_min} (its E {e_peak})")


def table10_structure():
    print("\n== 10. Structure of optima (census, a0=+1) ==")
    for n in range(10, 21):
        opts = census_optima(n)
        sums = sorted({sum(a) for a in opts})
        run_counts = sorted({runs(a) for a in opts})
        peaks = sorted({max(abs(c) for c in autocorrelations(a))
                        for a in opts})
        print(f"N={n} #opt={len(opts)} sums={sums} runs={run_counts} "
              f"peak={peaks}")


if __name__ == "__main__":
    start = time.time()
    table1_census()
    table2_congruences()
    table3_bnb()
    table4_ablation()
    table5_heuristics()
    table6_landscape()
    table7_moments()
    table8_constructions()
    table9_sidelobe()
    table10_structure()
    print(f"\ntotal {time.time() - start:.1f}s")
