"""Low autocorrelation binary sequences (LABS), exact small-scale lab.

A sequence a_0..a_{N-1} with a_i in {+1,-1} has aperiodic
autocorrelations C_k = sum_i a_i a_{i+k} for k = 1..N-1 and energy
E = sum_k C_k^2.  The LABS problem minimises E (equivalently maximises
the merit factor N^2/(2E)).  Everything here is exact integer or
Fraction arithmetic, standard library only.

Inspired by Tristan Hearn, "Branch and bound with dual certificates
for low autocorrelation binary sequences, with the optimal sequences
of lengths 67-71", arXiv:2612.40087 (submitted 2026-12-23).  Only the
abstract was read: the dual-certificate bounds, the GPU timings and
the optima for lengths 67-71 are the author's claims, not reproduced
here.  The branch-and-bound below is the lab's own partial-
autocorrelation bound combined with the energy congruences modulo 4
and 8, both derived and census-checked in this lab.
"""

import math
import random
from collections import Counter
from fractions import Fraction


# ---------------------------------------------------------------- basics

def autocorrelations(a):
    """[C_1, ..., C_{N-1}] for a sequence of +/-1."""
    n = len(a)
    return [sum(a[i] * a[i + k] for i in range(n - k)) for k in range(1, n)]


def energy(a):
    return sum(c * c for c in autocorrelations(a))


def merit_factor(a):
    return Fraction(len(a) ** 2, 2 * energy(a))


def energy_bits(x, n):
    """Energy of the length-n sequence encoded by bits of x.

    Bit i is 1 for a_i = -1 and 0 for a_i = +1.  C_k = (n-k) -
    2 * popcount(x XOR (x >> k) masked to n-k bits).
    """
    total = 0
    for k in range(1, n):
        m = n - k
        diff = (x ^ (x >> k)) & ((1 << m) - 1)
        c = m - 2 * diff.bit_count()
        total += c * c
    return total


def seq_of_bits(x, n):
    return [1 if (x >> i) & 1 == 0 else -1 for i in range(n)]


def parity_lower_bound(n):
    """C_k has the parity of n-k, so C_k^2 >= 1 whenever n-k is odd.

    There are floor(n/2) such k, hence E >= floor(n/2), with equality
    exactly for Barker-type sequences (all |C_k| <= 1).
    """
    return n // 2


# ------------------------------------------------------- energy congruences

def energy_mod4(n):
    """E mod 4 is forced: odd C_k contribute 1 mod 4, even C_k 0 mod 4,
    and exactly floor(n/2) of the C_k are odd."""
    return (n // 2) % 4


def energy_residues_mod8(n):
    """The set of residues E mod 8 can take, over all sequences.

    Odd C_k contribute 1 mod 8; even C_k contribute 0 if C_k = 0 mod 4
    and 4 if C_k = 2 mod 4.  So E = floor(n/2) + 4t (mod 8) where
    t = #{k : C_k = 2 mod 4}.  When n = 2m with m odd, t mod 2 is
    forced: sum over even k of C_k equals ((sum over even positions)^2
    + (sum over odd positions)^2 - n)/2, both position sums are odd,
    so that total is 1-m mod 4, giving t = (1-m)/2 mod 2.  Otherwise
    both parities of t occur (census-checked for n <= 16 in the
    benchmarks, n <= 14 in the tests).
    """
    odd = n // 2
    if n % 4 == 2:
        m = n // 2
        t_parity = ((1 - m) // 2) % 2
        return {(odd + 4 * t_parity) % 8}
    return {odd % 8, (odd + 4) % 8}


def census_residues_mod8(n):
    """Residues actually attained, by full census (a_0 fixed to +1;
    flipping every sign does not change E)."""
    return {energy_bits(x, n) % 8 for x in range(1 << (n - 1))}


# ------------------------------------------------------------------- census

def census_minima(n):
    """(E_min, number of optima with a_0 = +1, one optimal sequence)."""
    best = None
    count = 0
    example = None
    for x in range(1 << (n - 1)):
        e = energy_bits(x, n)
        if best is None or e < best:
            best, count, example = e, 1, seq_of_bits(x, n)
        elif e == best:
            count += 1
    return best, count, example


def census_optima(n):
    """All optimal sequences with a_0 = +1."""
    best, _, _ = census_minima(n)
    return [seq_of_bits(x, n) for x in range(1 << (n - 1))
            if energy_bits(x, n) == best]


def census_sidelobe(n):
    """Trade-off between energy and peak sidelobe max_k |C_k|.

    Returns (E_min, max|C| of an E-optimal sequence, smallest possible
    max|C|, smallest E among sequences attaining that peak).
    """
    best_e = None
    peak_of_best_e = None
    best_peak = None
    e_of_best_peak = None
    for x in range(1 << (n - 1)):
        a = seq_of_bits(x, n)
        cs = autocorrelations(a)
        e = sum(c * c for c in cs)
        peak = max(abs(c) for c in cs)
        if best_e is None or e < best_e:
            best_e, peak_of_best_e = e, peak
        if best_peak is None or peak < best_peak or (
                peak == best_peak and e < e_of_best_peak):
            best_peak, e_of_best_peak = peak, e
    return best_e, peak_of_best_e, best_peak, e_of_best_peak


# ---------------------------------------------------------- branch and bound

def min_possible_sq(partial, unknown):
    """Smallest possible C^2 given a partial sum and `unknown` terms
    still free, each +/-1.  C = partial + s with |s| <= unknown and
    s = unknown (mod 2)."""
    lo, hi = partial - unknown, partial + unknown
    if lo <= 0 <= hi:
        return 0 if (partial + unknown) % 2 == 0 else 1
    c = hi if hi < 0 else lo
    return c * c


def branch_and_bound(n, incumbent, order="ends", use_mod8=True,
                     bound="partial"):
    """Prove the optimum for length n, given an incumbent energy
    (an upper bound attained by some sequence; use a large number to
    search from scratch).  Returns (best energy found, nodes visited).

    Positions are assigned one at a time (a_0 = +1 fixed, which breaks
    the global sign symmetry).  For each shift k the lab tracks the
    partial autocorrelation sum over pairs with both ends assigned and
    the number of pairs still free; min_possible_sq turns that into a
    lower bound on C_k^2, and the bounds add.  With use_mod8 the total
    bound is rounded up to the next feasible residue mod 8 -- this
    only bites when n = 2 mod 4, the one case where the residue is a
    single value; the mod-4 congruence is already encoded in the
    per-shift bounds (odd C_k contribute an odd square, even C_k a
    multiple of 4).  bound="parity" replaces the partial bound by the
    constant parity bound, as an ablation.
    """
    a = [0] * n
    partial = [0] * n
    unknown = [n - k for k in range(n)]
    best = [incumbent]
    nodes = [0]

    if order == "seq":
        positions = list(range(n))
    elif order == "ends":
        positions = []
        i, j = 0, n - 1
        while i <= j:
            positions.append(i)
            if j != i:
                positions.append(j)
            i += 1
            j -= 1
    else:
        raise ValueError(order)
    positions.remove(0)
    positions = [0] + positions

    def contrib_of(k):
        if bound == "parity":
            return 1 if (n - k) % 2 else 0
        return min_possible_sq(partial[k], unknown[k])

    contrib = [0] + [contrib_of(k) for k in range(1, n)]
    lb_total = [sum(contrib[1:])]
    residues = energy_residues_mod8(n)

    def rec(idx):
        nodes[0] += 1
        lb = lb_total[0]
        if use_mod8 and bound == "partial":
            while lb % 8 not in residues:
                lb += 1
        if lb >= best[0]:
            return
        if idx == n:
            e = sum(partial[k] ** 2 for k in range(1, n))
            if e < best[0]:
                best[0] = e
            return
        pos = positions[idx]
        for v in ((1,) if pos == 0 else (1, -1)):
            a[pos] = v
            changed = []
            for k in range(1, n):
                for other in (pos + k, pos - k):
                    if 0 <= other < n and a[other] != 0 and other != pos:
                        old = contrib[k]
                        partial[k] += v * a[other]
                        unknown[k] -= 1
                        contrib[k] = contrib_of(k)
                        lb_total[0] += contrib[k] - old
                        changed.append((k, other, old))
            rec(idx + 1)
            for k, other, old in reversed(changed):
                lb_total[0] -= contrib[k] - old
                partial[k] -= v * a[other]
                unknown[k] += 1
                contrib[k] = old
            a[pos] = 0

    rec(0)
    return best[0], nodes[0]


# ---------------------------------------------------------------- heuristics

def flip_delta(a, cs, i):
    """Change in energy when flipping a[i]; cs = [0, C_1, ..., C_{n-1}]."""
    n = len(a)
    delta = 0
    for k in range(1, n):
        d = 0
        if i - k >= 0:
            d += -2 * a[i - k] * a[i]
        if i + k < n:
            d += -2 * a[i] * a[i + k]
        if d:
            delta += (cs[k] + d) ** 2 - cs[k] ** 2
    return delta


def _cs_of(a):
    return [0] + autocorrelations(a)


def first_improvement(n, rng):
    """Random start, repeatedly scan positions flipping any single
    sign that strictly lowers E, until a local minimum.  a_0 fixed."""
    a = [1] + [rng.choice((1, -1)) for _ in range(n - 1)]
    cs = _cs_of(a)
    e = sum(c * c for c in cs[1:])
    improved = True
    while improved:
        improved = False
        for i in range(1, n):
            d = flip_delta(a, cs, i)
            if d < 0:
                for k in range(1, n):
                    if i - k >= 0:
                        cs[k] += -2 * a[i - k] * a[i]
                    if i + k < n:
                        cs[k] += -2 * a[i] * a[i + k]
                a[i] = -a[i]
                e += d
                improved = True
    return e, a


def anneal(n, steps, rng, t_start=8.0, t_end=0.02):
    """Simulated annealing with single-sign flips, geometric cooling."""
    a = [1] + [rng.choice((1, -1)) for _ in range(n - 1)]
    cs = _cs_of(a)
    e = sum(c * c for c in cs[1:])
    best, best_a = e, a[:]
    for s in range(steps):
        temp = t_start * (t_end / t_start) ** (s / steps)
        i = rng.randrange(1, n)
        d = flip_delta(a, cs, i)
        if d <= 0 or rng.random() < math.exp(-d / max(temp, 1e-9)):
            for k in range(1, n):
                if i - k >= 0:
                    cs[k] += -2 * a[i - k] * a[i]
                if i + k < n:
                    cs[k] += -2 * a[i] * a[i + k]
            a[i] = -a[i]
            e += d
            if e < best:
                best, best_a = e, a[:]
    return best, best_a


def local_minima_census(n):
    """Counter of energies of single-flip local minima over all 2^n
    sequences (a local minimum: no single flip strictly lowers E)."""
    counter = Counter()
    for x in range(1 << n):
        a = seq_of_bits(x, n)
        cs = _cs_of(a)
        if all(flip_delta(a, cs, i) >= 0 for i in range(n)):
            counter[sum(c * c for c in cs[1:])] += 1
    return counter


# ------------------------------------------------------------- random moments

def random_moments(n):
    """Exact mean and variance of E for a uniform random sequence.

    E = sum over terms a_i a_{i+k} a_j a_{j+k}.  A term has expectation
    1 iff every index appears an even number of times; E[E^2] is
    counted by grouping terms by their set of odd-multiplicity
    indices (two terms multiply to expectation 1 iff the sets match).
    """
    terms = []
    for k in range(1, n):
        for i in range(n - k):
            for j in range(n - k):
                terms.append((i, i + k, j, j + k))
    mean = sum(1 for t in terms
               if all(t.count(v) % 2 == 0 for v in set(t)))
    groups = Counter()
    for t in terms:
        odd = frozenset(v for v in set(t) if t.count(v) % 2 == 1)
        groups[odd] += 1
    second = sum(c * c for c in groups.values())
    return Fraction(mean), Fraction(second - mean * mean)


# -------------------------------------------------------------- constructions

BARKER13 = [1, 1, 1, 1, 1, -1, -1, 1, 1, -1, 1, -1, 1]


def legendre_sequence(p):
    """Quadratic-residue sequence of prime length p: a_i = +1 if i is a
    nonzero square mod p, else -1 (so a_0 = -1)."""
    residues = {(i * i) % p for i in range(1, p)}
    return [1 if i in residues else -1 for i in range(p)]


def rudin_shapiro(m):
    """Rudin-Shapiro sequence of length 2^m via P,Q recursion:
    P' = P Q, Q' = P (-Q), starting from P = Q = [+1]."""
    p, q = [1], [1]
    for _ in range(m):
        p, q = p + q, p + [-x for x in q]
    return p


def runs(a):
    return 1 + sum(1 for i in range(1, len(a)) if a[i] != a[i - 1])
