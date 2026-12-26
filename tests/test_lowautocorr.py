import random
import unittest
from fractions import Fraction

from lowautocorr.core import (
    BARKER13, anneal, autocorrelations, branch_and_bound,
    census_minima, census_optima, census_residues_mod8, census_sidelobe,
    energy, energy_bits, energy_mod4, energy_residues_mod8,
    first_improvement, flip_delta, legendre_sequence, local_minima_census,
    merit_factor, min_possible_sq, parity_lower_bound, random_moments,
    rudin_shapiro, runs, seq_of_bits,
)


class TestBasics(unittest.TestCase):
    def test_autocorrelations_hand(self):
        self.assertEqual(autocorrelations([1, 1, -1]), [0, -1])
        self.assertEqual(energy([1, 1, -1]), 1)
        self.assertEqual(energy([1, 1, 1, 1]), 14)  # 9+4+1

    def test_energy_bits_matches(self):
        rng = random.Random(0)
        for n in range(2, 14):
            for _ in range(50):
                x = rng.randrange(1 << n)
                self.assertEqual(energy_bits(x, n),
                                 energy(seq_of_bits(x, n)))

    def test_symmetries_preserve_energy(self):
        rng = random.Random(1)
        for n in (7, 10, 13):
            a = [rng.choice((1, -1)) for _ in range(n)]
            e = energy(a)
            self.assertEqual(energy([-v for v in a]), e)          # flip
            self.assertEqual(energy(a[::-1]), e)                  # reverse
            alt = [v if i % 2 == 0 else -v for i, v in enumerate(a)]
            self.assertEqual(energy(alt), e)                      # alternating

    def test_merit_factor_fraction(self):
        self.assertEqual(merit_factor(BARKER13), Fraction(169, 12))

    def test_flip_delta_matches(self):
        rng = random.Random(2)
        for n in (6, 11, 15):
            a = [rng.choice((1, -1)) for _ in range(n)]
            cs = [0] + autocorrelations(a)
            for i in range(n):
                flipped = a[:i] + [-a[i]] + a[i + 1:]
                self.assertEqual(energy(a) + flip_delta(a, cs, i),
                                 energy(flipped))


class TestCongruences(unittest.TestCase):
    def test_mod4_census(self):
        for n in range(2, 15):
            residues = {energy_bits(x, n) % 4 for x in range(1 << (n - 1))}
            self.assertEqual(residues, {energy_mod4(n)})

    def test_mod8_census_matches_formula(self):
        for n in range(2, 15):
            self.assertEqual(census_residues_mod8(n),
                             energy_residues_mod8(n), f"n={n}")

    def test_mod8_single_residue_iff_n_2_mod_4(self):
        for n in range(2, 30):
            self.assertEqual(len(energy_residues_mod8(n)) == 1, n % 4 == 2)

    def test_parity_bound_and_barker_lengths(self):
        # Barker lengths attain the parity bound.
        for n, e_min in ((2, 1), (3, 1), (4, 2), (5, 2), (7, 3),
                         (11, 5), (13, 6)):
            self.assertEqual(census_minima(n)[0], e_min)
            self.assertEqual(e_min, parity_lower_bound(n))
        # n=6 is the first length where the bound is not attained.
        self.assertGreater(census_minima(6)[0], parity_lower_bound(6))


class TestCensus(unittest.TestCase):
    def test_known_minima(self):
        expected = {6: 7, 8: 8, 9: 12, 10: 13, 12: 10, 14: 19,
                    15: 15, 16: 24, 17: 32, 18: 25}
        for n, e_min in expected.items():
            self.assertEqual(census_minima(n)[0], e_min, f"n={n}")

    def test_optima_count_and_example(self):
        best, count, example = census_minima(14)
        self.assertEqual((best, count), (19, 36))
        self.assertEqual(energy(example), 19)
        self.assertEqual(example[0], 1)
        self.assertEqual(len(census_optima(13)), 2)

    def test_sidelobe_tradeoff(self):
        # n=16: energy-optimal peak is 3, but peak 2 is attainable at
        # higher energy 28 -- the two objectives genuinely differ.
        self.assertEqual(census_sidelobe(16), (24, 3, 2, 28))
        # n=18: no trade-off, the energy optimum already has peak 2.
        self.assertEqual(census_sidelobe(18), (25, 2, 2, 25))


class TestBranchAndBound(unittest.TestCase):
    def test_min_possible_sq(self):
        self.assertEqual(min_possible_sq(0, 5), 1)   # C odd, can be +-1
        self.assertEqual(min_possible_sq(0, 4), 0)   # C even, can be 0
        self.assertEqual(min_possible_sq(7, 2), 25)  # C in {5,7,9}
        self.assertEqual(min_possible_sq(-7, 2), 25)
        self.assertEqual(min_possible_sq(3, 0), 9)

    def test_proves_census_minima(self):
        for n in range(6, 19):
            e_min = census_minima(n)[0]
            best, _ = branch_and_bound(n, e_min)
            self.assertEqual(best, e_min, f"n={n}")

    def test_finds_optimum_from_scratch(self):
        best, _ = branch_and_bound(16, 10 ** 9)
        self.assertEqual(best, 24)

    def test_ends_order_beats_seq(self):
        _, nodes_seq = branch_and_bound(18, 25, order="seq")
        _, nodes_ends = branch_and_bound(18, 25, order="ends")
        self.assertLess(nodes_ends, nodes_seq)

    def test_mod8_helps_only_n_2_mod_4(self):
        _, plain = branch_and_bound(18, 25, use_mod8=False)
        _, rounded = branch_and_bound(18, 25, use_mod8=True)
        self.assertLess(rounded, plain)
        _, plain20 = branch_and_bound(20, 26, use_mod8=False)
        _, rounded20 = branch_and_bound(20, 26, use_mod8=True)
        self.assertEqual(plain20, rounded20)

    def test_parity_bound_ablation_is_brute_force(self):
        _, nodes = branch_and_bound(14, 19, bound="parity")
        self.assertEqual(nodes, 1 << 14)  # full tree, no pruning


class TestHeuristicsAndLandscape(unittest.TestCase):
    def test_first_improvement_local_minimum(self):
        rng = random.Random(3)
        e, a = first_improvement(20, rng)
        self.assertEqual(e, energy(a))
        cs = [0] + autocorrelations(a)
        self.assertTrue(all(flip_delta(a, cs, i) >= 0
                            for i in range(1, 20)))

    def test_anneal_never_worse_than_start_bound(self):
        rng = random.Random(4)
        e, a = anneal(24, 20000, rng)
        self.assertEqual(e, energy(a))
        self.assertLessEqual(e, 80)

    def test_local_minima_census_14(self):
        counter = local_minima_census(14)
        self.assertEqual(sum(counter.values()), 736)
        self.assertEqual(min(counter), 19)          # global optimum
        self.assertEqual(counter[19], 72)           # 36 optima x flip
        # every local-minimum energy is 3 mod 8 (forced residue, n=14)
        self.assertTrue(all(e % 8 == 3 for e in counter))


class TestMomentsAndConstructions(unittest.TestCase):
    def test_random_moments_vs_census(self):
        for n in (8, 10, 12):
            energies = [energy_bits(x, n) for x in range(1 << n)]
            mean = Fraction(sum(energies), len(energies))
            var = Fraction(sum(e * e for e in energies),
                           len(energies)) - mean ** 2
            self.assertEqual(random_moments(n), (mean, var))
            self.assertEqual(mean, Fraction(n * (n - 1), 2))

    def test_barker13(self):
        self.assertEqual(energy(BARKER13), 6)
        self.assertTrue(all(abs(c) <= 1
                            for c in autocorrelations(BARKER13)))

    def test_legendre_far_from_optimal(self):
        # Legendre merit factor stays near 1.3-1.4, far below optimum.
        for p in (11, 13, 17, 19):
            self.assertLess(merit_factor(legendre_sequence(p)), 2)

    def test_rudin_shapiro_merit_near_3(self):
        for m in (5, 6, 7, 8):
            f = merit_factor(rudin_shapiro(m))
            self.assertTrue(Fraction(5, 2) < f < Fraction(7, 2))

    def test_runs(self):
        self.assertEqual(runs([1, 1, -1, -1, 1]), 3)
        self.assertEqual(runs([1, -1, 1, -1]), 4)


if __name__ == "__main__":
    unittest.main()
