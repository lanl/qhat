"""Order defects, bound direction and nonmonotone counts are regression-sensitive."""
import unittest
from fractions import Fraction as F

import numpy as np
from scipy.linalg import expm

from qhat.analysis.trotter_steps import analyze_trotter_steps, estimate_trotter_steps
from qhat.analysis._trotter_ramps import relative_errors
from qhat.analysis._trotter_selection import Curve, invert


class TestTrotterSteps(unittest.TestCase):
    X = np.array([[0, 1], [1, 0]])
    Z = np.diag([1, -1])

    def test_strang_and_lie(self):
        terms = [self.X, self.Z]
        # Use exact dyadic time and budget so equality really means equality.
        self.assertEqual(estimate_trotter_steps(terms, 1 / 64, [1], time=.25, method="childs"), 4)
        self.assertEqual(estimate_trotter_steps(terms, 1 / 64, [.5, .5], time=.25, method="childs"), 1)
        for q in (1, 2, 4, 8):
            self.assertLessEqual(analyze_trotter_steps(terms, .02, [.5, .5], time=.3,
                                 expansion_degree=q).total_error_endpoint, .02)

    def test_rounded_or_defective_ramps(self):
        # Noncommuting two- and three-term products; degree four is a
        # truncation setting and is safe even for an inconsistent formula.
        terms = [self.X, self.Z, np.array([[0, -1j], [1j, 0]])]
        weights = [0.49, 0.5]
        for method in ("auto", "norm", "pair", "nested", "grouped_pair", "signed_defect",
                       "childs_weighted", "signed_taylor", "transport", "defect", "reference"):
            result = analyze_trotter_steps(terms, .02, weights, time=.35, method=method,
                                          expansion_degree=4)
            r = result.steps
            h = .35 / r
            step = np.eye(2)
            for i, c in enumerate(weights):
                for a in terms[::(-1)**i]:
                    step = expm(-1j * h * c * a) @ step
            true = np.linalg.norm(np.linalg.matrix_power(step, r) - expm(-.35j * sum(terms)), 2)
            self.assertLessEqual(true, result.total_error_endpoint + 2e-12, method)

    def test_global_enclosure(self):
        for method in ("interval", "interval_lower", "reference_lower", "hahn", "direct"):
            res = analyze_trotter_steps([self.X, self.Z], .01, [1], time=.2, method=method)
            if res.kind == "lower":
                self.assertLessEqual(res.steps, 4)
            else:
                self.assertGreaterEqual(res.steps, 4)
        with self.assertRaises(ValueError):
            estimate_trotter_steps([self.X, self.Z], .01, [1], time=.2, method="hahn")

    def test_scan_and_exhaustion(self):
        # A later revival can't establish a lower bound that skips count 2.
        gaps = [0.4, 0.002, 0.5, 0.001]
        self.assertEqual(invert(Curve('lower', lambda r:gaps[r - 1]), .01, 4)[0], 2)
        self.assertEqual(invert(Curve('lower', lambda r:.4), .01, 4), (5, None))
        with self.assertRaises(ValueError):
            invert(Curve('upper', lambda r:.4), .01, 4)
        self.assertEqual(relative_errors((F(1, 2), F(1, 2)), 2), (0, 0, 0))

    def test_term_count_independent_residual(self):
        # One forward ramp has known degree-two discrepancy. Triangle bound
        # ||A_2 - A_1^2/2|| <= B^2 includes cancellation of no formal words.
        self.assertEqual(relative_errors((F(1),), 2), (0, 0, 1))

    def test_dimension_guard(self):
        with self.assertRaisesRegex(ValueError, "dimension"):
            analyze_trotter_steps([self.X], .02, [1], time=1, method="signed_taylor", max_dimension=1)

    def test_enclosures_at_each_count(self):
        # Check directions even at a failing count, independently of the search.
        from qhat.analysis._trotter_dense import Simulation
        from qhat.analysis._trotter_interval import MatrixEnclosure
        terms = [self.X, self.Z, np.array([[0, -1j], [1j, 0]])]
        ramps = [(F(5, 8), 1), (F(-1, 8), -1), (F(1, 2), 1)]
        sim = Simulation(terms, ramps, degree=3)
        iv = MatrixEnclosure(terms, sim.factors, F(-7, 8), digits=40, degree=22)
        for r in (1, 2, 5):
            actual = sim.direct(-7 / 8, r)
            for lo, hi in (iv.bounds(r), sim.reference_interval(-7 / 8, r, 14),
                           sim.taylor(-7 / 8, r, 14, transport=True)):
                self.assertLessEqual(float(lo), actual + 3e-12)
                self.assertGreaterEqual(float(hi), actual - 3e-12)

    def test_method_classifications_and_commutator_bounds(self):
        from qhat.analysis.trotter_steps import trotter_error_at_steps
        terms = [self.X, self.Z, np.array([[0, -1j], [1j, 0]]) / 4]
        weights = [.375, .375, .25]
        args = dict(time=-.6, expansion_degree=3)
        actual = trotter_error_at_steps(terms, weights, 3, method="direct", **args)
        for name in ("norm", "pair", "auto", "childs_weighted", "childs_coarse",
                     "nested", "grouped_pair", "signed_defect", "defect", "taylor_majorant",
                     "signed_taylor", "reference", "transport"):
            upper = trotter_error_at_steps(terms, weights, 3, method=name, **args)
            self.assertGreaterEqual(float(upper), actual - 1.e-12, name)
        for name in ("leading", "doubling", "direct", "sampled"):
            s = analyze_trotter_steps(terms, .1, weights, method=name, samples=50, seed=123, **args)
            self.assertEqual(s.kind, "confidence-upper" if name == "sampled" else "approximation")

    def test_fixed_count_endpoint(self):
        from qhat.analysis.trotter_steps import trotter_error_at_steps
        terms = [self.X, self.Z]
        for method in ("auto", "norm", "pair", "signed_taylor", "interval", "hahn", "direct"):
            s = analyze_trotter_steps(terms, .02, [1], time=.4, method=method)
            at_r = trotter_error_at_steps(terms, [1], s.steps, time=.4, method=method)
            self.assertEqual(s.total_error_endpoint, at_r)

    def test_degree_22_and_majorant(self):
        terms = [self.X, self.Z]
        for method in ("signed_taylor", "taylor_majorant", "transport", "direct"):
            r = analyze_trotter_steps(terms, .003, [.5, .5], time=1., method=method)
            if method == "signed_taylor":
                signed = r.steps
            if method == "taylor_majorant":
                self.assertGreaterEqual(r.steps, signed)
            self.assertEqual(r.arithmetic, "floating-point")

    def test_eigenstate_and_two_block_methods(self):
        from qhat.analysis._trotter_dense import Simulation
        terms = [self.X, .5 * self.Z]
        energies, states = np.linalg.eigh(sum(terms))
        eig = (states[:, 0], energies[0])
        kwargs = dict(eigenpair=eig, second_eigenpair=(states[:, 1], energies[1]))
        sim = Simulation(terms, [(1, 1)])
        for method in ("hahn_state", "burgarth", "burgarth_two", "layden", "layden_cut"):
            result = analyze_trotter_steps(terms, .01, [1], time=.5, method=method, **kwargs)
            r = result.steps
            diff = sim.circuit(.5, r) - expm(-.5j * sum(terms))
            measured = np.linalg.norm(diff @ eig[0]) if method in (
                "burgarth", "burgarth_two", "hahn_state") else np.linalg.norm(diff, 2)
            if result.kind == "lower":
                self.assertLessEqual(result.total_error_endpoint, measured + 2e-12)
                for small in range(1, r):
                    gap = sim.circuit(.5, small) - expm(-.5j * sum(terms))
                    self.assertGreater(np.linalg.norm(gap @ eig[0]), .01)
            else:
                self.assertGreaterEqual(result.total_error_endpoint, measured - 2e-12)
        with self.assertRaisesRegex(ValueError, "eigenpair"):
            analyze_trotter_steps(terms, .1, [1], time=1, method="burgarth")

    def test_sector_phase_wrapping_and_complement(self):
        from itertools import combinations
        from qhat.analysis._trotter_quadratic import sector_chord
        phases = np.array([2.9, -2.6, 2.8, 1.75, -.3, 2.6, -.9])
        for eta in range(8):
            brute = max(abs(1 - np.exp(1j * sum(xs))) for xs in combinations(phases, eta))
            self.assertAlmostEqual(sector_chord(phases, eta), brute)
        for method in ("quadratic_direct", "quadratic_interval", "quadratic_lift"):
            result = analyze_trotter_steps([self.X, self.Z], .01, [1], time=.2,
                                          method=method, particles=1)
            self.assertGreaterEqual(result.steps, 4)
        self.assertEqual(estimate_trotter_steps([self.X, self.Z], 1.e-12, [1], time=5,
                                                method="quadratic_interval", particles=0), 1)
        with self.assertRaisesRegex(ValueError, "particles"):
            estimate_trotter_steps([self.X, self.Z], .01, [1], time=.2, method="quadratic_direct")

    def test_commuting_and_budget_conversion(self):
        from qhat.analysis.trotter_steps import energy_to_operator_budget
        result = analyze_trotter_steps([self.X, self.X], 1.e-25, [.75, -.25, .5], time=4,
                                      pair_norm=lambda i, j: 0)
        self.assertEqual(result.total_error_endpoint, 0)
        self.assertEqual(result.arithmetic, "rational")
        with self.assertRaisesRegex(ValueError, "no passing count"):
            estimate_trotter_steps([self.Z], .001, [.75], time=1, max_steps=16)
        self.assertAlmostEqual(float(energy_to_operator_budget(.2, -2)), 2 * np.sin(.2))
        self.assertEqual(energy_to_operator_budget(4, 1), 2)

    def test_bridge_circuit(self):
        # Independent chronological expansion, including actual floating additions.
        from qhat.analysis._trotter_dense import Simulation
        ramps = [(.1, 1), (.7, -1), (-.1, 1), (.3, -1)]
        terms = [self.X, self.Z]
        sim = Simulation(terms, ramps)
        for r in (1, 2, 5):
            factors = []
            for _ in range(r):
                for c, direction in ramps:
                    for j in range(2)[::direction]:
                        if factors and factors[-1][0] == j:
                            factors[-1][1] += c
                        else:
                            factors.append([j, c])
            actual = np.eye(2)
            for j, c in factors:
                actual = expm(-1.3j * c / r * terms[j]) @ actual
            np.testing.assert_allclose(sim.implemented_circuit(1.3, r, True), actual,
                                       rtol=0., atol=2e-14)


if __name__ == "__main__":
    unittest.main()
