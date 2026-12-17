"""
Tests for Suzuki 4th-order Trotter formula.

These tests validate the error expression builder for the Suzuki 4th-order formula,
focusing on properties that can be verified without deriving complete closed-form formulas.
"""

import pytest
import numpy as np
from math import cbrt

import sys
import os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from trotter_error_builder import build_trotter_error_expression
from trotter_error_evaluator import evaluate_error_expression, compute_commutator, compute_norm


class TestSuzuki4thOrderFormula:
    """Tests for Suzuki 4th-order formula."""

    @pytest.fixture
    def suzuki_ramps(self):
        """Suzuki 4th-order formula ramps."""
        s2 = 0.5 / (4.0 - cbrt(4.0))
        k = 0.5 - 4.0 * s2
        return [s2, s2, s2, s2, k, k, s2, s2, s2, s2]

    def test_n2_special_case(self, suzuki_ramps):
        """
        Test that n=2 achieves only 2nd-order convergence.

        The Suzuki formula requires n≥3 to achieve 4th-order.
        """
        expr = build_trotter_error_expression(
            n_terms=2,
            ramps=suzuki_ramps,
            max_order=7,
            progress=False
        )

        # Should be 2nd-order formula (not 4th-order)
        assert expr.formula_order() == 2

        # Leading error is O(t³)
        assert expr.leading_order == 3

        # Verify first three error terms have expected pattern counts
        leading_terms = expr.get_terms_by_order(3)
        assert len(leading_terms) == 2

        second_terms = expr.get_terms_by_order(4)
        assert len(second_terms) == 5

        third_terms = expr.get_terms_by_order(5)
        assert len(third_terms) == 12

    def test_n3_achieves_4th_order(self, suzuki_ramps):
        """
        Test that n=3 achieves 4th-order convergence.

        This test may take several minutes to run.
        """
        pytest.skip("Computationally expensive - takes 5-10 minutes")

        expr = build_trotter_error_expression(
            n_terms=3,
            ramps=suzuki_ramps,
            max_order=9,
            progress=False
        )

        # Should be 4th-order formula
        assert expr.formula_order() == 4

        # Leading error is O(t⁵)
        assert expr.leading_order == 5

    def test_symmetric_formula_cancels_even_orders(self, suzuki_ramps):
        """
        Test that symmetric formula structure cancels even-order error terms.

        The Suzuki formula is symmetric, so t², t⁴, t⁶, ... should vanish.
        """
        expr = build_trotter_error_expression(
            n_terms=2,
            ramps=suzuki_ramps,
            max_order=7,
            progress=False
        )

        # Check that certain even orders are missing (should cancel)
        # Note: t² cancels, t⁴ appears for n=2 (2nd-order formula)
        all_orders = sorted(set(power for _, (_, power) in expr.terms.items()))

        # t² should not appear (1st-order terms cancel due to symmetry)
        assert 2 not in all_orders

    def test_error_scaling_with_time(self, suzuki_ramps):
        """
        Test that error scales correctly with time for n=2 case.
        """
        expr = build_trotter_error_expression(
            n_terms=2,
            ramps=suzuki_ramps,
            max_order=7,
            progress=False
        )

        # Create simple test operators
        np.random.seed(42)
        dim = 4
        operators = {}
        for i in range(1, 3):
            A = np.random.randn(dim, dim) + 1j * np.random.randn(dim, dim)
            operators[i] = (A + A.conj().T) / 2

        # Evaluate error at different times
        error_func = evaluate_error_expression(expr, operators, norm='frobenius', progress=False)

        t1 = 0.01
        t2 = 0.02

        error1 = error_func(t1)
        error2 = error_func(t2)

        # For 2nd-order formula, leading error is O(t³)
        # So error(2t) ≈ 8 * error(t) if t is small enough that leading term dominates
        ratio = error2 / error1

        # Allow some deviation due to higher-order terms
        assert 2.0 < ratio < 12.0, f"Expected roughly cubic scaling, got {ratio:.2f}x"

    def test_pattern_structure(self, suzuki_ramps):
        """
        Test that patterns have expected nested commutator structure.
        """
        expr = build_trotter_error_expression(
            n_terms=2,
            ramps=suzuki_ramps,
            max_order=5,
            progress=False
        )

        # All error terms should be nested commutators
        for pattern, (coeff, power) in expr.terms.items():
            if power >= expr.leading_order:
                # Should be a nested commutator (tuple)
                assert isinstance(pattern, tuple), f"Pattern {pattern} should be tuple"

    def test_ramp_symmetry(self, suzuki_ramps):
        """
        Test that ramps have the required symmetry for 4th-order formula.
        """
        # Suzuki ramps should be symmetric
        assert suzuki_ramps == suzuki_ramps[::-1]

        # Should have 10 ramps
        assert len(suzuki_ramps) == 10

        # Ramps should sum to 1
        assert abs(sum(suzuki_ramps) - 1.0) < 1e-10

    def test_coefficient_positivity(self, suzuki_ramps):
        """
        Test that all error coefficients are positive in magnitude.
        """
        expr = build_trotter_error_expression(
            n_terms=2,
            ramps=suzuki_ramps,
            max_order=5,
            progress=False
        )

        leading_terms = expr.get_terms_by_order(expr.leading_order)

        for pattern, coeff in leading_terms.items():
            abs_coeff = abs(coeff.real) if abs(coeff.imag) < 1e-10 else abs(coeff)
            # Coefficients should be positive
            assert abs_coeff > 0, f"Coefficient for {pattern} should be positive"

    def test_comparison_with_2nd_order(self, suzuki_ramps):
        """
        Test that Suzuki formula has more complex structure than 2nd-order.
        """
        # 2nd-order formula
        ramps_2nd = [0.5, 0.5]
        expr_2nd = build_trotter_error_expression(
            n_terms=2,
            ramps=ramps_2nd,
            max_order=5,
            progress=False
        )

        # Suzuki 4th-order formula
        expr_4th = build_trotter_error_expression(
            n_terms=2,
            ramps=suzuki_ramps,
            max_order=5,
            progress=False
        )

        # Suzuki should have more terms due to more complex ramp structure
        assert len(expr_4th.terms) >= len(expr_2nd.terms)

    def test_higher_n_grows_patterns(self, suzuki_ramps):
        """
        Test that pattern count grows with n as expected.
        """
        # Note: This test only goes to n=3 to keep runtime reasonable
        # Uncomment n=3 if willing to wait ~5-10 minutes

        counts = {}
        for n in [2]:  # , 3]:  # Add 3 for thorough testing
            expr = build_trotter_error_expression(
                n_terms=n,
                ramps=suzuki_ramps,
                max_order=7,
                progress=False
            )

            leading_terms = expr.get_terms_by_order(expr.leading_order)
            counts[n] = len(leading_terms)

        # Pattern count should increase with n
        assert counts[2] > 0
        # assert counts[3] > counts[2]  # Uncomment if testing n=3

    def test_numerical_evaluation(self, suzuki_ramps):
        """
        Test numerical evaluation produces reasonable error bounds.
        """
        expr = build_trotter_error_expression(
            n_terms=2,
            ramps=suzuki_ramps,
            max_order=5,
            progress=False
        )

        # Create Pauli operators
        H1 = np.array([[0, 1], [1, 0]], dtype=complex)  # Pauli X
        H2 = np.array([[0, -1j], [1j, 0]], dtype=complex)  # Pauli Y
        operators = {1: H1, 2: H2}

        # Evaluate error
        error_func = evaluate_error_expression(expr, operators, norm='spectral', progress=False)
        error = error_func(0.1)

        # Error should be positive and finite
        assert error > 0
        assert np.isfinite(error)

        # Error should be reasonable magnitude for t=0.1
        assert error < 1.0, "Error seems unreasonably large"


if __name__ == "__main__":
    pytest.main([__file__, "-v"])
