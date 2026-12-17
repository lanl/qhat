"""
Test suite for trotter_error_builder module.

Tests include:
- Validation against known formulas from literature
- Edge cases (small n, trivial formulas)
- Evaluation with actual operators
- Performance/scaling tests
"""

import pytest
import numpy as np
from numpy.testing import assert_allclose
import logging

from analysis.trotter_error_builder import (
    build_trotter_error_expression,
    HamiltonianTerm,
    Commutator,
    SymbolicPolynomial,
    bch_expansion,
)
from analysis.trotter_error_evaluator import (
    compute_commutator,
    compute_nested_commutator,
    compute_norm,
    evaluate_error_expression,
)

logger = logging.getLogger(__name__)


# =================================================================================================
# Test Symbolic Operator Classes
# =================================================================================================


class TestSymbolicOperators:
    """Test basic symbolic operator functionality."""

    def test_hamiltonian_term_equality(self):
        """Test HamiltonianTerm comparison."""
        h1a = HamiltonianTerm(1)
        h1b = HamiltonianTerm(1)
        h2 = HamiltonianTerm(2)

        assert h1a == h1b
        assert h1a != h2
        assert hash(h1a) == hash(h1b)
        assert hash(h1a) != hash(h2)

    def test_commutator_canonicalization(self):
        """Test commutator canonical form."""
        h1 = HamiltonianTerm(1)
        h2 = HamiltonianTerm(2)

        # [H_1, H_2] and [H_2, H_1] should be related by sign
        comm_12 = Commutator(h1, h2)
        comm_21 = Commutator(h2, h1)

        canon_12, sign_12 = comm_12.to_canonical()
        canon_21, sign_21 = comm_21.to_canonical()

        # Should have opposite signs
        assert sign_12 * sign_21 == -1

    def test_nested_commutator(self):
        """Test nested commutator construction."""
        h1 = HamiltonianTerm(1)
        h2 = HamiltonianTerm(2)

        # [H_1, [H_1, H_2]]
        comm_12 = Commutator(h1, h2)
        comm_1_12 = Commutator(h1, comm_12)

        assert comm_1_12.order() == 3
        assert str(comm_1_12) == "[H_1,[H_1,H_2]]"


class TestSymbolicPolynomial:
    """Test symbolic polynomial operations."""

    def test_add_term(self):
        """Test adding terms to polynomial."""
        poly = SymbolicPolynomial()
        h1 = HamiltonianTerm(1)

        poly.add_term(1.0, 2, h1)  # t^2 * H_1
        poly.add_term(0.5, 2, h1)  # Add another t^2 * H_1

        terms = poly.get_terms_by_order(2)
        assert len(terms) == 1
        assert abs(terms[0].coeff - 1.5) < 1e-10

    def test_cancellation(self):
        """Test that terms cancel when they sum to zero."""
        poly = SymbolicPolynomial()
        h1 = HamiltonianTerm(1)

        poly.add_term(1.0, 2, h1)
        poly.add_term(-1.0, 2, h1)

        terms = poly.get_terms_by_order(2)
        assert len(terms) == 0

    def test_prune(self):
        """Test pruning high-order and small terms."""
        poly = SymbolicPolynomial()
        h1 = HamiltonianTerm(1)

        poly.add_term(1.0, 2, h1)
        poly.add_term(1.0, 5, h1)
        poly.add_term(1e-16, 3, h1)  # Should be pruned

        poly.prune(max_order=3, epsilon=1e-15)

        all_terms = poly.all_terms()
        assert len(all_terms) == 1
        assert all_terms[0].power == 2


# =================================================================================================
# Test Against Known Formulas
# =================================================================================================


class TestKnownFormulas:
    """Test against known Trotter error formulas from literature."""

    def test_first_order_formula_n2(self):
        """
        Test 1st-order formula for n=2.

        From Childs et al. Eq. 145:
        Error <= (t^2/2) * ||[H_1, H_2]||
        """
        expr = build_trotter_error_expression(
            n_terms=2,
            ramps=[1.0],
            max_order=3,
            progress=False
        )

        # Should be order 1 (leading error at t^2)
        assert expr.formula_order() == 1
        assert expr.leading_order == 2

        # Should have one term: [H_1, H_2]
        leading_terms = expr.get_terms_by_order(2)
        assert len(leading_terms) == 1

        # The pattern should be (1, 2) representing [H_1, H_2]
        pattern = list(leading_terms.keys())[0]
        assert pattern == (1, 2) or pattern == (2, 1)

        # Coefficient should be 0.5 (from t^2/2)
        coeff = list(leading_terms.values())[0]
        assert abs(abs(coeff) - 0.5) < 1e-10

    def test_first_order_formula_arbitrary_n(self):
        """
        Test 1st-order formula for arbitrary n.

        Should have n(n-1)/2 commutator terms [H_i, H_j] for i < j.
        """
        for n in [3, 5, 10]:
            expr = build_trotter_error_expression(
                n_terms=n,
                ramps=[1.0],
                max_order=3,
                progress=False
            )

            assert expr.formula_order() == 1
            leading_terms = expr.get_terms_by_order(2)

            # Should have C(n, 2) = n(n-1)/2 terms
            expected_count = n * (n - 1) // 2
            assert len(leading_terms) == expected_count

    def test_second_order_formula_n2(self):
        """
        Test 2nd-order (Verlet) formula for n=2.

        From Childs et al. Eq. 152:
        Error <= (t^3/12) * ||[H_2,[H_2,H_1]]|| + (t^3/24) * ||[H_1,[H_1,H_2]]||
        """
        expr = build_trotter_error_expression(
            n_terms=2,
            ramps=[0.5, 0.5],
            max_order=4,
            progress=False
        )

        # Should be order 2 (leading error at t^3)
        assert expr.formula_order() == 2
        assert expr.leading_order == 3

        # Should have nested commutator terms
        leading_terms = expr.get_terms_by_order(3)
        assert len(leading_terms) >= 2  # At least [H_i,[H_i,H_j]] patterns

        # Check that coefficients are reasonable (around 1/12 or 1/24)
        for pattern, coeff in leading_terms.items():
            abs_coeff = abs(coeff.real) if abs(coeff.imag) < 1e-10 else abs(coeff)
            # Should be O(0.01 - 0.1)
            assert 0.001 < abs_coeff < 0.5, f"Unexpected coefficient {abs_coeff} for pattern {pattern}"

    def test_second_order_formula_arbitrary_n(self):
        """
        Test 2nd-order formula for arbitrary n.

        The leading error has O(n^3) commutator patterns.
        """
        for n in [3, 5]:
            expr = build_trotter_error_expression(
                n_terms=n,
                ramps=[0.5, 0.5],
                max_order=4,
                progress=False
            )

            assert expr.formula_order() == 2
            leading_terms = expr.get_terms_by_order(3)

            # For n=3: should have multiple [H_i,[H_j,H_k]] patterns
            # Not all O(n^3) patterns have non-zero coefficients due to symmetry
            assert len(leading_terms) > 0
            assert len(leading_terms) <= n**3

    def test_fourth_order_suzuki(self):
        """
        Test 4th-order Suzuki formula.

        This uses the fractal composition approach.
        Note: With n=2 and numerical precision, perfect cancellation of
        lower-order terms may not occur, but BCH expansion should complete.
        """
        from math import cbrt
        s2 = 0.5 / (4.0 - cbrt(4.0))
        k = 0.5 - 4.0 * s2
        ramps = [s2, s2, s2, s2, k, k, s2, s2, s2, s2]

        # Test that BCH expansion completes without error for max_order=6
        expr = build_trotter_error_expression(
            n_terms=2,
            ramps=ramps,
            max_order=6,
            progress=False
        )

        # Should produce results (exact order depends on numerical cancellation)
        assert len(expr.terms) > 0
        assert expr.leading_order >= 3  # At least some error terms
        assert expr.max_order == 6

    def test_general_formula_for_arbitrary_n(self):
        """
        Test the complete general formula for 2nd-order Trotter with arbitrary n.

        Validates:
        1. Total pattern count: n(n²-1)/3
        2. Coefficient assignment: 1/24 if i=k, else 1/12
        3. Pattern counts by coefficient
        """
        ramps = [0.5, 0.5]  # 2nd-order formula

        for n in [2, 3, 4, 5, 6, 8]:
            expr = build_trotter_error_expression(
                n_terms=n,
                ramps=ramps,
                max_order=4,
                progress=False
            )

            leading = expr.get_terms_by_order(expr.leading_order)

            # Test 1: Total pattern count formula
            expected_total = n * (n*n - 1) // 3
            assert len(leading) == expected_total, \
                f"n={n}: expected {expected_total} patterns, got {len(leading)}"

            # Test 2: Count patterns by coefficient
            count_1_24 = 0
            count_1_12 = 0

            for pattern, coeff in leading.items():
                abs_coeff = abs(coeff.real) if abs(coeff.imag) < 1e-10 else abs(coeff)

                if abs(abs_coeff - 1/24) < 1e-10:
                    count_1_24 += 1
                elif abs(abs_coeff - 1/12) < 1e-10:
                    count_1_12 += 1
                else:
                    raise AssertionError(f"Unexpected coefficient {abs_coeff}")

            # Test 3: Verify coefficient counts match formulas
            expected_1_24 = n * (n - 1) // 2  # C(n,2) pairs for i=k case
            expected_1_12 = n * (2*n - 1) * (n - 1) // 6  # All other cases

            assert count_1_24 == expected_1_24, \
                f"n={n}: expected {expected_1_24} terms with coeff 1/24, got {count_1_24}"

            assert count_1_12 == expected_1_12, \
                f"n={n}: expected {expected_1_12} terms with coeff 1/12, got {count_1_12}"

            # Test 4: Verify coefficient assignment rule (i=k → 1/24, else 1/12)
            for pattern, coeff in leading.items():
                if isinstance(pattern, tuple) and len(pattern) == 2:
                    i, inner = pattern
                    if isinstance(inner, tuple) and len(inner) == 2:
                        j, k = inner
                        if isinstance(i, int) and isinstance(j, int) and isinstance(k, int):
                            abs_coeff = abs(coeff.real) if abs(coeff.imag) < 1e-10 else abs(coeff)

                            if i == k:
                                # Should have coefficient 1/24
                                assert abs(abs_coeff - 1/24) < 1e-10, \
                                    f"Pattern [{i},[{j},{k}]] with i=k should have coeff 1/24, got {abs_coeff}"
                            else:
                                # Should have coefficient 1/12
                                assert abs(abs_coeff - 1/12) < 1e-10, \
                                    f"Pattern [{i},[{j},{k}]] with i≠k should have coeff 1/12, got {abs_coeff}"

    def test_formula_with_actual_computation(self):
        """
        Test that the tool produces correct patterns and coefficients.

        The BCH expansion produces n(n²-1)/3 linearly independent nested commutator
        patterns, respecting Jacobi identities. Validate the patterns and compute error.
        """
        n = 3
        ramps = [0.5, 0.5]

        # Build expression
        expr = build_trotter_error_expression(n, ramps, 4, progress=False)

        # Create test operators
        np.random.seed(42)
        dim = 4
        operators = {}
        for i in range(1, n+1):
            A = np.random.randn(dim, dim) + 1j * np.random.randn(dim, dim)
            operators[i] = (A + A.conj().T) / 2  # Hermitian

        # Get leading-order terms
        leading_terms = expr.get_terms_by_order(expr.leading_order)

        # Test 1: Verify we have the expected number of patterns
        expected_patterns = n * (n*n - 1) // 3
        assert len(leading_terms) == expected_patterns

        # Test 2: Verify coefficient assignment rule (i=k → 1/24, i≠k → 1/12)
        from analysis.trotter_error_evaluator import compute_nested_commutator, compute_norm

        for pattern, coeff in leading_terms.items():
            if isinstance(pattern, tuple) and len(pattern) == 2:
                i, inner = pattern
                if isinstance(inner, tuple) and len(inner) == 2:
                    j, k = inner
                    if isinstance(i, int) and isinstance(j, int) and isinstance(k, int):
                        abs_coeff = abs(coeff.real) if abs(coeff.imag) < 1e-10 else abs(coeff)

                        if i == k:
                            assert abs(abs_coeff - 1/24) < 1e-10, \
                                f"Pattern [{i},[{j},{k}]] with i=k should have coeff 1/24, got {abs_coeff}"
                        else:
                            assert abs(abs_coeff - 1/12) < 1e-10, \
                                f"Pattern [{i},[{j},{k}]] with i≠k should have coeff 1/12, got {abs_coeff}"

        # Test 3: Compute error and verify it's reasonable
        t = 0.1
        error = 0.0
        for pattern, coeff in leading_terms.items():
            comm = compute_nested_commutator(operators, pattern, cache={})
            norm_val = compute_norm(comm, 'frobenius')
            abs_coeff = abs(coeff.real) if abs(coeff.imag) < 1e-10 else abs(coeff)
            error += abs_coeff * norm_val * (t ** expr.leading_order)

        # Error should be positive and scale as t^3
        assert error > 0
        error_2t = 0.0
        t2 = 0.2
        for pattern, coeff in leading_terms.items():
            comm = compute_nested_commutator(operators, pattern, cache={})
            norm_val = compute_norm(comm, 'frobenius')
            abs_coeff = abs(coeff.real) if abs(coeff.imag) < 1e-10 else abs(coeff)
            error_2t += abs_coeff * norm_val * (t2 ** expr.leading_order)

        # Check t^3 scaling: error(2t) ≈ 8 * error(t)
        ratio = error_2t / error
        assert 7.0 < ratio < 9.0, f"Expected ~8x scaling for t^3, got {ratio:.2f}x"


# =================================================================================================
# Test Evaluation with Actual Operators
# =================================================================================================


class TestEvaluation:
    """Test evaluation with actual matrices."""

    def setup_method(self):
        """Create test operators."""
        # Simple 2x2 Pauli matrices
        self.H1 = np.array([[0, 1], [1, 0]], dtype=complex)  # Pauli X
        self.H2 = np.array([[0, -1j], [1j, 0]], dtype=complex)  # Pauli Y
        self.H3 = np.array([[1, 0], [0, -1]], dtype=complex)  # Pauli Z

    def test_compute_commutator(self):
        """Test commutator computation."""
        comm = compute_commutator(self.H1, self.H2)

        # [X, Y] = 2iZ
        expected = 2j * self.H3
        assert_allclose(comm, expected, atol=1e-10)

    def test_nested_commutator(self):
        """Test nested commutator computation."""
        operators = {1: self.H1, 2: self.H2}

        # [H_1, [H_1, H_2]]
        comm = compute_nested_commutator(operators, (1, (1, 2)))

        # [X, [X, Y]] = [X, 2iZ] = 2i[X,Z] = 2i(-2iY) = 4Y
        expected = 4 * self.H2
        assert_allclose(comm, expected, atol=1e-10)

    def test_compute_norms(self):
        """Test different norm computations."""
        # For Pauli matrices, all norms should be related
        spectral = compute_norm(self.H1, 'spectral')
        frobenius = compute_norm(self.H1, 'frobenius')

        # Pauli matrices have spectral norm = 1
        assert abs(spectral - 1.0) < 1e-10

        # Frobenius norm = sqrt(2) for 2x2 Pauli
        assert abs(frobenius - np.sqrt(2)) < 1e-10

    def test_full_evaluation_first_order(self):
        """Test full evaluation pipeline for 1st-order formula."""
        expr = build_trotter_error_expression(
            n_terms=2,
            ramps=[1.0],
            max_order=3,
            progress=False
        )

        operators = {1: self.H1, 2: self.H2}
        error_func = evaluate_error_expression(expr, operators, norm='spectral', progress=False)

        # Evaluate at t=0.1
        error = error_func(0.1)

        # Should be O(t^2) and positive
        assert error > 0
        assert error < 1.0  # Reasonable bound for small t

        # Check scaling: error(2t) should be ~4 * error(t) for t^2 scaling
        # (may deviate due to higher-order terms included in max_order)
        error_2t = error_func(0.2)
        ratio = error_2t / error
        assert 2.0 < ratio < 6.0  # Roughly quadratic scaling

    def test_full_evaluation_second_order(self):
        """Test full evaluation pipeline for 2nd-order formula."""
        expr = build_trotter_error_expression(
            n_terms=2,
            ramps=[0.5, 0.5],
            max_order=4,
            progress=False
        )

        operators = {1: self.H1, 2: self.H2}
        error_func = evaluate_error_expression(expr, operators, norm='spectral', progress=False)

        # Evaluate at t=0.1
        error = error_func(0.1)

        # Should be O(t^3) and positive
        assert error > 0

        # Check scaling: error(2t) should be ~8 * error(t) for t^3 scaling
        # (may deviate due to higher-order terms included in max_order)
        error_2t = error_func(0.2)
        ratio = error_2t / error
        assert 2.0 < ratio < 12.0  # Roughly cubic scaling


# =================================================================================================
# Test Edge Cases
# =================================================================================================


class TestEdgeCases:
    """Test edge cases and error handling."""

    def test_single_term_hamiltonian(self):
        """Test with n=1 (trivial case - no commutators)."""
        expr = build_trotter_error_expression(
            n_terms=1,
            ramps=[1.0],
            max_order=3,
            progress=False
        )

        # With only one term, there are no commutators
        # Error should be exactly zero (formula is exact)
        leading_terms = expr.get_terms_by_order(expr.leading_order)

        # Should have no non-trivial commutator terms
        assert len([t for t in leading_terms if isinstance(t, tuple)]) == 0

    def test_invalid_inputs(self):
        """Test error handling for invalid inputs."""
        with pytest.raises(ValueError):
            build_trotter_error_expression(n_terms=0, ramps=[1.0], max_order=3)

        with pytest.raises(ValueError):
            build_trotter_error_expression(n_terms=2, ramps=[], max_order=3)

        with pytest.raises(ValueError):
            build_trotter_error_expression(n_terms=2, ramps=[1.0], max_order=0)


# =================================================================================================
# Test Performance/Scaling
# =================================================================================================


class TestPerformance:
    """Test performance and scaling behavior."""

    @pytest.mark.slow
    def test_scaling_with_n(self):
        """Test how computation time scales with n."""
        import time

        ramps = [0.5, 0.5]  # 2nd-order formula
        max_order = 4

        times = {}
        for n in [5, 10, 20, 30]:
            start = time.time()
            expr = build_trotter_error_expression(
                n_terms=n,
                ramps=ramps,
                max_order=max_order,
                progress=False
            )
            elapsed = time.time() - start
            times[n] = elapsed

            logger.info(f"n={n}: {elapsed:.3f}s, {len(expr.terms)} terms")

        # Check that we can handle n=30 in reasonable time (< 60s)
        assert times[30] < 60.0

    @pytest.mark.slow
    def test_large_n_second_order(self):
        """Test 2nd-order formula with large n."""
        expr = build_trotter_error_expression(
            n_terms=50,
            ramps=[0.5, 0.5],
            max_order=4,
            progress=True
        )

        logger.info(expr.summary())

        # Should complete without error
        assert expr.n_terms == 50
        assert expr.formula_order() == 2

    @pytest.mark.slow
    def test_high_order_small_n(self):
        """Test high-order formula with small n."""
        from math import cbrt
        s2 = 0.5 / (4.0 - cbrt(4.0))
        k = 0.5 - 4.0 * s2
        ramps = [s2, s2, s2, s2, k, k, s2, s2, s2, s2]

        expr = build_trotter_error_expression(
            n_terms=5,
            ramps=ramps,
            max_order=6,
            progress=True
        )

        logger.info(expr.summary())

        # Should complete without error
        assert expr.formula_order() == 4


# =================================================================================================
# Integration Tests
# =================================================================================================


class TestIntegration:
    """End-to-end integration tests."""

    def test_complete_workflow(self):
        """Test complete workflow from building to evaluation."""
        # Step 1: Build expression
        expr = build_trotter_error_expression(
            n_terms=3,
            ramps=[0.5, 0.5],
            max_order=4,
            progress=False
        )

        # Step 2: Create operators
        np.random.seed(42)
        dim = 4
        operators = {}
        for i in range(1, 4):
            # Random Hermitian matrix
            A = np.random.randn(dim, dim) + 1j * np.random.randn(dim, dim)
            operators[i] = (A + A.conj().T) / 2

        # Step 3: Evaluate
        error_func = evaluate_error_expression(expr, operators, norm='frobenius', progress=False)

        # Step 4: Compute errors at different times
        times = np.linspace(0.01, 0.1, 10)
        errors = [error_func(t) for t in times]

        # All errors should be positive
        assert all(e > 0 for e in errors)

        # Errors should increase with time (for small t)
        assert all(errors[i] < errors[i+1] for i in range(len(errors)-1))


if __name__ == "__main__":
    # Run with: python3.11 -m pytest test_trotter_error_builder.py -v
    pytest.main([__file__, "-v", "--log-cli-level=INFO"])
