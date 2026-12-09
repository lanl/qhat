"""
Tests for exact computation of Trotter error coefficients.

Includes:
- Analytical validation with hand-calculable test cases
- Edge cases and boundary conditions
- Basic function validation
"""

import numpy as np
from openfermion import QubitOperator
import sys
import os

from qhat.analysis.trotter_coefficients_fast import (
    compute_C1_exact,
    compute_C21_exact,
    compute_C22_exact,
    generate_all_pairs,
    generate_all_triples,
    preprocess_pauli_terms,
    trotter_error_estimator_fast,
)


# =============================================================================
# Basic Function Tests
# =============================================================================

def test_generate_pairs():
    """Test deterministic pair generation."""
    pairs = generate_all_pairs(5)
    assert len(pairs) == 10, f"Expected 10 pairs, got {len(pairs)}"
    # Verify all pairs are unique
    pair_set = set(tuple(p) for p in pairs)
    assert len(pair_set) == 10, "Pairs should be unique"
    print("✓ Test passed: generate_all_pairs")


def test_generate_triples():
    """Test deterministic triple generation."""
    triples = generate_all_triples(5)
    # Ordered (i, j) with i, j > k, i == j allowed (the commutator is not symmetric
    # in i, j): k=0: 4^2=16, k=1: 3^2=9, k=2: 2^2=4, k=3: 1 -> 30 (was C(5,3)=10)
    assert len(triples) == 30, f"Expected 30 triples, got {len(triples)}"
    print("✓ Test passed: generate_all_triples")


# =============================================================================
# Analytical Validation Tests
# =============================================================================

def test_two_anticommuting_paulis():
    """
    H = X₀ + Y₀

    Expected: C1 = 2, C21 = 4 (only i = j = Y: ||[Y,[Y,X]]|| = 4), C22 = 4
    Therefore: C1_est = 1.0, C2_est = 4/12 + 4/24 = 0.5
    (C21 includes the i = j terms; without them it would be 0.)
    """
    H1 = QubitOperator('X0', 1.0)
    H2 = QubitOperator('Y0', 1.0)
    terms = [H1, H2]

    c1_ex, c2_ex = trotter_error_estimator_fast(terms, 10, mode='exact')
    c1_auto, c2_auto = trotter_error_estimator_fast(terms, 60, mode='monte_carlo', auto_exact=True)

    expected_c1 = 1.0
    expected_c2 = 0.5

    assert abs(c1_ex - expected_c1) < 1e-10, f"Exact C1: got {c1_ex}, expected {expected_c1}"
    assert abs(c2_ex - expected_c2) < 1e-10, f"Exact C2: got {c2_ex}, expected {expected_c2}"
    assert abs(c1_auto - expected_c1) < 1e-10, f"Auto C1: got {c1_auto}, expected {expected_c1}"
    assert abs(c2_auto - expected_c2) < 1e-10, f"Auto C2: got {c2_auto}, expected {expected_c2}"

    print("✓ Test passed: Two anticommuting Paulis")


def test_three_mutually_anticommuting():
    """
    H = X₀ + Y₀ + Z₀

    Expected: C1 = 6, C22 = 12 (three pairs, each 4).
    C21: nonzero only for i = j: (1,1,0), (2,2,0), (2,2,1), each 4 -> 12;
    mixed (i != j) triples vanish since [Z,X] ~ Y commutes with Y, etc.
    Therefore: C1_est = 3.0, C2_est = 12/12 + 12/24 = 1.5
    (C21 includes the i = j terms; without them C21 = 0, giving 0.5)
    """
    H1 = QubitOperator('X0', 1.0)
    H2 = QubitOperator('Y0', 1.0)
    H3 = QubitOperator('Z0', 1.0)
    terms = [H1, H2, H3]

    c1_ex, c2_ex = trotter_error_estimator_fast(terms, 10, mode='exact')

    expected_c1 = 3.0
    expected_c2 = 1.5

    assert abs(c1_ex - expected_c1) < 1e-10, f"C1: got {c1_ex}, expected {expected_c1}"
    assert abs(c2_ex - expected_c2) < 1e-10, f"C2: got {c2_ex}, expected {expected_c2}"

    print("✓ Test passed: Three mutually anticommuting Paulis")


def test_commuting_paulis():
    """
    H = X₀ + X₁ (commuting)

    Expected: C1 = 0, C2 = 0
    """
    H1 = QubitOperator('X0', 1.0)
    H2 = QubitOperator('X1', 1.0)
    terms = [H1, H2]

    c1_ex, c2_ex = trotter_error_estimator_fast(terms, 10, mode='exact')

    assert abs(c1_ex) < 1e-10, f"C1: got {c1_ex}, expected 0.0"
    assert abs(c2_ex) < 1e-10, f"C2: got {c2_ex}, expected 0.0"

    print("✓ Test passed: Commuting Paulis")


def test_non_unit_coefficients():
    """
    H = 2X₀ + 3Y₀

    Expected: C1 = 12, C21 = 4*3^2*2 = 72 (i = j = Y), C22 = 4*2^2*3 = 48
    Therefore: C1_est = 6.0, C2_est = 72/12 + 48/24 = 8.0
    (C21 includes the i = j term; without it C2_est would be 2.0)
    """
    H1 = QubitOperator('X0', 2.0)
    H2 = QubitOperator('Y0', 3.0)
    terms = [H1, H2]

    c1_ex, c2_ex = trotter_error_estimator_fast(terms, 10, mode='exact')

    expected_c1 = 6.0
    expected_c2 = 8.0

    assert abs(c1_ex - expected_c1) < 1e-10, f"C1: got {c1_ex}, expected {expected_c1}"
    assert abs(c2_ex - expected_c2) < 1e-10, f"C2: got {c2_ex}, expected {expected_c2}"

    print("✓ Test passed: Non-unit coefficients")


# =============================================================================
# Edge Cases
# =============================================================================

def test_single_term():
    """N=1: Single term - no pairs or triples."""
    terms = [QubitOperator('X0', 1.0)]
    c1, c2 = trotter_error_estimator_fast(terms, 10, mode='exact')

    assert c1 == 0.0, f"Expected C1=0, got {c1}"
    assert c2 == 0.0, f"Expected C2=0, got {c2}"
    print("✓ Test passed: N=1 (single term)")


def test_two_terms_minimum_pairs():
    """N=2: Minimum for pairs, no triples."""
    terms = [QubitOperator('X0', 1.0), QubitOperator('Y0', 1.0)]
    c1, c2 = trotter_error_estimator_fast(terms, 10, mode='exact')

    assert c1 > 0, f"Expected C1>0, got {c1}"
    assert c2 > 0, f"Expected C2>0, got {c2}"
    print("✓ Test passed: N=2 (minimum for pairs)")


def test_three_terms_minimum_triples():
    """N=3: Minimum for triples."""
    terms = [
        QubitOperator('X0', 1.0),
        QubitOperator('Y0', 1.0),
        QubitOperator('Z0', 1.0)
    ]
    c1, c2 = trotter_error_estimator_fast(terms, 10, mode='exact')

    assert c1 > 0, f"Expected C1>0, got {c1}"
    assert c2 > 0, f"Expected C2>0, got {c2}"
    print("✓ Test passed: N=3 (minimum for triples)")


def test_all_commute():
    """All terms commute - should give zeros."""
    terms = [
        QubitOperator('X0', 1.0),
        QubitOperator('X1', 1.0),
        QubitOperator('X2', 1.0),
        QubitOperator('X3', 1.0)
    ]
    c1, c2 = trotter_error_estimator_fast(terms, 10, mode='exact')

    assert abs(c1) < 1e-10, f"Expected C1≈0, got {c1}"
    assert abs(c2) < 1e-10, f"Expected C2≈0, got {c2}"
    print("✓ Test passed: All commuting terms")


def test_mixed_commuting_anticommuting():
    """Mix of commuting and anticommuting terms."""
    terms = [
        QubitOperator('X0', 1.0),  # anticommutes with Y0
        QubitOperator('Y0', 1.0),  # anticommutes with X0
        QubitOperator('X1', 1.0),  # commutes with above
        QubitOperator('Y1', 1.0)   # anticommutes with X1
    ]
    c1, c2 = trotter_error_estimator_fast(terms, 10, mode='exact')

    # Expected: 2 pairs contribute (X0,Y0) and (X1,Y1)
    # C1 = 2+2 = 4, so C1_est = 2.0
    assert abs(c1 - 2.0) < 1e-10, f"Expected C1=2.0, got {c1}"
    assert c2 > 0, f"Expected C2>0, got {c2}"
    print("✓ Test passed: Mixed commuting/anticommuting")


def test_zero_coefficients():
    """Terms with zero coefficients should not contribute."""
    terms = [
        QubitOperator('X0', 0.0),
        QubitOperator('Y0', 1.0),
        QubitOperator('Z0', 1.0)
    ]
    c1, c2 = trotter_error_estimator_fast(terms, 10, mode='exact')

    # Only Y0-Z0 pair contributes: C1 = 2, so C1_est = 1.0
    assert abs(c1 - 1.0) < 1e-10, f"Expected C1=1.0, got {c1}"
    print("✓ Test passed: Zero coefficients")


def test_complex_coefficients():
    """Complex coefficients should work correctly."""
    terms = [
        QubitOperator('X0', 1.0 + 1.0j),
        QubitOperator('Y0', 2.0 - 0.5j)
    ]
    c1, c2 = trotter_error_estimator_fast(terms, 10, mode='exact')

    # |ab| = sqrt(2.5^2 + 1.5^2) = sqrt(8.5)
    expected = np.sqrt(8.5)
    assert abs(c1 - expected) < 1e-10, f"Expected C1={expected}, got {c1}"
    print("✓ Test passed: Complex coefficients")


def test_large_coefficients():
    """Large coefficients should scale correctly."""
    terms = [
        QubitOperator('X0', 100.0),
        QubitOperator('Y0', 200.0)
    ]
    c1, c2 = trotter_error_estimator_fast(terms, 10, mode='exact')

    # C1 = 2|100*200| = 40000, so C1_est = 20000
    assert abs(c1 - 20000.0) < 1e-8, f"Expected C1=20000, got {c1}"
    print("✓ Test passed: Large coefficients")


# =============================================================================
# Test Runner
# =============================================================================

if __name__ == "__main__":
    print("="*70)
    print("EXACT COMPUTATION TESTS")
    print("="*70)
    print()

    # Basic function tests
    print("Basic Function Tests:")
    test_generate_pairs()
    test_generate_triples()
    print()

    # Analytical tests
    print("Analytical Validation:")
    test_two_anticommuting_paulis()
    test_three_mutually_anticommuting()
    test_commuting_paulis()
    test_non_unit_coefficients()
    print()

    # Edge cases
    print("Edge Cases:")
    test_single_term()
    test_two_terms_minimum_pairs()
    test_three_terms_minimum_triples()
    test_all_commute()
    test_mixed_commuting_anticommuting()
    test_zero_coefficients()
    test_complex_coefficients()
    test_large_coefficients()
    print()

    print("="*70)
    print("✅ ALL EXACT COMPUTATION TESTS PASSED!")
    print("="*70)
