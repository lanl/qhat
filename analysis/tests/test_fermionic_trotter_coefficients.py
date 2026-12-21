"""
Tests for the exact native Trotter error coefficients (`fermionic_trotter_coefficients.py`).

The pinned cases are the two orders of n_0 and B_01 from the plan (unit values, for hand
derivation) and a non-special companion.  Dense matrices are the oracle: the actual error of one
first-order or Strang step, at positive and negative times, must stay below the bound, and the
sums must cover the exact bracket norms of a real tensor file loaded through QHAT's loader.
"""

from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm

import qhat.analysis.fermionic_trotter_coefficients as native
from qhat.analysis.config_types import HamiltonianConfiguration
from qhat.analysis.fermionic_trotter_coefficients import (
    CoefficientSums, coefficient_sums, fermionic_trotter_error_coefficients)
from qhat.analysis.hamiltonian import load_numpy
from qhat.common.terms import fermionic_term
from qhat.common.terms.anti_hermitian_binomial_term import AntiHermitianBinomialTerm
from qhat.common.terms.fermion_expression import commutator, norm_bound
from qhat.common.terms.hermitian_binomial_term import HermitianBinomialTerm
from qhat.common.terms.hermitian_monomial_term import HermitianMonomialTerm
from qhat.common.terms.identity_term import IdentityTerm
from qhat.common.terms.single_pauli_term import SinglePauliTerm

TENSOR_FILE = Path(__file__).parent.parent / "examples/Be-H_1.30_sto-6g_as-003-003.tensors.npz"

G = 1.3 - 0.4j          # |G|^2 = 1.85


def density(n, occupied, c):
    return HermitianMonomialTerm(n, occupied, c)


def hop(n, create, annihilate, g, occupied=()):
    return HermitianBinomialTerm(n, create, annihilate, occupied, g)


def reference_sums(terms):
    """The three sums by their definitions, with no skipping, from the public bracket functions."""
    terms = [t for t in terms if not isinstance(t, IdentityTerm)]
    n = len(terms)
    pair = sum(norm_bound(commutator(terms[j], terms[k])) for k in range(n) for j in range(k + 1, n))
    repeated = sum(norm_bound(commutator(terms[k], commutator(terms[j], terms[k])))
                   for k in range(n) for j in range(k + 1, n))
    later = sum(norm_bound(commutator(terms[i], commutator(terms[j], terms[k])))
                for k in range(n) for j in range(k + 1, n) for i in range(k + 1, n))
    return pair, repeated, later


def dense_exact_sums(terms):
    """The same sums with exact spectral norms of dense brackets (a lower bound on each sum)."""
    m = [t.to_dense_matrix() for t in terms if not isinstance(t, IdentityTerm)]
    comm = lambda a, b: a @ b - b @ a
    norm = lambda a: np.linalg.norm(a, 2)
    n = len(m)
    pair = repeated = later = 0.0
    for k in range(n):
        for j in range(k + 1, n):
            q = comm(m[j], m[k])
            pair += norm(q)
            repeated += norm(comm(m[k], q))
            later += sum(norm(comm(m[i], q)) for i in range(k + 1, n))
    return pair, repeated, later


def step_errors(terms, tau):
    """Spectral-norm errors of one first-order step and one Strang step (H_0 outside) of duration
    tau, against exp(-i tau H)."""
    m = [t.to_dense_matrix() for t in terms]
    exact = expm(-1j * tau * sum(m))
    lie = np.eye(len(exact), dtype=complex)
    for h in reversed(m):            # H_0 acts first
        lie = lie @ expm(-1j * tau * h)
    half = [expm(-0.5j * tau * h) for h in m]
    strang = np.eye(len(exact), dtype=complex)
    for h in half + half[::-1]:      # H_0 is the outermost factor on both sides
        strang = strang @ h
    return np.linalg.norm(lie - exact, 2), np.linalg.norm(strang - exact, 2)


# =============================================================================
# Pinned cases from the plan
# =============================================================================

def test_unit_case_in_both_orders():
    n0, b01 = density(2, (0,), 1.0), hop(2, (0,), (1,), 1.0)
    assert coefficient_sums([n0, b01]) == (1.0, 1.0, 4.0)
    assert coefficient_sums([b01, n0]) == (1.0, 4.0, 1.0)
    assert fermionic_trotter_error_coefficients([n0, b01]) == (0.5, 1 / 24 + 4 / 12)
    assert fermionic_trotter_error_coefficients([b01, n0]) == (0.5, 4 / 24 + 1 / 12)


def test_non_special_companion_in_both_orders():
    n0, b = density(2, (0,), 0.7), hop(2, (0,), (1,), G)
    pair, repeated, later = 0.7 * abs(G), 0.7 ** 2 * abs(G), 4 * 0.7 * 1.85
    assert coefficient_sums([n0, b]) == pytest.approx((pair, repeated, later), rel=1e-13)
    assert coefficient_sums([b, n0]) == pytest.approx((pair, later, repeated), rel=1e-13)
    assert fermionic_trotter_error_coefficients([n0, b]) == pytest.approx(
        (pair / 2, repeated / 24 + later / 12), rel=1e-13)


def test_both_repeated_index_contributions():
    # With two terms the outer sums hold only repeated indices: [H_0, [H_1, H_0]] (outer index
    # k) and [H_1, [H_1, H_0]] (i == j).  Dropping either makes a sum zero.
    n0, b = density(2, (0,), 0.7), hop(2, (0,), (1,), G)
    sums = coefficient_sums([n0, b])
    assert sums.repeated_outer_sum == pytest.approx(norm_bound(commutator(n0, commutator(b, n0))))
    assert sums.later_outer_sum == pytest.approx(norm_bound(commutator(b, commutator(b, n0))))
    # Three terms, where i != j also contributes.
    terms = [density(3, (1,), -0.83), hop(3, (0,), (1,), G), hop(3, (1,), (2,), 0.45 + 0.6j)]
    assert coefficient_sums(terms) == pytest.approx(reference_sums(terms), rel=1e-13)


def test_identity_at_any_position_changes_nothing():
    terms = [density(3, (1,), -0.83), hop(3, (0,), (1,), G), hop(3, (1,), (2,), 0.45 + 0.6j)]
    expected = coefficient_sums(terms)
    for position in range(len(terms) + 1):
        with_identity = terms[:position] + [IdentityTerm(3, 0.29)] + terms[position:]
        assert coefficient_sums(with_identity) == expected


def test_all_commuting_input_is_zero():
    terms = [hop(4, (0,), (1,), 0.3 + 0.2j), density(4, (2,), -0.6), density(4, (0, 1), 0.41),
             density(4, (3,), 1.7), density(4, (2, 3), -0.23)]
    assert coefficient_sums(terms) == (0.0, 0.0, 0.0)
    assert fermionic_trotter_error_coefficients(terms) == (0.0, 0.0)


def test_first_order_skips_the_double_brackets(monkeypatch):
    terms = [density(3, (1,), -0.83), hop(3, (0,), (1,), G), hop(3, (1,), (2,), 0.45 + 0.6j)]
    full = coefficient_sums(terms)
    calls = []
    real = native.bracket_words
    monkeypatch.setattr(native, "bracket_words", lambda a, b: calls.append(1) or real(a, b))
    assert coefficient_sums(terms, second_order=False) == CoefficientSums(full.pair_sum, None, None)
    assert len(calls) == 3          # one per pair, no outer brackets
    assert fermionic_trotter_error_coefficients(terms, second_order=False) == (
        full.pair_sum / 2, None)


# =============================================================================
# Dense step errors
# =============================================================================

@pytest.mark.parametrize("tau", [0.013, -0.013, 0.31, -0.31, 1.7, -1.7])
def test_dense_steps_are_bounded_with_the_first_term_outside(tau):
    # A small outer hop and a large inner one: the Strang error with H_0 outside is above the
    # bound computed for the reverse order, so this checks which factor is the outer one.
    terms = [hop(3, (1,), (2,), 0.04 - 0.05j), hop(3, (0,), (2,), 1.4 + 0.75j)]
    c1, c2 = fermionic_trotter_error_coefficients(terms)
    _, c2_reversed = fermionic_trotter_error_coefficients(terms[::-1])
    lie, strang = step_errors(terms, tau)
    assert lie <= tau ** 2 * c1
    assert strang <= abs(tau) ** 3 * c2
    assert strang > abs(tau) ** 3 * c2_reversed


@pytest.mark.parametrize("tau", [0.37, -0.37, 1.3, -1.3])
def test_dense_steps_are_bounded_for_the_companion_in_both_orders(tau):
    n0, b = density(2, (0,), 0.7), hop(2, (0,), (1,), G)
    for terms in ([n0, b], [b, n0]):
        c1, c2 = fermionic_trotter_error_coefficients(terms)
        lie, strang = step_errors(terms, tau)
        assert lie <= tau ** 2 * c1
        assert strang <= abs(tau) ** 3 * c2


# =============================================================================
# A real tensor file through QHAT's loader
# =============================================================================

@pytest.fixture(scope="module")
def file_terms():
    config = HamiltonianConfiguration()
    config.load_second_quantization(str(TENSOR_FILE), term_family="fermionic")
    return load_numpy(config).terms()


def test_real_file_bounds_cover_dense_brackets_and_steps(file_terms):
    sums = coefficient_sums(file_terms)
    assert sums == pytest.approx(reference_sums(file_terms), rel=1e-12)
    dense = dense_exact_sums(file_terms)
    assert all(native_sum >= exact * (1 - 1e-12) for native_sum, exact in zip(sums, dense))
    c1, c2 = fermionic_trotter_error_coefficients(file_terms)
    for tau in (0.023, -0.023, 0.41, -0.41):
        lie, strang = step_errors(file_terms, tau)
        assert lie <= tau ** 2 * c1
        assert strang <= abs(tau) ** 3 * c2


def test_no_pauli_or_dense_conversion(file_terms, monkeypatch):
    expected = coefficient_sums(file_terms)
    def forbidden(*args, **kwargs):
        raise AssertionError("native coefficients must not convert terms")
    for cls in (fermionic_term.FermionicTerm, HermitianMonomialTerm, HermitianBinomialTerm):
        monkeypatch.setattr(cls, "to_pauli_strings", forbidden)
        monkeypatch.setattr(cls, "to_dense_matrix", forbidden)
    monkeypatch.setattr(fermionic_term, "dense_matrix_from_words", forbidden)
    assert coefficient_sums(file_terms) == expected


# =============================================================================
# Rejected inputs
# =============================================================================

def test_rejects_mixed_widths():
    with pytest.raises(ValueError, match="widths"):
        coefficient_sums([density(2, (0,), 0.7), hop(3, (0,), (1,), G)])
    with pytest.raises(ValueError, match="widths"):
        coefficient_sums([density(2, (0,), 0.7), IdentityTerm(3, 0.29)])


def test_rejects_a_non_hermitian_factor():
    k = AntiHermitianBinomialTerm(2, (0,), (1,), (), G)
    with pytest.raises(ValueError, match="not Hermitian"):
        coefficient_sums([density(2, (0,), 0.7), k])


def test_rejects_pauli_terms():
    with pytest.raises(TypeError, match="fermionic terms"):
        coefficient_sums([density(3, (0,), 0.7), SinglePauliTerm("ZZI", 0.37)])
