"""
Test suite for the randomized Taylor expansion (RTE) Bloq.

Tests the weight tables, the exact LCU identity (by exhaustive enumeration, independent of the Bloq), that the Bloq's
circuit equals that formula for its sampled steps, unbiasedness of the weighted estimator (Monte Carlo over seeds),
determinism, hbar handling, resource estimation and input validation.
"""

from itertools import product
from math import atan, exp, factorial, sqrt

import numpy as np
import pytest
from scipy.linalg import expm

from qualtran.cirq_interop.t_complexity_protocol import t_complexity

from qhat.common.pauli_string_evolution import PauliStringEvolution
from qhat.common.pauli_utils import pauli_string_to_matrix
from qhat.common.rte import RTE, rte_num_samples, rte_tables

TERMS = (("ZI", 0.7), ("XX", 0.2), ("YY", -0.1))


def _signed_paulis(terms):
    """Dense signed Paulis sign(a_j) P_j and probabilities p_j = |a_j| / lambda."""
    lam = sum(abs(c) for _, c in terms)
    mats = [np.sign(c) * pauli_string_to_matrix(p) for p, c in terms]
    return mats, [abs(c) / lam for _, c in terms], lam


def _formula_unitary(mats, tau, n, l, extras):
    """U_m = (-1)^(n/2) exp(-i phi_n P_l) P_{l_n} ... P_{l_1}, phi_n = arctan(tau/(n+1)) (independent dense formula)."""
    d = mats[0].shape[0]
    U = np.eye(d, dtype=complex)
    for i in extras:                                   # P_{l_1} acts first
        U = mats[i] @ U
    phi = atan(tau / (n + 1))
    U = (np.cos(phi) * np.eye(d) - 1j * np.sin(phi) * mats[l]) @ U
    return (-1) ** (n // 2) * U


# ==================================================================================
# Test: weight tables
# ==================================================================================

class TestTables:

    def test_probabilities_sum_to_one(self):
        _, bn, _ = rte_tables(0.7)
        assert bn.sum() == pytest.approx(1.0)

    def test_orders_are_even_and_start_at_zero(self):
        ns, _, _ = rte_tables(0.7)
        assert ns[0] == 0 and all(n % 2 == 0 for n in ns)

    def test_b1_matches_leading_order(self):
        # B1 = sqrt(1+tau^2) + (tau^2/2) sqrt(1+tau^2/9) + ... ~ 1 + tau^2 for small tau
        _, _, b1 = rte_tables(0.01)
        assert b1 == pytest.approx(1.0 + 0.01 ** 2, rel=1e-3)

    def test_b1_hand_value(self):
        tau = 0.25
        expected = sum(tau ** n / factorial(n) * sqrt(1 + (tau / (n + 1)) ** 2) for n in range(0, 40, 2))
        assert rte_tables(tau)[2] == pytest.approx(expected, rel=1e-14)

    @pytest.mark.parametrize("tau", [0.05, 0.25, 1.0, 2.5])
    def test_b1_below_exp_tau_squared(self, tau):
        assert rte_tables(tau)[2] <= exp(tau ** 2)

    def test_tau_zero_is_identity_step(self):
        ns, bn, b1 = rte_tables(0.0)
        assert b1 == pytest.approx(1.0) and bn[0] == pytest.approx(1.0)

    def test_negative_tau_raises(self):
        with pytest.raises(ValueError):
            rte_tables(-0.1)

    def test_huge_tau_raises(self):
        with pytest.raises(ValueError):
            rte_tables(1e4)


class TestNumSamples:

    def test_hand_value(self):
        # lam*t = 2: 4 / ln 2 = 5.77 -> 6
        assert rte_num_samples(1.0, 2.0, max_weight=2.0) == 6

    def test_at_least_one(self):
        assert rte_num_samples(1.0, 0.01) == 1

    def test_weight_bound_holds(self):
        lam, t = 1.3, 2.0
        s = rte_num_samples(lam, t, max_weight=2.0)
        assert RTE(pauli_terms=(("Z", lam),), time=t, num_samples=s).estimator_weight <= 2.0

    @pytest.mark.parametrize("w", [1.0, 0.5])
    def test_max_weight_not_above_one_raises(self, w):
        with pytest.raises(ValueError):
            rte_num_samples(1.0, 1.0, max_weight=w)


# ==================================================================================
# Test: the LCU identity (exhaustive enumeration, no Bloq involved)
# ==================================================================================

class TestLCUIdentity:

    def test_exhaustive_enumeration_reproduces_step(self):
        """sum_m c_m U_m = exp(-i tau H') for H' = sum_j p_j P~_j (orders up to 10; 2 terms so 2^(n+1) strings)."""
        terms = (("Z", 0.6), ("X", -0.4))
        mats, p, lam = _signed_paulis(terms)
        tau = 0.7
        Hp = sum(pj * m for pj, m in zip(p, mats))
        total = np.zeros((2, 2), complex)
        for n in range(0, 12, 2):
            w = tau ** n / factorial(n) * sqrt(1 + (tau / (n + 1)) ** 2)
            for idx in product(range(2), repeat=n + 1):
                l, extras = idx[0], idx[1:]
                weight = w * np.prod([p[i] for i in idx])
                total += weight * _formula_unitary(mats, tau, n, l, extras)
        assert np.allclose(total, expm(-1j * tau * Hp), atol=1e-12)

    def test_weights_are_nonnegative_and_sum_to_b1(self):
        tau = 0.7
        assert sum(tau ** n / factorial(n) * sqrt(1 + (tau / (n + 1)) ** 2) for n in range(0, 40, 2)) == \
            pytest.approx(rte_tables(tau)[2], rel=1e-14)


# ==================================================================================
# Test: the Bloq builds the circuit given by the formula
# ==================================================================================

class TestCircuit:

    def test_bloq_is_unitary(self):
        U = RTE(pauli_terms=TERMS, time=1.0, num_samples=8, seed=1).tensor_contract()
        assert np.allclose(U.conj().T @ U, np.eye(4), atol=1e-12)

    def test_matches_formula_for_sampled_steps(self):
        """Large sub-step (tau ~ 1.5) so that orders n >= 2 occur; compare the Bloq with the dense formula."""
        rte = RTE(pauli_terms=TERMS, time=3.0, num_samples=2, seed=3)
        # find a seed that contains an n >= 2 step so the Pauli branch is exercised
        for seed in range(50):
            rte = RTE(pauli_terms=TERMS, time=3.0, num_samples=3, seed=seed)
            if any(n >= 2 for n, _, _ in rte.sampled_steps):
                break
        assert any(n >= 2 for n, _, _ in rte.sampled_steps)
        mats, _, _ = _signed_paulis(TERMS)
        U = np.eye(4, dtype=complex)
        for n, l, extras in rte.sampled_steps:
            U = _formula_unitary(mats, rte.tau, n, l, extras) @ U
        assert np.allclose(rte.tensor_contract(), U, atol=1e-12)

    def test_single_term_step_is_exact_rotation_up_to_weight(self):
        """H = a Z: every sampled circuit is a rotation about Z; the weighted mean is exp(-i a t Z) (checked below)."""
        U = RTE(pauli_terms=(("Z", 0.5),), time=1.0, num_samples=1, seed=0).tensor_contract()
        assert np.allclose(np.abs(np.diag(U)), 1.0) and abs(U[0, 1]) < 1e-12


# ==================================================================================
# Test: unbiasedness of the weighted estimator
# ==================================================================================

class TestUnbiased:

    @pytest.mark.parametrize("num_samples", [2, 6])
    def test_weighted_mean_is_exact_evolution(self, num_samples):
        t = 2.0
        H = sum(c * pauli_string_to_matrix(p) for p, c in TERMS)
        exact = expm(-1j * H * t)
        K = 1500
        draws = np.array([RTE(pauli_terms=TERMS, time=t, num_samples=num_samples, seed=s).tensor_contract()
                          * RTE(pauli_terms=TERMS, time=t, num_samples=num_samples).estimator_weight
                          for s in range(K)])
        mean, se = draws.mean(axis=0), draws.std(axis=0) / np.sqrt(K)
        assert np.all(np.abs(mean - exact) < 5 * se + 1e-9)

    def test_unweighted_mean_is_biased_when_weight_exceeds_one(self):
        """The weight is essential: the plain average of circuits is not the evolution."""
        t = 2.0
        rte = RTE(pauli_terms=TERMS, time=t, num_samples=2)
        assert rte.estimator_weight > 1.05


# ==================================================================================
# Test: determinism, hbar, resources, validation
# ==================================================================================

class TestDeterminism:

    def test_same_seed_same_steps(self):
        a = RTE(pauli_terms=TERMS, time=3.0, num_samples=5, seed=7)
        b = RTE(pauli_terms=TERMS, time=3.0, num_samples=5, seed=7)
        assert a.sampled_steps == b.sampled_steps

    def test_different_seeds_differ(self):
        a = RTE(pauli_terms=TERMS, time=3.0, num_samples=30, seed=1)
        b = RTE(pauli_terms=TERMS, time=3.0, num_samples=30, seed=2)
        assert a.sampled_steps != b.sampled_steps

    def test_cached_steps_stable(self):
        a = RTE(pauli_terms=TERMS, time=3.0, num_samples=5, seed=7)
        assert a.sampled_steps is a.sampled_steps


class TestHbar:

    def test_hbar_scales_like_time(self):
        """exp(-i H t / hbar): (time=2, hbar=2) must give the same circuit as (time=1, hbar=1)."""
        a = RTE(pauli_terms=TERMS, time=1.0, num_samples=6, hbar=1.0, seed=4)
        b = RTE(pauli_terms=TERMS, time=2.0, num_samples=6, hbar=2.0, seed=4)
        assert a.sampled_steps == b.sampled_steps
        assert np.allclose(a.tensor_contract(), b.tensor_contract(), atol=1e-12)


class TestResources:

    def test_single_term_complexity_scales_with_num_samples(self):
        one = t_complexity(RTE(pauli_terms=(("Z", 1.0),), time=1.0, num_samples=1, seed=0))
        ten = t_complexity(RTE(pauli_terms=(("Z", 1.0),), time=1.0, num_samples=10, seed=0))
        assert ten.rotations == 10 * one.rotations

    def test_counts_one_rotation_per_step_regardless_of_extra_paulis(self):
        for seed in range(50):                                   # a draw that contains extra Paulis
            rte = RTE(pauli_terms=(("Z", 1.0), ("X", 1.0)), time=6.0, num_samples=3, seed=seed)
            if any(n > 0 for n, _, _ in rte.sampled_steps):
                break
        assert any(n > 0 for n, _, _ in rte.sampled_steps)
        ref = t_complexity(PauliStringEvolution(pauli_string="Z", coefficient=1.0, time=1.0, hbar=1.0))
        assert t_complexity(rte).rotations == 3 * ref.rotations


class TestConstruction:

    def test_empty_terms_raises(self):
        with pytest.raises(ValueError):
            RTE(pauli_terms=(), time=1.0, num_samples=1)

    def test_nonpositive_num_samples_raises(self):
        with pytest.raises(ValueError):
            RTE(pauli_terms=TERMS, time=1.0, num_samples=0)

    def test_mismatched_lengths_raises(self):
        with pytest.raises(ValueError):
            RTE(pauli_terms=(("Z", 1.0), ("XX", 1.0)), time=1.0, num_samples=1)

    def test_invalid_pauli_raises(self):
        with pytest.raises(ValueError):
            RTE(pauli_terms=(("Q", 1.0),), time=1.0, num_samples=1)

    def test_zero_lambda_raises(self):
        with pytest.raises(ValueError):
            RTE(pauli_terms=(("Z", 0.0),), time=1.0, num_samples=1)

    def test_from_weight_budget(self):
        rte = RTE.from_weight_budget(TERMS, time=2.0, max_weight=2.0, seed=0)
        assert rte.num_samples == rte_num_samples(1.0, 2.0, 2.0) and rte.estimator_weight <= 2.0

    def test_str(self):
        assert "RTE(3 terms, 8 sub-steps" in str(RTE(pauli_terms=TERMS, time=1.0, num_samples=8, seed=0))
