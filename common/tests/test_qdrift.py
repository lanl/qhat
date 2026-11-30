"""
Test suite for the qDRIFT Bloq.

Tests preprocessing (lambda, probabilities), sample-count estimation, determinism of the
random sampling, unitary correctness against exact matrix exponentiation, resource estimation,
and input validation.
"""

import numpy as np
import pytest
from scipy.linalg import expm

from qualtran.cirq_interop.t_complexity_protocol import t_complexity

from qhat.common.pauli_utils import pauli_string_to_matrix
from qhat.common.qdrift import (
    QDrift,
    qdrift_lambda_and_probabilities,
    qdrift_num_samples,
)


# ==================================================================================
# Test: lambda and probability preprocessing
# ==================================================================================

class TestLambdaAndProbabilities:
    """Test qdrift_lambda_and_probabilities against hand-computed values."""

    def test_qdrift_tex_capstone_example(self):
        """H = 0.7 Z0 + 0.2 X0X1 - 0.1 Y0Y1 -> lambda=1.0, p=(0.7, 0.2, 0.1)."""
        terms = [("Z", 0.7), ("XX", 0.2), ("YY", -0.1)]
        lam, probabilities = qdrift_lambda_and_probabilities(terms)
        assert lam == pytest.approx(1.0)
        assert probabilities == pytest.approx((0.7, 0.2, 0.1))

    def test_single_term(self):
        lam, probabilities = qdrift_lambda_and_probabilities([("X", 2.5)])
        assert lam == pytest.approx(2.5)
        assert probabilities == pytest.approx((1.0,))

    def test_negative_coefficients_use_magnitude(self):
        lam, probabilities = qdrift_lambda_and_probabilities([("X", -1.0), ("Z", -1.0)])
        assert lam == pytest.approx(2.0)
        assert probabilities == pytest.approx((0.5, 0.5))

    def test_probabilities_sum_to_one(self):
        terms = [("X", 0.3), ("Y", -1.7), ("Z", 4.1)]
        _, probabilities = qdrift_lambda_and_probabilities(terms)
        assert sum(probabilities) == pytest.approx(1.0)

    def test_zero_lambda_raises(self):
        with pytest.raises(ValueError):
            qdrift_lambda_and_probabilities([("X", 0.0), ("Z", 0.0)])


# ==================================================================================
# Test: sample-count estimation
# ==================================================================================

class TestNumSamples:
    """Test qdrift_num_samples against the large-N formula N = ceil(2 lambda^2 t^2 / epsilon)."""

    def test_hand_computed_value(self):
        # lambda=1.0, t=2.0, epsilon=0.1 -> 2*1*4/0.1 = 80
        assert qdrift_num_samples(lam=1.0, time=2.0, epsilon=0.1) == 80

    def test_rounds_up(self):
        # 2*1*1/0.3 = 6.666... -> 7
        assert qdrift_num_samples(lam=1.0, time=1.0, epsilon=0.3) == 7

    def test_at_least_one(self):
        assert qdrift_num_samples(lam=1e-9, time=1e-9, epsilon=1.0) == 1

    def test_nonpositive_epsilon_raises(self):
        with pytest.raises(ValueError):
            qdrift_num_samples(lam=1.0, time=1.0, epsilon=0.0)
        with pytest.raises(ValueError):
            qdrift_num_samples(lam=1.0, time=1.0, epsilon=-1.0)


# ==================================================================================
# Test: construction and validation
# ==================================================================================

class TestConstruction:
    """Test QDrift construction and __attrs_post_init__ validation."""

    def test_basic_construction(self):
        qdrift = QDrift(pauli_terms=(("X", 1.0), ("Z", 1.0)), time=1.0, num_samples=10)
        assert qdrift.num_terms == 2
        assert qdrift.num_qubits == 1
        assert qdrift.lambda_ == pytest.approx(2.0)

    def test_empty_terms_raises(self):
        with pytest.raises(ValueError):
            QDrift(pauli_terms=(), time=1.0, num_samples=10)

    def test_nonpositive_num_samples_raises(self):
        with pytest.raises(ValueError):
            QDrift(pauli_terms=(("X", 1.0),), time=1.0, num_samples=0)
        with pytest.raises(ValueError):
            QDrift(pauli_terms=(("X", 1.0),), time=1.0, num_samples=-5)

    def test_mismatched_lengths_raises(self):
        with pytest.raises(ValueError):
            QDrift(pauli_terms=(("X", 1.0), ("XX", 1.0)), time=1.0, num_samples=10)

    def test_invalid_pauli_alphabet_raises(self):
        with pytest.raises(ValueError):
            QDrift(pauli_terms=(("Q", 1.0),), time=1.0, num_samples=10)

    def test_zero_lambda_raises(self):
        with pytest.raises(ValueError):
            QDrift(pauli_terms=(("X", 0.0), ("Z", 0.0)), time=1.0, num_samples=10)

    def test_from_error_budget(self):
        qdrift = QDrift.from_error_budget(
            pauli_terms=[("ZI", 0.7), ("XX", 0.2), ("YY", -0.1)],
            time=2.0,
            epsilon=0.1,
            seed=0,
        )
        # lambda = 1.0 -> N = ceil(2 * 1 * 4 / 0.1) = 80
        assert qdrift.num_samples == 80


# ==================================================================================
# Test: determinism of the random sampling
# ==================================================================================

class TestDeterminism:
    """Test that sampled_sequence is fixed by seed and cached."""

    def test_same_seed_gives_same_sequence(self):
        terms = (("X", 0.6), ("Z", 0.4))
        a = QDrift(pauli_terms=terms, time=1.0, num_samples=200, seed=42)
        b = QDrift(pauli_terms=terms, time=1.0, num_samples=200, seed=42)
        assert a.sampled_sequence == b.sampled_sequence

    def test_different_seeds_give_different_sequences(self):
        terms = (("X", 0.6), ("Z", 0.4))
        a = QDrift(pauli_terms=terms, time=1.0, num_samples=200, seed=1)
        b = QDrift(pauli_terms=terms, time=1.0, num_samples=200, seed=2)
        assert a.sampled_sequence != b.sampled_sequence

    def test_cached_sequence_is_stable_across_accesses(self):
        qdrift = QDrift(pauli_terms=(("X", 0.6), ("Z", 0.4)), time=1.0, num_samples=200, seed=7)
        first = qdrift.sampled_sequence
        second = qdrift.sampled_sequence
        assert first == second

    def test_none_seed_usually_differs(self):
        terms = (("X", 0.6), ("Z", 0.4))
        a = QDrift(pauli_terms=terms, time=1.0, num_samples=200, seed=None)
        b = QDrift(pauli_terms=terms, time=1.0, num_samples=200, seed=None)
        # Astronomically unlikely to collide for 200 draws from a 2-outcome distribution
        # unless something is wrong with the entropy source.
        assert a.sampled_sequence != b.sampled_sequence


# ==================================================================================
# Test: unitary correctness against exact matrix exponentiation
# ==================================================================================

class TestUnitaryGeneration:
    """Test that a single (seeded, large-N) qDRIFT realization approximates exp(-i H t)."""

    def _exact_unitary(self, pauli_terms, time):
        H = sum(coeff * pauli_string_to_matrix(ps) for ps, coeff in pauli_terms)
        return expm(-1j * H * time)

    def test_two_term_noncommuting_hamiltonian(self):
        pauli_terms = (("X", 0.5), ("Z", 0.3))
        time = 0.2
        qdrift = QDrift(pauli_terms=pauli_terms, time=time, num_samples=4000, seed=1234)

        U_qdrift = qdrift.tensor_contract()
        U_exact = self._exact_unitary(pauli_terms, time)

        assert np.allclose(U_qdrift, U_exact, atol=5e-2)

    def test_capstone_example_two_qubits(self):
        """The qdrift.tex capstone Hamiltonian: H = 0.7 Z0 + 0.2 X0X1 - 0.1 Y0Y1."""
        pauli_terms = (("ZI", 0.7), ("XX", 0.2), ("YY", -0.1))
        time = 0.3
        qdrift = QDrift(pauli_terms=pauli_terms, time=time, num_samples=6000, seed=99)

        U_qdrift = qdrift.tensor_contract()
        U_exact = self._exact_unitary(pauli_terms, time)

        assert np.allclose(U_qdrift, U_exact, atol=5e-2)

    def test_single_term_is_exact(self):
        """A single-term Hamiltonian has no sampling randomness at all: every draw picks the
        same term, so qDRIFT should reproduce exp(-i H t) to numerical precision regardless of
        num_samples (the total angle is unchanged by how finely it's split)."""
        pauli_terms = (("X", 0.5),)
        time = 0.7
        qdrift = QDrift(pauli_terms=pauli_terms, time=time, num_samples=17, seed=5)

        U_qdrift = qdrift.tensor_contract()
        U_exact = self._exact_unitary(pauli_terms, time)

        assert np.allclose(U_qdrift, U_exact, atol=1e-10)

    def test_error_shrinks_with_more_samples(self):
        """Larger num_samples should (for a fixed seed family) tend to reduce the error norm,
        demonstrating the qDRIFT error scaling qualitatively."""
        pauli_terms = (("X", 0.6), ("Z", 0.4), ("Y", 0.3))
        time = 0.5
        U_exact = self._exact_unitary(pauli_terms, time)

        errors = []
        for num_samples in (50, 5000):
            qdrift = QDrift(pauli_terms=pauli_terms, time=time, num_samples=num_samples, seed=2024)
            U_qdrift = qdrift.tensor_contract()
            errors.append(np.linalg.norm(U_qdrift - U_exact, ord=2))

        assert errors[1] < errors[0]


# ==================================================================================
# Test: resource estimation
# ==================================================================================

class TestResourceEstimation:
    """Test _t_complexity_ against a hand-computed Counter-based expectation."""

    def test_single_term_complexity_scales_with_num_samples(self):
        # Every sample picks the only term, so this is num_samples copies of one rotation.
        qdrift_10 = QDrift(pauli_terms=(("X", 1.0),), time=1.0, num_samples=10, seed=0)
        qdrift_20 = QDrift(pauli_terms=(("X", 1.0),), time=1.0, num_samples=20, seed=0)

        tc_10 = t_complexity(qdrift_10)
        tc_20 = t_complexity(qdrift_20)

        assert tc_20.t == 2 * tc_10.t
        assert tc_20.clifford == 2 * tc_10.clifford

    def test_complexity_matches_manual_count(self):
        from collections import Counter
        from qualtran.cirq_interop.t_complexity_protocol import TComplexity
        from qhat.common.pauli_string_evolution import PauliStringEvolution

        pauli_terms = (("X", 0.6), ("Z", 0.4))
        qdrift = QDrift(pauli_terms=pauli_terms, time=1.0, num_samples=300, seed=11)

        counts = Counter(qdrift.sampled_sequence)
        expected = TComplexity()
        for idx, count in counts.items():
            pse = PauliStringEvolution(pauli_string=pauli_terms[idx][0], coefficient=1.0, time=1.0)
            expected += count * t_complexity(pse)

        assert t_complexity(qdrift) == expected


# ==================================================================================
# Test: string representations
# ==================================================================================

class TestStringRepresentations:

    def test_str_contains_key_info(self):
        qdrift = QDrift(pauli_terms=(("X", 1.0), ("Z", 1.0)), time=1.0, num_samples=10, seed=3)
        s = str(qdrift)
        assert "2 terms" in s
        assert "10 samples" in s

    def test_repr_round_trip_fields(self):
        qdrift = QDrift(pauli_terms=(("X", 1.0),), time=0.5, num_samples=5, seed=1)
        r = repr(qdrift)
        assert "QDrift(" in r
        assert "num_samples=5" in r
