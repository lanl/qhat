"""Tests for `FermionicTerm` and `HermitianMonomialTerm`.

The contract tests in `test_terms.py` also run on `HermitianMonomialTerm`.  Expected matrices here
are built independently, from Jordan-Wigner ladder operators written with `np.kron`.
"""

import numpy as np
import pytest

from qhat.common.terms.base_term import BaseTerm
from qhat.common.terms.fermionic_term import (
    FermionicTerm, WeightedWord, dense_matrix_from_words)
from qhat.common.terms.hermitian_monomial_term import HermitianMonomialTerm
from qhat.common.terms.identity_term import IdentityTerm

FILLED = np.diag([0.0, 1.0])   # n on one qubit: |1> is occupied
LOWER = np.array([[0.0, 1.0], [0.0, 0.0]])   # |0><1|, empties the orbital
RAISE = LOWER.T
Z = np.diag([1.0, -1.0])
EYE = np.eye(2)


def kron_all(factors):
    result = np.eye(1)
    for factor in factors:
        result = np.kron(result, factor)
    return result


def number(width, p):
    return kron_all([FILLED if q == p else EYE for q in range(width)])


def ladder(width, p, creating):
    """Jordan-Wigner a+_p or a_p: Z on every orbital below p."""
    op = RAISE if creating else LOWER
    return kron_all([Z if q < p else op if q == p else EYE for q in range(width)])


class TestHermitianMonomialTerm:
    def test_is_a_fermionic_base_term_with_reserved_rank(self):
        term = HermitianMonomialTerm(5, (0, 2), -2.3)
        assert isinstance(term, FermionicTerm) and isinstance(term, BaseTerm)
        assert not isinstance(IdentityTerm(5, 1.1), FermionicTerm)
        assert 200 <= HermitianMonomialTerm.key_rank <= 299
        assert term.operator_key() == (200, 5, (0, 2))

    def test_weighted_words_are_named_and_unpackable(self):
        (word,) = HermitianMonomialTerm(5, (0, 2), -2.3)._weighted_words()
        assert word == WeightedWord(-2.3, (0, 2), (), ())
        assert (word.weight, word.occupied, word.create, word.annihilate) == tuple(word)

    def test_abstract_base_cannot_be_built(self):
        with pytest.raises(TypeError):
            FermionicTerm()

    def test_matrix_of_minus_two_n0_n2(self):
        # Coefficient -2.3 rather than -2, so a dropped or rescaled weight shows up.
        term = HermitianMonomialTerm(4, (0, 2), -2.3)
        expected = -2.3 * number(4, 0) @ number(4, 2)
        np.testing.assert_allclose(term.to_dense_matrix(), expected, atol=1e-14)

    def test_matrix_uses_full_width_and_orbital_labels(self):
        term = HermitianMonomialTerm(12, (3,), 0.6)
        assert term.num_qubits() == 12
        matrix = term.to_dense_matrix()
        # Orbital 3 of 12 is bit 8 of the basis index (qubit 0 is the most significant bit).
        assert matrix[1 << 8, 1 << 8] == 0.6
        assert matrix[1 << 7, 1 << 7] == 0
        assert np.count_nonzero(matrix) == 2 ** 11

    def test_spectral_data_is_fresh_after_combining(self):
        a = HermitianMonomialTerm(3, (1,), 0.7)
        b = HermitianMonomialTerm(3, (1,), -0.2)
        combined = a.combine_with(b)
        assert combined.coefficient == pytest.approx(0.5)
        assert combined.spectral_midpoint() == pytest.approx(0.25)
        assert combined.spectral_half_width() == pytest.approx(0.25)
        assert combined.spectral_norm() == pytest.approx(0.5)
        assert combined._stored_spectral_data() == combined.compute_spectral_data()
        assert combined.occupied == (1,) and combined.num_qubits() == 3

    def test_negative_coefficient_spectral_data(self):
        term = HermitianMonomialTerm(3, (0, 1), -1.7)
        assert term.spectral_midpoint() == pytest.approx(-0.85)
        assert term.spectral_half_width() == pytest.approx(0.85)

    def test_exact_cancellation_gives_zero_identity_of_the_same_width(self):
        a = HermitianMonomialTerm(6, (1, 4), 0.37)
        result = a.combine_with(HermitianMonomialTerm(6, (1, 4), -0.37))
        assert result == IdentityTerm(6, 0.0)

    def test_combining_unlike_terms_raises(self):
        a = HermitianMonomialTerm(4, (0, 2), 0.3)
        for other in (HermitianMonomialTerm(4, (0,), 0.3), HermitianMonomialTerm(5, (0, 2), 0.3),
                      IdentityTerm(4, 0.3)):
            with pytest.raises(ValueError, match="not like terms"):
                a.combine_with(other)

    @pytest.mark.parametrize("kwargs", [
        dict(occupied=(), coefficient=0.5),
        dict(occupied=(0, 1), coefficient=0.0),
        dict(occupied=(0, 1), coefficient=0.5 + 0.5j),
        dict(occupied=(0, 1), coefficient=float("nan")),
        dict(occupied=(0, 1), coefficient=float("inf")),
        dict(occupied=(1, 0), coefficient=0.5),
        dict(occupied=(1, 1), coefficient=0.5),
        dict(occupied=(0, 4), coefficient=0.5),
        dict(occupied=(-1, 2), coefficient=0.5),
    ])
    def test_invalid_direct_input_raises_value_error(self, kwargs):
        with pytest.raises(ValueError):
            HermitianMonomialTerm(4, **kwargs)

    @pytest.mark.parametrize("occupied", [[0, 1], (0.0, 1), (True, 2), "01", 3])
    def test_invalid_label_types_raise_type_error(self, occupied):
        with pytest.raises(TypeError):
            HermitianMonomialTerm(4, occupied, 0.5)

    @pytest.mark.parametrize("width", [0, -2])
    def test_invalid_width_raises_value_error(self, width):
        with pytest.raises(ValueError):
            HermitianMonomialTerm(width, (0,), 0.5)

    @pytest.mark.parametrize("width", [2.0, True, "4"])
    def test_invalid_width_type_raises_type_error(self, width):
        with pytest.raises(TypeError):
            HermitianMonomialTerm(width, (0,), 0.5)

    def test_numpy_integers_are_normalized_to_int(self):
        term = HermitianMonomialTerm(np.int64(4), (np.int64(1), np.int64(3)), 0.4)
        assert term == HermitianMonomialTerm(4, (1, 3), 0.4)
        assert all(type(p) is int for p in term.occupied)

    def test_unsupported_operations_say_so(self):
        term = HermitianMonomialTerm(3, (0,), 0.4)
        with pytest.raises(NotImplementedError):
            term.to_pauli_strings()
        with pytest.raises(NotImplementedError):
            term.generate_evolution_operator(0.3)
        with pytest.raises(NotImplementedError):
            term.sign_controlled()


class TestDenseMatrixFromWords:
    """The base reader applies directed products with signs.  A monomial exercises only the
    density, so these check hops and a double excitation against independent JW ladders."""

    def test_complex_nonadjacent_hop_with_spectator(self):
        g = 0.8 - 1.9j
        # g n_1 a+_0 a_2: orbital 1 is a spectator between the active orbitals.
        words = (WeightedWord(g, (1,), (0,), (2,)),)
        expected = g * number(3, 1) @ ladder(3, 0, True) @ ladder(3, 2, False)
        np.testing.assert_allclose(dense_matrix_from_words(3, words), expected, atol=1e-14)

    def test_double_excitation_order_of_factors(self):
        # a+_0 a+_3 a_4 a_1 acts as a_1 first, then a_4, then a+_3, then a+_0.
        words = (WeightedWord(1.7, (), (0, 3), (1, 4)),)
        expected = 1.7 * (ladder(5, 0, True) @ ladder(5, 3, True)
                          @ ladder(5, 4, False) @ ladder(5, 1, False))
        np.testing.assert_allclose(dense_matrix_from_words(5, words), expected, atol=1e-14)

    def test_impossible_action_gives_zero(self):
        # The spectator n_0 and the creation a+_0 both need orbital 0, which cannot be both
        # occupied and empty.
        words = (WeightedWord(1.0, (0,), (0,), (1,)),)
        np.testing.assert_allclose(dense_matrix_from_words(2, words), 0.0)
