"""Tests for `FermionicTerm`, `HermitianMonomialTerm` and `HermitianBinomialTerm`.

The contract tests in `test_terms.py` also run on the concrete terms.  Expected matrices here
are built independently, from Jordan-Wigner ladder operators written with `np.kron`.
"""

import numpy as np
import pytest

from qhat.common.terms.anti_hermitian_binomial_term import (
    AntiHermitianBinomialTerm, anti_hermitian_binomial_term)
from qhat.common.terms.base_term import BaseTerm
from qhat.common.terms.fermionic_term import (
    FermionicTerm, WeightedWord, dense_matrix_from_words)
from qhat.common.terms.hermitian_binomial_term import (
    HermitianBinomialTerm, hermitian_binomial_term)
from qhat.common.terms.hermitian_monomial_term import HermitianMonomialTerm, monomial_term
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
            term.generate_evolution_operator(0.3, ctrl_values=(1,))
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


def hop_matrix(width, g, create, annihilate, occupied=()):
    """g T + conj(g) T^+ built from independent JW ladders, T = n_occupied a+_create a_annihilate
    with the creators in increasing and the annihilators in decreasing label order."""
    def product(creates, annihilates):
        op = np.eye(2 ** width)
        for p in occupied:
            op = op @ number(width, p)
        for p in creates:
            op = op @ ladder(width, p, True)
        for p in reversed(annihilates):
            op = op @ ladder(width, p, False)
        return op
    forward = product(create, annihilate)
    return g * forward + np.conj(g) * forward.conj().T


class TestHermitianBinomialTerm:
    def test_rank_key_and_words(self):
        g = 0.8 - 1.9j
        term = HermitianBinomialTerm(5, (0,), (2,), (1,), g)
        assert isinstance(term, FermionicTerm) and 200 <= term.key_rank <= 299
        assert term.key_rank not in (HermitianMonomialTerm.key_rank,)
        assert term.operator_key() == (201, 5, (0,), (2,), (1,))
        forward, reverse = term._weighted_words()
        assert forward == WeightedWord(g, (1,), (0,), (2,))
        assert reverse == WeightedWord(g.conjugate(), (1,), (2,), (0,))

    def test_complex_nonadjacent_hop_with_spectator(self):
        g = 0.8 - 1.9j
        term = HermitianBinomialTerm(3, (0,), (2,), (1,), g)
        np.testing.assert_allclose(
            term.to_dense_matrix(), hop_matrix(3, g, (0,), (2,), (1,)), atol=1e-14)

    def test_double_excitation_and_nonadjacent_signs(self):
        g = -0.6 + 1.1j
        term = HermitianBinomialTerm(5, (0, 3), (1, 4), (), g)
        np.testing.assert_allclose(
            term.to_dense_matrix(), hop_matrix(5, g, (0, 3), (1, 4)), atol=1e-14)
        # The same hop with a spectator below, inside and above the active orbitals.
        term = HermitianBinomialTerm(6, (1, 3), (2, 5), (0,), g)
        np.testing.assert_allclose(
            term.to_dense_matrix(), hop_matrix(6, g, (1, 3), (2, 5), (0,)), atol=1e-14)

    def test_matrix_is_hermitian(self):
        matrix = HermitianBinomialTerm(4, (0,), (3,), (1,), 0.3 + 0.7j).to_dense_matrix()
        np.testing.assert_allclose(matrix, matrix.conj().T, atol=1e-14)

    def test_spectral_data_matches_dense_spectrum(self):
        term = HermitianBinomialTerm(4, (0,), (3,), (1,), 0.3 + 0.7j)
        eigenvalues = np.linalg.eigvalsh(term.to_dense_matrix())
        assert term.spectral_midpoint() == pytest.approx((eigenvalues.max() + eigenvalues.min()) / 2)
        assert term.spectral_half_width() == pytest.approx(
            (eigenvalues.max() - eigenvalues.min()) / 2)
        assert term.spectral_norm() == pytest.approx(abs(0.3 + 0.7j))

    def test_combining_complex_amplitudes(self):
        a = HermitianBinomialTerm(4, (0,), (2,), (1,), 1 + 1j)
        b = HermitianBinomialTerm(4, (0,), (2,), (1,), 1 - 1j)
        combined = a.combine_with(b)
        assert combined == HermitianBinomialTerm(4, (0,), (2,), (1,), 2.0)
        assert combined.spectral_norm() == pytest.approx(2.0)
        assert combined._stored_spectral_data() == combined.compute_spectral_data()
        np.testing.assert_allclose(
            combined.to_dense_matrix(), a.to_dense_matrix() + b.to_dense_matrix(), atol=1e-14)

    def test_amplitudes_with_different_phases_are_like_terms(self):
        a = HermitianBinomialTerm(4, (0,), (2,), (), 0.5j)
        b = HermitianBinomialTerm(4, (0,), (2,), (), 0.7)
        assert a.operator_key() == b.operator_key() and a != b
        np.testing.assert_allclose(a.combine_with(b).to_dense_matrix(),
                                   a.to_dense_matrix() + b.to_dense_matrix(), atol=1e-14)

    def test_exact_cancellation_gives_zero_identity(self):
        a = HermitianBinomialTerm(4, (0,), (2,), (), 0.3 - 0.4j)
        result = a.combine_with(HermitianBinomialTerm(4, (0,), (2,), (), -0.3 + 0.4j))
        assert result == IdentityTerm(4, 0.0)

    def test_unlike_terms_do_not_combine(self):
        a = HermitianBinomialTerm(4, (0,), (2,), (1,), 0.3)
        for other in (HermitianBinomialTerm(4, (0,), (2,), (), 0.3),
                      HermitianBinomialTerm(4, (0,), (3,), (1,), 0.3),
                      HermitianBinomialTerm(5, (0,), (2,), (1,), 0.3),
                      HermitianMonomialTerm(4, (1,), 0.3)):
            with pytest.raises(ValueError, match="not like terms"):
                a.combine_with(other)

    @pytest.mark.parametrize("kwargs", [
        dict(create=(), annihilate=(), occupied=()),
        dict(create=(0,), annihilate=(1, 2), occupied=()),
        dict(create=(0,), annihilate=(0,), occupied=()),
        dict(create=(0, 1), annihilate=(1, 2), occupied=()),
        dict(create=(0,), annihilate=(2,), occupied=(2,)),
        dict(create=(2,), annihilate=(0,), occupied=()),   # non-canonical orientation
        dict(create=(1, 0), annihilate=(2, 3), occupied=()),
        dict(create=(0,), annihilate=(4,), occupied=()),
        dict(create=(0,), annihilate=(2,), occupied=(), coefficient=0.0),
        dict(create=(0,), annihilate=(2,), occupied=(), coefficient=float("nan")),
        dict(create=(0,), annihilate=(2,), occupied=(), coefficient=complex(1, float("inf"))),
    ])
    def test_invalid_direct_input_raises_value_error(self, kwargs):
        kwargs.setdefault("coefficient", 0.5 + 0.1j)
        with pytest.raises(ValueError):
            HermitianBinomialTerm(4, **kwargs)

    def test_invalid_types_raise_type_error(self):
        with pytest.raises(TypeError):
            HermitianBinomialTerm(4, [0], (2,), (), 0.5)
        with pytest.raises(TypeError):
            HermitianBinomialTerm(4, (0,), (2,), (), "0.5")

    def test_unsupported_operations_say_so(self):
        term = HermitianBinomialTerm(3, (0,), (2,), (), 0.4)
        with pytest.raises(NotImplementedError):
            term.to_pauli_strings()
        with pytest.raises(NotImplementedError):
            term.generate_evolution_operator(0.3, ctrl_values=(1,))
        with pytest.raises(NotImplementedError):
            term.sign_controlled()


class TestHermitianBinomialFactory:
    def test_both_orientations_give_the_same_operator(self):
        g = 0.4 + 1.3j
        (forward,) = hermitian_binomial_term(5, (0, 3), (1, 4), (2,), g)
        (swapped,) = hermitian_binomial_term(5, (1, 4), (0, 3), (2,), np.conj(g))
        assert forward == swapped == HermitianBinomialTerm(5, (0, 3), (1, 4), (2,), g)
        np.testing.assert_allclose(
            swapped.to_dense_matrix(), hop_matrix(5, g, (0, 3), (1, 4), (2,)), atol=1e-14)

    def test_swapped_input_conjugates_the_amplitude(self):
        g = 0.4 + 1.3j
        # g a+_2 a_0 + conj(g) a+_0 a_2 is the canonical term with amplitude conj(g).
        (term,) = hermitian_binomial_term(3, (2,), (0,), (), g)
        assert term.create == (0,) and term.annihilate == (2,)
        assert term.coefficient == np.conj(g)
        np.testing.assert_allclose(
            term.to_dense_matrix(), hop_matrix(3, g, (2,), (0,)), atol=1e-14)

    def test_zero_amplitude_gives_nothing(self):
        assert hermitian_binomial_term(3, (0,), (2,), (), 0) == ()
        assert hermitian_binomial_term(3, (2,), (0,), (), 0j) == ()

    def test_zero_amplitude_still_validates_the_transfer(self):
        with pytest.raises(ValueError):
            hermitian_binomial_term(2, (5,), (0,), (), 0)
        with pytest.raises(ValueError):
            hermitian_binomial_term(4, (0, 1), (2,), (), 0)
        with pytest.raises(TypeError):
            hermitian_binomial_term(4, (0,), (1,), (), False)
        with pytest.raises(TypeError):
            hermitian_binomial_term(4, (0,), (1,), (), np.array([1, 2]))

    def test_factory_still_validates(self):
        with pytest.raises(ValueError):
            hermitian_binomial_term(3, (0,), (0,), (), 0.5)
        with pytest.raises(ValueError):
            hermitian_binomial_term(3, (2,), (0,), (0,), 0.5)


def anti_hop_matrix(width, g, create, annihilate, occupied=()):
    """g T - conj(g) T^+ built from the same independent JW ladders as `hop_matrix`."""
    forward = _forward_part(width, create, annihilate, occupied)
    return g * forward - np.conj(g) * forward.conj().T


def _forward_part(width, create, annihilate, occupied):
    op = np.eye(2 ** width)
    for p in occupied:
        op = op @ number(width, p)
    for p in create:
        op = op @ ladder(width, p, True)
    for p in reversed(annihilate):
        op = op @ ladder(width, p, False)
    return op


class TestAntiHermitianBinomialTerm:
    def test_rank_key_and_words(self):
        g = 0.8 - 1.9j
        term = AntiHermitianBinomialTerm(5, (0,), (2,), (1,), g)
        assert isinstance(term, FermionicTerm) and term.key_rank == 202
        assert term.operator_key() == (202, 5, (0,), (2,), (1,))
        forward, reverse = term._weighted_words()
        assert forward == WeightedWord(g, (1,), (0,), (2,))
        assert reverse == WeightedWord(-g.conjugate(), (1,), (2,), (0,))

    def test_same_orbitals_as_hermitian_binomial_have_distinct_keys(self):
        args = (5, (0,), (2,), (1,), 0.4 + 0.3j)
        b, k = HermitianBinomialTerm(*args), AntiHermitianBinomialTerm(*args)
        assert b.operator_key() != k.operator_key()
        assert b.operator_key()[1:] == k.operator_key()[1:]
        with pytest.raises(ValueError, match="not like terms"):
            b.combine_with(k)
        with pytest.raises(ValueError, match="not like terms"):
            k.combine_with(b)

    def test_complex_nonadjacent_hop_with_spectator(self):
        g = 0.8 - 1.9j
        term = AntiHermitianBinomialTerm(3, (0,), (2,), (1,), g)
        np.testing.assert_allclose(
            term.to_dense_matrix(), anti_hop_matrix(3, g, (0,), (2,), (1,)), atol=1e-14)

    def test_double_excitation_and_nonadjacent_signs(self):
        g = -0.6 + 1.1j
        for width, create, annihilate, occupied in [
                (5, (0, 3), (1, 4), ()), (6, (1, 3), (2, 5), (0,))]:
            term = AntiHermitianBinomialTerm(width, create, annihilate, occupied, g)
            np.testing.assert_allclose(
                term.to_dense_matrix(),
                anti_hop_matrix(width, g, create, annihilate, occupied), atol=1e-14)

    def test_matrix_is_anti_hermitian_and_not_flagged_hermitian(self):
        term = AntiHermitianBinomialTerm(4, (0,), (3,), (1,), 0.3 + 0.7j)
        matrix = term.to_dense_matrix()
        np.testing.assert_allclose(matrix, -matrix.conj().T, atol=1e-14)
        assert not term.is_hermitian()

    def test_i_times_real_amplitude_matches_hermitian_binomial(self):
        # K(g) with g = 0.7 is T - T^+ scaled; i K(g) = B(i g).
        g = 0.7
        k = AntiHermitianBinomialTerm(4, (0,), (3,), (1,), g)
        b = HermitianBinomialTerm(4, (0,), (3,), (1,), 1j * g)
        np.testing.assert_allclose(1j * k.to_dense_matrix(), b.to_dense_matrix(), atol=1e-14)

    def test_spectral_data_is_norm_only(self):
        g = 0.3 + 0.7j
        term = AntiHermitianBinomialTerm(4, (0,), (3,), (1,), g)
        singular = np.linalg.svd(term.to_dense_matrix(), compute_uv=False)[0]
        assert term.spectral_norm() == pytest.approx(singular)
        assert term.spectral_norm() == pytest.approx(abs(g))
        for name in ("spectral_midpoint", "spectral_half_width"):
            with pytest.raises(ValueError, match="not Hermitian"):
                getattr(term, name)()

    def test_combining_complex_amplitudes(self):
        a = AntiHermitianBinomialTerm(4, (0,), (2,), (1,), 1 + 1j)
        b = AntiHermitianBinomialTerm(4, (0,), (2,), (1,), 0.3 - 2j)
        combined = a.combine_with(b)
        assert combined == AntiHermitianBinomialTerm(4, (0,), (2,), (1,), 1.3 - 1j)
        assert combined.spectral_norm() == pytest.approx(abs(1.3 - 1j))
        assert combined._stored_spectral_data() == combined.compute_spectral_data()
        np.testing.assert_allclose(
            combined.to_dense_matrix(), a.to_dense_matrix() + b.to_dense_matrix(), atol=1e-14)

    def test_exact_cancellation_gives_zero_identity(self):
        a = AntiHermitianBinomialTerm(4, (0,), (2,), (), 0.3 - 0.4j)
        result = a.combine_with(AntiHermitianBinomialTerm(4, (0,), (2,), (), -0.3 + 0.4j))
        assert result == IdentityTerm(4, 0.0)

    @pytest.mark.parametrize("kwargs", [
        dict(create=(), annihilate=(), occupied=()),
        dict(create=(0,), annihilate=(1, 2), occupied=()),
        dict(create=(0,), annihilate=(0,), occupied=()),
        dict(create=(0,), annihilate=(2,), occupied=(2,)),
        dict(create=(2,), annihilate=(0,), occupied=()),   # non-canonical orientation
        dict(create=(0,), annihilate=(4,), occupied=()),
        dict(create=(0,), annihilate=(2,), occupied=(), coefficient=0.0),
        dict(create=(0,), annihilate=(2,), occupied=(), coefficient=float("nan")),
    ])
    def test_invalid_direct_input_raises_value_error(self, kwargs):
        kwargs.setdefault("coefficient", 0.5 + 0.1j)
        with pytest.raises(ValueError):
            AntiHermitianBinomialTerm(4, **kwargs)

    def test_invalid_types_raise_type_error(self):
        with pytest.raises(TypeError):
            AntiHermitianBinomialTerm(4, [0], (2,), (), 0.5)
        with pytest.raises(TypeError):
            AntiHermitianBinomialTerm(4, (0,), (2,), (), "0.5")

    def test_evolution_sign_control_and_pauli_conversion_are_rejected(self):
        term = AntiHermitianBinomialTerm(3, (0,), (2,), (), 0.4)
        with pytest.raises(ValueError, match="not Hermitian"):
            term.generate_evolution_operator(0.3)
        with pytest.raises(ValueError, match="not Hermitian"):
            term.sign_controlled()
        with pytest.raises(ValueError, match="not Hermitian"):
            term.to_pauli_strings()


class TestAntiHermitianBinomialFactory:
    def test_both_orientations_give_the_same_operator(self):
        g = 0.4 + 1.3j
        (forward,) = anti_hermitian_binomial_term(5, (0, 3), (1, 4), (2,), g)
        (swapped,) = anti_hermitian_binomial_term(5, (1, 4), (0, 3), (2,), -np.conj(g))
        assert forward == swapped == AntiHermitianBinomialTerm(5, (0, 3), (1, 4), (2,), g)

    def test_swapped_input_negates_the_conjugate_amplitude(self):
        g = 0.4 + 1.3j
        # g a+_2 a_0 - conj(g) a+_0 a_2 is the canonical term with amplitude -conj(g).
        (term,) = anti_hermitian_binomial_term(3, (2,), (0,), (), g)
        assert term.create == (0,) and term.annihilate == (2,)
        assert term.coefficient == -np.conj(g)
        np.testing.assert_allclose(
            term.to_dense_matrix(), anti_hop_matrix(3, g, (2,), (0,)), atol=1e-14)

    def test_zero_amplitude_gives_nothing(self):
        assert anti_hermitian_binomial_term(3, (0,), (2,), (), 0) == ()
        assert anti_hermitian_binomial_term(3, (2,), (0,), (), 0j) == ()

    def test_zero_amplitude_still_validates_the_transfer(self):
        with pytest.raises(ValueError):
            anti_hermitian_binomial_term(2, (5,), (0,), (), 0)
        with pytest.raises(ValueError):
            anti_hermitian_binomial_term(4, (0, 1), (2,), (), 0)
        with pytest.raises(TypeError):
            anti_hermitian_binomial_term(4, (0,), (1,), (), False)
        with pytest.raises(TypeError):
            anti_hermitian_binomial_term(4, (0,), (1,), (), np.array([1, 2]))

    def test_factory_still_validates(self):
        with pytest.raises(ValueError):
            anti_hermitian_binomial_term(3, (0,), (0,), (), 0.5)
        with pytest.raises(ValueError):
            anti_hermitian_binomial_term(3, (2,), (0,), (0,), 0.5)


class TestMonomialFactory:
    def test_nonempty_product_gives_monomial(self):
        assert monomial_term(4, (0, 2), -0.37) == (HermitianMonomialTerm(4, (0, 2), -0.37),)

    def test_empty_product_gives_identity_of_that_width(self):
        assert monomial_term(4, (), -0.37) == (IdentityTerm(4, -0.37),)

    def test_zero_gives_nothing(self):
        assert monomial_term(4, (0, 2), 0.0) == ()
        assert monomial_term(4, (), 0.0) == ()

    def test_validation(self):
        with pytest.raises(ValueError):
            monomial_term(4, (2, 0), 0.5)
        with pytest.raises(ValueError):
            monomial_term(4, (0,), 0.5 + 0.5j)
