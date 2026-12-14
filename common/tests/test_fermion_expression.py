"""Tests for `FermionExpression`, `commutator` and `nested_commutator`.

Expected matrices come from Jordan-Wigner ladder matrices built in `test_fermion_words` (np.kron),
not from `to_dense_matrix`, so a bug in the packer or the bracket cannot make both sides agree.
Amplitudes are non-special (1.3 - 0.4j and the like); unit-coefficient cases are the derived ones.
"""

import numpy as np
import pytest

from qhat.common.terms.anti_hermitian_binomial_term import AntiHermitianBinomialTerm
from qhat.common.terms.fermion_expression import (
    FermionExpression, as_expression, commutator, nested_commutator)
from qhat.common.terms.fermion_words import PackedWord, bracket_words
from qhat.common.terms.hermitian_binomial_term import HermitianBinomialTerm
from qhat.common.terms.hermitian_monomial_term import HermitianMonomialTerm
from qhat.common.terms.identity_term import IdentityTerm
from qhat.common.tests.test_fermion_words import (
    expression_matrix, written_product_matrix)

WIDTH = 4
G = 1.3 - 0.4j
H = -0.6 + 0.9j


def mono(occupied, c, width=WIDTH):
    return HermitianMonomialTerm(width, occupied, c)


def herm(create, annihilate, g, occupied=(), width=WIDTH):
    return HermitianBinomialTerm(width, create, annihilate, occupied, g)


def anti(create, annihilate, g, occupied=(), width=WIDTH):
    return AntiHermitianBinomialTerm(width, create, annihilate, occupied, g)


def matrix(operand, width=WIDTH):
    """The dense matrix of a term or expression, via the independent ladder oracle."""
    if isinstance(operand, IdentityTerm):
        return operand.coefficient * np.eye(2 ** width)
    return expression_matrix(width, as_expression(operand).words)


def commutator_matrix(a, b):
    return matrix(a) @ matrix(b) - matrix(b) @ matrix(a)


TERMS = [
    mono((0, 2), -0.7),
    herm((0,), (1,), G),
    herm((0,), (2,), H, occupied=(1,)),
    herm((0, 1), (2, 3), G),
    herm((0, 3), (1, 2), H),
    anti((0,), (1,), G),
    anti((0, 2), (1, 3), H),
    anti((1,), (3,), 0.8, occupied=(0,)),
]


class TestToFermionExpression:
    @pytest.mark.parametrize("term", TERMS, ids=repr)
    def test_matches_written_ladder_products(self, term):
        expected = sum(written_product_matrix(WIDTH, w.weight, w.occupied, w.create, w.annihilate)
                       for w in term._weighted_words())
        expression = term.to_fermion_expression()
        assert expression.num_qubits == WIDTH
        assert np.allclose(matrix(expression), expected)
        assert np.allclose(matrix(expression), term.to_dense_matrix())

    def test_density_is_a_single_word(self):
        expression = mono((0, 3), -2.0).to_fermion_expression()
        assert expression.words == {PackedWord(0, 0, 0b1001, 0): -2.0}

    def test_scalar_identity_keeps_its_width(self):
        expression = as_expression(IdentityTerm(6, 3.5))
        assert expression.num_qubits == 6
        assert expression.words == {PackedWord(0, 0, 0, 0): 3.5}
        assert np.allclose(matrix(expression, 6), 3.5 * np.eye(64))

    def test_width_check_applies_to_identity_too(self):
        with pytest.raises(ValueError, match="width"):
            as_expression(IdentityTerm(5, 1.0), WIDTH)

    def test_rejects_other_objects(self):
        with pytest.raises(TypeError):
            as_expression("n_0")


class TestExpressionAlgebra:
    def test_zero_expression_keeps_the_width(self):
        zero = commutator(mono((0,), 0.7), mono((1, 2), 1.1))
        assert isinstance(zero, FermionExpression)
        assert zero.num_qubits == WIDTH and zero.words == {} and zero.is_zero()

    def test_sum_difference_and_scalar(self):
        a, b = herm((0,), (1,), G), mono((2,), 0.7)
        total = a.to_fermion_expression() + b + IdentityTerm(WIDTH, 0.25)
        assert np.allclose(matrix(total), matrix(a) + matrix(b) + 0.25 * np.eye(16))
        assert np.allclose(matrix(2j * (total - b)), 2j * (matrix(a) + 0.25 * np.eye(16)))
        assert (total - total).is_zero()

    def test_sum_rejects_other_width(self):
        with pytest.raises(ValueError, match="width"):
            mono((0,), 1.0).to_fermion_expression() + mono((0,), 1.0, width=5)

    def test_equality_ignores_unexpanded_empty_checks(self):
        # a+_0 (1 - n_1) a_2 is a+_0 a_2 - a+_0 n_1 a_2
        compact = FermionExpression(WIDTH, {PackedWord(1, 4, 0, 2): 0.3})
        expanded = FermionExpression(WIDTH, {PackedWord(1, 4, 0, 0): 0.3,
                                             PackedWord(1, 4, 2, 0): -0.3})
        assert compact == expanded and compact != FermionExpression(WIDTH, {})
        assert compact != FermionExpression(WIDTH + 1, expanded.words)

    def test_rejects_odd_parity_words(self):
        # [a+_0, a+_1] = 2 a+_0 a+_1, but the bracket would skip the pair and return zero.
        with pytest.raises(ValueError, match="even-parity"):
            FermionExpression(2, {PackedWord(1, 0, 0, 0): 0.7})
        with pytest.raises(ValueError, match="even-parity"):
            FermionExpression(WIDTH, {PackedWord(1, 4, 0, 0): 0.3, PackedWord(3, 4, 0, 0): G})
        # Even but not number-conserving is accepted: a+_0 a+_1.
        assert FermionExpression(2, {PackedWord(3, 0, 0, 0): G}).words

    @pytest.mark.parametrize("word", [
        PackedWord(3, 1, 0, 0),        # a+_0 a+_1 with a_0 also on orbital 0 (even parity)
        PackedWord(0, 0, 2, 2),        # n_1 and 1 - n_1 on the same orbital
        PackedWord(1, 1 << 5, 0, 0),   # orbital 5 on a 2-orbital register
        PackedWord(0, 0, 1 << 2, 0),   # orbital 2 on a 2-orbital register: one past the end
        PackedWord(-1, 2, 0, 0),       # a negative mask
    ])
    def test_rejects_malformed_words(self, word):
        with pytest.raises(ValueError):
            FermionExpression(2, {word: 0.7})

    def test_rejects_non_words_and_bad_widths(self):
        with pytest.raises(TypeError):
            FermionExpression(2, {(1, 2, 0, 0): 0.7})
        for width in (0, -3):
            with pytest.raises(ValueError):
                FermionExpression(width, {})
        for width in (2.0, True):
            with pytest.raises(TypeError):
                FermionExpression(width, {})

    def test_accepts_the_last_orbital_and_checks_zero_weight_words_too(self):
        assert FermionExpression(2, {PackedWord(1, 2, 0, 0): G}).words
        with pytest.raises(ValueError):
            FermionExpression(2, {PackedWord(3, 1, 0, 0): 0})

    def test_immutable_and_unhashable(self):
        expression = mono((0,), 1.0).to_fermion_expression()
        with pytest.raises(AttributeError):
            expression.num_qubits = 3
        with pytest.raises(TypeError):
            hash(expression)
        expression.words.clear()   # a copy
        assert expression.words

    @pytest.mark.parametrize("a", TERMS, ids=repr)
    def test_adjoint_matches_conjugate_transpose(self, a):
        expression = a.to_fermion_expression()
        assert np.allclose(matrix(expression.adjoint()), matrix(expression).conj().T)

    def test_adjoint_of_a_mixed_sum(self):
        # words with 0, 2 and 4 create/annihilate letters, so both parities of reorder sign occur
        total = (2.0 - 1.5j) * herm((0, 1), (2, 3), G, width=5).to_fermion_expression() \
            + 0.4j * anti((0,), (4,), H, occupied=(2,), width=5).to_fermion_expression() \
            + mono((1, 3), 0.9, width=5)
        assert np.allclose(matrix(total.adjoint(), 5), matrix(total, 5).conj().T)
        assert total.adjoint().adjoint() == total

    def test_adjoint_of_a_single_directed_word_is_not_the_term(self):
        # T alone is not Hermitian; its adjoint is a different word with a conjugated weight
        forward = FermionExpression(WIDTH, {PackedWord(0b1, 0b10, 0, 0): G})
        reverse = forward.adjoint()
        assert reverse.words == {PackedWord(0b10, 0b1, 0, 0): -G.conjugate()}
        assert np.allclose(matrix(reverse), matrix(forward).conj().T)

    def test_hermitian_terms_are_self_adjoint_and_anti_hermitian_are_not(self):
        b, k = herm((0, 1), (2, 3), G), anti((0, 1), (2, 3), G)
        assert b.to_fermion_expression().adjoint() == b.to_fermion_expression()
        assert k.to_fermion_expression().adjoint() == -k.to_fermion_expression()


class TestCommutator:
    @pytest.mark.parametrize("i", range(len(TERMS)))
    @pytest.mark.parametrize("j", range(len(TERMS)))
    def test_every_pair_matches_dense(self, i, j):
        a, b = TERMS[i], TERMS[j]
        assert np.allclose(matrix(commutator(a, b)), commutator_matrix(a, b))

    def test_density_with_hop_keeps_the_outside_density(self):
        # [n_0 n_2, B_01] = n_2 K_01: orbital 2 stays a condition on the result
        result = commutator(mono((0, 2), 1.0), herm((0,), (1,), 1.0))
        assert result == anti((0,), (1,), 1.0, occupied=(2,)).to_fermion_expression()
        assert result != commutator(mono((0,), 1.0), herm((0,), (1,), 1.0))

    def test_density_with_hop_non_special(self):
        c = 0.7
        result = commutator(mono((0, 2), c), herm((0,), (1,), G))
        assert result == anti((0,), (1,), c * G, occupied=(2,)).to_fermion_expression()
        # filled-and-emptied by the hop gives zero, emptied gives a minus sign
        assert commutator(mono((0, 1), c), herm((0,), (1,), G)).is_zero()
        assert commutator(mono((1,), c), herm((0,), (1,), G)) \
            == anti((0,), (1,), -c * G).to_fermion_expression()

    def test_two_hops_make_an_anti_hermitian_hop(self):
        # [B_01, B_12] = K_02 with unit amplitudes
        assert commutator(herm((0,), (1,), 1.0), herm((1,), (2,), 1.0)) \
            == anti((0,), (2,), 1.0).to_fermion_expression()

    def test_imaginary_diagonal(self):
        # [B(1), B(i)] = -2i (n_0 - n_1): two Hermitian operators, imaginary diagonal result
        result = commutator(herm((0,), (1,), 1.0), herm((0,), (1,), 1j))
        assert result.words == {PackedWord(0, 0, 0b01, 0): -2j, PackedWord(0, 0, 0b10, 0): 2j}
        assert np.allclose(matrix(result), commutator_matrix(herm((0,), (1,), 1.0),
                                                           herm((0,), (1,), 1j)))

    def test_hop_with_its_antihermitian_partner(self):
        # [B_01, K_01] = -2 (n_0 - n_1)
        result = commutator(herm((0,), (1,), 1.0), anti((0,), (1,), 1.0))
        assert result.words == {PackedWord(0, 0, 0b01, 0): -2.0, PackedWord(0, 0, 0b10, 0): 2.0}

    def test_two_double_excitations_make_a_triple_excitation(self):
        b1 = herm((0, 1), (2, 3), 1.0, width=7)
        b2 = herm((3, 4), (5, 6), 1.0, width=7)
        assert commutator(b1, b2) == anti((0, 1, 4), (2, 5, 6), 1.0, width=7).to_fermion_expression()

    def test_antisymmetric_and_scalar_identity_commutes(self):
        a, b = TERMS[3], TERMS[4]
        assert commutator(a, b) == -commutator(b, a)
        for term in TERMS:
            assert commutator(IdentityTerm(WIDTH, 2.5), term).is_zero()
            assert commutator(term, IdentityTerm(WIDTH, 2.5)).num_qubits == WIDTH

    def test_identity_width_mismatch_raises(self):
        with pytest.raises(ValueError, match="width"):
            commutator(IdentityTerm(WIDTH + 1, 1.0), TERMS[0])
        with pytest.raises(ValueError, match="width"):
            commutator(TERMS[0], IdentityTerm(WIDTH + 1, 1.0))

    def test_accepts_expression_operands(self):
        first = commutator(herm((0,), (1,), G), herm((1,), (2,), H))
        second = commutator(first, mono((0,), 0.7))
        expected = commutator_matrix(first, mono((0,), 0.7))
        assert np.allclose(matrix(second), expected)

    def test_bit_above_64(self):
        width = 80
        hop = herm((64,), (70,), G, width=width)
        result = commutator(mono((64,), 0.7, width=width), hop)
        assert result.num_qubits == width
        assert result == anti((64,), (70,), 0.7 * G, width=width).to_fermion_expression()
        assert commutator(mono((64, 70), 0.7, width=width), hop).is_zero()
        assert all(word.create >> 64 for word in result.words if word.create)


class TestEmptyCheckCancellation:
    SUM_A = (herm((0,), (1,), 1.0), herm((0,), (2,), 1.0))      # B_01 + B_02
    SUM_B = (herm((1,), (2,), 1.0), mono((0,), 1.0))            # B_12 + n_0

    def sum_of(self, terms):
        total = terms[0].to_fermion_expression()
        for term in terms[1:]:
            total = total + term
        return total

    def test_raw_bracket_has_twelve_entries_that_cancel_after_expansion(self):
        left, right = self.sum_of(self.SUM_A), self.sum_of(self.SUM_B)
        raw = bracket_words(left.words, right.words)
        assert len(raw) == 12                    # not empty, so an emptiness test would be wrong
        assert commutator(left, right).is_zero()
        assert commutator(left, right).words == {}
        assert np.allclose(commutator_matrix(left, right), 0)

    def test_nonspecial_version_still_cancels_only_when_it_should(self):
        # B_01 + B_02 and B_12 + n_0 commute only because all weights are equal; scale one
        left = self.sum_of((herm((0,), (1,), G), herm((0,), (2,), G)))
        right = self.sum_of((herm((1,), (2,), H), mono((0,), 0.9)))
        assert not commutator(left, right).is_zero()   # genuinely nonzero; unequal diagonal
        assert np.allclose(matrix(commutator(left, right)), commutator_matrix(left, right))


class TestNestedCommutator:
    A, B, C = mono((0,), 0.7), herm((0,), (1,), G), herm((1,), (2,), H)

    def test_nests_to_the_right(self):
        nested = nested_commutator(self.A, self.B, self.C)
        right = commutator(self.A, commutator(self.B, self.C))
        left = commutator(commutator(self.A, self.B), self.C)
        assert nested == right
        assert np.allclose(matrix(nested), matrix(self.A) @ commutator_matrix(self.B, self.C)
                           - commutator_matrix(self.B, self.C) @ matrix(self.A))
        assert nested != left          # Jacobi: the two nestings genuinely differ here

    def test_four_operands_and_a_single_operand(self):
        d = mono((2,), -0.4)
        def bracket(x, y):
            return x @ y - y @ x
        expected = bracket(matrix(self.A), bracket(matrix(self.B),
                                                   bracket(matrix(self.C), matrix(d))))
        assert np.allclose(matrix(nested_commutator(self.A, self.B, self.C, d)), expected)
        assert nested_commutator(self.B) == self.B.to_fermion_expression()

    def test_result_has_empty_checks_expanded_and_zero_is_empty(self):
        # [B_01, [B_12, B_02]] passes through 1 - n_p words; the export must hold none of them
        for operands in [(self.B, self.C, herm((0,), (2,), 1.0)), (self.A, self.B, self.C)]:
            assert all(word.empty == 0 for word in nested_commutator(*operands).words)
        assert nested_commutator(self.B, self.B, self.B).words == {}

    def test_repeated_density_returns_the_hop(self):
        # [n_0, [n_0, B(g)]] = B(g), so the weights multiply
        result = nested_commutator(mono((0,), 3.0), mono((0,), 0.7), self.B)
        assert np.allclose(matrix(result), matrix(herm((0,), (1,), 2.1 * G)))
        assert set(result.words) == set(herm((0,), (1,), 1.0).to_fermion_expression().words)
        assert nested_commutator(self.B, mono((0,), 3.0), mono((2,), 0.7)).is_zero()

    def test_needs_an_operand_and_matching_widths(self):
        with pytest.raises(ValueError):
            nested_commutator()
        with pytest.raises(ValueError, match="width"):
            nested_commutator(self.A, IdentityTerm(WIDTH + 1, 1.0), self.B)
