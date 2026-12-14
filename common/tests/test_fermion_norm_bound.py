"""Tests for `norm_bound` / `norm_bound_words`: an upper bound on the spectral norm of a bracket.

Exact norms come from dense Jordan-Wigner matrices built by the ladder oracle in
`test_fermion_words`.  Amplitudes are non-special; unit cases are the hand-derived ones.
"""

import itertools

import numpy as np
import pytest

from qhat.common.terms.fermion_expression import (
    FermionExpression, as_expression, commutator, nested_commutator, norm_bound)
from qhat.common.terms.fermion_words import PackedWord, norm_bound_words
from qhat.common.terms.identity_term import IdentityTerm
from qhat.common.tests.test_fermion_expression import TERMS, WIDTH, anti, G, H, herm, mono
from qhat.common.tests.test_fermion_words import expression_matrix

HOP = PackedWord(0b001, 0b010, 0, 0)       # a+_0 a_1
REVERSE_HOP = PackedWord(0b010, 0b001, 0, 0)   # a+_1 a_0
SPECTATOR_HOP = PackedWord(0b001, 0b010, 0b100, 0)   # a+_0 a_1 n_2


def spectral_norm(operand, width=WIDTH):
    expression = operand if isinstance(operand, FermionExpression) else operand.to_fermion_expression()
    return np.linalg.norm(expression_matrix(width, expression.words), 2)


class TestWordPairing:
    def test_missing_reverse_counts_the_one_direction(self):
        weight = 0.7 - 1.1j
        assert norm_bound_words({HOP: weight}) == pytest.approx(abs(weight))

    def test_reverse_pair_counts_the_larger_magnitude_once(self):
        # a = 0.7, b = 1.9 (imaginary): singular values of the 2x2 block are 0.7 and 1.9.
        bound = norm_bound_words({HOP: 0.7, REVERSE_HOP: 1.9j})
        assert bound == pytest.approx(1.9)
        assert bound == pytest.approx(
            np.linalg.norm(expression_matrix(2, {HOP: 0.7, REVERSE_HOP: 1.9j}), 2))

    def test_pairing_does_not_depend_on_which_direction_is_listed_first(self):
        forward = norm_bound_words({HOP: 0.7, REVERSE_HOP: 1.9})
        backward = norm_bound_words({REVERSE_HOP: 1.9, HOP: 0.7})
        assert forward == backward == pytest.approx(1.9)

    def test_different_spectators_are_not_paired(self):
        # The reverse of a+_0 a_1 n_2 is a+_1 a_0 n_2, not a+_1 a_0: two separate contributions.
        bound = norm_bound_words({SPECTATOR_HOP: 0.7, REVERSE_HOP: 1.9})
        assert bound == pytest.approx(0.7 + 1.9)

    def test_matching_spectators_are_paired(self):
        reverse = PackedWord(0b010, 0b001, 0b100, 0)
        assert norm_bound_words({SPECTATOR_HOP: 0.7, reverse: 1.9}) == pytest.approx(1.9)

    def test_diagonal_words_add(self):
        n0, n1 = PackedWord(0, 0, 0b01, 0), PackedWord(0, 0, 0b10, 0)
        assert norm_bound_words({n0: 0.7j, n1: -0.4}) == pytest.approx(1.1)

    def test_empty_expression_is_zero(self):
        assert norm_bound_words({}) == 0.0

    def test_rejects_uncanonical_words(self):
        with pytest.raises(ValueError, match="empty checks"):
            norm_bound_words({PackedWord(0b001, 0b100, 0, 0b010): 1.3})


class TestAgainstDenseNorms:
    def test_single_excitation_is_exact(self):
        term = herm((0,), (1,), G)
        assert norm_bound(term) == pytest.approx(abs(G))
        assert norm_bound(term) == pytest.approx(spectral_norm(term))

    def test_single_directed_word_is_exact(self):
        expression = FermionExpression(WIDTH, {SPECTATOR_HOP: 1.3 - 0.4j})
        assert norm_bound(expression) == pytest.approx(spectral_norm(expression))

    def test_double_excitation_with_spectator_is_exact(self):
        term = herm((0, 3), (1, 2), H)
        assert norm_bound(term) == pytest.approx(abs(H))
        assert norm_bound(term) == pytest.approx(spectral_norm(term))

    def test_monomial_and_identity(self):
        assert norm_bound(mono((0, 2), -0.7)) == pytest.approx(0.7)
        assert norm_bound(IdentityTerm(WIDTH, -2.3)) == pytest.approx(2.3)

    def test_overlapping_diagonals_are_strictly_larger_than_the_norm(self):
        # [B_01, K_01] = -2 (n_0 - n_1): bound 4 (two diagonal words), exact norm 2.
        bracket = commutator(herm((0,), (1,), 1.0), anti((0,), (1,), 1.0))
        assert norm_bound(bracket) == pytest.approx(4.0)
        assert spectral_norm(bracket) == pytest.approx(2.0)

    def test_non_special_diagonal_overlap(self):
        # [B(g), K(h)] with g, h non-special: still a diagonal pair, bound exceeds the norm.
        bracket = commutator(herm((0,), (1,), G), anti((0,), (1,), H))
        assert norm_bound(bracket) > spectral_norm(bracket) * (1 + 1e-6)

    def test_bracket_of_density_and_hop(self):
        # [0.7 n_0, B(g)] = 0.7 K(g): one word with its reverse, bound 0.7 |g|, exact.
        bracket = commutator(mono((0,), 0.7), herm((0,), (1,), G))
        assert norm_bound(bracket) == pytest.approx(0.7 * abs(G))
        assert norm_bound(bracket) == pytest.approx(spectral_norm(bracket))

    def test_is_zero_after_hole_cancellation(self):
        # B01 + B02 commutes with B12 + n0 but the raw bracket has 12 uncancelled words.
        left = as_expression(herm((0,), (1,), 1.0)) + herm((0,), (2,), 1.0)
        right = as_expression(herm((1,), (2,), 1.0)) + mono((0,), 1.0)
        assert norm_bound(commutator(left, right)) == pytest.approx(0.0, abs=1e-12)

    def test_accepts_unexpanded_empty_checks(self):
        # The empty check is expanded inside norm_bound; unexpanded words are not an error there.
        expression = FermionExpression(WIDTH, {PackedWord(0b001, 0b100, 0, 0b010): 1.3})
        assert norm_bound(expression) == pytest.approx(1.3 + 1.3)   # a+_0 a_2 and -a+_0 n_1 a_2
        assert spectral_norm(expression) == pytest.approx(1.3)

    @pytest.mark.parametrize("pair", list(itertools.combinations(range(len(TERMS)), 2)))
    def test_never_below_the_norm_for_brackets(self, pair):
        a, b = TERMS[pair[0]], TERMS[pair[1]]
        bracket = commutator(a, b)
        assert norm_bound(bracket) >= spectral_norm(bracket) - 1e-12

    @pytest.mark.parametrize("triple", [(0, 1, 2), (1, 3, 5), (2, 3, 4), (5, 6, 1), (4, 7, 3),
                                        (7, 1, 2), (3, 4, 5), (6, 0, 7)])
    def test_never_below_the_norm_for_nested_brackets(self, triple):
        bracket = nested_commutator(*(TERMS[i] for i in triple))
        assert norm_bound(bracket) >= spectral_norm(bracket) - 1e-12

    def test_bound_is_strictly_larger_somewhere_in_the_fixture_brackets(self):
        gaps = [norm_bound(commutator(a, b)) - spectral_norm(commutator(a, b))
                for a, b in itertools.combinations(TERMS, 2)]
        assert max(gaps) > 1e-3

    def test_sum_is_a_bound_for_a_mixed_expression(self):
        expression = TERMS[1].to_fermion_expression() * 0.6 + TERMS[3].to_fermion_expression()
        assert norm_bound(expression) >= spectral_norm(expression) - 1e-12


def test_norm_bound_accepts_an_identity_width_check():
    assert norm_bound(IdentityTerm(WIDTH, 0.0)) == 0.0
