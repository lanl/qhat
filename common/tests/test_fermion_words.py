"""Tests for the packed-word arithmetic in `fermion_words`.

Every expected matrix is built from Jordan-Wigner ladder matrices (`np.kron`), independently of
`dense_matrix_from_words`: a packed word is the product of its letters in increasing orbital order,
and a term is its written ladder product, both multiplied out as matrices here.
"""

import itertools
import random

import numpy as np
import pytest

from qhat.common.terms.anti_hermitian_binomial_term import AntiHermitianBinomialTerm
from qhat.common.terms.fermion_words import (
    PackedWord, expand_empty_checks, multiply_words, orbital_mask, pack_weighted_words)
from qhat.common.terms.fermionic_term import WeightedWord
from qhat.common.terms.hermitian_binomial_term import HermitianBinomialTerm
from qhat.common.terms.hermitian_monomial_term import HermitianMonomialTerm

FILLED = np.diag([0.0, 1.0])   # n on one qubit: |1> is occupied
LOWER = np.array([[0.0, 1.0], [0.0, 0.0]])   # |0><1|, empties the orbital
RAISE = LOWER.T
Z = np.diag([1.0, -1.0])
EYE = np.eye(2)

LETTERS = ("create", "annihilate", "occupied", "empty", None)


def kron_all(factors):
    result = np.eye(1)
    for factor in factors:
        result = np.kron(result, factor)
    return result


def ladder(width, p, creating):
    """Jordan-Wigner a+_p or a_p: Z on every orbital below p."""
    op = RAISE if creating else LOWER
    return kron_all([Z if q < p else op if q == p else EYE for q in range(width)])


def number(width, p):
    return kron_all([FILLED if q == p else EYE for q in range(width)])


def letter_matrix(width, p, letter):
    if letter == "create":
        return ladder(width, p, True)
    if letter == "annihilate":
        return ladder(width, p, False)
    if letter == "occupied":
        return number(width, p)
    if letter == "empty":
        return np.eye(2 ** width) - number(width, p)
    return np.eye(2 ** width)


def word_from_letters(letters, labels=None):
    """The `PackedWord` giving `letters[i]` to orbital `labels[i]` (default: orbital i)."""
    labels = range(len(letters)) if labels is None else labels
    masks = [orbital_mask(p for p, x in zip(labels, letters) if x == name)
             for name in LETTERS[:4]]
    return PackedWord(*masks)


def packed_word_matrix(width, word):
    """The product of the word's letters, lowest orbital leftmost."""
    result = np.eye(2 ** width)
    for p in range(width):
        bit = 1 << p
        letter = next((name for name, mask in zip(LETTERS, word) if mask & bit), None)
        result = result @ letter_matrix(width, p, letter)
    return result


def expression_matrix(width, expression):
    total = np.zeros((2 ** width, 2 ** width), dtype=complex)
    for word, weight in expression.items():
        total += weight * packed_word_matrix(width, word)
    return total


def written_product_matrix(width, weight, occupied, create, annihilate):
    """weight * n_occupied * a+_create[0] ... a+_create[-1] a_annihilate[-1] ... a_annihilate[0]."""
    result = weight * np.eye(2 ** width, dtype=complex)
    for p in occupied:
        result = result @ number(width, p)
    for p in create:
        result = result @ ladder(width, p, True)
    for p in reversed(annihilate):
        result = result @ ladder(width, p, False)
    return result


G = 1.3 - 0.4j


class TestPackWeightedWords:
    @pytest.mark.parametrize("term, width", [
        (HermitianMonomialTerm(4, (0, 2), -0.73), 4),
        (HermitianBinomialTerm(4, (0,), (3,), (), G), 4),
        (AntiHermitianBinomialTerm(4, (0,), (3,), (), G), 4),
        # Nonadjacent hop past a spectator, both reverse-weight signs.
        (HermitianBinomialTerm(4, (0,), (3,), (1,), G), 4),
        (AntiHermitianBinomialTerm(4, (0,), (3,), (1,), G), 4),
        # Interleaved double excitation (0, 3) <- (1, 4) with a spectator inside.
        (HermitianBinomialTerm(5, (0, 3), (1, 4), (2,), G), 5),
        (AntiHermitianBinomialTerm(5, (0, 3), (1, 4), (2,), G), 5),
        # Double excitation (0, 1) <- (2, 3), whose reordering sign is -1.
        (HermitianBinomialTerm(5, (0, 1), (2, 3), (4,), G), 5),
        (AntiHermitianBinomialTerm(5, (0, 1), (2, 3), (4,), G), 5),
    ])
    def test_packed_term_matches_ladder_matrices(self, term, width):
        # The expected matrix uses the term's fields, not its `_weighted_words()`.
        packed = pack_weighted_words(term._weighted_words())
        if isinstance(term, HermitianMonomialTerm):
            expected = written_product_matrix(width, term.coefficient, term.occupied, (), ())
        else:
            reverse = (-1 if isinstance(term, AntiHermitianBinomialTerm) else 1) * np.conj(G)
            expected = (written_product_matrix(width, G, term.occupied, term.create,
                                               term.annihilate)
                        + written_product_matrix(width, reverse, term.occupied, term.annihilate,
                                                 term.create))
        np.testing.assert_allclose(expression_matrix(width, packed), expected, atol=1e-14)

    @pytest.mark.parametrize("cls, reverse_sign", [
        (HermitianBinomialTerm, 1), (AntiHermitianBinomialTerm, -1)])
    def test_reverse_weights_of_a_double_excitation(self, cls, reverse_sign):
        # a+_0 a+_1 a_3 a_2 has one inversion, its reverse a+_2 a+_3 a_1 a_0 has five: both are -1.
        packed = pack_weighted_words(cls(4, (0, 1), (2, 3), (), G)._weighted_words())
        assert packed == {PackedWord(0b0011, 0b1100, 0, 0): -G,
                          PackedWord(0b1100, 0b0011, 0, 0): -reverse_sign * np.conj(G)}

    def test_interleaved_double_excitation_keeps_its_sign(self):
        # a+_0 a+_3 a_4 a_1 = +a+_0 a_1 a+_3 a_4 (two inversions); spectator 2 adds no sign.
        packed = pack_weighted_words([WeightedWord(0.61, (2,), (0, 3), (1, 4))])
        assert packed == {PackedWord(0b01001, 0b10010, 0b00100, 0): 0.61}

    def test_monomial_packs_to_one_occupation_word(self):
        packed = pack_weighted_words(HermitianMonomialTerm(6, (1, 5), -0.73)._weighted_words())
        assert packed == {PackedWord(0, 0, 0b100010, 0): -0.73}

    def test_like_words_add_and_cancelled_words_are_dropped(self):
        g = 2 + 3j
        assert pack_weighted_words([WeightedWord(g, (), (0,), (1,)),
                                    WeightedWord(-g, (), (0,), (1,))]) == {}
        packed = pack_weighted_words([WeightedWord(0.4, (2,), (0,), (1,)),
                                      WeightedWord(0.35j, (2,), (0,), (1,))])
        assert packed == {PackedWord(0b001, 0b010, 0b100, 0): 0.4 + 0.35j}

    def test_labels_above_bit_64(self):
        packed = pack_weighted_words([WeightedWord(0.9, (64,), (2, 65), (3, 66))])
        # a+_2 a+_65 a_66 a_3 -> a+_2 a_3 a+_65 a_66: two inversions, so +1.
        assert packed == {PackedWord((1 << 2) | (1 << 65), (1 << 3) | (1 << 66), 1 << 64, 0): 0.9}


def all_words(width):
    return [word_from_letters(letters) for letters in itertools.product(LETTERS, repeat=width)]


def assert_product_matches_matrices(width, left, right):
    expected = packed_word_matrix(width, left) @ packed_word_matrix(width, right)
    result = multiply_words(left, right)
    if result is None:
        np.testing.assert_allclose(expected, 0, atol=1e-14)
    else:
        word, sign = result
        np.testing.assert_allclose(sign * packed_word_matrix(width, word), expected, atol=1e-14)
        assert np.abs(expected).max() > 0


class TestMultiplyWords:
    def test_every_product_on_three_orbitals(self):
        # All 125 x 125 ordered pairs: every letter combination on a shared orbital, and every
        # crossing between orbitals.
        matrices = {word: packed_word_matrix(3, word) for word in all_words(3)}
        for left, right in itertools.product(matrices, repeat=2):
            expected = matrices[left] @ matrices[right]
            result = multiply_words(left, right)
            if result is None:
                assert not expected.any()
            else:
                word, sign = result
                np.testing.assert_allclose(sign * matrices[word], expected, atol=1e-14)

    def test_random_products_on_five_orbitals(self):
        rng = random.Random(20261214)
        words = all_words(5)
        for _ in range(1500):
            assert_product_matches_matrices(5, rng.choice(words), rng.choice(words))

    def test_hop_products_from_the_guide(self):
        # A = a+_0 a_1, B = a+_1 a_2: AB = a+_0 (1 - n_1) a_2 and BA = -a+_0 n_1 a_2.
        a = word_from_letters(("create", "annihilate", None))
        b = word_from_letters((None, "create", "annihilate"))
        assert multiply_words(a, b) == (PackedWord(0b001, 0b100, 0, 0b010), 1)
        assert multiply_words(b, a) == (PackedWord(0b001, 0b100, 0b010, 0), -1)

    def test_repeated_labels_multiply_in_written_order(self):
        create, annihilate = PackedWord(1 << 2, 0, 0, 0), PackedWord(0, 1 << 2, 0, 0)
        assert multiply_words(create, create) is None
        assert multiply_words(annihilate, annihilate) is None
        number_word, sign = multiply_words(create, annihilate)
        assert (number_word, sign) == (PackedWord(0, 0, 1 << 2, 0), 1)
        # a+_p a_p a+_p a_p = n_p n_p = n_p, and a_p a+_p = 1 - n_p.
        assert multiply_words(number_word, number_word) == (number_word, 1)
        assert multiply_words(annihilate, create) == (PackedWord(0, 0, 0, 1 << 2), 1)
        # Repeated labels inside a two-body word: (a+_0 a+_1 a_1 a_0) acting twice is n_0 n_1.
        density = PackedWord(0, 0, 0b11, 0)
        assert multiply_words(density, density) == (density, 1)

    def test_products_above_bit_64_match_a_small_relabelling(self):
        # The sign depends only on the order of the labels, so orbitals (1, 3, 64, 65) must behave
        # exactly like (0, 1, 2, 3), which the dense check covers.
        small, wide = (0, 1, 2, 3), (1, 3, 64, 65)
        rng = random.Random(65)
        patterns = list(itertools.product(LETTERS, repeat=4))
        relabel = dict(zip(small, wide))
        for _ in range(1500):
            p, q = rng.choice(patterns), rng.choice(patterns)
            small_result = multiply_words(word_from_letters(p, small), word_from_letters(q, small))
            wide_result = multiply_words(word_from_letters(p, wide), word_from_letters(q, wide))
            if small_result is None:
                assert wide_result is None
                continue
            word, sign = small_result
            expected = PackedWord(*(orbital_mask(relabel[i] for i in small if mask >> i & 1)
                                    for mask in word))
            assert wide_result == (expected, sign)
            assert_product_matches_matrices(4, word_from_letters(p), word_from_letters(q))

    def test_crossing_at_bits_64_and_65(self):
        # a+_65 a_64 = -a_64 a+_65; the reverse order needs no reordering.
        create_65, annihilate_64 = PackedWord(1 << 65, 0, 0, 0), PackedWord(0, 1 << 64, 0, 0)
        assert multiply_words(create_65, annihilate_64) == (PackedWord(1 << 65, 1 << 64, 0, 0), -1)
        assert multiply_words(annihilate_64, create_65) == (PackedWord(1 << 65, 1 << 64, 0, 0), 1)


class TestExpandEmptyChecks:
    def test_single_empty_check(self):
        # 0.3 a+_0 (1 - n_1) a_2 = 0.3 a+_0 a_2 - 0.3 a+_0 n_1 a_2.
        expanded = expand_empty_checks({PackedWord(0b001, 0b100, 0, 0b010): 0.3})
        assert expanded == {PackedWord(0b001, 0b100, 0, 0): 0.3,
                            PackedWord(0b001, 0b100, 0b010, 0): -0.3}

    def test_three_empty_checks_give_eight_words(self):
        weight = -0.47 + 0.21j
        expression = {PackedWord(0, 0, 0b10000, 0b01011): weight}
        expanded = expand_empty_checks(expression)
        assert len(expanded) == 8
        assert all(word.empty == 0 for word in expanded)
        np.testing.assert_allclose(expression_matrix(5, expanded),
                                   expression_matrix(5, expression), atol=1e-14)

    def test_empty_check_above_bit_64(self):
        expanded = expand_empty_checks({PackedWord(1, 2, 0, 1 << 65): 1.7})
        assert expanded == {PackedWord(1, 2, 0, 0): 1.7, PackedWord(1, 2, 1 << 65, 0): -1.7}

    def test_cancellation_shows_only_after_expansion(self):
        # 0.3 (1 - n_1) + 0.3 n_1 - 0.3 I is zero, though its packed form has three words.
        expression = {PackedWord(0, 0, 0, 0b10): 0.3, PackedWord(0, 0, 0b10, 0): 0.3,
                      PackedWord(0, 0, 0, 0): -0.3}
        assert expand_empty_checks(expression) == {}
        # a_1 a+_1 + a+_1 a_1 is the identity.
        hole = multiply_words(PackedWord(0, 0b10, 0, 0), PackedWord(0b10, 0, 0, 0))
        particle = multiply_words(PackedWord(0b10, 0, 0, 0), PackedWord(0, 0b10, 0, 0))
        summed = {hole[0]: 0.8 * hole[1], particle[0]: 0.8 * particle[1]}
        assert expand_empty_checks(summed) == {PackedWord(0, 0, 0, 0): 0.8}

    def test_equal_operators_have_equal_canonical_forms(self):
        # The commutator [a+_0 a_1, a+_1 a_2] from products, against a+_0 a_2 packed directly.
        a = PackedWord(0b001, 0b010, 0, 0)
        b = PackedWord(0b010, 0b100, 0, 0)
        (ab, sign_ab), (ba, sign_ba) = multiply_words(a, b), multiply_words(b, a)
        u, v = 0.7, -1.1 + 0.6j
        bracket = {ab: sign_ab * u * v}
        bracket[ba] = bracket.get(ba, 0) - sign_ba * u * v
        expected = pack_weighted_words([WeightedWord(u * v, (), (0,), (2,))])
        assert expand_empty_checks(bracket) == expected

    def test_random_expressions_keep_their_matrices(self):
        rng = random.Random(4)
        words = all_words(4)
        for _ in range(40):
            expression = {rng.choice(words): complex(rng.uniform(-2, 2), rng.uniform(-2, 2))
                          for _ in range(5)}
            expanded = expand_empty_checks(expression)
            assert all(word.empty == 0 for word in expanded)
            np.testing.assert_allclose(expression_matrix(4, expanded),
                                       expression_matrix(4, expression), atol=1e-12)
