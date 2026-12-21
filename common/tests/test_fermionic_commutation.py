"""Tests for `commutes` on the three native fermionic term kinds."""

import itertools

import numpy as np
import pytest

from qhat.analysis.ordering import reorder_terms
from qhat.common.terms import commutation
from qhat.common.terms.anti_hermitian_binomial_term import (
    AntiHermitianBinomialTerm, anti_hermitian_binomial_term)
from qhat.common.terms.commutation import commutes, commutes_function
from qhat.common.terms.hermitian_binomial_term import HermitianBinomialTerm, hermitian_binomial_term
from qhat.common.terms.hermitian_monomial_term import HermitianMonomialTerm, monomial_term
from qhat.common.terms.identity_term import IdentityTerm

from .term_helpers import FakeNumberTerm

KINDS = (HermitianMonomialTerm, HermitianBinomialTerm, AntiHermitianBinomialTerm)
N = 4


def _monomial(occupied, c):
    return monomial_term(N, occupied, c)[0]


def _hermitian(create, annihilate, occupied, g):
    return hermitian_binomial_term(N, create, annihilate, occupied, g)[0]


def _anti(create, annihilate, occupied, g):
    return anti_hermitian_binomial_term(N, create, annihilate, occupied, g)[0]


def _terms():
    """Native terms on 4 orbitals with non-special values, covering all three kinds."""
    return [
        _monomial((0,), 0.73),
        _monomial((0, 2), -0.41),
        _monomial((3,), 1.27),
        _hermitian((0,), (1,), (), 1.3 - 0.4j),
        _hermitian((0,), (1,), (), 0.55 + 0.9j),    # same orbitals, other phase
        _hermitian((0,), (1,), (2,), -0.62 + 0.17j),
        _hermitian((1,), (2,), (), 0.38 - 0.71j),
        _hermitian((2,), (3,), (), 0.84 + 0.29j),
        _hermitian((0, 1), (2, 3), (), -0.47 + 0.66j),
        _anti((0,), (1,), (), 0.93 - 0.35j),
        _anti((0,), (1,), (3,), 0.26 + 0.58j),
        _anti((2,), (3,), (), -0.77 + 0.12j),
        _anti((0, 1), (2, 3), (), 0.34 - 0.88j),
    ]


def _dense_commute(a, b):
    ma, mb = a.to_dense_matrix(), b.to_dense_matrix()
    return np.allclose(ma @ mb - mb @ ma, 0.0)


def test_every_unordered_pair_of_kinds_is_registered_once():
    for type_a, type_b in itertools.combinations_with_replacement(KINDS, 2):
        commutes_function(type_a, type_b)
        commutes_function(type_b, type_a)
    registered = [pair for pair in commutation._REGISTRY if set(pair) <= set(KINDS)]
    assert len(registered) == 6
    assert len({frozenset(pair) for pair in registered}) == 6


def test_all_pairs_match_dense_commutators_in_both_orders():
    terms = _terms()
    results = set()
    for a, b in itertools.product(terms, repeat=2):
        expected = _dense_commute(a, b)
        assert commutes(a, b) == expected, (a, b)
        results.add(expected)
    assert results == {True, False}


def test_the_listed_pairs_commute_or_not():
    n0, n02 = _monomial((0,), 0.73), _monomial((0, 2), -0.41)
    b01 = _hermitian((0,), (1,), (), 1.3 - 0.4j)
    b23 = _hermitian((2,), (3,), (), 0.84 + 0.29j)
    b12 = _hermitian((1,), (2,), (), 0.38 - 0.71j)
    assert commutes(n0, n02)                  # two densities
    assert commutes(b01, b23)                 # disjoint orbitals
    assert not commutes(b01, b12)             # share orbital 1
    assert not commutes(n0, b01)              # [n_0, B_01] = K_01
    assert not commutes(n02, b01)             # orbital 2 is a spectator, still not zero
    assert commutes(_monomial((0, 1), 0.52), b01)  # n_0 n_1 is zero on both states B_01 swaps
    assert commutes(b01, b01)


def test_same_orbitals_different_phase_do_not_commute():
    # [B(1.3-0.4i), B(0.55+0.9i)] is a nonzero imaginary diagonal.
    a = _hermitian((0,), (1,), (), 1.3 - 0.4j)
    b = _hermitian((0,), (1,), (), 0.55 + 0.9j)
    assert not commutes(a, b) and not commutes(b, a)


def test_cancelling_sum_of_words_is_detected_by_the_exact_bracket():
    # B_01 and a spectator-dependent hop on the same orbitals share support but commute.
    a = _hermitian((0,), (1,), (2,), 0.61 - 0.23j)
    b = _hermitian((0,), (1,), (), 0.61 - 0.23j)
    assert commutes(a, b) == _dense_commute(a, b)


def test_identity_commutes_with_native_terms_in_both_orders():
    identity = IdentityTerm(N, 0.731)
    for term in _terms():
        assert commutes(identity, term) and commutes(term, identity)


def test_mismatched_widths_raise():
    a = monomial_term(3, (0,), 0.4)[0]
    b = _hermitian((0,), (1,), (), 0.7)
    with pytest.raises(ValueError, match="3 and 4 qubits"):
        commutes(a, b)
    with pytest.raises(ValueError, match="qubits"):
        commutes(b, a)


def test_native_and_unregistered_types_still_raise_type_error():
    with pytest.raises(TypeError, match="HermitianMonomialTerm.*FakeNumberTerm"):
        commutes(_monomial((0,), 0.5), FakeNumberTerm(0, N, 0.3))


def test_wide_register_beyond_bit_64():
    n = 70
    a = hermitian_binomial_term(n, (2,), (68,), (), 0.4 + 0.3j)[0]
    b = hermitian_binomial_term(n, (66,), (69,), (), 0.9 - 0.2j)[0]
    c = hermitian_binomial_term(n, (66,), (68,), (), 0.5 + 0.1j)[0]
    d = monomial_term(n, (69,), 0.8)[0]
    assert commutes(a, b) and commutes(b, a)
    assert not commutes(a, c) and not commutes(c, a)
    assert commutes(a, d)
    assert not commutes(b, d)


def test_greedy_ordering_groups_native_terms_without_the_pauli_bridge(monkeypatch):
    def refuse(self, *args, **kwargs):
        raise AssertionError("the Pauli bridge was called")

    for kind in KINDS:
        monkeypatch.setattr(kind, "to_pauli_strings", refuse)
        monkeypatch.setattr(kind, "to_dense_matrix", refuse)
    n0 = _monomial((0,), 0.73)
    b01 = _hermitian((0,), (1,), (), 1.3 - 0.4j)
    b23 = _hermitian((2,), (3,), (), 0.84 + 0.29j)
    n3 = _monomial((3,), 1.27)
    ordered = reorder_terms([b01, n0, b23, n3], "group_evolve_greedy")
    assert sorted(map(id, ordered)) == sorted(map(id, [b01, n0, b23, n3]))
    assert len(ordered) == 4
