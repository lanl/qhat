"""
Tests for `reorder_terms`, which orders Hamiltonian terms (not dense strings).

Tests include:
- Each key-based method on a small hand-built list, with negative coefficients.
- Stable ties in both magnitude directions.
- Identity terms go last, in input order, for every method.
- Input is not mutated, the same objects come back, generators work.
- Errors for an unknown method and for non-term elements.
"""

import pytest

from analysis.ordering import reorder_terms
from analysis.tests.term_helpers import FakeNumberTerm
from qhat.common.terms.identity_term import IdentityTerm
from qhat.common.terms.single_pauli_term import pauli_term

ALL_METHODS = [
    None, "magnitude", "magnitude_descending", "magnitude_ascending", "lexicographical"]


def make_terms():
    """Returns (zz, xi, iz, yx, identity): norms 1.37, 0.31, 0.74, 0.52, 0.93."""
    zz = pauli_term("ZZ", -1.37)
    xi = pauli_term("XI", 0.31)
    iz = pauli_term("IZ", 0.74)
    yx = pauli_term("YX", -0.52)
    identity = pauli_term("II", 0.93)
    return zz, xi, iz, yx, identity


def assert_same_objects(actual, expected):
    assert len(actual) == len(expected)
    assert all(a is e for a, e in zip(actual, expected))


def test_none_keeps_input_order():
    zz, xi, iz, yx, _ = make_terms()
    assert_same_objects(reorder_terms([xi, zz, yx, iz], None), [xi, zz, yx, iz])


def test_magnitude_descending_uses_absolute_value():
    zz, xi, iz, yx, _ = make_terms()
    assert_same_objects(
        reorder_terms([xi, yx, zz, iz], "magnitude_descending"), [zz, iz, yx, xi])


def test_magnitude_ascending():
    zz, xi, iz, yx, _ = make_terms()
    assert_same_objects(
        reorder_terms([zz, xi, iz, yx], "magnitude_ascending"), [xi, yx, iz, zz])


def test_magnitude_is_alias_of_descending():
    zz, xi, iz, yx, identity = make_terms()
    terms = [xi, identity, zz, yx, iz]
    assert_same_objects(
        reorder_terms(terms, "magnitude"), reorder_terms(terms, "magnitude_descending"))


def test_ties_keep_input_order_in_both_directions():
    first = pauli_term("XI", 0.61)
    second = pauli_term("IY", -0.61)
    third = pauli_term("ZZ", 0.61)
    small = pauli_term("XX", 0.17)
    large = pauli_term("YY", 1.43)
    terms = [first, small, second, large, third]
    assert_same_objects(
        reorder_terms(terms, "magnitude_descending"), [large, first, second, third, small])
    assert_same_objects(
        reorder_terms(terms, "magnitude_ascending"), [small, first, second, third, large])


def test_lexicographical_orders_by_pauli_string():
    zz, xi, iz, yx, _ = make_terms()
    # Dense strings: IZ < XI < YX < ZZ (I < X < Y < Z).
    assert_same_objects(reorder_terms([zz, yx, xi, iz], "lexicographical"), [iz, xi, yx, zz])


def test_lexicographical_across_term_types_orders_by_key_rank():
    zz, xi, _, _, _ = make_terms()
    number_term = FakeNumberTerm(1, 2, 0.45)
    assert_same_objects(
        reorder_terms([number_term, zz, xi], "lexicographical"), [xi, zz, number_term])


@pytest.mark.parametrize("method", ALL_METHODS)
def test_identity_terms_go_last_in_input_order(method):
    zz, xi, iz, yx, identity = make_terms()
    other_identity = pauli_term("II", -2.11)
    result = reorder_terms([identity, xi, zz, other_identity, iz, yx], method)
    assert_same_objects(result[-2:], [identity, other_identity])
    assert all(not isinstance(term, IdentityTerm) for term in result[:-2])
    assert len(result) == 6


def test_identity_is_last_even_when_lexicographically_first_or_largest():
    zz, xi, _, _, _ = make_terms()
    big_identity = IdentityTerm(2, 5.3)
    assert_same_objects(
        reorder_terms([big_identity, xi, zz], "lexicographical"), [xi, zz, big_identity])
    assert_same_objects(reorder_terms([xi, big_identity, zz], "magnitude"), [zz, xi, big_identity])


def test_empty_input_returns_empty_list():
    for method in ALL_METHODS:
        assert reorder_terms([], method) == []


@pytest.mark.parametrize("method", ALL_METHODS)
def test_input_not_mutated_and_new_list_returned(method):
    zz, xi, iz, yx, identity = make_terms()
    terms = [identity, xi, zz, iz, yx]
    snapshot = list(terms)
    result = reorder_terms(terms, method)
    assert result is not terms
    assert_same_objects(terms, snapshot)
    assert {id(t) for t in result} == {id(t) for t in terms}


def test_generator_and_tuple_input():
    zz, xi, iz, yx, identity = make_terms()
    expected = [zz, iz, yx, xi, identity]
    assert_same_objects(
        reorder_terms((t for t in [identity, xi, zz, yx, iz]), "magnitude"), expected)
    assert_same_objects(reorder_terms((identity, xi, zz, yx, iz), "magnitude"), expected)


def test_unknown_method_raises_value_error_naming_it():
    zz, _, _, _, _ = make_terms()
    with pytest.raises(ValueError, match="no_such_method") as excinfo:
        reorder_terms([zz], "no_such_method")
    assert "lexicographical" in str(excinfo.value)


def test_unknown_method_raises_even_for_empty_input():
    with pytest.raises(ValueError, match="no_such_method"):
        reorder_terms([], "no_such_method")


def test_non_term_element_raises_type_error():
    zz, _, _, _, _ = make_terms()
    with pytest.raises(TypeError):
        reorder_terms([zz, ("XI", 0.5)], "magnitude")
    with pytest.raises(TypeError):
        reorder_terms([zz, "XI"], None)
