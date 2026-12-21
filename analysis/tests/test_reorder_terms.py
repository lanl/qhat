"""
Tests for `reorder_terms`, which orders Hamiltonian term objects.

Tests include:
- Each key-based method on a small hand-built list, with negative coefficients.
- Stable ties in both magnitude directions.
- Identity terms go last, in input order, for every method.
- Input is not mutated, the same objects come back, generators work.
- Errors for an unknown method and for non-term elements.
- group_evolve_greedy: hand-derived properties, identity last, dense-matrix check of the
  commutation graph, unregistered term types, and networkx coloring independence from edge order.
- group_evolve_xyz: X, Y, Z groups in input order, identity last, errors for mixed letters and
  non-single-Pauli terms, empty input, same objects returned.
- random: permutation of the same objects, reproducible per seed, seeds differ, seed=None works,
  identity last, input not mutated, seed validation, seed rejected for other methods (before the
  seed itself is checked), fresh_ordering_seed.
"""

import random

import networkx as nx
import numpy as np
import pytest

from analysis.ordering import _commutation_graph, fresh_ordering_seed, reorder_terms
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


# group_evolve_greedy: colors the graph "edge when two terms do not commute" and emits color 0
# first, then color 1, ...; within a color the terms are in greedy_color's coloring order.


def dense_strings(terms):
    return [term.pauli_string.to_dense() for term in terms]


def dense_commute(term_a, term_b):
    a, b = term_a.to_dense_matrix(), term_b.to_dense_matrix()
    return np.allclose(a @ b, b @ a)


def test_greedy_all_commuting_terms_are_one_group_in_input_order():
    terms = [pauli_term(s, c) for s, c in
             [("ZZI", 0.41), ("IZZ", -0.83), ("ZIZ", 1.07), ("ZII", 0.29), ("IIZ", -0.66)]]
    assert_same_objects(reorder_terms(terms, "group_evolve_greedy"), terms)


def test_greedy_mutually_anticommuting_terms_are_all_kept():
    # X, Y, Z on one qubit form a triangle, so each is a group of its own; any order is valid.
    z, x, y = pauli_term("Z", 0.52), pauli_term("X", -1.18), pauli_term("Y", 0.37)
    result = reorder_terms([z, x, y], "group_evolve_greedy")
    assert sorted(dense_strings(result)) == ["X", "Y", "Z"]


def test_greedy_adjacent_groups_are_each_mutually_commuting():
    # ZZ anticommutes with XI and IX, which commute with each other, so XI and IX can share a
    # group and ZZ cannot be in it.  Whatever the order, ZZ is not between XI and IX.
    xi, ix, zz = pauli_term("XI", 0.35), pauli_term("IX", -0.91), pauli_term("ZZ", 0.64)
    result = dense_strings(reorder_terms([xi, ix, zz], "group_evolve_greedy"))
    assert result[1] != "ZZ"


def test_greedy_identity_terms_go_last():
    xi, zi, iz = pauli_term("XI", 0.71), pauli_term("ZI", -0.44), pauli_term("IZ", 1.31)
    first_identity, second_identity = IdentityTerm(2, 0.83), IdentityTerm(2, -0.12)
    result = reorder_terms([first_identity, xi, zi, second_identity, iz], "group_evolve_greedy")
    assert sorted(dense_strings(result[:3])) == ["IZ", "XI", "ZI"]
    assert_same_objects(result[3:], [first_identity, second_identity])


def test_greedy_empty_single_and_only_identity_inputs():
    zz = pauli_term("ZZ", 0.4)
    identity = IdentityTerm(2, 0.9)
    assert reorder_terms([], "group_evolve_greedy") == []
    assert_same_objects(reorder_terms([zz], "group_evolve_greedy"), [zz])
    assert_same_objects(reorder_terms([identity], "group_evolve_greedy"), [identity])


def test_greedy_graph_matches_dense_commutation_and_output_is_a_permutation():
    rng = np.random.default_rng(4217)
    num_qubits = 3
    strings = {"".join(rng.choice(list("IXYZ"), num_qubits)) for _ in range(40)}
    strings.discard("III")
    strings = sorted(strings)
    rng.shuffle(strings)
    terms = [pauli_term(s, c) for s, c in zip(strings, rng.uniform(-2, 2, len(strings)))]
    assert len(terms) > 10

    result = reorder_terms(terms, "group_evolve_greedy")
    assert sorted(map(id, result)) == sorted(map(id, terms))

    # The graph has an edge exactly where the dense matrices do not commute, so any proper
    # coloring of it (which is what the grouping uses) puts only commuting terms in a group.
    expected_edges = {(i, j) for i in range(len(terms)) for j in range(i + 1, len(terms))
                      if not dense_commute(terms[i], terms[j])}
    graph = _commutation_graph(terms)
    assert {tuple(sorted(edge)) for edge in graph.edges} == expected_edges


def test_greedy_term_types_without_a_commutes_function_raise_naming_both_types():
    # Only the last pair involves the unregistered type, so the error must not hide behind the
    # earlier, supported pairs.
    terms = [pauli_term("XI", 0.5), pauli_term("ZZ", 0.7), FakeNumberTerm(0, 2, 0.3)]
    with pytest.raises(TypeError, match="SinglePauliTerm") as excinfo:
        reorder_terms(terms, "group_evolve_greedy")
    assert "FakeNumberTerm" in str(excinfo.value)
    with pytest.raises(TypeError, match="FakeNumberTerm"):
        reorder_terms([FakeNumberTerm(0, 2, 0.3), pauli_term("XI", 0.5)], "group_evolve_greedy")


def test_greedy_single_unregistered_term_has_no_pairs_and_is_returned():
    # Documented behavior: with fewer than two terms no commutes function is needed.
    fake = FakeNumberTerm(0, 2, 0.3)
    assert_same_objects(reorder_terms([fake], "group_evolve_greedy"), [fake])


def test_greedy_coloring_does_not_depend_on_edge_insertion_order():
    # `_commutation_graph` relies on this: `nx.greedy_color` uses node order and the graph only.
    rng = random.Random(8)
    for _ in range(40):
        num_nodes = rng.randint(2, 25)
        edges = [(i, j) for i in range(num_nodes) for j in range(i + 1, num_nodes)
                 if rng.random() < 0.3]
        reference = nx.Graph()
        reference.add_nodes_from(range(num_nodes))
        reference.add_edges_from(edges)
        shuffled = nx.Graph()
        shuffled.add_nodes_from(range(num_nodes))
        shuffled_edges = [(j, i) if rng.random() < 0.5 else (i, j) for i, j in edges]
        rng.shuffle(shuffled_edges)
        shuffled.add_edges_from(shuffled_edges)
        assert list(nx.greedy_color(reference).items()) == list(nx.greedy_color(shuffled).items())


# group_evolve_xyz: single Pauli strings only.  Each term has one non-identity letter; the output is
# all X-type, then Y-type, then Z-type, each group in input order.


def test_xyz_groups_by_letter_in_input_order():
    zi = pauli_term("IIZ", -0.37)
    xi = pauli_term("XII", 0.83)
    yi = pauli_term("IYI", 1.91)
    x2 = pauli_term("IXI", -0.29)
    z2 = pauli_term("ZII", 0.66)
    y2 = pauli_term("YII", -1.13)
    x3 = pauli_term("IIX", 0.12)
    terms = [zi, yi, xi, z2, y2, x2, x3]
    assert_same_objects(
        reorder_terms(terms, "group_evolve_xyz"), [xi, x2, x3, yi, y2, zi, z2])


def test_xyz_identity_terms_go_last_in_input_order():
    xi = pauli_term("XII", 0.71)
    zi = pauli_term("IIZ", -0.44)
    yi = pauli_term("IYI", 1.31)
    first_identity, second_identity = IdentityTerm(3, 0.83), IdentityTerm(3, -0.12)
    terms = [first_identity, zi, xi, second_identity, yi]
    assert_same_objects(
        reorder_terms(terms, "group_evolve_xyz"), [xi, yi, zi, first_identity, second_identity])


def test_xyz_mixed_letter_string_raises_naming_it():
    xi = pauli_term("XII", 0.5)
    mixed = pauli_term("XY", 0.4)
    with pytest.raises(ValueError, match="group_evolve_xyz can only be used") as excinfo:
        reorder_terms([xi, mixed], "group_evolve_xyz")
    assert "XY" in str(excinfo.value)


def test_xyz_non_single_pauli_term_raises_type_error():
    xi = pauli_term("XII", 0.5)
    fake = FakeNumberTerm(0, 3, 0.3)
    with pytest.raises(TypeError, match="group_evolve_xyz") as excinfo:
        reorder_terms([xi, fake], "group_evolve_xyz")
    assert "FakeNumberTerm" in str(excinfo.value)
    assert "single Pauli strings" in str(excinfo.value)


def test_xyz_empty_input_returns_empty_list():
    assert reorder_terms([], "group_evolve_xyz") == []


def test_xyz_returns_the_same_objects():
    xi = pauli_term("XII", 0.5)
    zi = pauli_term("IIZ", -0.7)
    yi = pauli_term("IYI", 0.2)
    terms = [zi, xi, yi]
    result = reorder_terms(terms, "group_evolve_xyz")
    assert result is not terms
    assert_same_objects(result, [xi, yi, zi])
    assert_same_objects(terms, [zi, xi, yi])


# ---- random ----

def make_many_terms():
    """Returns 14 distinct non-identity single-qubit-pair terms with varied coefficients."""
    labels = ["XI", "YI", "ZI", "IX", "IY", "IZ", "XX", "XY", "XZ", "YX", "YY", "YZ", "ZX", "ZY"]
    return [pauli_term(label, 0.13 + 0.071 * k) for k, label in enumerate(labels)]


def test_random_is_permutation_of_same_objects():
    terms = make_many_terms()
    result = reorder_terms(terms, "random", seed=17)
    assert result is not terms
    assert len(result) == len(terms)
    assert sorted(id(t) for t in result) == sorted(id(t) for t in terms)


def test_random_same_seed_same_order():
    terms = make_many_terms()
    assert_same_objects(
        reorder_terms(terms, "random", seed=4242), reorder_terms(terms, "random", seed=4242))


def test_random_different_seeds_give_different_orders():
    terms = make_many_terms()
    first = reorder_terms(terms, "random", seed=3)
    second = reorder_terms(terms, "random", seed=91)
    assert [id(t) for t in first] != [id(t) for t in second]


def test_random_same_seed_on_copy_of_input_list():
    terms = make_many_terms()
    assert_same_objects(
        reorder_terms(terms, "random", seed=58), reorder_terms(list(terms), "random", seed=58))


def test_random_seed_none_returns_permutation():
    terms = make_many_terms()
    result = reorder_terms(terms, "random")
    assert sorted(id(t) for t in result) == sorted(id(t) for t in terms)


def test_random_identity_terms_last_in_input_order():
    terms = make_many_terms()
    id_a = pauli_term("II", 0.93)
    id_b = pauli_term("II", -0.27)
    mixed = [id_a] + terms[:7] + [id_b] + terms[7:]
    result = reorder_terms(mixed, "random", seed=12)
    assert result[-2] is id_a
    assert result[-1] is id_b
    assert sorted(id(t) for t in result[:-2]) == sorted(id(t) for t in terms)


def test_random_does_not_mutate_input():
    terms = make_many_terms()
    snapshot = list(terms)
    reorder_terms(terms, "random", seed=77)
    assert_same_objects(terms, snapshot)


def test_random_empty_input():
    assert reorder_terms([], "random", seed=5) == []


@pytest.mark.parametrize(
    "method", [None, "magnitude", "lexicographical", "group_evolve_greedy", "group_evolve_xyz"])
def test_seed_with_non_random_method_raises(method):
    zz, xi, iz, yx, _ = make_terms()
    with pytest.raises(ValueError, match="only used by the \"random\""):
        reorder_terms([zz, xi, iz, yx], method, seed=8)


@pytest.mark.parametrize(
    "seed, error", [(True, TypeError), (1.5, TypeError), ("3", TypeError), (-1, ValueError)])
def test_bad_seed_raises(seed, error):
    zz, xi, iz, yx, _ = make_terms()
    with pytest.raises(error):
        reorder_terms([zz, xi, iz, yx], "random", seed=seed)


def test_bad_seed_is_rejected_before_reading_terms():
    with pytest.raises(TypeError, match="seed"):
        reorder_terms(["not a term"], "random", seed=2.5)


@pytest.mark.parametrize("seed", [True, 1.5, "3", -1])
def test_method_without_a_seed_is_reported_before_the_seed_is_checked(seed):
    # A user who did not ask for a seeded method should hear that the method has no seed, not that
    # the seed is bad.
    with pytest.raises(ValueError, match="only used by the \"random\""):
        reorder_terms([], "magnitude", seed=seed)


def test_unknown_method_is_reported_before_the_seed_is_checked():
    with pytest.raises(ValueError, match="not currently supported"):
        reorder_terms([], "bogus", seed=-1)


def test_unknown_method_message_lists_random():
    with pytest.raises(ValueError) as excinfo:
        reorder_terms([], "bogus")
    assert "'random'" in str(excinfo.value)


def test_fresh_ordering_seed_is_non_negative_int_and_reproduces():
    seed = fresh_ordering_seed()
    assert isinstance(seed, int) and not isinstance(seed, bool)
    assert seed >= 0
    terms = make_many_terms()
    assert_same_objects(
        reorder_terms(terms, "random", seed=seed), reorder_terms(terms, "random", seed=seed))
