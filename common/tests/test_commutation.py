"""Tests for `commutes` and its registry."""

import itertools

import numpy as np
import pytest

from qhat.common.terms import commutation
from qhat.common.terms.commutation import commutes, commutes_function, register_commutes
from qhat.common.terms.identity_term import IdentityTerm
from qhat.common.terms.single_pauli_term import SinglePauliTerm, pauli_bitmasks
from qhat.common.pauli_string import PauliString

from .term_helpers import FakeNumberTerm

THREE_QUBIT_STRINGS = [
    "".join(letters) for letters in itertools.product("IXYZ", repeat=3) if set(letters) != {"I"}]


def _dense_commute(a, b):
    ma, mb = a.to_dense_matrix(), b.to_dense_matrix()
    return np.allclose(ma @ mb - mb @ ma, 0.0)


def _coefficient(index):
    return 0.37 + 0.113 * index * (-1) ** index


def test_all_three_qubit_pairs_match_dense_commutators():
    terms = [SinglePauliTerm(s, _coefficient(i)) for i, s in enumerate(THREE_QUBIT_STRINGS)]
    assert len(terms) == 63
    for a, b in itertools.product(terms, repeat=2):
        assert commutes(a, b) == _dense_commute(a, b), (a, b)


def test_symmetric():
    terms = [SinglePauliTerm(s, _coefficient(i)) for i, s in enumerate(THREE_QUBIT_STRINGS)]
    for a, b in itertools.combinations(terms, 2):
        assert commutes(a, b) == commutes(b, a)


def test_identity_commutes_with_everything_in_both_orders():
    identity = IdentityTerm(3, 0.731)
    term = SinglePauliTerm("XYZ", -0.442)
    assert commutes(identity, term) and commutes(term, identity)
    assert commutes(identity, IdentityTerm(3, -1.3))
    # Identity is handled before any lookup, so it works even for unregistered types.
    assert commutes(identity, FakeNumberTerm(1, 3, 0.9))
    assert commutes(FakeNumberTerm(1, 3, 0.9), identity)


def test_registered_pair_found_in_either_order():
    a = SinglePauliTerm("XZY", 0.61)
    b = SinglePauliTerm("ZZX", -0.27)
    forward = commutes_function(SinglePauliTerm, SinglePauliTerm)
    assert forward(a, b) == forward(b, a) == commutes(a, b)


class _LeftTerm(FakeNumberTerm):
    pass


class _RightTerm(FakeNumberTerm):
    pass


def test_registration_in_one_order_is_found_in_both_orders(monkeypatch):
    monkeypatch.setattr(commutation, "_REGISTRY", dict(commutation._REGISTRY))
    calls = []

    @register_commutes(_LeftTerm, _RightTerm)
    def _function(left, right):
        calls.append((type(left), type(right)))
        return True

    left, right = _LeftTerm(0, 2, 0.4), _RightTerm(1, 2, 0.8)
    assert commutes(left, right)
    assert commutes(right, left)
    # The function always receives its arguments in the registered order.
    assert calls == [(_LeftTerm, _RightTerm)] * 2
    assert commutes_function(_RightTerm, _LeftTerm)(right, left)


def test_registering_a_pair_twice_is_rejected(monkeypatch):
    monkeypatch.setattr(commutation, "_REGISTRY", dict(commutation._REGISTRY))
    with pytest.raises(ValueError, match="already registered"):
        register_commutes(SinglePauliTerm, SinglePauliTerm)(lambda a, b: True)
    register_commutes(_LeftTerm, _RightTerm)(lambda a, b: True)
    with pytest.raises(ValueError, match="already registered"):
        register_commutes(_RightTerm, _LeftTerm)(lambda a, b: True)


def test_unregistered_pair_names_both_types():
    pauli = SinglePauliTerm("XZ", 0.5)
    number = FakeNumberTerm(0, 2, 0.3)
    for first, second in [(pauli, number), (number, pauli), (number, number)]:
        with pytest.raises(TypeError) as excinfo:
            commutes(first, second)
        message = str(excinfo.value)
        assert type(first).__name__ in message and type(second).__name__ in message
    with pytest.raises(TypeError, match="SinglePauliTerm.*FakeNumberTerm"):
        commutes_function(SinglePauliTerm, FakeNumberTerm)


def _wide(num_qubits, operators, coefficient):
    return SinglePauliTerm(operators, coefficient, num_qubits=num_qubits)


def test_strings_wider_than_64_qubits():
    n = 70
    # Differ (X vs Z) on qubit 69 only, beyond a 64-bit word: anticommute.
    a = _wide(n, {2: "X", 69: "X"}, 0.31)
    b = _wide(n, {2: "X", 69: "Z"}, 0.77)
    assert not commutes(a, b) and not commutes(b, a)
    # Differ on qubits 65 and 69 (and agree on 2): two differences, commute.
    c = _wide(n, {2: "X", 65: "Y", 69: "X"}, -0.58)
    d = _wide(n, {2: "X", 65: "Z", 69: "Z"}, 0.19)
    assert commutes(c, d) and commutes(d, c)
    # Disjoint supports commute; same string commutes with itself.
    e = _wide(n, {0: "Z", 1: "Y"}, 0.23)
    f = _wide(n, {66: "X", 68: "Y"}, 0.91)
    assert commutes(e, f)
    assert commutes(a, a)
    # Y vs X on one high qubit anticommutes.
    assert not commutes(_wide(n, {64: "Y"}, 0.4), _wide(n, {64: "X"}, 0.6))


def test_mismatched_num_qubits_raises():
    with pytest.raises(ValueError, match="3 and 4 qubits"):
        commutes(SinglePauliTerm("XYZ", 0.4), SinglePauliTerm("XYZI", 0.7))


def test_pauli_bitmasks():
    assert pauli_bitmasks(PauliString.from_dense("XYZI")) == (0b0011, 0b0110)
    assert pauli_bitmasks(PauliString.from_dense("IIII")) == (0, 0)


def test_bitmask_fields_do_not_affect_eq_hash_or_repr():
    a = SinglePauliTerm("XYZ", 0.43)
    b = SinglePauliTerm("XYZ", 0.43, with_spectral_data=False)
    assert a == b and hash(a) == hash(b)
    assert repr(a) == "SinglePauliTerm(XYZ, 0.43)"
    assert a != SinglePauliTerm("XYY", 0.43)
    # Same masks regardless of input format.
    assert SinglePauliTerm({0: "X", 2: "Z"}, 0.2, num_qubits=3) == SinglePauliTerm("XIZ", 0.2)
    assert (SinglePauliTerm({2: "Z", 0: "X"}, 0.2, num_qubits=3)._x_mask
            == SinglePauliTerm("XIZ", 0.2)._x_mask)
