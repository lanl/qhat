"""Tests for the representation-independent PauliString value type."""

import pytest

from qhat.common.pauli_string import PauliString, as_pauli_string


def test_construct_from_dense():
    pauli = PauliString.from_dense("IIXYIZ")

    assert pauli.num_qubits == 6
    assert len(pauli) == 6
    assert pauli.to_dense() == "IIXYIZ"
    assert pauli.to_sparse() == ((2, "X"), (3, "Y"), (5, "Z"))
    assert pauli.to_sparse_dict() == {2: "X", 3: "Y", 5: "Z"}


def test_dense_and_sparse_inputs_create_equal_values():
    dense = PauliString.from_dense("IIXYIZ")
    sparse = PauliString.from_sparse(
        {5: "Z", 2: "X", 3: "Y"},
        num_qubits=6,
    )

    assert dense == sparse
    assert hash(dense) == hash(sparse)


def test_pauli_string_can_be_a_dictionary_key():
    pauli = PauliString.from_dense("XII")
    hamiltonian = {pauli: 0.5}

    assert hamiltonian[PauliString.from_sparse(((0, "X"),), 3)] == 0.5


def test_string_representations():
    pauli = PauliString.from_dense("IIXYIZ")

    assert str(pauli) == "IIXYIZ"
    assert repr(pauli) == "PauliString.from_dense('IIXYIZ')"


@pytest.mark.parametrize(
    "dense, sparse",
    [
        ("IIII", ()),
        ("I", ()),
        ("XIII", ((0, "X"),)),
        ("IIZI", ((2, "Z"),)),
        ("XIZI", ((0, "X"), (2, "Z"))),
        ("XYZ", ((0, "X"), (1, "Y"), (2, "Z"))),
    ],
)
def test_dense_to_sparse_conversions(dense, sparse):
    assert PauliString.from_dense(dense).to_sparse() == sparse


@pytest.mark.parametrize(
    "sparse, num_qubits, dense",
    [
        ((), 4, "IIII"),
        ((), 1, "I"),
        (((0, "X"),), 4, "XIII"),
        (((2, "Z"),), 4, "IIZI"),
        (((3, "Y"),), 5, "IIIYI"),
        (((0, "X"), (2, "Z")), 4, "XIZI"),
        (((1, "Y"), (3, "Z")), 5, "IYIZI"),
    ],
)
def test_sparse_to_dense_conversions(sparse, num_qubits, dense):
    assert PauliString.from_sparse(sparse, num_qubits).to_dense() == dense


@pytest.mark.parametrize("dense", ["IIII", "XIII", "XYZI", "XYZIXYZ"])
def test_round_trip_conversion_preserves_dense_string(dense):
    pauli = PauliString.from_dense(dense)

    assert PauliString.from_sparse(pauli.to_sparse(), len(pauli)).to_dense() == dense


def test_sparse_input_is_sorted_and_drops_identity_operators():
    pauli = PauliString.from_sparse(
        ((3, "Z"), (0, "I"), (1, "X")),
        num_qubits=4,
    )

    assert pauli.to_sparse() == ((1, "X"), (3, "Z"))
    assert pauli.to_dense() == "IXIZ"


def test_identity_pauli_string():
    pauli = PauliString.from_sparse({}, num_qubits=4)

    assert pauli.to_dense() == "IIII"
    assert pauli.to_sparse() == ()


def test_zero_qubit_identity_pauli_string():
    dense = PauliString.from_dense("")
    sparse = PauliString.from_sparse((), num_qubits=0)

    assert dense == sparse
    assert dense.to_dense() == ""
    assert dense.to_sparse() == ()


@pytest.mark.parametrize("value", ["IXA", "xyz"])
def test_invalid_dense_input(value):
    with pytest.raises(ValueError):
        PauliString.from_dense(value)


def test_invalid_dense_input_identifies_invalid_operator():
    with pytest.raises(ValueError, match="Invalid Pauli operator 'Q'"):
        PauliString.from_dense("XQZI")


def test_num_qubits_cannot_be_negative():
    with pytest.raises(ValueError, match="non-negative"):
        PauliString.from_sparse((), num_qubits=-1)


@pytest.mark.parametrize(
    "operators, error, message",
    [
        (((-1, "X"),), ValueError, "outside the range"),
        (((3, "X"),), ValueError, "outside the range"),
        (((0, "X"), (0, "Y")), ValueError, "Duplicate"),
        (((0, "A"),), ValueError, "Invalid Pauli operator"),
        (((0.5, "X"),), TypeError, "indices must be integers"),
    ],
)
def test_invalid_sparse_input(operators, error, message):
    with pytest.raises(error, match=message):
        PauliString.from_sparse(operators, num_qubits=3)


@pytest.mark.parametrize("dense, expected", [
    ("III", True),
    ("IXI", False),
    ("Z", False),
    ("", True),
])
def test_is_identity(dense, expected):
    assert PauliString.from_dense(dense).is_identity() is expected


def test_is_identity_for_sparse_input():
    assert PauliString.from_sparse((), num_qubits=3).is_identity()
    assert PauliString.from_sparse(((0, "I"),), num_qubits=3).is_identity()
    assert not PauliString.from_sparse(((1, "Y"),), num_qubits=3).is_identity()


def test_as_pauli_string_accepts_every_input_format():
    expected = PauliString.from_dense("XZI")
    assert as_pauli_string("XZI") == expected
    assert as_pauli_string(expected) is expected
    assert as_pauli_string(((0, "X"), (1, "Z")), 3) == expected
    assert as_pauli_string({1: "Z", 0: "X"}, num_qubits=3) == expected
    assert as_pauli_string((), 2) == PauliString.from_dense("II")


def test_as_pauli_string_ignores_num_qubits_for_dense_and_pauli_string():
    expected = PauliString.from_dense("XZI")
    assert as_pauli_string("XZI", num_qubits=7) == expected
    assert as_pauli_string(expected, num_qubits=7) is expected


def test_as_pauli_string_sparse_requires_num_qubits():
    with pytest.raises(ValueError, match="num_qubits is required"):
        as_pauli_string(((0, "X"),))


def test_ordering_is_lexicographic_with_i_x_y_z():
    strings = ["IIII", "IIIZ", "IXII", "XIII", "XYZI", "YIII", "ZIII"]
    shuffled = [strings[i] for i in (4, 0, 6, 2, 5, 1, 3)]
    ordered = sorted(PauliString.from_dense(s) for s in shuffled)
    assert [p.to_dense() for p in ordered] == strings


def test_ordering_puts_fewer_qubits_first_and_compares_equal_strings_as_equal():
    assert PauliString.from_dense("ZZ") < PauliString.from_dense("III")
    assert PauliString.from_dense("XY") <= PauliString.from_dense("XY")
    assert not PauliString.from_dense("XY") < PauliString.from_dense("XY")
    assert PauliString.from_dense("YI") > PauliString.from_dense("XZ")
