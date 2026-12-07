"""
Tests for Pauli-string ordering behavior.

Tests include:
- Default ordering preserves input order and returns a dictionary.
- Empty input returns an empty dictionary.
- group_evolve_xyz correctly handles Y-only Pauli terms.
- group_evolve_xyz safely handles identity-only Pauli terms.
- group_evolve_xyz rejects mixed Pauli terms.
"""

import pytest
from analysis.ordering import reorder_paulis


def test_none_ordering_returns_dict_and_preserves_order():
    pauli_strings = {"ZI": 1.0, "XI": 2.0, "IZ": 3.0}

    ordered = reorder_paulis(pauli_strings, None)

    assert isinstance(ordered, dict)
    assert list(ordered.items()) == list(pauli_strings.items())


def test_empty_ordering_input_returns_empty_dict():
    ordered = reorder_paulis({}, None)

    assert isinstance(ordered, dict)
    assert ordered == {}


def test_group_evolve_xyz_handles_y_only_terms():
    pauli_strings = {"ZII": 3.0, "YII": 2.0, "XII": 1.0}

    ordered = reorder_paulis(pauli_strings, "group_evolve_xyz")

    assert isinstance(ordered, dict)
    assert list(ordered.keys()) == ["XII", "YII", "ZII"]


def test_group_evolve_xyz_handles_identity_only_terms():
    pauli_strings = {"III": 0.5, "YII": 1.0, "ZII": 2.0}

    ordered = reorder_paulis(pauli_strings, "group_evolve_xyz")

    assert list(ordered.keys()) == ["III", "YII", "ZII"]


def test_group_evolve_xyz_rejects_mixed_pauli_terms():
    pauli_strings = {"XYZ": 1.0}

    with pytest.raises(Exception, match="group_evolve_xyz can only be used"):
        reorder_paulis(pauli_strings, "group_evolve_xyz")


def test_encode_ramped_trotter_orders_hamiltonian_with_identity(caplog):
    import logging
    from qhat.analysis.config_types import UnitaryConfiguration
    from qhat.analysis.hamiltonian import Hamiltonian
    from qhat.analysis.unitary import encode_ramped_trotter
    from qhat.common.terms.identity_term import IdentityTerm
    from qhat.common.terms.single_pauli_term import SinglePauliTerm

    H = Hamiltonian.from_pauli_strings({"ZI": 1.0, "II": 0.5, "XI": 3.0}, 2)
    config = UnitaryConfiguration()
    config.encode_ramped_trotter(
        energy_error=1e-2, ordering_method="magnitude", trotter_order="first order",
        trotter_steps=2)
    with caplog.at_level(logging.WARNING):
        trotter = encode_ramped_trotter(config, H, tevol_hbar=0.7)

    assert "Unable to sort terms" not in caplog.text
    # Trotterization moves the identity out of the sequence, into its identity factor
    assert trotter.hamiltonian_terms == (SinglePauliTerm("XI", 3.0), SinglePauliTerm("ZI", 1.0))
    assert trotter.identity_factor == IdentityTerm(2, 0.5)


def test_lexicographical_ordering_puts_identity_first_then_sorts_strings():
    pauli_strings = {"ZI": 1.0, "XY": 0.1, "II": 5.0, "IZ": 7.0, "YI": 0.5}

    ordered = reorder_paulis(pauli_strings, "lexicographical")

    assert list(ordered) == ["II", "IZ", "XY", "YI", "ZI"]
    assert ordered["XY"] == 0.1
