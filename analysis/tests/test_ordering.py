"""
Tests for the ordering of Hamiltonian terms in the Trotter encoding.

Tests include:
- encode_ramped_trotter orders the terms by magnitude and moves the identity term out of the sequence.

Ordering of terms directly (each method, identity placement, errors) is tested in test_reorder_terms.py.
"""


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
    # Trotterization moves the identity out of the sequence, into its identity coefficient
    assert trotter.hamiltonian_terms == (SinglePauliTerm("XI", 3.0), SinglePauliTerm("ZI", 1.0))
    assert trotter.identity_coefficient == 0.5
