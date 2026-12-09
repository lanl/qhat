"""Tests that `encode_ramped_trotter` orders the terms once, before the Trotter error bounds, and
gives the bounds and the circuit the same order."""

import numpy as np
import pytest

import qhat.analysis.trotter_coefficients_fast as fast
from qhat.analysis.config_types import UnitaryConfiguration
from qhat.analysis.hamiltonian import Hamiltonian
from qhat.analysis.unitary import encode_ramped_trotter
from qhat.common.terms.identity_term import IdentityTerm
from qhat.common.terms.single_pauli_term import pauli_term
from .term_helpers import FakeNumberTerm

# Deliberately unsorted, with the identity in the middle and non-round coefficients.
PAULIS = [("XIZ", 0.53), ("ZZI", 1.07), ("III", 3.71), ("IYY", -0.71), ("XXX", 0.29),
          ("ZIY", 0.19), ("YZX", -0.43)]


def pauli_hamiltonian(pauli_list=PAULIS, num_qubits=3):
    return Hamiltonian.from_pauli_strings(dict(pauli_list), num_qubits)


def random_hamiltonian(seed, num_qubits=5, num_terms=12):
    rng = np.random.default_rng(seed)
    strings = {}  # a dict, for a reproducible order (set order of strings varies per process)
    while len(strings) < num_terms:
        string = "".join(rng.choice(list("IXYZ"), size=num_qubits))
        if string != "I" * num_qubits:
            strings[string] = None
    # Not sorted, so that "input order" differs from "lexicographical".
    terms = [pauli_term(s, float(rng.normal())) for s in strings]
    return Hamiltonian(terms, num_qubits)


def encode(hamiltonian, ordering_method=None, estimator=None, monkeypatch=None, **kwargs):
    """Encode with automatic step count; `estimator` replaces the Trotter error estimator."""
    if estimator is not None:
        monkeypatch.setattr(fast, "trotter_error_estimator_fast", estimator)
    config = UnitaryConfiguration()
    config.encode_ramped_trotter(energy_error=1e-2, trotter_order="second order",
                                 ordering_method=ordering_method, **kwargs)
    return encode_ramped_trotter(config, hamiltonian, 0.61)


class RecordingEstimator:
    """A fake estimator that records the operators it is given."""

    def __init__(self):
        self.calls = []

    def __call__(self, operators, *args, **kwargs):
        self.calls.append([str(op) for op in operators])
        return 0.3, 0.04


def pre_change_operators(hamiltonian):
    """The operator strings the estimator received before ordering moved ahead of the bounds."""
    from openfermion import QubitOperator
    return [str(QubitOperator(pstr.to_sparse(), coeff))
            for pstr, coeff in hamiltonian.to_pauli_strings().items()
            if not pstr.is_identity()]


def circuit_operators(trotter):
    """The operator strings of the Trotterization's terms, in circuit order."""
    from openfermion import QubitOperator
    return [str(QubitOperator(pstr.to_sparse(), coeff))
            for term in trotter.hamiltonian_terms
            for pstr, coeff in term.to_pauli_strings().items()]


def test_input_order_gives_the_estimator_the_same_operators_as_before(monkeypatch):
    H = pauli_hamiltonian()
    recorder = RecordingEstimator()
    encode(H, None, recorder, monkeypatch)
    assert recorder.calls == [pre_change_operators(H)]
    assert len(recorder.calls[0]) == len(PAULIS) - 1


@pytest.mark.parametrize("method", ["magnitude", "lexicographical", "group_evolve_greedy"])
def test_estimator_sees_the_order_the_circuit_uses(monkeypatch, method):
    H = pauli_hamiltonian()
    recorder = RecordingEstimator()
    trotter = encode(H, method, recorder, monkeypatch)

    circuit_order = circuit_operators(trotter)
    assert len(recorder.calls) == 1
    assert recorder.calls[0] == circuit_order
    # The ordering actually did something, so the comparison is not vacuous.
    assert circuit_order != pre_change_operators(H)


def test_exact_c2_depends_on_the_order_but_c1_does_not(monkeypatch):
    values = {}
    real = fast.trotter_error_estimator_fast

    def spy(*args, **kwargs):
        result = real(*args, **kwargs)
        values[current] = result
        return result

    monkeypatch.setattr(fast, "trotter_error_estimator_fast", spy)
    H = random_hamiltonian(seed=3)
    for current in (None, "lexicographical"):
        encode(H, current, error_coeff_mode="exact")
    (c1_input, c2_input), (c1_lex, c2_lex) = values[None], values["lexicographical"]
    assert c1_input == pytest.approx(c1_lex, rel=1e-12)
    # Seed 3: C2 = 38.77 (input order) vs 44.50 (lexicographical).
    assert abs(c2_input - c2_lex) > 0.02 * c2_input


def test_unsupported_ordering_fails_before_the_bounds(monkeypatch):
    H = Hamiltonian([pauli_term("XI", 0.43), FakeNumberTerm(0, 2, 0.81)], 2)
    recorder = RecordingEstimator()
    with pytest.raises((ValueError, TypeError)):
        encode(H, "group_evolve_xyz", recorder, monkeypatch)
    assert recorder.calls == []


def test_unknown_ordering_raises_value_error(monkeypatch):
    recorder = RecordingEstimator()
    with pytest.raises(ValueError):
        encode(pauli_hamiltonian(), "no_such_ordering", recorder, monkeypatch)
    assert recorder.calls == []


def test_hamiltonian_is_not_modified(monkeypatch):
    H = pauli_hamiltonian()
    before = H.terms()
    encode(H, "magnitude", RecordingEstimator(), monkeypatch)
    assert H.terms() == before
