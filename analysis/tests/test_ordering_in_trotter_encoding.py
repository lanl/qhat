"""Tests that `encode_ramped_trotter` orders the terms once, before the Trotter error bounds, and
gives the bounds and the circuit the same order."""

import logging
import re

import numpy as np
import pytest

import qhat.analysis.trotter_coefficients_fast as fast
from qhat.analysis.config_types import UnitaryConfiguration
from qhat.analysis.hamiltonian import Hamiltonian
from qhat.analysis.ordering import reorder_terms
from qhat.analysis.unitary import encode_ramped_trotter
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


def hamiltonian_order_operators(hamiltonian):
    """The non-identity operator strings of `Hamiltonian.to_pauli_strings()`,
    in Hamiltonian order.
    """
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


def test_input_order_gives_the_estimator_the_hamiltonian_order_operators(monkeypatch):
    H = pauli_hamiltonian()
    recorder = RecordingEstimator()
    encode(H, None, recorder, monkeypatch)
    assert recorder.calls == [hamiltonian_order_operators(H)]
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
    assert circuit_order != hamiltonian_order_operators(H)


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


def non_identity_terms(hamiltonian, seed):
    return [t for t in reorder_terms(hamiltonian.terms(), "random", seed=seed)
            if not t.to_pauli_strings().popitem()[0].is_identity()]


def test_random_ordering_with_a_seed_feeds_the_bounds_the_circuit_order(monkeypatch):
    H = pauli_hamiltonian()
    recorder = RecordingEstimator()
    trotter = encode(H, "random", recorder, monkeypatch, ordering_seed=7319)
    circuit_order = circuit_operators(trotter)
    assert len(recorder.calls) == 1
    assert recorder.calls[0] == circuit_order
    assert circuit_order != hamiltonian_order_operators(H)


def test_the_same_seed_gives_the_same_circuit(monkeypatch):
    H = pauli_hamiltonian()
    first = encode(H, "random", RecordingEstimator(), monkeypatch, ordering_seed=4081)
    second = encode(H, "random", RecordingEstimator(), monkeypatch, ordering_seed=4081)
    assert first.hamiltonian_terms == second.hamiltonian_terms
    assert list(first.hamiltonian_terms) == non_identity_terms(H, 4081)


def test_chosen_seed_is_logged_and_reproduces_the_ordering(monkeypatch, caplog):
    H = random_hamiltonian(seed=11, num_terms=9)
    config = UnitaryConfiguration()
    config.encode_ramped_trotter(energy_error=1e-2, trotter_order="second order",
                                 ordering_method="random")
    monkeypatch.setattr(fast, "trotter_error_estimator_fast", RecordingEstimator())
    with caplog.at_level(logging.INFO, logger="qhat.analysis.unitary"):
        first = encode_ramped_trotter(config, H, 0.61)
    match = re.search(r"random, seed (\d+) chosen by QHAT \(set unitary\.ordering_seed = (\d+) "
                      r"to reproduce this ordering\)", caplog.text)
    assert match is not None
    assert match.group(1) == match.group(2)
    assert config.ordering_seed is None
    second = encode(H, "random", RecordingEstimator(), monkeypatch,
                    ordering_seed=int(match.group(1)))
    assert second.hamiltonian_terms == first.hamiltonian_terms


def test_user_seed_is_logged_without_the_chosen_by_qhat_note(monkeypatch, caplog):
    with caplog.at_level(logging.INFO, logger="qhat.analysis.unitary"):
        encode(pauli_hamiltonian(), "random", RecordingEstimator(), monkeypatch,
               ordering_seed=2957)
    assert "-- term ordering: random, seed 2957" in caplog.text
    assert "chosen by QHAT" not in caplog.text


@pytest.mark.parametrize("method", [None, "magnitude"])
def test_seed_with_a_method_that_ignores_it_raises(monkeypatch, method):
    recorder = RecordingEstimator()
    with pytest.raises(ValueError, match='only used by the "random"'):
        encode(pauli_hamiltonian(), method, recorder, monkeypatch, ordering_seed=613)
    assert recorder.calls == []


@pytest.mark.parametrize("seed, error", [(-17, ValueError), (2.5, TypeError)])
def test_invalid_seed_raises_before_the_bounds(monkeypatch, seed, error):
    recorder = RecordingEstimator()
    with pytest.raises(error):
        encode(pauli_hamiltonian(), "random", recorder, monkeypatch, ordering_seed=seed)
    assert recorder.calls == []
