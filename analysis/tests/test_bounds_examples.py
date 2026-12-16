"""The `examples/bounds_*.config` cases: which of the two spectrum intervals is tighter.

Each tensor file (written by `examples/hamgen_bound_examples.py`, with g = 5.3) is loaded as
native fermionic terms.  The expected intervals are the closed forms quoted in the configuration
files, and the exact spectrum comes from the dense matrix.
"""

from pathlib import Path

import numpy as np
import pytest

from qhat.analysis.config_types import HamiltonianConfiguration
from qhat.analysis.hamiltonian import (
    Hamiltonian,
    _fermionic_terms_to_qubit_operator,
    load_numpy,
)
from qhat.common.hermiticity import real_pauli_coefficients

EXAMPLES = Path(__file__).parent.parent / "examples"
G = 5.3

# name: (native interval, Pauli interval, exact spectrum extremes)
CASES = {
    "native_tighter": ((0.0, G), (-G / 2, G), (0.0, G)),
    "pauli_tighter": ((-2.0, 2.0), (0.0, 1.0), (0.0, 1.0)),
    "split": ((-2.0, G + 2), (-G / 2, G + 1), (0.0, G + 1)),
}


def load(name):
    config = HamiltonianConfiguration()
    config.load_second_quantization(
        str(EXAMPLES / f"bounds_{name}.npz"), term_family="fermionic")
    return load_numpy(config)


def interval_of_pauli_conversion(hamiltonian):
    qubit_operator = _fermionic_terms_to_qubit_operator(hamiltonian.terms())
    converted = Hamiltonian.from_pauli_strings(
        real_pauli_coefficients(qubit_operator.terms), hamiltonian.num_qubits())
    return Hamiltonian._termwise_spectrum_bounds(converted.terms())[:2]


@pytest.mark.parametrize("name", CASES)
def test_each_interval_and_the_exact_spectrum(name):
    native, pauli, exact = CASES[name]
    H = load(name)
    np.testing.assert_allclose(Hamiltonian._termwise_spectrum_bounds(H.terms())[:2], native)
    np.testing.assert_allclose(interval_of_pauli_conversion(H), pauli)
    eigenvalues = np.linalg.eigvalsh(H.to_dense_matrix())
    np.testing.assert_allclose((eigenvalues[0], eigenvalues[-1]), exact, atol=1e-12)


@pytest.mark.parametrize("name", CASES)
def test_returned_bounds_are_the_intersection(name):
    native, pauli, exact = CASES[name]
    bounds = load(name).compute_spectrum_bounds()
    np.testing.assert_allclose(bounds, (max(native[0], pauli[0]), min(native[1], pauli[1])))
    assert bounds[0] <= exact[0] and exact[1] <= bounds[1]


def test_native_is_tighter_in_one_case_and_pauli_in_the_other():
    assert CASES["native_tighter"][0][0] > CASES["native_tighter"][1][0]
    assert CASES["pauli_tighter"][1][0] > CASES["pauli_tighter"][0][0]


def test_split_case_takes_its_lower_bound_from_native_and_upper_from_pauli():
    native, pauli, _ = CASES["split"]
    bounds = load("split").compute_spectrum_bounds()
    assert native[0] > pauli[0] and bounds[0] == pytest.approx(native[0])
    assert pauli[1] < native[1] and bounds[1] == pytest.approx(pauli[1])
