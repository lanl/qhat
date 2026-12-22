"""
Test construction of Pauli String LCU block encodings.
"""

import numpy as np
import pytest

from pyLIQTR.ProblemInstances.ProblemInstance import ProblemInstance

from qhat.analysis.config_types import (
    GeneralConfiguration,
    GeneralConfigurationUser,
)
from qhat.analysis.hamiltonian import Hamiltonian
from qhat.common.pauli_string_lcu import PauliStringLCU, PyLIQTRPauliStringLCU


def test_pauli_string_lcu1():
    """Test converting a small, simple Hamiltonian to Pauli String LCU
       block encoding."""
    # Create a simple 1-qubit Hamiltonian
    pauli_data = {
        'X': 1.0,
        'Z': 1.0,
    }
    H = Hamiltonian.from_pauli_strings(pauli_data, 1)

    # Convert Hamiltonian to matrix
    H_matrix = H.to_dense_matrix()

    # Create unitary operator and convert to matrix
    # energy error = 5.0 => probability_eps ~= 0.44
    unitaryop = PauliStringLCU(H, 'AS', energy_error=5.0)
    unitarymx = unitaryop.tensor_contract()

    # Verify that the upper corner of our unitary is equal to the
    # original Hamiltonian matrix, scaled
    alpha = np.sum(list(H.to_pauli_strings().values()))
    scale = 1. / alpha
    np.testing.assert_array_almost_equal(unitarymx[0:2,0:2], scale * H_matrix)


def test_pauli_string_lcu2():
    """Test converting a small, slightly more complex Hamiltonian to
       Pauli String LCU block encoding."""
    # Create a simple 2-qubit Hamiltonian
    pauli_data = {
        'XX': 1.0,
        'YZ': 1.0,
        'ZY': 2.0,
    }
    H = Hamiltonian.from_pauli_strings(pauli_data, 2)

    # Convert Hamiltonian to matrix
    H_matrix = H.to_dense_matrix()

    # Create unitary operator and convert to matrix
    # energy error = 5.0 => probability_eps ~= 0.10
    unitaryop = PauliStringLCU(H, 'AS', energy_error=5.0)
    unitarymx = unitaryop.tensor_contract()

    # Verify that the upper corner of our unitary is equal to the
    # original Hamiltonian matrix, scaled
    alpha = np.sum(list(H.to_pauli_strings().values()))
    scale = 1. / alpha
    np.testing.assert_array_almost_equal(unitarymx[0:4,0:4], scale * H_matrix)


def test_pauli_string_lcu_with_identity():
    """The identity term is accepted and encoded as an ordinary LCU term."""
    H = Hamiltonian.from_pauli_strings({'XX': 1.0, 'II': 1.0, 'ZY': 2.0}, 2)
    H_matrix = H.to_dense_matrix()

    # A coarse energy error keeps the alias-sampling registers small enough to tensor-contract;
    # the weights 1:1:2 are exact at that precision.
    unitaryop = PauliStringLCU(H, 'AS', energy_error=5.0)
    unitarymx = unitaryop.tensor_contract()

    alpha = np.sum(np.abs(list(H.to_pauli_strings().values())))
    assert alpha == pytest.approx(4.0)
    np.testing.assert_array_almost_equal(unitarymx[0:4,0:4], H_matrix / alpha)


# Define a wrapper class to make a QHAT PauliString Hamiltonian behave
# like a PyLIQTR ProblemInstance
class PauliStringInstance(Hamiltonian, ProblemInstance):
    def __init__(self, hamiltonian):
        super().__init__(hamiltonian.terms(), hamiltonian.num_qubits())

    def _dense_pauli_strings(self):
        return {pauli.to_dense(): coef for pauli, coef in self.to_pauli_strings().items()}

    def __str__(self):
        return str(self._dense_pauli_strings())

    def n_terms(self, encoding, **kwargs):
        return len(self.to_pauli_strings())

    def n_qubits(self):
        return self.num_qubits()

    def get_alpha(self):
        return np.sum(list(self.to_pauli_strings().values()))

    def yield_PauliLCU_Info(self, do_pad=0, return_as='strings'):
        for t in self._dense_pauli_strings().items():
            yield t


def test_pauli_string_lcu_pyliqtr1():
    """Test converting a small, simple Hamiltonian to Pauli String LCU
       block encoding."""
    # Create a simple 1-qubit Hamiltonian
    pauli_data = {
        'X': 1.0,
        'Z': 1.0,
    }
    inst = PauliStringInstance(Hamiltonian.from_pauli_strings(pauli_data, 1))

    # Convert Hamiltonian to matrix
    H_matrix = inst.to_dense_matrix()

    # Create unitary operator and convert to matrix
    # energy error = 5.0 => probability_eps ~= 0.44
    unitaryop = PyLIQTRPauliStringLCU(inst, 'AS', energy_error=5.0)
    unitarymx = unitaryop.tensor_contract()

    # Verify that the upper corner of our unitary is equal to the
    # original Hamiltonian matrix, scaled
    scale = 1. / inst.get_alpha()
    np.testing.assert_array_almost_equal(unitarymx[0:2,0:2], scale * H_matrix)


def test_pauli_string_lcu_pyliqtr2():
    """Test converting a small, slightly more complex Hamiltonian to
       Pauli String LCU block encoding."""
    # Create a simple 2-qubit Hamiltonian
    pauli_data = {
        'XX': 1.0,
        'YZ': 1.0,
        'ZY': 2.0,
    }
    inst = PauliStringInstance(Hamiltonian.from_pauli_strings(pauli_data, 2))

    # Convert Hamiltonian to matrix
    H_matrix = inst.to_dense_matrix()

    # Create unitary operator and convert to matrix
    # energy error = 5.0 => probability_eps ~= 0.10
    unitaryop = PyLIQTRPauliStringLCU(inst, 'AS', energy_error=5.0)
    unitarymx = unitaryop.tensor_contract()

    # Verify that the upper corner of our unitary is equal to the
    # original Hamiltonian matrix, scaled
    scale = 1. / inst.get_alpha()
    np.testing.assert_array_almost_equal(unitarymx[0:4,0:4], scale * H_matrix)


