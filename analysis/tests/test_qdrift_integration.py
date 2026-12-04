"""
Integration tests for the qDRIFT unitary encoding.

Tests that:
1. UnitaryConfiguration.encode_qdrift(...) sets configuration fields correctly.
2. encode_as_unitary(...) routes "qdrift" to encode_qdrift and returns a QDrift bloq
   sized correctly from the Hamiltonian and error budget.
3. The resulting QDrift bloq round-trips through build_algorithm the same way any other
   unitary does.
"""

import math

import pytest

from qhat.analysis.algorithm import build_algorithm
from qhat.analysis.config_types import AlgorithmConfiguration, UnitaryConfiguration
from qhat.analysis.hamiltonian import Hamiltonian
from qhat.analysis.unitary import encode_as_unitary, encode_qdrift
from qhat.common.qdrift import QDrift
from qhat.common.terms.single_pauli_term import SinglePauliTerm


def _small_hamiltonian():
    """A 2-qubit Hamiltonian with no pySCF/molecule generation required."""
    data = {"ZI": 0.7, "XX": 0.2, "YY": -0.1}
    terms = [SinglePauliTerm(pstr, coeff) for pstr, coeff in data.items()]
    return Hamiltonian(terms, num_qubits=2)


# =============================================================================
# Test: UnitaryConfiguration.encode_qdrift
# =============================================================================

class TestUnitaryConfiguration:

    def test_sets_method_and_energy_error(self):
        config = UnitaryConfiguration()
        config.encode_qdrift(energy_error=1e-3)

        assert config.method == "qdrift"
        assert config.energy_error == 1e-3
        assert config.seed is None

    def test_accepts_optional_seed(self):
        config = UnitaryConfiguration()
        config.encode_qdrift(energy_error=1e-3, seed=42)

        assert config.seed == 42

    def test_only_once(self):
        config = UnitaryConfiguration()
        config.encode_qdrift(energy_error=1e-3)
        with pytest.raises(AssertionError):
            config.encode_qdrift(energy_error=1e-3)


# =============================================================================
# Test: encode_qdrift / encode_as_unitary routing
# =============================================================================

class TestEncodeQdrift:

    def test_encode_qdrift_returns_qdrift_bloq(self):
        config = UnitaryConfiguration()
        config.encode_qdrift(energy_error=1e-2, seed=7)
        hamiltonian = _small_hamiltonian()
        tevol_hbar = 1.0

        qdrift = encode_qdrift(config, hamiltonian, tevol_hbar)

        assert isinstance(qdrift, QDrift)
        assert qdrift.num_qubits == 2
        assert qdrift.lambda_ == pytest.approx(1.0)  # |0.7| + |0.2| + |-0.1|
        assert qdrift.seed == 7

    def test_num_samples_matches_error_budget_formula(self):
        config = UnitaryConfiguration()
        energy_error = 1e-2
        config.encode_qdrift(energy_error=energy_error, seed=1)
        hamiltonian = _small_hamiltonian()
        tevol_hbar = 2.0

        qdrift = encode_qdrift(config, hamiltonian, tevol_hbar)

        eps_qdrift = energy_error * tevol_hbar / (2 * math.pi)
        expected_N = math.ceil(2.0 * qdrift.lambda_ ** 2 * tevol_hbar ** 2 / eps_qdrift)
        assert qdrift.num_samples == expected_N

    def test_encode_as_unitary_routes_to_qdrift(self):
        config = UnitaryConfiguration()
        config.encode_qdrift(energy_error=1e-2, seed=3)
        hamiltonian = _small_hamiltonian()

        result = encode_as_unitary(config, hamiltonian, tevol_hbar=1.0)

        assert isinstance(result, QDrift)

    def test_encode_as_unitary_case_insensitive(self):
        config = UnitaryConfiguration()
        config.method = "QDRIFT"
        config.energy_error = 1e-2
        config.seed = None
        hamiltonian = _small_hamiltonian()

        result = encode_as_unitary(config, hamiltonian, tevol_hbar=1.0)

        assert isinstance(result, QDrift)


# =============================================================================
# Test: round-trip through build_algorithm
# =============================================================================

class TestAlgorithmRoundTrip:

    def test_time_evolution_returns_qdrift_unchanged(self):
        config = UnitaryConfiguration()
        config.encode_qdrift(energy_error=1e-2, seed=5)
        hamiltonian = _small_hamiltonian()
        qdrift = encode_qdrift(config, hamiltonian, tevol_hbar=1.0)

        algorithm_config = AlgorithmConfiguration()
        algorithm_config.method = "time evolution"

        algorithm = build_algorithm(algorithm_config, qdrift)

        assert algorithm is qdrift
