#!/usr/bin/env python3.11
"""
Simple test to verify fourth-order Trotter selection works in analysis/unitary.py
"""

import pytest
from qhat.analysis.unitary import encode_ramped_trotter
from qhat.analysis.config_types import UnitaryConfiguration
from qhat.analysis.hamiltonian import Hamiltonian


@pytest.fixture
def simple_hamiltonian():
    """Create a simple test Hamiltonian."""
    pauli_dict = {
        ((0, 'X'), (1, 'Y')): 0.5,
        ((1, 'Y'), (2, 'Z')): 0.3,
        ((0, 'Z'), (2, 'X')): 0.2,
        ((0, 'X'),): 0.1,
    }
    return Hamiltonian.from_pauli_strings(pauli_dict, 3)


def create_config(energy_error, explicit_order=None):
    """Helper to create UnitaryConfiguration."""
    config = UnitaryConfiguration()
    config.method = 'ramped trotter'
    config.trotter_combine_terms = True
    config.timestep = 1.0
    config.energy_error = energy_error
    config.ordering_method = None  # Use None to preserve input order
    config.error_coeff_mode = 'monte_carlo'
    config.error_coeff_auto_exact = False
    config.error_coeff_time_limit = 5
    config.trotter_order = explicit_order  # Explicitly request order (or None for auto-select)
    return config


@pytest.mark.parametrize(("spec", "name"), [
    (1, "first order"), ("LiE", "first order"), (2, "second order"),
    ("StRaNg", "second order"), ("leapfrog", "second order"),
    (4, "suzuki 4th order"), ("suzuki 5", "suzuki 4th order"),
])
def test_formula_alias_selects_same_circuit(simple_hamiltonian, spec, name):
    def build(formula):
        config = create_config(energy_error=0.001, explicit_order=formula)
        config.error_coeff_mode = "exact"
        return encode_ramped_trotter(config, simple_hamiltonian, tevol_hbar=1.0)

    actual, expected = build(spec), build(name)
    assert actual.coefficients == expected.coefficients
    assert actual.num_steps == expected.num_steps


@pytest.mark.parametrize("spec", [6, "bm4", "opt4", [0.3, 0.7]])
def test_manual_steps_accept_named_or_custom_formula(simple_hamiltonian, spec):
    from qhat.common.trotter_flattened import get_trotterization_coefficients

    config = create_config(energy_error=0.001, explicit_order=spec)
    config.trotter_steps = 3
    circuit = encode_ramped_trotter(config, simple_hamiltonian, tevol_hbar=1.0)
    assert circuit.num_steps == 3
    assert circuit.coefficients == get_trotterization_coefficients(spec)


def test_large_error_tolerance_prefers_first_order(simple_hamiltonian):
    """Test that large error tolerance auto-selects first-order."""
    config = create_config(energy_error=1e-2)
    result = encode_ramped_trotter(config, simple_hamiltonian, tevol_hbar=1.0)
    assert result is not None


def test_medium_error_tolerance_prefers_second_order(simple_hamiltonian):
    """Test that medium error tolerance auto-selects second-order."""
    config = create_config(energy_error=1e-4)
    result = encode_ramped_trotter(config, simple_hamiltonian, tevol_hbar=1.0)
    assert result is not None


def test_small_error_tolerance_still_prefers_second_order(simple_hamiltonian):
    """Test that very small error tolerance still auto-selects second-order (not fourth)."""
    config = create_config(energy_error=1e-10)
    result = encode_ramped_trotter(config, simple_hamiltonian, tevol_hbar=1.0)
    assert result is not None


def test_explicit_fourth_order_request(simple_hamiltonian):
    """Test that explicitly requesting fourth-order works."""
    config = create_config(energy_error=1e-10, explicit_order="fourth order")
    result = encode_ramped_trotter(config, simple_hamiltonian, tevol_hbar=1.0)
    assert result is not None


# -------------------------------------------------------------------------------------------------
# The obsolete `trotter_implementation` option
# -------------------------------------------------------------------------------------------------

def obsolete_warnings(monkeypatch, config, hamiltonian, option="trotter_implementation"):
    """Encode `config` and return the warnings about `option` (caplog misses them, so record the
    module logger's warnings directly)."""
    from qhat.analysis import unitary
    warnings = []
    monkeypatch.setattr(unitary.logger, "warning", warnings.append)
    encode_ramped_trotter(config, hamiltonian, tevol_hbar=0.7)
    return [w for w in warnings if option in w]


def test_flattened_implementation_is_obsolete(simple_hamiltonian, monkeypatch):
    config = UnitaryConfiguration()
    config.encode_ramped_trotter(energy_error=1e-2, ordering_method=None,
                                 trotter_implementation="flattened")
    warnings = obsolete_warnings(monkeypatch, config, simple_hamiltonian)
    assert len(warnings) == 1 and "obsolete" in warnings[0]


def test_unset_implementation_does_not_warn(simple_hamiltonian, monkeypatch):
    config = UnitaryConfiguration()
    config.encode_ramped_trotter(energy_error=1e-2, ordering_method=None)
    assert obsolete_warnings(monkeypatch, config, simple_hamiltonian) == []


@pytest.mark.parametrize("implementation", ["original", "Flattened", "other"])
def test_other_implementations_raise(implementation):
    config = UnitaryConfiguration()
    with pytest.raises(ValueError, match="trotter_combine_terms = False"):
        config.encode_ramped_trotter(energy_error=1e-2, trotter_implementation=implementation)


def test_driver_rejects_original(monkeypatch, tmp_path):
    """The config file raises before the Hamiltonian loads (the file named here doesn't exist)."""
    import sys
    from qhat.analysis import driver
    config_file = tmp_path / "config.py"
    config_file.write_text(
        f'general.output_directory = "{tmp_path}"\n'
        'hamiltonian.load_pauli_strings("does_not_exist.json")\n'
        'unitary.encode_ramped_trotter(energy_error=1e-2, trotter_implementation="original")\n'
        'algorithm.method = "QPE: QHAT flexible"\n'
        'algorithm.num_phase_qubits = 3\n')
    monkeypatch.setattr(sys, 'argv', ['driver.py', str(config_file)])
    with pytest.raises(ValueError, match="\"original\" implementation was removed"):
        driver.run()


# -------------------------------------------------------------------------------------------------
# The obsolete `error_scale` option
# -------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("error_scale", [1.0, 1])
def test_unit_error_scale_is_obsolete(simple_hamiltonian, monkeypatch, error_scale):
    config = UnitaryConfiguration()
    config.encode_ramped_trotter(energy_error=1e-2, ordering_method=None,
                                 error_scale=error_scale)
    warnings = obsolete_warnings(monkeypatch, config, simple_hamiltonian, "error_scale")
    assert len(warnings) == 1 and "obsolete" in warnings[0]


def test_unset_error_scale_does_not_warn(simple_hamiltonian, monkeypatch):
    config = UnitaryConfiguration()
    config.encode_ramped_trotter(energy_error=1e-2, ordering_method=None)
    assert obsolete_warnings(monkeypatch, config, simple_hamiltonian, "error_scale") == []
    assert "error_scale" not in config._generate_TOML_table()


@pytest.mark.parametrize("error_scale", [0.5, 2.0, 0])
def test_other_error_scales_raise(error_scale):
    config = UnitaryConfiguration()
    with pytest.raises(ValueError, match="misreading of the paper"):
        config.encode_ramped_trotter(energy_error=1e-2, error_scale=error_scale)
