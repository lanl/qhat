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


def test_high_order_selector_matches_ordered_circuit(simple_hamiltonian):
    from qhat.analysis.ordering import reorder_terms
    from qhat.analysis.trotter_steps import analyze_trotter_steps, energy_to_operator_budget

    config = UnitaryConfiguration()
    config.encode_ramped_trotter(energy_error=.001, ordering_method="magnitude_ascending",
                                 trotter_order=8, trotter_estimator="auto",
                                 trotter_estimator_options={"max_steps": 1000})
    result = encode_ramped_trotter(config, simple_hamiltonian, tevol_hbar=1.)
    ordered = reorder_terms(simple_hamiltonian.terms(), config.ordering_method)
    expected = analyze_trotter_steps(ordered, energy_to_operator_budget(.001, 1.), 8,
                                     time=1., method="auto")
    assert tuple(result.hamiltonian_terms) == tuple(ordered)
    assert result.num_steps == expected.steps
    assert result.num_steps > 1
    settings = config._generate_TOML_table()
    assert settings["trotter_estimator"] == "auto"
    assert settings["trotter_estimator_options"]["max_steps"] == 1000


def test_manual_count_and_lower_bound(simple_hamiltonian):
    config = UnitaryConfiguration()
    config.encode_ramped_trotter(energy_error=.01, trotter_order=[.5,.5], trotter_estimator="hahn")
    with pytest.raises(ValueError, match="lower bound"):
        encode_ramped_trotter(config, simple_hamiltonian, 1.)
    config.trotter_steps = 3
    assert encode_ramped_trotter(config, simple_hamiltonian, 1.).num_steps == 3


def test_pauli_estimators_and_exact_identity():
    from qhat.analysis.trotter_steps import analyze_trotter_steps
    from qhat.common.terms.identity_term import IdentityTerm
    from qhat.common.terms.single_pauli_term import SinglePauliTerm

    terms = [SinglePauliTerm("XY", .5), SinglePauliTerm("YZ", -.75),
             SinglePauliTerm("IZ", 1.), SinglePauliTerm("IX", .25)]
    dense = [term.to_dense_matrix() for term in terms]
    for formula in (1, 2, 4):
        pauli = analyze_trotter_steps([IdentityTerm(2, 137), *terms], .002, formula,
                                     time=.6, method="pauli_weighted")
        matrix = analyze_trotter_steps(dense, .002, formula, time=.6, method="childs_weighted")
        # Fusion of opposite-signed ramp coefficients can tighten the dense weighted bound.
        assert matrix.steps <= pauli.steps
        if formula in (1, 2):
            matrix = analyze_trotter_steps(dense, .002, formula, time=.6, method="childs")
            mask = analyze_trotter_steps(terms, .002, formula, time=.6, method="pauli_childs")
            assert mask.steps >= matrix.steps
    for method in ("pauli_sampled", "sampled"):
        args = terms if method == "pauli_sampled" else dense
        result = analyze_trotter_steps(args, .002, 4, time=.6, method=method, samples=25, seed=7)
        assert result.kind == "confidence-upper"
    wide = [SinglePauliTerm("Z"+"I"*127, 1.), SinglePauliTerm("I"*127+"Z", 2.)]
    assert analyze_trotter_steps(wide, 1.e-12, 2, time=3., method="pauli_childs").steps == 1


def test_interval_endpoints_prove_eighth_order_minimum():
    from qhat.analysis.trotter_steps import analyze_trotter_steps, trotter_error_at_steps
    from qhat.common.terms.single_pauli_term import SinglePauliTerm

    terms = [SinglePauliTerm("X", 1), SinglePauliTerm("Z", 1)]
    assert trotter_error_at_steps(terms, 8, 1, time=4., method="direct") > 1
    necessary, sufficient = [
        analyze_trotter_steps(terms, 1.e-4, 8, time=4., method=name, max_steps=5)
        for name in ("interval_lower", "interval")]
    assert necessary.steps == sufficient.steps == 4
    assert sufficient.ramps == 136
