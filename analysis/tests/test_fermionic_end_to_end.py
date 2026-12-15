"""End to end from a tensor file: the native fermionic family and the Pauli family, run by the driver.

A 4-orbital file with complex, non-special values (integrals scaled by 1.7, an evolution time of
0.83, energy error 0.021) goes through QHAT's own loader, the configured ramped-Trotter path and the
circuit builder, once with `term_family="fermionic"` and once with the default.  The checks are:

* the step count and error coefficients against the dense ordered factors (an oracle built from
  the same ordered terms' matrices, which the loader tests tie to the tensors), and against the
  Pauli run;
* the evolved matrix against the exact exponential of the tensor file's Hamiltonian;
* the log lines that name the term family and the evaluator;
* the TOML summary, which holds only what the configuration file set.

The settings-conflict tests (`term_family` with mixed fermion-boson input and with the error
coefficient options) run the encoder with a recording circuit builder, so they stay fast.
"""

import math
import re
import sys
import tomllib
from pathlib import Path

import numpy as np
import pytest
import scipy.linalg

import qhat.common.trotter_flattened as flattened
from qhat.analysis import driver
from qhat.analysis.config_types import HamiltonianConfiguration, UnitaryConfiguration
from qhat.analysis.hamiltonian import load_numpy
from qhat.analysis.ordering import reorder_terms
from qhat.analysis.unitary import encode_ramped_trotter
from qhat.common.terms.identity_term import IdentityTerm
from qhat.common.terms.single_pauli_term import SinglePauliTerm

from .test_fermionic_hamiltonian import dense_from_tensors

NUM_ORBITALS = 4
SCALE = 1.7
CONSTANT = 0.37 * SCALE
TIME = 0.83            # t / hbar: not a multiple of 2 pi
ENERGY_ERROR = 0.021


def write_tensor_file(path):
    """Complex, Hermitian, non-antisymmetrized tensors with non-special values."""
    rng = np.random.default_rng(5)
    n = NUM_ORBITALS
    one_body = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    one_body = SCALE * (one_body + one_body.conj().T) / 2
    two_body = rng.normal(size=(n,) * 4) + 1j * rng.normal(size=(n,) * 4)
    two_body = 0.3 * SCALE * (two_body + two_body.transpose(3, 2, 1, 0).conj()) / 2
    np.savez(path, ecore=np.array(CONSTANT), h1e=one_body, eri=two_body)
    return one_body, two_body


def configuration_text(output_directory, tensor_file, family_option, unitary_lines=""):
    return (
        f'general.output_directory = "{output_directory}"\n'
        'general.print_verbose()\n'
        f'hamiltonian.load_second_quantization("{tensor_file}"{family_option})\n'
        f'unitary.encode_ramped_trotter(energy_error={ENERGY_ERROR}, timestep={TIME}, '
        'ordering_method="lexicographical")\n'
        f'{unitary_lines}'
        'algorithm.method = "time evolution"\n'
        'analysis.save_operator_to_file(filename="U.npz", source="approximate", '
        'operator_type="time_evolution", representation="matrix")\n'
        'analysis.save_operator_to_file(filename="H.npz", source="exact", '
        'operator_type="hamiltonian", representation="matrix")\n')


class Run:
    """The files one driver run leaves behind."""

    def __init__(self, directory, tensors):
        self.directory = directory
        self.log = (directory / "analysis.log").read_text()
        (toml_file,) = directory.glob("*.toml")
        self.toml = tomllib.loads(toml_file.read_text())
        self.hamiltonian = np.load(directory / "H.npz", allow_pickle=True)["matrix"]
        self.unitary = np.load(directory / "U.npz", allow_pickle=True)["matrix"]
        self.tensors = tensors
        self.c1, self.c2 = (float(x) for x in re.search(
            r"Trotter error coefficients: C1 = (\S+), C2 = (\S+)", self.log).groups())
        self.method, steps = re.search(
            r"use (\w+ order) formula with (\d+) steps", self.log).groups()
        self.steps = int(steps)

    def error_of_evolution(self):
        exact = scipy.linalg.expm(-1j * TIME * self.hamiltonian)
        return np.linalg.norm(self.unitary - exact, 2)


@pytest.fixture(scope="module")
def tensors(tmp_path_factory):
    directory = tmp_path_factory.mktemp("tensors")
    one_body, two_body = write_tensor_file(directory / "tensors.npz")
    return directory / "tensors.npz", one_body, two_body


def run_driver(tmp_path_factory, tensors, name, family_option):
    tensor_file, one_body, two_body = tensors
    directory = tmp_path_factory.mktemp(name)
    config_file = directory / "config.py"
    config_file.write_text(configuration_text(directory, tensor_file, family_option))
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(sys, "argv", ["driver.py", str(config_file)])
        driver.run()
    return Run(directory, (one_body, two_body))


@pytest.fixture(scope="module")
def native_run(tmp_path_factory, tensors):
    return run_driver(tmp_path_factory, tensors, "native", ', term_family="fermionic"')


@pytest.fixture(scope="module")
def pauli_run(tmp_path_factory, tensors):
    return run_driver(tmp_path_factory, tensors, "pauli", "")


def load_hamiltonian(tensor_file, **options):
    config = HamiltonianConfiguration()
    config.load_second_quantization(str(tensor_file), **options)
    return load_numpy(config)


@pytest.fixture(scope="module")
def dense_oracle(tensors):
    """The error coefficients of the ordered native factors from their dense matrices.

    The same sums as the estimator, in its convention: C1 = P/2 and C2 = D/24 + L/12 with
    P = sum_{k<j} ||[H_j, H_k]||, D = sum_{k<j} ||[H_k, [H_k, H_j]]|| and
    L = sum_k sum_{i>k, j>k} ||[H_i, [H_j, H_k]]||, H_0 the outermost factor.
    """
    tensor_file, _, _ = tensors
    ordered = reorder_terms(load_hamiltonian(tensor_file, term_family="fermionic").terms(),
                            "lexicographical")
    factors = [term.to_dense_matrix() for term in ordered if not isinstance(term, IdentityTerm)]

    def commutator(a, b):
        return a @ b - b @ a

    def norm(matrix):
        return np.linalg.norm(matrix, 2)

    pair_sum = repeated_outer = later_outer = 0.0
    for k, low in enumerate(factors):
        for j in range(k + 1, len(factors)):
            inner = commutator(factors[j], low)
            pair_sum += norm(inner)
            repeated_outer += norm(commutator(low, commutator(low, factors[j])))
        for j in range(k + 1, len(factors)):
            inner = commutator(factors[j], low)
            for i in range(k + 1, len(factors)):
                later_outer += norm(commutator(factors[i], inner))
    return pair_sum / 2, repeated_outer / 24 + later_outer / 12


def second_order_steps(c2):
    return max(1, math.ceil(TIME * math.sqrt(c2 / ENERGY_ERROR)))


class TestNativeRun:

    def test_loaded_hamiltonian_matches_the_tensor_file(self, native_run, tensors):
        _, one_body, two_body = tensors
        expected = dense_from_tensors(CONSTANT, one_body, two_body)
        assert np.allclose(native_run.hamiltonian, expected, rtol=0, atol=1e-12)

    def test_coefficients_bound_the_dense_ordered_factors(self, native_run, dense_oracle):
        dense_c1, dense_c2 = dense_oracle
        assert native_run.c1 >= dense_c1
        assert native_run.c2 >= dense_c2
        # an overestimate, but not a loose one, so a missing or doubled term would show
        assert native_run.c1 <= 1.25 * dense_c1
        assert native_run.c2 <= 2.0 * dense_c2

    def test_step_count_follows_from_the_logged_coefficients(self, native_run, dense_oracle):
        assert native_run.method == "second order"
        assert native_run.steps == second_order_steps(native_run.c2)
        assert native_run.steps >= second_order_steps(dense_oracle[1])
        assert native_run.steps > 1

    def test_evolution_is_within_the_error_budget(self, native_run):
        error = native_run.error_of_evolution()
        assert error > 1e-6    # the Trotter error is real, so the evolution was not skipped
        assert error <= TIME ** 3 * native_run.c2 / native_run.steps ** 2
        assert error <= TIME * ENERGY_ERROR

    def test_log_names_the_family_and_the_evaluator(self, native_run):
        log = native_run.log
        assert 'term family "fermionic"' in log
        assert "Mapped fermionic operators" not in log
        assert "exact evaluation on the native fermionic terms" in log
        assert ("error_coeff_mode, error_coeff_auto_exact and error_coeff_time_limit "
                "do not apply to native fermionic terms and were not used") in log
        assert "Error coefficient computation mode" not in log
        assert "Preprocessing" not in log     # the Pauli estimator did not run


class TestPauliRun:

    def test_loaded_hamiltonian_matches_the_native_one(self, native_run, pauli_run):
        assert np.allclose(pauli_run.hamiltonian, native_run.hamiltonian, rtol=0, atol=1e-12)

    def test_log_names_the_mapping_and_the_mode(self, pauli_run):
        log = pauli_run.log
        assert "Mapped fermionic operators to qubit operators using JW method." in log
        assert 'term family "fermionic"' not in log
        assert "Error coefficient computation mode: monte_carlo" in log
        assert "exact evaluation on the native fermionic terms" not in log
        assert "were not used" not in log

    def test_evolution_is_within_the_error_budget(self, pauli_run):
        error = pauli_run.error_of_evolution()
        assert error > 1e-6
        assert error <= TIME ** 3 * pauli_run.c2 / pauli_run.steps ** 2
        assert error <= TIME * ENERGY_ERROR

    def test_both_families_choose_comparable_step_counts(self, native_run, pauli_run):
        """Both bound the same Trotter error with different factors, so neither is far off."""
        assert pauli_run.method == native_run.method == "second order"
        assert pauli_run.steps == second_order_steps(pauli_run.c2)
        ratio = native_run.steps / pauli_run.steps
        assert 0.5 < ratio < 2.0

    def test_both_evolutions_agree_within_their_budgets(self, native_run, pauli_run):
        difference = np.linalg.norm(native_run.unitary - pauli_run.unitary, 2)
        assert difference <= 2 * TIME * ENERGY_ERROR


class TestToml:

    HAMILTONIAN_KEYS = {"source", "filename", "fermion_to_qubit_transform",
                        "boson_to_qubit_transform", "lower_bound", "exact_energy_lower_bound",
                        "upper_bound", "exact_energy_upper_bound"}
    UNITARY_KEYS = {"method", "timestep", "energy_error", "trotter_combine_terms",
                    "ordering_method"}

    def test_native_toml_holds_the_option_the_file_set(self, native_run):
        table = native_run.toml["hamiltonian"]
        assert table["term_family"] == "fermionic"
        assert set(table) == self.HAMILTONIAN_KEYS | {"term_family"}

    def test_pauli_toml_has_no_family_because_none_was_set(self, pauli_run):
        assert set(pauli_run.toml["hamiltonian"]) == self.HAMILTONIAN_KEYS

    @pytest.mark.parametrize("run_name", ["native_run", "pauli_run"])
    def test_unitary_table_holds_only_what_the_file_set(self, request, run_name):
        """The coefficients, the step count, the order and the evaluator are QHAT's choices."""
        run = request.getfixturevalue(run_name)
        table = run.toml["unitary"]
        assert set(table) == self.UNITARY_KEYS
        assert table["timestep"] == TIME
        assert table["energy_error"] == ENERGY_ERROR
        for chosen in ("trotter_steps", "trotter_order", "error_coeff_mode"):
            assert chosen not in table
        assert "evaluator" not in run.toml["hamiltonian"]


def recording_builder(monkeypatch):
    calls = []

    def build(terms, method, tevol_hbar, nsteps, **kwargs):
        calls.append({"terms": list(terms), "method": method, "nsteps": nsteps})
        return "circuit"

    monkeypatch.setattr(flattened, "build_ramped_trotterized_unitary", build)
    return calls


def encode(hamiltonian, caplog, monkeypatch, *, steps=None, **coefficient_options):
    calls = recording_builder(monkeypatch)
    config = UnitaryConfiguration()
    config.encode_ramped_trotter(energy_error=ENERGY_ERROR, ordering_method="lexicographical",
                                 trotter_order="second order",
                                 trotter_steps=steps)
    for name, value in coefficient_options.items():    # as a configuration script sets them
        setattr(config, name, value)
    caplog.clear()
    with caplog.at_level("INFO", logger="qhat.analysis.unitary"):
        encode_ramped_trotter(config, hamiltonian, TIME)
    (call,) = calls
    return call, caplog.text


COEFFICIENT_OPTIONS = [
    {},
    {"error_coeff_mode": "monte_carlo"},
    {"error_coeff_mode": "exact"},
    {"error_coeff_mode": "monte_carlo", "error_coeff_auto_exact": True,
     "error_coeff_time_limit": 3},
    {"error_coeff_mode": "exact", "error_coeff_auto_exact": True, "error_coeff_time_limit": 7},
]


class TestSettingsConflicts:

    @pytest.fixture
    def native(self, tensors):
        return load_hamiltonian(tensors[0], term_family="fermionic")

    @pytest.fixture
    def baseline(self, native, caplog, monkeypatch):
        """The run with no coefficient options set."""
        return encode(native, caplog, monkeypatch)[0]

    @pytest.mark.parametrize("options", COEFFICIENT_OPTIONS)
    def test_native_ignores_the_coefficient_options_and_says_so(
            self, native, baseline, caplog, monkeypatch, options):
        call, log = encode(native, caplog, monkeypatch, **options)
        assert call["nsteps"] == baseline["nsteps"]
        assert [t.operator_key() for t in call["terms"]] == [
            t.operator_key() for t in baseline["terms"]]
        assert "exact evaluation on the native fermionic terms" in log
        assert "do not apply to native fermionic terms and were not used" in log
        assert "Error coefficient computation mode" not in log

    @pytest.mark.parametrize("options", COEFFICIENT_OPTIONS[1:3])
    def test_pauli_applies_the_mode_it_was_given(self, tensors, caplog, monkeypatch, options):
        pauli = load_hamiltonian(tensors[0])
        _, log = encode(pauli, caplog, monkeypatch, **options)
        assert f"Error coefficient computation mode: {options['error_coeff_mode']}" in log
        assert "were not used" not in log

    def test_explicit_steps_skip_the_estimator_for_both_families(self, tensors, caplog,
                                                                 monkeypatch):
        for options in ({}, {"term_family": "fermionic"}):
            hamiltonian = load_hamiltonian(tensors[0], **options)
            call, log = encode(hamiltonian, caplog, monkeypatch, steps=9)
            assert call["nsteps"] == 9
            assert "Trotter error coefficients" not in log
            assert "were not used" not in log

    def test_bk_native_run_uses_the_same_coefficients(self, tensors, native, baseline, caplog,
                                                      monkeypatch):
        bk = load_hamiltonian(tensors[0], fermion_to_qubit_transform="BK",
                              term_family="fermionic")
        call, log = encode(bk, caplog, monkeypatch)
        assert call["nsteps"] == baseline["nsteps"]
        assert "exact evaluation on the native fermionic terms" in log

    @pytest.fixture
    def mixed_file(self, tmp_path, tensors):
        rng = np.random.default_rng(3)
        n = NUM_ORBITALS
        data = dict(np.load(tensors[0]))
        interaction = rng.normal(size=(n, n, 2)) + 1j * rng.normal(size=(n, n, 2))
        data["fb_interaction"] = (interaction + interaction.conj().transpose(1, 0, 2)) / 2
        data["bosonic_scalar"] = np.array(0.4)
        np.savez(tmp_path / "mixed.npz", **data)
        return tmp_path / "mixed.npz"

    @pytest.mark.parametrize("options", COEFFICIENT_OPTIONS)
    def test_native_with_mixed_fermion_boson_input_names_the_option(
            self, mixed_file, options):
        """The loader refuses before the coefficient options could matter."""
        with pytest.raises(ValueError, match='term_family="fermionic"'):
            load_hamiltonian(mixed_file, term_family="fermionic", max_bosons_per_state=2)

    def test_pauli_with_mixed_input_runs_with_monte_carlo(self, mixed_file, caplog, monkeypatch):
        mixed = load_hamiltonian(mixed_file, max_bosons_per_state=2)
        assert all(isinstance(t, (SinglePauliTerm, IdentityTerm)) for t in mixed.terms())
        call, log = encode(mixed, caplog, monkeypatch, error_coeff_mode="monte_carlo",
                          error_coeff_time_limit=2)
        assert call["nsteps"] >= 1
        assert "Error coefficient computation mode: monte_carlo" in log

    def test_pauli_with_mixed_input_refuses_an_infeasible_exact_mode(
            self, mixed_file, caplog, monkeypatch):
        """334 Pauli terms are too many to enumerate; the error names the mode to use instead."""
        mixed = load_hamiltonian(mixed_file, max_bosons_per_state=2)
        with pytest.raises(ValueError, match="mode='monte_carlo'"):
            encode(mixed, caplog, monkeypatch, error_coeff_mode="exact")

    def test_unknown_family_names_the_option(self, tensors):
        with pytest.raises(ValueError, match="term_family"):
            load_hamiltonian(tensors[0], term_family="first_quantization")
