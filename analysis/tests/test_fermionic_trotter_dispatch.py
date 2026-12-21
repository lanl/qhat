"""
Tests for the native fermionic dispatch of the Trotter error coefficients in
`encode_ramped_trotter`.

The terms come from a real tensor file through QHAT's loader.  The circuit builder is replaced by
a recorder, because native terms have no circuits yet; the tests check which terms the builder
receives, which coefficients chose the step count, and that nothing converts the native terms to
Pauli strings or dense matrices.  The Pauli path is pinned in `test_pauli_estimator_baseline.py`.
"""

import logging
import math
from pathlib import Path

import pytest

import qhat.analysis.trotter_coefficients_fast as fast
import qhat.common.trotter_flattened as flattened
from qhat.analysis.config_types import HamiltonianConfiguration, UnitaryConfiguration
from qhat.analysis.fermionic_trotter_coefficients import fermionic_trotter_error_coefficients
from qhat.analysis.hamiltonian import Hamiltonian, load_numpy
from qhat.analysis.ordering import reorder_terms
from qhat.analysis.unitary import encode_ramped_trotter
from qhat.common.terms import fermionic_term
from qhat.common.terms.identity_term import IdentityTerm
from qhat.common.terms.hermitian_binomial_term import HermitianBinomialTerm
from qhat.common.terms.hermitian_monomial_term import HermitianMonomialTerm

TENSOR_FILE = Path(__file__).parent.parent / "examples/Be-H_1.30_sto-6g_as-003-003.tensors.npz"
TIME = 0.47          # t / hbar
ENERGY_ERROR = 0.013


@pytest.fixture(scope="module")
def native_hamiltonian():
    config = HamiltonianConfiguration()
    config.load_second_quantization(str(TENSOR_FILE), term_family="fermionic")
    return load_numpy(config)


@pytest.fixture(scope="module")
def hamiltonian_with_constant(native_hamiltonian):
    """The same tensors with a nonzero constant, so the Hamiltonian has an identity term."""
    core = native_hamiltonian.core_operator()
    return Hamiltonian.from_fermionic_second_quantization(
        0.37, core.one_body_tensor, core.two_body_tensor, "JW", term_family="fermionic")


class BuilderRecorder:
    def __init__(self):
        self.calls = []

    def __call__(self, terms, method, tevol_hbar, nsteps, **kwargs):
        self.calls.append({"terms": list(terms), "method": method, "nsteps": nsteps})
        return "circuit"


@pytest.fixture
def builder(monkeypatch):
    recorder = BuilderRecorder()
    monkeypatch.setattr(flattened, "build_ramped_trotterized_unitary", recorder)
    return recorder


def run(hamiltonian, **options):
    config = UnitaryConfiguration()
    config.encode_ramped_trotter(energy_error=ENERGY_ERROR, **options)
    return config, lambda: encode_ramped_trotter(config, hamiltonian, TIME)


def expected_steps(terms, order):
    c1, c2 = fermionic_trotter_error_coefficients(
        [t for t in terms if not isinstance(t, IdentityTerm)])
    if order == "first order":
        return max(1, math.ceil(TIME * c1 / ENERGY_ERROR))
    return max(1, math.ceil(TIME * math.sqrt(c2 / ENERGY_ERROR)))


@pytest.mark.parametrize("order", ["first order", "second order"])
def test_step_count_comes_from_the_native_coefficients(native_hamiltonian, builder, order):
    _, encode = run(native_hamiltonian, trotter_order=order)
    encode()
    (call,) = builder.calls
    assert call["method"] == order
    assert call["nsteps"] == expected_steps(native_hamiltonian.terms(), order)
    assert call["nsteps"] > 1


@pytest.mark.parametrize("seed", [3, 11])
def test_builder_and_estimator_see_the_same_random_order(native_hamiltonian, builder,
                                                         monkeypatch, seed):
    ordered = reorder_terms(native_hamiltonian.terms(), "random", seed=seed)
    seen = []
    import qhat.analysis.fermionic_trotter_coefficients as native
    real = native.fermionic_trotter_error_coefficients
    monkeypatch.setattr(native, "fermionic_trotter_error_coefficients",
                        lambda terms, **kw: seen.append(list(terms)) or real(terms, **kw))
    _, encode = run(native_hamiltonian, trotter_order="second order", ordering_method="random",
                    ordering_seed=seed)
    encode()
    (call,) = builder.calls
    assert [t.operator_key() for t in call["terms"]] == [t.operator_key() for t in ordered]
    (estimated,) = seen
    assert [t.operator_key() for t in estimated] == [
        t.operator_key() for t in ordered if not isinstance(t, IdentityTerm)]
    assert call["nsteps"] == expected_steps(ordered, "second order")


def test_identity_is_filtered_before_the_estimator(hamiltonian_with_constant, builder,
                                                   monkeypatch):
    native_hamiltonian = hamiltonian_with_constant
    assert any(isinstance(t, IdentityTerm) for t in native_hamiltonian.terms())
    import qhat.analysis.fermionic_trotter_coefficients as native
    seen = []
    real = native.fermionic_trotter_error_coefficients
    monkeypatch.setattr(native, "fermionic_trotter_error_coefficients",
                        lambda terms, **kw: seen.append(list(terms)) or real(terms, **kw))
    run(native_hamiltonian, trotter_order="second order")[1]()
    assert not any(isinstance(t, IdentityTerm) for t in seen[0])
    # the circuit builder still gets the identity (Trotterization applies it once)
    assert any(isinstance(t, IdentityTerm) for t in builder.calls[0]["terms"])


def test_first_order_skips_the_double_brackets(native_hamiltonian, builder, monkeypatch):
    import qhat.analysis.fermionic_trotter_coefficients as native
    flags = []
    real = native.fermionic_trotter_error_coefficients
    monkeypatch.setattr(native, "fermionic_trotter_error_coefficients",
                        lambda terms, **kw: flags.append(kw["second_order"]) or real(terms, **kw))
    run(native_hamiltonian, trotter_order="first order")[1]()
    run(native_hamiltonian, trotter_order="second order")[1]()
    assert flags == [False, True]


def test_no_order_requested_selects_between_first_and_second(native_hamiltonian, builder):
    run(native_hamiltonian)[1]()
    (call,) = builder.calls
    terms = native_hamiltonian.terms()
    c1, c2 = fermionic_trotter_error_coefficients(
        [t for t in terms if not isinstance(t, IdentityTerm)])
    s1 = TIME * c1 / ENERGY_ERROR
    s2 = TIME * math.sqrt(c2 / ENERGY_ERROR)
    assert call["method"] == ("first order" if s1 < 2 * s2 else "second order")


def test_pauli_estimator_options_are_ignored_and_logged(native_hamiltonian, builder, monkeypatch,
                                                        caplog):
    monkeypatch.setattr(fast, "trotter_error_estimator_fast",
                        lambda *a, **k: pytest.fail("the Pauli estimator must not run"))
    config, encode = run(native_hamiltonian, trotter_order="second order")
    config.error_coeff_mode = "monte_carlo"
    config.error_coeff_auto_exact = True
    config.error_coeff_time_limit = 1
    with caplog.at_level(logging.INFO, logger="qhat.analysis.unitary"):
        encode()
    text = caplog.text
    assert "exact evaluation on the native fermionic terms" in text
    assert "error_coeff_mode, error_coeff_auto_exact and error_coeff_time_limit" in text
    assert "were not used" in text
    # same step count as with other option values
    config.error_coeff_mode = "exact"
    config.error_coeff_time_limit = 500
    encode()
    assert builder.calls[0]["nsteps"] == builder.calls[1]["nsteps"]


def test_user_given_steps_skip_the_estimator(native_hamiltonian, builder, monkeypatch):
    import qhat.analysis.fermionic_trotter_coefficients as native
    monkeypatch.setattr(native, "fermionic_trotter_error_coefficients",
                        lambda *a, **k: pytest.fail("no estimator with explicit steps"))
    run(native_hamiltonian, trotter_order="second order", trotter_steps=7)[1]()
    assert builder.calls[0]["nsteps"] == 7


def test_native_estimation_does_not_convert_to_pauli_or_dense(native_hamiltonian, builder,
                                                              monkeypatch):
    def forbidden(*args, **kwargs):
        raise AssertionError("native estimation must not convert terms")
    for cls in (fermionic_term.FermionicTerm, HermitianMonomialTerm, HermitianBinomialTerm,
                IdentityTerm):
        monkeypatch.setattr(cls, "to_pauli_strings", forbidden)
        monkeypatch.setattr(cls, "to_dense_matrix", forbidden)
    monkeypatch.setattr(Hamiltonian, "to_pauli_strings", forbidden)
    monkeypatch.setattr(fermionic_term, "dense_matrix_from_words", forbidden)
    run(native_hamiltonian, trotter_order="second order")[1]()
    assert builder.calls[0]["nsteps"] > 1


def test_pauli_family_still_uses_the_pauli_estimator(builder, monkeypatch):
    calls = []
    real = fast.trotter_error_estimator_fast
    monkeypatch.setattr(fast, "trotter_error_estimator_fast",
                        lambda *a, **k: calls.append(1) or real(*a, **k))
    pauli = Hamiltonian.from_pauli_strings({"XXI": 0.83, "ZZI": 1.17, "IYZ": -0.61}, 3)
    run(pauli, trotter_order="second order")[1]()
    assert calls == [1]
