"""Baseline for the Pauli Trotter error estimator and step selection in `encode_ramped_trotter`.

The native fermionic terms of `fermionic_terms_work/fermionic_terms_plan.md` must reproduce these
numbers for Pauli input.  What is pinned:
  * the estimator returns (C1 / 2, C21 / 12 + C22 / 24), where, for terms H_0, H_1, ... in circuit
    order, C1 = sum_{k<j} ||[H_j, H_k]|| and C21 = sum_k sum_{i>k, j>k} ||[H_i, [H_j, H_k]]||
    and C22 = sum_{k<j} ||[H_k, [H_k, H_j]]||;
  * C1 does not depend on the order of the terms, but C21 + C22 does;
  * the identity term is left out of the estimator's input;
  * first order uses s1 = t C1 / eps and second order uses s2 = t sqrt(C2 / eps), rounded up;
  * a user-given step count skips the estimator;
  * `error_coeff_mode` "exact" and "monte_carlo" agree on a small input (the Monte Carlo path
    enumerates every combination when that is feasible).
`error_coeff_mode` and the other `error_coeff_*` options have no entry in `UnitaryConfiguration`,
so these tests set them as attributes of the configuration, which is what `encode_ramped_trotter`
reads with `getattr`.
"""

import math

import numpy as np
import pytest
from openfermion import QubitOperator

import qhat.analysis.trotter_coefficients_fast as fast
from qhat.analysis.config_types import UnitaryConfiguration
from qhat.analysis.hamiltonian import Hamiltonian
from qhat.analysis.unitary import encode_ramped_trotter
from .test_nested_commutator_bounds import oracle

# Noncommuting (XXI and ZZI anticommute-pair up, IYZ and XIX do too), non-round coefficients, and
# an identity term that must not reach the estimator.
PAULIS = [("XXI", 0.83), ("ZZI", 1.17), ("IYZ", -0.61), ("XIX", 0.37), ("III", 2.9)]
REVERSED = list(reversed(PAULIS))
TIME = 0.47          # t / hbar
ENERGY_ERROR = 0.013

# Pinned (C1 / 2, C21 / 12 + C22 / 24) for the two orders; each was also checked against the
# dense-matrix oracle in `test_exact_values_match_the_dense_oracle`.
C1_PINNED = 1.8785999999999998
C2_PINNED = {"input": 0.9057659999999998, "reversed": 1.2551473333333332}


def hamiltonian(pauli_list):
    return Hamiltonian.from_pauli_strings(dict(pauli_list), 3)


def operators(pauli_list):
    """The non-identity terms as QubitOperators, in the given order."""
    return [QubitOperator(" ".join(f"{p}{q}" for q, p in enumerate(s) if p != "I"), c)
            for s, c in pauli_list if s != "III"]


def encode(pauli_list, trotter_order="second order", estimator=None, monkeypatch=None,
           mode=None, auto_exact=None, trotter_steps=None):
    if estimator is not None:
        monkeypatch.setattr(fast, "trotter_error_estimator_fast", estimator)
    config = UnitaryConfiguration()
    config.encode_ramped_trotter(energy_error=ENERGY_ERROR, trotter_order=trotter_order,
                                 trotter_steps=trotter_steps)
    if mode is not None:
        config.error_coeff_mode = mode
    if auto_exact is not None:
        config.error_coeff_auto_exact = auto_exact
    config.error_coeff_time_limit = 30
    return encode_ramped_trotter(config, hamiltonian(pauli_list), TIME)


class SpyEstimator:
    """Wraps the real estimator and records its arguments and result."""

    def __init__(self):
        self.real = fast.trotter_error_estimator_fast
        self.calls = []

    def __call__(self, operators, *args, **kwargs):
        result = self.real(operators, *args, **kwargs)
        self.calls.append({"operators": list(operators), "args": args, "kwargs": kwargs,
                           "result": result})
        return result


def test_exact_values_match_the_dense_oracle():
    for pauli_list, key in ((PAULIS, "input"), (REVERSED, "reversed")):
        ops = operators(pauli_list)
        c1_o, c2_o = oracle(ops)
        c1, c2 = fast.trotter_error_estimator_fast(ops, 30, mode="exact")
        assert c1 == pytest.approx(c1_o, rel=1e-12)
        assert c2 == pytest.approx(c2_o, rel=1e-12)
        assert c1 == pytest.approx(C1_PINNED, rel=1e-12)
        assert c2 == pytest.approx(C2_PINNED[key], rel=1e-12)


def test_c1_ignores_the_order_but_c2_does_not():
    assert C2_PINNED["input"] != pytest.approx(C2_PINNED["reversed"], rel=1e-3)


@pytest.mark.parametrize("mode, auto_exact", [("exact", None), ("monte_carlo", None),
                                              ("monte_carlo", True)])
@pytest.mark.parametrize("pauli_list, key", [(PAULIS, "input"), (REVERSED, "reversed")])
def test_encode_passes_the_ordered_terms_without_identity(monkeypatch, mode, auto_exact,
                                                          pauli_list, key):
    spy = SpyEstimator()
    encode(pauli_list, "second order", spy, monkeypatch, mode, auto_exact)
    (call,) = spy.calls
    assert [str(op) for op in call["operators"]] == [str(op) for op in operators(pauli_list)]
    assert len(call["operators"]) == len(PAULIS) - 1
    assert call["args"] == (30,)
    assert call["kwargs"] == {"mode": mode, "auto_exact": bool(auto_exact)}
    c1, c2 = call["result"]
    assert c1 == pytest.approx(C1_PINNED, rel=1e-12)
    assert c2 == pytest.approx(C2_PINNED[key], rel=1e-12)


def test_unset_options_default_to_monte_carlo_without_auto_exact(monkeypatch):
    spy = SpyEstimator()
    config = UnitaryConfiguration()
    config.encode_ramped_trotter(energy_error=ENERGY_ERROR, trotter_order="second order")
    monkeypatch.setattr(fast, "trotter_error_estimator_fast", spy)
    encode_ramped_trotter(config, hamiltonian(PAULIS), TIME)
    assert spy.calls[0]["args"] == (60,)
    assert spy.calls[0]["kwargs"] == {"mode": "monte_carlo", "auto_exact": False}


def test_error_coeff_options_are_not_taken_from_the_encode_call(monkeypatch):
    """`encode_ramped_trotter(error_coeff_mode=...)` is dropped by `UnitaryConfiguration`."""
    config = UnitaryConfiguration()
    config.encode_ramped_trotter(energy_error=ENERGY_ERROR, trotter_order="second order",
                                 error_coeff_mode="exact")
    assert not hasattr(config, "error_coeff_mode")


@pytest.mark.parametrize("trotter_order, key", [("first order", "input"),
                                                ("second order", "input"),
                                                ("second order", "reversed")])
def test_step_count_is_the_rounded_up_formula(trotter_order, key):
    pauli_list = PAULIS if key == "input" else REVERSED
    trotter = encode(pauli_list, trotter_order, mode="exact")
    if trotter_order == "first order":
        steps = TIME * C1_PINNED / ENERGY_ERROR
    else:
        steps = TIME * math.sqrt(C2_PINNED[key] / ENERGY_ERROR)
    assert trotter.num_steps == max(1, math.ceil(steps))
    assert trotter.num_steps == STEPS[(trotter_order, key)]
    assert steps != int(steps)  # a non-integer, so the rounding is exercised


# Pinned step counts from the formula above.
STEPS = {("first order", "input"): 68, ("second order", "input"): 4,
         ("second order", "reversed"): 5}


def test_user_given_steps_skip_the_estimator(monkeypatch):
    spy = SpyEstimator()
    trotter = encode(PAULIS, "second order", spy, monkeypatch, trotter_steps=7)
    assert spy.calls == []
    assert trotter.num_steps == 7


def test_the_identity_goes_to_the_phase_not_the_sequence():
    trotter = encode(PAULIS, "second order", mode="exact")
    assert trotter.identity_coefficient == pytest.approx(2.9)
    assert len(trotter.hamiltonian_terms) == len(PAULIS) - 1


def test_identity_does_not_change_the_step_count():
    without = [p for p in PAULIS if p[0] != "III"]
    assert (encode(without, "second order", mode="exact").num_steps
            == encode(PAULIS, "second order", mode="exact").num_steps)


def test_without_a_requested_order_the_cheaper_ramp_count_wins():
    """r1 s1 = 68 against r2 s2 = 2 * 3.92 for the input order: second order, 4 steps."""
    trotter = encode(PAULIS, None, mode="exact")
    assert trotter.num_steps == 4
    assert trotter.coefficients == encode(PAULIS, "second order", mode="exact").coefficients
