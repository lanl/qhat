"""Exact Trotter error of the first-quantized electron gas, checked against the error bounds.

The Hamiltonian is H = T + V (discrete-Laplacian kinetic term, Coulomb term), split into the two
terms used by the circuit.  The second-order formula with T outermost is
    S(dt) = exp(-i T dt/2) exp(-i V dt) exp(-i T dt/2),
and for r steps of a total time t,
    ||exp(-i H t) - S(t/r)^r|| <= C2 t^3 / r^2,
    C2 = ||[V, [V, T]]|| / 12 + ||[T, [T, V]]|| / 24.
`trotter_error_estimator_fast` returns the same C2 after splitting both terms into Pauli strings.
That is a bound for the two-term formula as well when the strings within each term commute (here
every side length is 2, so each kinetic string is a single X).  The Coulomb circuit evaluates
Vtilde in fixed point, adding at most t ||V - Vtilde|| on top of the Trotter error.

Systems are kept to at most 8 qubits so that dense matrices are cheap.
"""

import numpy as np
import pytest
from openfermion import QubitOperator
from scipy.linalg import expm

from qhat.analysis.trotter_coefficients_fast import trotter_error_estimator_fast
from qhat.common.terms.first_quantized_terms import (
    CoulombTerm, DiscreteLaplacianKineticTerm, FirstQuantizedGeometry)
from qhat.common.trotter_flattened import Trotterization

TIME = 0.8

SYSTEMS = [
    # (side lengths, internal degrees, electrons, hopping, coupling)
    pytest.param((2, 2, 2), (("spin", 2),), 2, 1.0, 1.0, id="2x2x2-spin-2e"),
    pytest.param((2, 2), (), 3, 0.7, 1.3, id="2x2-spinless-3e"),
]


def electron_gas(shape, internal, electrons, hopping, coupling):
    geometry = FirstQuantizedGeometry(shape, internal)
    qubits = electrons * geometry.qubits_per_particle
    assert qubits <= 8
    kinetic = DiscreteLaplacianKineticTerm(hopping, geometry, electrons, qubits, range(qubits))
    coulomb = CoulombTerm(coupling, geometry, electrons, qubits, range(qubits))
    return kinetic, coulomb


def commutator(a, b):
    return a @ b - b @ a


def norm(matrix):
    return np.linalg.norm(matrix, 2)


def two_term_c2(t_matrix, v_matrix):
    return (norm(commutator(v_matrix, commutator(v_matrix, t_matrix))) / 12
            + norm(commutator(t_matrix, commutator(t_matrix, v_matrix))) / 24)


def pauli_c2(kinetic, coulomb):
    strings = {}
    for term in (kinetic, coulomb):
        for pauli, coefficient in term.to_pauli_strings().items():
            strings[pauli] = strings.get(pauli, 0) + coefficient
    operators = [QubitOperator(pauli.to_sparse(), coefficient)
                 for pauli, coefficient in strings.items() if not pauli.is_identity()]
    _, c2 = trotter_error_estimator_fast(operators, 60, mode="exact")
    return c2


def dense_strang(t_matrix, v_matrix, time, steps):
    dt = time / steps
    half_kinetic = expm(-0.5j * dt * t_matrix)
    step = half_kinetic @ expm(-1j * dt * v_matrix) @ half_kinetic
    return np.linalg.matrix_power(step, steps)


def coulomb_arithmetic_bound(coulomb, electrons):
    """Fixed-point bound on ||V - Vtilde||: |g| 2^-p per pair, no saturation."""
    pairs = electrons * (electrons - 1) // 2
    return pairs * abs(coulomb.coupling) * 2.0 ** -coulomb.precision_bits


@pytest.mark.parametrize("shape, internal, electrons, hopping, coupling", SYSTEMS)
def test_dense_strang_error_is_below_two_term_and_pauli_bounds(
        shape, internal, electrons, hopping, coupling):
    kinetic, coulomb = electron_gas(shape, internal, electrons, hopping, coupling)
    t_matrix = kinetic.to_dense_matrix()
    v_matrix = coulomb.to_dense_matrix()
    exact = expm(-1j * TIME * (t_matrix + v_matrix))

    c2_two_term = two_term_c2(t_matrix, v_matrix)
    c2_pauli = pauli_c2(kinetic, coulomb)
    assert c2_two_term > 0
    assert c2_two_term <= c2_pauli * (1 + 1e-12)

    errors = []
    for steps in (1, 2, 4, 8, 16, 32, 64):
        error = norm(exact - dense_strang(t_matrix, v_matrix, TIME, steps))
        errors.append(error)
        assert error <= c2_two_term * TIME ** 3 / steps ** 2 * (1 + 1e-9)
    # Second order: once in the asymptotic regime, doubling r divides the error by about 4.
    assert errors[-2] / errors[-1] == pytest.approx(4, rel=0.05)


@pytest.mark.parametrize("shape, internal, electrons, hopping, coupling", SYSTEMS)
def test_circuit_differs_from_dense_strang_only_by_coulomb_arithmetic(
        shape, internal, electrons, hopping, coupling):
    kinetic, coulomb = electron_gas(shape, internal, electrons, hopping, coupling)
    steps = 3
    circuit = Trotterization.from_method(
        hamiltonian_terms=(kinetic, coulomb), method="second order",
        time=TIME, num_steps=steps).tensor_contract()
    expected = dense_strang(kinetic.to_dense_matrix(), coulomb.to_dense_matrix(), TIME, steps)
    # Each V factor is off by at most dt ||V - Vtilde||, and the V time totals TIME.
    bound = TIME * coulomb_arithmetic_bound(coulomb, electrons)
    assert norm(circuit - expected) <= bound + 1e-12
