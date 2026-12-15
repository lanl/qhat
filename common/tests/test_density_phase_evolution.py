"""
Tests for DensityPhaseEvolution and the evolution of a HermitianMonomialTerm.

The oracle is built here from the occupations directly, and from the dense matrix of the term
(`expm(-i t H / hbar)`), so a wrong phase, qubit order or spectator handling cannot cancel out.
"""

from itertools import product

import numpy as np
import pytest
from scipy.linalg import expm

from qualtran.resource_counting import QubitCount, get_cost_value

from qhat.common.density_phase_evolution import DensityPhaseEvolution
from qhat.common.terms.hermitian_monomial_term import HermitianMonomialTerm


def diagonal_exponential(num_qubits, occupied, coefficient, time, hbar):
    """exp(-i c t N / hbar), N = product of n_p, written state by state (orbital 0 leftmost)."""
    diagonal = []
    for bits in product((0, 1), repeat=num_qubits):
        filled = all(bits[p] for p in occupied)
        diagonal.append(np.exp(-1j * coefficient * time / hbar) if filled else 1.0)
    return np.diag(diagonal)


# (num_qubits, occupied): spectators in every position, one to all occupied, and enough
# controls (3) to make the phase borrow its spectators as dirty ancillas.
LAYOUTS = [(1, (0,)), (2, (1,)), (3, (0, 2)), (3, (1,)), (3, (0, 1, 2)), (4, (0, 3)),
           (4, (1, 2)), (5, (0, 2, 4)), (5, (1, 2, 3))]
# Non-special values: negative and positive coefficient and time, hbar != 1.
VALUES = [(-0.73, 0.41, 1.3), (1.9, -0.67, 0.8), (0.55, 2.3, 1.0)]


@pytest.mark.parametrize("num_qubits, occupied", LAYOUTS)
@pytest.mark.parametrize("coefficient, time, hbar", VALUES)
class TestUnitary:
    def test_matrix_matches_the_diagonal_exponential(self, num_qubits, occupied, coefficient,
                                                     time, hbar):
        bloq = DensityPhaseEvolution(num_qubits, occupied, coefficient, time, hbar)
        np.testing.assert_allclose(
            bloq.tensor_contract(),
            diagonal_exponential(num_qubits, occupied, coefficient, time, hbar), atol=1e-12)

    def test_decomposition_matches_the_diagonal_exponential(self, num_qubits, occupied,
                                                            coefficient, time, hbar):
        bloq = DensityPhaseEvolution(num_qubits, occupied, coefficient, time, hbar)
        np.testing.assert_allclose(
            bloq.decompose_bloq().tensor_contract(),
            diagonal_exponential(num_qubits, occupied, coefficient, time, hbar), atol=1e-10)

    def test_adjoint_decomposition_is_the_inverse(self, num_qubits, occupied, coefficient, time,
                                                  hbar):
        bloq = DensityPhaseEvolution(num_qubits, occupied, coefficient, time, hbar)
        forward = bloq.decompose_bloq().tensor_contract()
        backward = bloq.adjoint().decompose_bloq().tensor_contract()
        np.testing.assert_allclose(backward, forward.conj().T, atol=1e-10)

    def test_term_evolution_matches_expm_of_its_dense_matrix(self, num_qubits, occupied,
                                                             coefficient, time, hbar):
        term = HermitianMonomialTerm(num_qubits, occupied, coefficient)
        expected = expm(-1j * time / hbar * term.to_dense_matrix())
        bloq = term.generate_evolution_operator(time, hbar)
        np.testing.assert_allclose(bloq.tensor_contract(), expected, atol=1e-12)
        np.testing.assert_allclose(bloq.decompose_bloq().tensor_contract(), expected, atol=1e-10)


class TestSpecificStates:
    def test_phase_only_where_every_occupied_orbital_is_filled(self):
        # |1 x 1> for x = 0 (empty spectator) and x = 1 get the phase; every other state is fixed.
        bloq = DensityPhaseEvolution(3, (0, 2), 0.7, 0.3, 1.0)
        unitary = bloq.decompose_bloq().tensor_contract()
        phase = np.exp(-1j * 0.7 * 0.3)
        for index in range(8):
            bits = [(index >> (2 - p)) & 1 for p in range(3)]
            assert unitary[index, index] == pytest.approx(phase if bits[0] and bits[2] else 1.0)
        np.testing.assert_allclose(unitary, np.diag(np.diag(unitary)), atol=1e-12)

    def test_negative_time_is_the_inverse_of_positive_time(self):
        forward = DensityPhaseEvolution(4, (0, 2), -0.73, 0.41, 1.3)
        backward = DensityPhaseEvolution(4, (0, 2), -0.73, -0.41, 1.3)
        np.testing.assert_allclose(backward.decompose_bloq().tensor_contract(),
                                   forward.decompose_bloq().tensor_contract().conj().T, atol=1e-10)

    def test_adjoint_flips_the_flag_and_is_the_conjugate_transpose(self):
        bloq = DensityPhaseEvolution(3, (0, 1), 0.9, 0.35, 1.2)
        assert bloq.adjoint().is_adjoint and bloq.adjoint().adjoint() == bloq
        np.testing.assert_allclose(bloq.adjoint().tensor_contract(),
                                   bloq.tensor_contract().conj().T, atol=1e-12)

    def test_hbar_scales_time(self):
        a = DensityPhaseEvolution(3, (1,), 0.8, 0.6, 2.0).tensor_contract()
        b = DensityPhaseEvolution(3, (1,), 0.8, 0.3, 1.0).tensor_contract()
        np.testing.assert_allclose(a, b, atol=1e-12)


class TestResources:
    @pytest.mark.parametrize("num_qubits, occupied", LAYOUTS)
    def test_peak_qubits_is_the_register_width(self, num_qubits, occupied):
        # No ancilla: the spectators are borrowed, so QubitCount stays at the register width.
        bloq = DensityPhaseEvolution(num_qubits, occupied, 0.7, 0.3)
        assert get_cost_value(bloq, QubitCount()) == num_qubits
        assert get_cost_value(bloq.decompose_bloq(), QubitCount()) == num_qubits

    @pytest.mark.parametrize("num_qubits, occupied", LAYOUTS)
    def test_call_graph_matches_the_decomposition(self, num_qubits, occupied):
        bloq = DensityPhaseEvolution(num_qubits, occupied, 0.7, 0.3)
        from_decomposition = {}
        for binst in bloq.decompose_bloq().bloq_instances:
            from_decomposition[binst.bloq] = from_decomposition.get(binst.bloq, 0) + 1
        assert dict(bloq.build_call_graph(None)) == from_decomposition

    def test_one_occupied_orbital_is_a_single_rotation(self):
        counts = {str(b): n for b, n in
                  DensityPhaseEvolution(3, (1,), 0.7, 0.3).build_call_graph(None)}
        assert sum(n for name, n in counts.items() if name.startswith("Rz")) == 1


class TestValidation:
    @pytest.mark.parametrize("kwargs, error", [
        (dict(num_qubits=0, occupied=(0,)), ValueError),
        (dict(num_qubits=2.0, occupied=(0,)), TypeError),
        (dict(num_qubits=3, occupied=()), ValueError),
        (dict(num_qubits=3, occupied=(1, 0)), ValueError),
        (dict(num_qubits=3, occupied=(1, 1)), ValueError),
        (dict(num_qubits=3, occupied=(3,)), ValueError),
        (dict(num_qubits=3, occupied=(-1,)), ValueError),
        (dict(num_qubits=3, occupied=[0]), TypeError),
        (dict(num_qubits=3, occupied=(True,)), TypeError),
        (dict(num_qubits=3, occupied=(0,), coefficient=1 + 1j), ValueError),
        (dict(num_qubits=3, occupied=(0,), time=float("nan")), ValueError),
    ])
    def test_invalid_input_is_rejected(self, kwargs, error):
        defaults = dict(coefficient=0.7, time=0.3)
        with pytest.raises(error):
            DensityPhaseEvolution(**{**defaults, **kwargs})


class TestTermEvolution:
    def test_arguments_reach_the_bloq(self):
        term = HermitianMonomialTerm(4, (0, 2), -0.73)
        assert term.generate_evolution_operator(0.41, 1.3, is_adjoint=True) == \
            DensityPhaseEvolution(4, (0, 2), -0.73, 0.41, 1.3, is_adjoint=True)

    def test_register_is_the_full_width_without_controls(self):
        bloq = HermitianMonomialTerm(6, (1, 4), 0.7).generate_evolution_operator(0.3)
        registers = {register.name: register for register in bloq.signature}
        assert set(registers) == {"q"} and registers["q"].total_bits() == 6

    def test_controls_reach_the_bloq(self):
        term = HermitianMonomialTerm(3, (0,), 0.7)
        bloq = term.generate_evolution_operator(
            0.3, ctrl_values=(0, 1), multi_control_method="direct")
        assert bloq == DensityPhaseEvolution(
            3, (0,), 0.7, 0.3, ctrl_values=(0, 1), multi_control_method="direct")

    def test_omitting_the_control_phase_is_rejected(self):
        # It needs the "ancilla" rotation method, which the native circuits do not support.
        with pytest.raises(ValueError, match="omit_control_phase"):
            HermitianMonomialTerm(3, (0,), 0.7).generate_evolution_operator(
                0.3, omit_control_phase=True)
