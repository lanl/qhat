"""
Tests for ExcitationRotationEvolution and the evolution of a HermitianBinomialTerm.

Two oracles, both independent of the circuit and of the Bloq's own matrix: `expm` of the term's
dense matrix, and the block formula exp(-i tau B) = I + (cos(|g| tau) - 1) Pi - i sin(|g| tau) B / |g|
built from the written ladder product T (`written_product_matrix`, Jordan-Wigner `np.kron`
ladders), with Pi = T T^+ + T^+ T.
"""

import itertools

import numpy as np
import pytest
from scipy.linalg import expm

from qualtran.resource_counting import QubitCount, get_cost_value

from qhat.common.terms.excitation_rotation_evolution import ExcitationRotationEvolution
from qhat.common.terms.hermitian_binomial_term import HermitianBinomialTerm
from qhat.common.tests.test_fermion_words import written_product_matrix

# (num_qubits, create, annihilate, occupied): nearest-neighbor and nonadjacent hops, a hop
# past a free spectator (both spectator parities), a filled spectator inside, a hop to a lower
# orbital, double excitations (interleaved too), and enough controls (3+) to borrow dirty qubits.
LAYOUTS = [
    (2, (0,), (1,), ()),
    (3, (0,), (2,), ()),
    (3, (1,), (2,), ()),
    (3, (0,), (2,), (1,)),
    (4, (0,), (3,), (1,)),
    (4, (1,), (3,), ()),
    (4, (0, 1), (2, 3), ()),
    (5, (0, 3), (1, 4), (2,)),
    (5, (0, 2), (3, 4), ()),
    (6, (1, 4), (2, 5), (3,)),
]
# Non-special amplitudes: real, negative real, imaginary and complex (positive and negative parts).
AMPLITUDES = [0.7, -0.45, 0.6j, -0.8j, 0.83 - 0.47j, -0.31 + 0.92j]
# (time, hbar): positive and negative time, hbar != 1.
TIMES = [(0.41, 1.3), (-0.67, 0.8)]


def block_formula(num_qubits, create, annihilate, occupied, amplitude, time, hbar):
    """I + (cos(|g| tau) - 1) Pi - i sin(|g| tau) B / |g|, from the written ladder product."""
    transfer = written_product_matrix(num_qubits, 1.0, occupied, create, annihilate)
    binomial = amplitude * transfer + np.conj(amplitude) * transfer.conj().T
    projector = transfer @ transfer.conj().T + transfer.conj().T @ transfer
    tau = time / hbar
    magnitude = abs(amplitude)
    return (np.eye(2 ** num_qubits) + (np.cos(magnitude * tau) - 1) * projector
            - 1j * np.sin(magnitude * tau) / magnitude * binomial)


def make(layout, amplitude, time, hbar, **kwargs):
    num_qubits, create, annihilate, occupied = layout
    return ExcitationRotationEvolution(
        num_qubits, create, annihilate, occupied, amplitude, time, hbar, **kwargs)


@pytest.mark.parametrize("layout", LAYOUTS)
@pytest.mark.parametrize("amplitude", AMPLITUDES)
@pytest.mark.parametrize("time, hbar", TIMES)
class TestUnitary:
    def test_matrix_matches_the_block_formula(self, layout, amplitude, time, hbar):
        np.testing.assert_allclose(
            make(layout, amplitude, time, hbar).tensor_contract(),
            block_formula(*layout, amplitude, time, hbar), atol=1e-12)

    def test_decomposition_matches_the_block_formula(self, layout, amplitude, time, hbar):
        np.testing.assert_allclose(
            make(layout, amplitude, time, hbar).decompose_bloq().tensor_contract(),
            block_formula(*layout, amplitude, time, hbar), atol=1e-10)

    def test_term_evolution_matches_expm_of_its_dense_matrix(self, layout, amplitude, time, hbar):
        term = HermitianBinomialTerm(*layout, amplitude)
        expected = expm(-1j * time / hbar * term.to_dense_matrix())
        bloq = term.generate_evolution_operator(time, hbar)
        np.testing.assert_allclose(bloq.tensor_contract(), expected, atol=1e-12)
        np.testing.assert_allclose(bloq.decompose_bloq().tensor_contract(), expected, atol=1e-10)

    def test_adjoint_decomposition_is_the_inverse(self, layout, amplitude, time, hbar):
        bloq = make(layout, amplitude, time, hbar)
        forward = bloq.decompose_bloq().tensor_contract()
        backward = bloq.adjoint().decompose_bloq().tensor_contract()
        np.testing.assert_allclose(backward, forward.conj().T, atol=1e-10)


class TestSpecificStates:
    def test_hop_past_a_spectator_carries_the_jordan_wigner_sign(self):
        # g a+_0 a_2 + h.c. on 3 orbitals.  Spectator 1 empty: |001> <-> |100>; filled:
        # |011> <-> -|110> (a+_0 a_2 |011> = -|110>), so the filled block rotates with the
        # opposite sign.  Check each block entry against a hand-derived value.
        g, tau = 0.6 - 0.8j, 0.35
        unitary = make((3, (0,), (2,), ()), g, tau, 1.0).decompose_bloq().tensor_contract()
        magnitude = abs(g)
        c, s = np.cos(magnitude * tau), np.sin(magnitude * tau)
        # <100| U |001> = -i sin * g / |g|;  <110| U |011> = +i sin * g / |g|.
        assert unitary[0b100, 0b001] == pytest.approx(-1j * s * g / magnitude)
        assert unitary[0b110, 0b011] == pytest.approx(1j * s * g / magnitude)
        assert unitary[0b001, 0b001] == pytest.approx(c)
        assert unitary[0b110, 0b110] == pytest.approx(c)

    @pytest.mark.parametrize("layout", LAYOUTS)
    def test_states_outside_the_enabled_patterns_are_unchanged(self, layout):
        num_qubits, create, annihilate, occupied = layout
        amplitude = 0.83 - 0.47j
        unitary = make(layout, amplitude, 0.41, 1.3).decompose_bloq().tensor_contract()
        transfer = written_product_matrix(num_qubits, 1.0, occupied, create, annihilate)
        active = np.abs(transfer).sum(axis=0) + np.abs(transfer).sum(axis=1)
        for index in range(2 ** num_qubits):
            if active[index] == 0:
                column = np.zeros(2 ** num_qubits)
                column[index] = 1.0
                np.testing.assert_allclose(unitary[:, index], column, atol=1e-10)

    def test_inactive_patterns_of_a_double_excitation(self):
        # create (0, 1), annihilate (2, 3): |1100> <-> |0011> only.  The half-moved patterns
        # |1000>, |0100>, |1010>, ... and the filled |1111> and empty |0000> stay put.
        unitary = make((4, (0, 1), (2, 3), ()), 0.5 + 0.3j, 0.7, 1.1).decompose_bloq()
        unitary = unitary.tensor_contract()
        moved = {0b1100, 0b0011}
        for index in range(16):
            if index not in moved:
                assert unitary[index, index] == pytest.approx(1.0)
        assert abs(unitary[0b1100, 0b1100]) < 1.0 - 1e-3

    def test_negative_time_is_the_inverse_of_positive_time(self):
        forward = make(LAYOUTS[7], 0.83 - 0.47j, 0.41, 1.3)
        backward = make(LAYOUTS[7], 0.83 - 0.47j, -0.41, 1.3)
        np.testing.assert_allclose(backward.decompose_bloq().tensor_contract(),
                                   forward.decompose_bloq().tensor_contract().conj().T, atol=1e-10)

    def test_adjoint_flips_the_flag_and_is_the_conjugate_transpose(self):
        bloq = make(LAYOUTS[4], 0.83 - 0.47j, 0.35, 1.2)
        assert bloq.adjoint().is_adjoint and bloq.adjoint().adjoint() == bloq
        np.testing.assert_allclose(bloq.adjoint().tensor_contract(),
                                   bloq.tensor_contract().conj().T, atol=1e-12)

    def test_hbar_scales_time(self):
        a = make(LAYOUTS[3], 0.4 + 0.2j, 0.6, 2.0).tensor_contract()
        b = make(LAYOUTS[3], 0.4 + 0.2j, 0.3, 1.0).tensor_contract()
        np.testing.assert_allclose(a, b, atol=1e-12)

    def test_conjugate_amplitude_is_the_transpose_of_the_hop(self):
        # g T + conj(g) T^+ with g -> conj(g) swaps the roles of T and T^+, so exp(-i tau B)
        # becomes its own transpose (every entry is real or the same entries conjugated).
        a = make(LAYOUTS[4], 0.83 - 0.47j, 0.41, 1.3).decompose_bloq().tensor_contract()
        b = make(LAYOUTS[4], 0.83 + 0.47j, 0.41, 1.3).decompose_bloq().tensor_contract()
        np.testing.assert_allclose(b, a.T, atol=1e-10)


class TestResources:
    @pytest.mark.parametrize("layout", LAYOUTS)
    def test_peak_qubits_is_the_register_width(self, layout):
        # No ancilla: the unused orbitals are borrowed, so QubitCount stays at the register width.
        bloq = make(layout, 0.83 - 0.47j, 0.3, 1.0)
        assert get_cost_value(bloq, QubitCount()) == layout[0]
        assert get_cost_value(bloq.decompose_bloq(), QubitCount()) == layout[0]

    @pytest.mark.parametrize("layout", LAYOUTS)
    @pytest.mark.parametrize("amplitude", [0.7, 0.83 - 0.47j])
    def test_call_graph_matches_the_decomposition(self, layout, amplitude):
        bloq = make(layout, amplitude, 0.3, 1.0)
        from_decomposition = {}
        for binst in bloq.decompose_bloq().bloq_instances:
            from_decomposition[binst.bloq] = from_decomposition.get(binst.bloq, 0) + 1
        assert dict(bloq.build_call_graph(None)) == from_decomposition


class TestValidation:
    @pytest.mark.parametrize("kwargs, error", [
        (dict(num_qubits=0), ValueError),
        (dict(create=(1,), annihilate=(0,)), ValueError),      # not canonical orientation
        (dict(create=(), annihilate=()), ValueError),
        (dict(create=(0,), annihilate=(0,)), ValueError),
        (dict(create=(0,), annihilate=(1, 2)), ValueError),    # unequal lengths
        (dict(occupied=(2,)), ValueError),                      # overlaps an active orbital
        (dict(annihilate=(3,)), ValueError),                    # out of range
        (dict(coefficient=0), ValueError),
        (dict(coefficient=float("nan")), ValueError),
        (dict(time=1 + 1j), ValueError),
        (dict(hbar=float("inf")), ValueError),
    ])
    def test_invalid_input_is_rejected(self, kwargs, error):
        defaults = dict(num_qubits=3, create=(0,), annihilate=(2,), occupied=(), coefficient=0.7,
                        time=0.3)
        with pytest.raises(error):
            ExcitationRotationEvolution(**{**defaults, **kwargs})


class TestTermEvolution:
    def test_arguments_reach_the_bloq(self):
        term = HermitianBinomialTerm(5, (0, 3), (1, 4), (2,), 0.83 - 0.47j)
        assert term.generate_evolution_operator(0.41, 1.3, is_adjoint=True) == \
            ExcitationRotationEvolution(5, (0, 3), (1, 4), (2,), 0.83 - 0.47j, 0.41, 1.3,
                                        is_adjoint=True)

    def test_register_is_the_full_width_without_controls(self):
        bloq = HermitianBinomialTerm(6, (1,), (4,), (2,), 0.7).generate_evolution_operator(0.3)
        registers = {register.name: register for register in bloq.signature}
        assert set(registers) == {"q"} and registers["q"].total_bits() == 6

    def test_controls_reach_the_bloq(self):
        term = HermitianBinomialTerm(3, (0,), (2,), (), 0.7)
        bloq = term.generate_evolution_operator(
            0.3, ctrl_values=(0, 1), multi_control_method="direct")
        assert bloq == ExcitationRotationEvolution(
            3, (0,), (2,), (), 0.7, 0.3, ctrl_values=(0, 1), multi_control_method="direct")

    def test_omitting_the_control_phase_is_rejected(self):
        # It needs the "ancilla" rotation method, which the native circuits do not support.
        with pytest.raises(ValueError, match="omit_control_phase"):
            HermitianBinomialTerm(3, (0,), (2,), (), 0.7).generate_evolution_operator(
                0.3, omit_control_phase=True)

    def test_orientation_swapped_factory_gives_the_same_evolution(self):
        from qhat.common.terms.hermitian_binomial_term import hermitian_binomial_term
        (swapped,) = hermitian_binomial_term(4, (3,), (0,), (1,), 0.83 + 0.47j)
        direct = HermitianBinomialTerm(4, (0,), (3,), (1,), 0.83 - 0.47j)
        np.testing.assert_allclose(
            swapped.generate_evolution_operator(0.41, 1.3).decompose_bloq().tensor_contract(),
            direct.generate_evolution_operator(0.41, 1.3).decompose_bloq().tensor_contract(),
            atol=1e-10)
