"""Tests for `jordan_wigner_transfer`, the sign and circuit layout of one particle transfer.

The oracle is the transfer's written ladder product, multiplied out from Jordan-Wigner ladder
matrices (`np.kron`, from `test_fermion_words`), independently of `dense_matrix_from_words` and of
the code under test.  The expected matrix is rebuilt from the layout fields alone, in the frame
after the CNOT fan-out, so a wrong pivot, pattern, control or sign cannot cancel out.
"""

import itertools
import random

import numpy as np
import pytest

from qhat.common.terms.hermitian_binomial_term import HermitianBinomialTerm
from qhat.common.terms.jordan_wigner_transfer import JordanWignerTransfer, jordan_wigner_transfer
from qhat.common.tests.test_fermion_words import written_product_matrix


def basis_states(num_qubits):
    """Every occupation tuple, in matrix index order (orbital 0 leftmost)."""
    return list(itertools.product((0, 1), repeat=num_qubits))


def fan_out_matrix(num_qubits, layout):
    """The permutation of the CNOTs from the pivot onto each `fan_out` orbital (self-inverse)."""
    states = basis_states(num_qubits)
    index = {bits: i for i, bits in enumerate(states)}
    matrix = np.zeros((2 ** num_qubits,) * 2)
    for i, bits in enumerate(states):
        image = list(bits)
        for p in layout.fan_out:
            image[p] ^= bits[layout.pivot]
        matrix[index[tuple(image)], i] = 1.0
    return matrix


def enabled(bits, layout):
    """Whether the fan-out frame state `bits` is in the rotation's enabled subspace."""
    return (all(bits[p] == v for p, v in zip(layout.fan_out, layout.enabled_pattern))
            and all(bits[p] for p in layout.occupied))


def pivot_frame_matrix(num_qubits, layout, amplitude, reverse_amplitude):
    """In the fan-out frame: amplitude * sign on |pivot 1><pivot 0| and reverse_amplitude * sign
    on |pivot 0><pivot 1|, for every enabled configuration of the other qubits; zero elsewhere."""
    states = basis_states(num_qubits)
    index = {bits: i for i, bits in enumerate(states)}
    matrix = np.zeros((2 ** num_qubits,) * 2, dtype=complex)
    for i, bits in enumerate(states):
        if bits[layout.pivot] or not enabled(bits, layout):
            continue
        flipped = list(bits)
        flipped[layout.pivot] = 1
        j = index[tuple(flipped)]
        sign = layout.sign(bits)
        matrix[j, i] += sign * amplitude
        matrix[i, j] += sign * reverse_amplitude
    return matrix


def assert_layout_matches_ladders(num_qubits, create, annihilate, occupied):
    layout = jordan_wigner_transfer(num_qubits, create, annihilate, occupied)
    fan_out = fan_out_matrix(num_qubits, layout)
    transfer = written_product_matrix(num_qubits, 1.0, occupied, create, annihilate)
    np.testing.assert_array_equal(
        transfer, fan_out @ pivot_frame_matrix(num_qubits, layout, 1.0, 0.0) @ fan_out)
    # The whole binomial with a complex amplitude: g T + conj(g) T^+.
    g = 0.83 - 0.47j
    binomial = HermitianBinomialTerm(num_qubits, create, annihilate, occupied, g)
    np.testing.assert_allclose(
        binomial.to_dense_matrix(),
        fan_out @ pivot_frame_matrix(num_qubits, layout, g, g.conjugate()) @ fan_out, atol=1e-15)


# (num_qubits, create, annihilate, occupied, expected layout), each derived by hand: apply the
# word right to left to the source with free spectators empty, then count active labels above
# each free spectator.
PINNED = [
    (2, (0,), (1,), (), JordanWignerTransfer(0, (1,), (1,), (), 1, ())),
    (3, (0,), (2,), (), JordanWignerTransfer(0, (2,), (1,), (), 1, (1,))),
    # a_2 passes the filled orbital 1.
    (3, (0,), (2,), (1,), JordanWignerTransfer(0, (2,), (1,), (1,), -1, ())),
    # Orbital 3 has no active label above it.
    (4, (0,), (2,), (), JordanWignerTransfer(0, (2,), (1,), (), 1, (1,))),
    (4, (1,), (3,), (), JordanWignerTransfer(1, (3,), (1,), (), 1, (2,))),
    # Free spectators 0 (four labels above) and 8 (none) do not count; 2 and 6 do.
    (9, (1, 4), (3, 7), (5,), JordanWignerTransfer(1, (3, 4, 7), (1, 0, 1), (5,), -1, (2, 6))),
]


@pytest.mark.parametrize("num_qubits, create, annihilate, occupied, expected", PINNED)
def test_hand_derived_layouts(num_qubits, create, annihilate, occupied, expected):
    assert jordan_wigner_transfer(num_qubits, create, annihilate, occupied) == expected


# Adjacent and nonadjacent hops, double excitations in nested, crossed and separated order,
# occupied spectators inside and outside the active span, free spectators on both sides.
LAYOUTS = [
    (2, (0,), (1,), ()),
    (3, (0,), (2,), ()),
    (3, (0,), (2,), (1,)),
    (3, (1,), (2,), (0,)),
    (4, (0,), (3,), (1,)),
    (4, (1,), (3,), ()),
    (5, (2,), (4,), (0, 3)),
    (4, (0, 1), (2, 3), ()),
    (4, (0, 3), (1, 2), ()),
    (4, (0, 2), (1, 3), ()),
    (5, (0, 2), (1, 4), (3,)),
    (6, (0, 3), (2, 5), (1,)),
    (6, (1, 2), (3, 5), (4,)),
    (7, (1, 4), (3, 6), (5,)),
    (6, (0, 1, 4), (2, 3, 5), ()),
]


@pytest.mark.parametrize("num_qubits, create, annihilate, occupied", LAYOUTS)
def test_layout_reproduces_the_ladder_action(num_qubits, create, annihilate, occupied):
    assert_layout_matches_ladders(num_qubits, create, annihilate, occupied)


def test_random_layouts_reproduce_the_ladder_action():
    rng = random.Random(20261214)
    for _ in range(60):
        num_qubits = rng.randint(2, 7)
        size = rng.randint(1, min(3, num_qubits // 2))
        orbitals = rng.sample(range(num_qubits), 2 * size + rng.randint(0, num_qubits - 2 * size))
        first = tuple(sorted(orbitals[:size]))
        second = tuple(sorted(orbitals[size:2 * size]))
        create, annihilate = min(first, second), max(first, second)
        occupied = tuple(sorted(p for p in orbitals[2 * size:] if rng.random() < 0.5))
        assert_layout_matches_ladders(num_qubits, create, annihilate, occupied)


def test_hop_past_a_free_spectator_state_by_state():
    """0 <-> 2 on 3 orbitals: both occupations of orbital 1, and the inactive patterns 00 and 11
    of the two active orbitals, which the binomial leaves at zero."""
    layout = jordan_wigner_transfer(3, (0,), (2,), ())
    g = -0.61 + 1.27j
    binomial = HermitianBinomialTerm(3, (0,), (2,), (), g).to_dense_matrix()
    index = {bits: i for i, bits in enumerate(basis_states(3))}
    for middle in (0, 1):
        source, destination = index[(0, middle, 1)], index[(1, middle, 0)]
        sign = layout.sign((0, middle, 1))
        assert sign == (-1) ** middle
        assert binomial[destination, source] == pytest.approx(sign * g)
        assert binomial[source, destination] == pytest.approx(sign * g.conjugate())
        for inactive in ((0, middle, 0), (1, middle, 1)):
            np.testing.assert_array_equal(binomial[:, index[inactive]], 0)
            np.testing.assert_array_equal(binomial[index[inactive], :], 0)


def test_sign_reads_only_the_parity_orbitals():
    layout = jordan_wigner_transfer(9, (1, 4), (3, 7), (5,))
    source = [0, 0, 0, 1, 0, 1, 0, 1, 0]
    assert layout.sign(source) == -1
    for p, expected in ((0, -1), (2, 1), (6, 1), (8, -1)):
        filled = list(source)
        filled[p] = 1
        assert layout.sign(filled) == expected
    source[2] = source[6] = 1
    assert layout.sign(source) == -1


@pytest.mark.parametrize("create, annihilate, occupied, error", [
    ((2,), (0,), (), ValueError),        # not in canonical orientation
    ((0,), (1,), (1,), ValueError),      # orbital with two roles
    ((0,), (1, 2), (), ValueError),      # unequal lengths
    ((0,), (3,), (), ValueError),        # outside the register
    ([0], (1,), (), TypeError),          # not a tuple
])
def test_rejects_invalid_transfers(create, annihilate, occupied, error):
    with pytest.raises(error):
        jordan_wigner_transfer(3, create, annihilate, occupied)
