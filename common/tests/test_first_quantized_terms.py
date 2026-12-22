from itertools import product

import numpy as np
import pytest
from scipy.linalg import expm
from qualtran.cirq_interop.t_complexity_protocol import t_complexity
from qualtran.resource_counting import get_cost_value, QubitCount

from qhat.common.pauli_utils import pauli_string_to_matrix
from qhat.common.terms.first_quantized_circuits import (
    ArithmeticInverseSquareRoot, PairDisplacement, SumOfSquaresArithmetic)
from qhat.common.terms.first_quantized_terms import (
    CoulombTerm,
    DiscreteLaplacianKineticTerm,
    FirstQuantizedGeometry,
    OneBodyPotentialTerm,
    OneBodySinePotential,
    ThreeBodyPotentialTerm,
    TwoBodyPotentialTerm,
)


class ExamplePotentialTerm(OneBodyPotentialTerm):
    """Minimal concrete term used to test geometry and qubit placement."""

    def __init__(self, potential, geometry, num_particles, total_qubits, target_qubits):
        super().__init__(geometry, num_particles, total_qubits, target_qubits)
        self._potential = potential

    def potential_at_site(self, site):
        return self._potential(site)

    def to_dense_matrix(self):
        raise NotImplementedError

    def generate_evolution_operator(self, t, hbar=1.0, **kwargs):
        raise NotImplementedError

    def sign_controlled(self):
        raise NotImplementedError

    def to_pauli_strings(self):
        raise NotImplementedError

    def is_hermitian(self):
        return True

    def compute_spectral_data(self):
        raise NotImplementedError

    def _stored_spectral_data(self):
        return None

    def operator_key(self):
        raise NotImplementedError

    def combine_with(self, other):
        raise NotImplementedError

    def __str__(self):
        return "example potential"

    def __repr__(self):
        return "ExamplePotentialTerm()"


class ExampleSinePotential(OneBodySinePotential):
    """Supplies the one unresolved BaseTerm operation so the implemented behavior can be tested."""

    def sign_controlled(self):
        raise NotImplementedError


class ExampleDiscreteLaplacian(DiscreteLaplacianKineticTerm):
    """Supplies the two unresolved circuit operations for implemented behavior tests."""

    def generate_evolution_operator(self, t, hbar=1.0, **kwargs):
        raise NotImplementedError

    def sign_controlled(self):
        raise NotImplementedError


class _PotentialStubs:
    def to_dense_matrix(self):
        raise NotImplementedError

    def generate_evolution_operator(self, t, hbar=1.0, **kwargs):
        raise NotImplementedError

    def sign_controlled(self):
        raise NotImplementedError

    def to_pauli_strings(self):
        raise NotImplementedError

    def is_hermitian(self):
        return True

    def compute_spectral_data(self):
        raise NotImplementedError

    def _stored_spectral_data(self):
        return None

    def operator_key(self):
        raise NotImplementedError

    def combine_with(self, other):
        raise NotImplementedError

    def __str__(self):
        return "example relative-coordinate potential"

    def __repr__(self):
        return f"{type(self).__name__}()"


class ExampleTwoBodyPotential(_PotentialStubs, TwoBodyPotentialTerm):
    def potential_at_displacement(self, displacement):
        return sum(component * component for component in displacement)


class ExampleThreeBodyPotential(_PotentialStubs, ThreeBodyPotentialTerm):
    def potential_at_displacements(self, displacement_12, displacement_13):
        return sum(displacement_12) + 2 * sum(displacement_13)


class ExampleCoulombTerm(CoulombTerm):
    def sign_controlled(self):
        raise NotImplementedError


def test_geometry_encodes_dimensions_separately():
    geometry = FirstQuantizedGeometry(
        side_lengths=(5, 5, 5),
        internal_degrees=(("spin", 2), ("isospin", 3)),
    )

    assert geometry.spatial_qubits == (3, 3, 3)
    assert geometry.internal_qubits == (("spin", 1), ("isospin", 2))
    assert geometry.qubits_per_particle == 12


def test_geometry_is_immutable_and_hashable():
    geometry = FirstQuantizedGeometry((5,), (("spin", 2),))

    assert hash(geometry)
    with pytest.raises(AttributeError):
        geometry.side_lengths = (7,)


def test_term_maps_logical_particle_qubits_to_global_qubits():
    geometry = FirstQuantizedGeometry((5, 3), (("spin", 2),))
    term = ExamplePotentialTerm(
        potential=lambda site: 0.0,
        geometry=geometry,
        num_particles=2,
        total_qubits=20,
        target_qubits=(5, 7, 9, 11, 13, 6, 8, 10, 12, 14, 16, 18),
    )

    assert term.num_qubits() == 20
    assert term.particle_qubits(0) == (5, 7, 9, 11, 13, 6)
    assert term.particle_qubits(1) == (8, 10, 12, 14, 16, 18)
    assert term.spatial_axis_qubits(0, 0) == (5, 7, 9)
    assert term.spatial_axis_qubits(0, 1) == (11, 13)
    assert term.internal_degree_qubits(0, "spin") == (6,)


@pytest.mark.parametrize(
    "target_qubits, error",
    [
        ((0, 1), "must contain 3 entries"),
        ((0, 1, 1), "must not contain duplicate"),
        ((0, 1, 5), "outside"),
    ],
)
def test_term_rejects_invalid_target_qubits(target_qubits, error):
    geometry = FirstQuantizedGeometry((5,))

    with pytest.raises(ValueError, match=error):
        ExamplePotentialTerm(lambda site: 0.0, geometry, 1, 5, target_qubits)


def test_geometry_rejects_duplicate_internal_names():
    with pytest.raises(ValueError, match="occurs more than once"):
        FirstQuantizedGeometry((5,), (("spin", 2), ("spin", 3)))


def test_one_body_potential_evaluates_and_sums_particles():
    geometry = FirstQuantizedGeometry((4, 3), (("spin", 2),))
    seen = []

    def potential(site):
        seen.append(site)
        x, y, spin = site
        return 10 * x + 2 * y - spin

    term = ExamplePotentialTerm(potential, geometry, 2, 10, range(10))

    assert term.evaluate(((1, 2, 0), (3, 0, 1))) == 14 + 29
    assert seen == [(1, 2, 0), (3, 0, 1)]


@pytest.mark.parametrize(
    "positions, error",
    [
        (((1, 2, 0),), "one site for each"),
        (((1, 2), (0, 0, 0)), "must have 3 coordinates"),
        (((4, 2, 0), (0, 0, 0)), "outside"),
        (((1, 2, True), (0, 0, 0)), "must be an integer"),
    ],
)
def test_one_body_potential_validates_sites(positions, error):
    geometry = FirstQuantizedGeometry((4, 3), (("spin", 2),))
    term = ExamplePotentialTerm(lambda site: 0.0, geometry, 2, 10, range(10))

    with pytest.raises((TypeError, ValueError), match=error):
        term.evaluate(positions)


def test_one_body_potential_requires_real_finite_values():
    geometry = FirstQuantizedGeometry((2,))

    complex_term = ExamplePotentialTerm(lambda site: 1j, geometry, 1, 1, (0,))
    with pytest.raises(ValueError, match="must be real"):
        complex_term.evaluate(((0,),))

    infinite_term = ExamplePotentialTerm(lambda site: float("inf"), geometry, 1, 1, (0,))
    with pytest.raises(ValueError, match="must be finite"):
        infinite_term.evaluate(((0,),))


def test_two_body_potential_uses_minimum_image_and_unordered_pairs():
    geometry = FirstQuantizedGeometry((5, 4), (("spin", 2),))
    term = ExampleTwoBodyPotential(geometry, 3, 18, range(18))

    positions = ((0, 0, 0), (4, 3, 1), (2, 0, 0))
    # Pair displacements are (-1, -1), (2, 0), and (-2, 1).
    assert term.evaluate(positions) == 2 + 4 + 5


def test_three_body_potential_uses_two_relative_displacements_per_triple():
    geometry = FirstQuantizedGeometry((5,))
    term = ExampleThreeBodyPotential(geometry, 4, 12, range(12))

    # Four particles produce four unordered triples.
    assert term.evaluate(((0,), (1,), (2,), (4,))) == (
        (1 + 2 * 2) + (1 + 2 * -1) + (2 + 2 * -1) + (1 + 2 * -2)
    )


def test_relative_coordinate_potentials_validate_complete_sites():
    geometry = FirstQuantizedGeometry((4,), (("spin", 2),))
    term = ExampleTwoBodyPotential(geometry, 2, 6, range(6))

    with pytest.raises(ValueError, match="one site for each"):
        term.evaluate(((0, 0),))
    with pytest.raises(ValueError, match="must have 2 coordinates"):
        term.evaluate(((0,), (1, 0)))


def test_coulomb_evaluation_and_default_on_site_value():
    geometry = FirstQuantizedGeometry((8, 8))
    term = ExampleCoulombTerm(2.0, geometry, 3, 18, range(18))

    assert term.on_site == 2.0
    assert term.potential_at_displacement((0, 0)) == 2.0
    assert term.evaluate(((0, 0), (1, 0), (7, 7))) == pytest.approx(
        2.0 + 2.0 / np.sqrt(2) + 2.0 / np.sqrt(5))


def test_coulomb_custom_on_site_value():
    geometry = FirstQuantizedGeometry((4,))
    term = ExampleCoulombTerm(1.5, geometry, 2, 4, range(4), on_site=7.0)

    assert term.evaluate(((2,), (2,))) == 7.0


@pytest.mark.parametrize("axis_widths, first, second, expected", [
    ((2,), 0, 3, 1),
    ((2,), 0, 2, 2),
    ((2, 2), 0b0000, 0b1110, 0b0110),
])
def test_pair_displacement_classical_minimum_image(axis_widths, first, second, expected):
    assert PairDisplacement(axis_widths)._output_mask(first, second) == expected


@pytest.mark.parametrize("dimensions", (1, 2, 3))
def test_arithmetic_inverse_square_root_matches_radial_values(dimensions):
    width = 3
    squares = SumOfSquaresArithmetic(width, dimensions)
    inverse = ArithmeticInverseSquareRoot(squares.result_bitsize, 24)
    for displacement in product(range(1 << width), repeat=dimensions):
        squared = sum(value * value for value in displacement)
        if squared:
            actual = inverse.approximate(squared) / inverse.scale
            assert actual == pytest.approx(1 / np.sqrt(squared), abs=1 / inverse.scale)


def test_coulomb_evolution_requires_power_of_two_side_lengths():
    term = CoulombTerm(1.0, FirstQuantizedGeometry((3,)), 2, 4, range(4))
    with pytest.raises(NotImplementedError, match="power-of-two"):
        term.generate_evolution_operator(0.1)


def test_coulomb_arithmetic_resource_count_scales_to_many_particles():
    geometry = FirstQuantizedGeometry((16, 16, 16), (("spin", 2),))
    particles = 8
    qubits = particles * geometry.qubits_per_particle
    evolution = CoulombTerm(
        1.0, geometry, particles, qubits, range(qubits)).generate_evolution_operator(0.1)

    complexity = t_complexity(evolution)
    assert complexity.t > 0
    assert complexity.rotations == 25 * particles * (particles - 1) // 2
    assert get_cost_value(evolution, QubitCount()) < 250


@pytest.mark.parametrize("kwargs", [
    {},
    {"is_adjoint": True},
    {"ctrl_values": (1,)},
])
def test_coulomb_arithmetic_evolution_matches_small_dense_exponential(kwargs):
    term = CoulombTerm(
        1.25, FirstQuantizedGeometry((4,)), 2, 4, range(4), on_site=0.3,
        precision_bits=18)
    actual = term.generate_evolution_operator(0.2, hbar=1.3, **kwargs).tensor_contract()
    expected = expm(-1j * term.to_dense_matrix() * 0.2 / 1.3)
    if kwargs.get("is_adjoint"):
        expected = expected.conj().T
    if kwargs.get("ctrl_values"):
        expected = np.block([[np.eye(16), np.zeros((16, 16))],
                             [np.zeros((16, 16)), expected]])
    assert np.allclose(actual, expected, atol=2e-6)


def test_coulomb_pauli_decomposition_matches_dense_matrix():
    geometry = FirstQuantizedGeometry((4,))
    term = ExampleCoulombTerm(1.25, geometry, 2, 5, (0, 1, 3, 4))

    reconstructed = sum(
        coefficient * pauli_string_to_matrix(pauli.to_dense())
        for pauli, coefficient in term.to_pauli_strings().items()
    )
    assert np.allclose(reconstructed, term.to_dense_matrix())


def test_coulomb_padded_states_have_zero_potential():
    geometry = FirstQuantizedGeometry((3,))
    term = ExampleCoulombTerm(1.0, geometry, 2, 4, range(4))
    diagonal = np.diag(term.to_dense_matrix())

    # First particle is in padded local basis state 3.
    assert np.all(diagonal[12:16] == 0.0)


def test_coulomb_spectral_enclosure_contains_dense_spectrum():
    geometry = FirstQuantizedGeometry((4,))
    term = ExampleCoulombTerm(-1.0, geometry, 3, 6, range(6), on_site=0.25)
    eigenvalues = np.diag(term.to_dense_matrix()).real
    lo = term.spectral_midpoint() - term.spectral_half_width()
    hi = term.spectral_midpoint() + term.spectral_half_width()

    assert lo <= eigenvalues.min()
    assert hi >= eigenvalues.max()
    assert not term.spectral_data_is_exact()


def test_coulomb_combines_coupling_and_on_site_values():
    geometry = FirstQuantizedGeometry((4,))
    left = ExampleCoulombTerm(1.0, geometry, 2, 4, range(4), on_site=2.0)
    right = ExampleCoulombTerm(-0.25, geometry, 2, 4, range(4), on_site=0.5)

    combined = left.combine_with(right)
    assert combined.coupling == pytest.approx(0.75)
    assert combined.on_site == pytest.approx(2.5)
    assert np.allclose(combined.to_dense_matrix(), left.to_dense_matrix() + right.to_dense_matrix())


@pytest.mark.parametrize("term", [
    OneBodySinePotential(1.25, FirstQuantizedGeometry((4,)), 1, 2, (0, 1)),
    CoulombTerm(0.75, FirstQuantizedGeometry((2,)), 2, 2, (0, 1)),
    DiscreteLaplacianKineticTerm(0.5, FirstQuantizedGeometry((4,)), 1, 2, (0, 1)),
], ids=lambda term: type(term).__name__)
def test_sign_controlled_term_is_minus_z_tensor_term(term):
    signed = term.sign_controlled()
    expected = -np.kron(np.diag([1, -1]), term.to_dense_matrix())

    assert signed.num_qubits() == term.num_qubits() + 1
    assert signed.target_qubits == tuple(qubit + 1 for qubit in term.target_qubits)
    assert np.allclose(signed.to_dense_matrix(), expected)
    with pytest.raises(ValueError, match="already sign-controlled"):
        signed.sign_controlled()


@pytest.mark.parametrize("term", [
    OneBodySinePotential(1.25, FirstQuantizedGeometry((4,)), 1, 2, (0, 1)),
    CoulombTerm(0.75, FirstQuantizedGeometry((2,)), 2, 2, (0, 1)),
    DiscreteLaplacianKineticTerm(0.5, FirstQuantizedGeometry((4,)), 1, 2, (0, 1)),
], ids=lambda term: type(term).__name__)
def test_sign_controlled_evolution_matches_dense_exponential(term):
    signed = term.sign_controlled()
    actual = signed.generate_evolution_operator(0.2, hbar=1.3).tensor_contract()
    expected = expm(-1j * signed.to_dense_matrix() * 0.2 / 1.3)

    assert np.allclose(actual, expected, atol=1e-10)


def test_sine_potential_evaluation_ignores_internal_degrees():
    geometry = FirstQuantizedGeometry((4, 3), (("spin", 2),))
    term = ExampleSinePotential(2.0, geometry, 2, 10, range(10))

    actual = term.evaluate(((1, 0, 0), (3, 1, 1)))
    expected = 2 * (1 + 0) + 2 * (-1 + 3**0.5 / 2)
    assert actual == pytest.approx(expected)


def test_sine_potential_padded_states_have_zero_potential():
    geometry = FirstQuantizedGeometry((3,))
    term = ExampleSinePotential(2.0, geometry, 1, 2, (0, 1))

    assert term._decode_local_basis(3) is None
    assert np.diag(term.to_dense_matrix())[3] == 0.0


def test_sine_potential_pauli_decomposition_matches_dense_matrix():
    geometry = FirstQuantizedGeometry((4,))
    term = ExampleSinePotential(1.5, geometry, 1, 3, (0, 2))

    reconstructed = sum(
        coefficient * pauli_string_to_matrix(pauli.to_dense())
        for pauli, coefficient in term.to_pauli_strings().items()
    )
    assert np.allclose(reconstructed, term.to_dense_matrix())


def test_sine_potential_spectral_data_matches_dense_matrix():
    geometry = FirstQuantizedGeometry((5, 3))
    term = ExampleSinePotential(-1.25, geometry, 1, 5, range(5))
    eigenvalues = np.diag(term.to_dense_matrix()).real

    assert term.spectral_midpoint() == pytest.approx((eigenvalues.max() + eigenvalues.min()) / 2)
    assert term.spectral_half_width() == pytest.approx(
        (eigenvalues.max() - eigenvalues.min()) / 2)


def test_sine_potential_combines_amplitudes():
    geometry = FirstQuantizedGeometry((4,))
    left = ExampleSinePotential(1.5, geometry, 1, 2, (0, 1))
    right = ExampleSinePotential(-0.25, geometry, 1, 2, (0, 1))

    combined = left.combine_with(right)
    assert combined.amplitude == pytest.approx(1.25)
    assert combined.evaluate(((1,),)) == pytest.approx(1.25)


def test_discrete_laplacian_dispersion():
    geometry = FirstQuantizedGeometry((4, 3), (("spin", 2),))
    term = ExampleDiscreteLaplacian((1.5, 0.25), geometry, 2, 10, range(10))

    assert term.dispersion_at_momentum((0, 0)) == pytest.approx(0.0)
    assert term.dispersion_at_momentum((2, 0)) == pytest.approx(6.0)
    assert term.evaluate(((1, 1), (3, 2))) == pytest.approx(
        2 * 1.5 * (1 - np.cos(np.pi / 2))
        + 2 * 0.25 * (1 - np.cos(2 * np.pi / 3))
        + 2 * 1.5 * (1 - np.cos(3 * np.pi / 2))
        + 2 * 0.25 * (1 - np.cos(4 * np.pi / 3))
    )


def test_discrete_laplacian_dense_matrix_on_ring():
    geometry = FirstQuantizedGeometry((4,))
    term = ExampleDiscreteLaplacian(2.0, geometry, 1, 2, (0, 1))

    expected = np.array([
        [4, -2, 0, -2],
        [-2, 4, -2, 0],
        [0, -2, 4, -2],
        [-2, 0, -2, 4],
    ], dtype=complex)
    assert np.allclose(term.to_dense_matrix(), expected)


def test_discrete_laplacian_is_identity_on_internal_degrees():
    geometry = FirstQuantizedGeometry((2,), (("spin", 2),))
    term = ExampleDiscreteLaplacian(1.0, geometry, 1, 2, (0, 1))
    spatial = np.array([[2, -2], [-2, 2]], dtype=complex)

    assert np.allclose(term.to_dense_matrix(), np.kron(spatial, np.eye(2)))


def test_discrete_laplacian_padded_states_are_zero_and_decoupled():
    geometry = FirstQuantizedGeometry((3,))
    term = ExampleDiscreteLaplacian(1.0, geometry, 1, 2, (0, 1))
    matrix = term.to_dense_matrix()

    assert np.allclose(matrix[3, :], 0)
    assert np.allclose(matrix[:, 3], 0)


def test_discrete_laplacian_pauli_decomposition_matches_dense_matrix():
    geometry = FirstQuantizedGeometry((3,))
    term = ExampleDiscreteLaplacian(0.75, geometry, 1, 3, (0, 2))

    reconstructed = sum(
        coefficient * pauli_string_to_matrix(pauli.to_dense())
        for pauli, coefficient in term.to_pauli_strings().items()
    )
    assert np.allclose(reconstructed, term.to_dense_matrix())


def test_discrete_laplacian_spectral_data_matches_dense_matrix():
    geometry = FirstQuantizedGeometry((5, 4))
    term = ExampleDiscreteLaplacian((1.25, -0.5), geometry, 1, 5, range(5))
    eigenvalues = np.linalg.eigvalsh(term.to_dense_matrix())

    assert term.spectral_midpoint() == pytest.approx((eigenvalues[-1] + eigenvalues[0]) / 2)
    assert term.spectral_half_width() == pytest.approx((eigenvalues[-1] - eigenvalues[0]) / 2)


def test_discrete_laplacian_combines_hopping_strengths():
    geometry = FirstQuantizedGeometry((4, 3))
    left = ExampleDiscreteLaplacian((1.0, 2.0), geometry, 1, 4, range(4))
    right = ExampleDiscreteLaplacian((-0.25, 0.5), geometry, 1, 4, range(4))

    combined = left.combine_with(right)
    assert combined.hopping == pytest.approx((0.75, 2.5))
    assert np.allclose(combined.to_dense_matrix(), left.to_dense_matrix() + right.to_dense_matrix())


def test_discrete_laplacian_momentum_paulis_scale_per_axis_and_ignore_spin():
    geometry = FirstQuantizedGeometry((4, 8), (("spin", 3),))
    term = DiscreteLaplacianKineticTerm((1.0, 0.25), geometry, 2, 14, range(14))

    paulis = term._momentum_pauli_strings()
    spatial_targets = {
        qubit
        for particle in range(term.num_particles)
        for axis in range(len(geometry.side_lengths))
        for qubit in term.spatial_axis_qubits(particle, axis)
    }
    internal_targets = {
        qubit
        for particle in range(term.num_particles)
        for qubit in term.internal_degree_qubits(particle, "spin")
    }

    # At most one Walsh coefficient per axis basis state, per particle.  Equal identity terms
    # from different axes and particles may combine, so this is an upper bound.
    assert len(paulis) <= term.num_particles * sum(1 << width for width in geometry.spatial_qubits)
    for pauli in paulis:
        support = {qubit for qubit, symbol in enumerate(pauli.to_dense()) if symbol != "I"}
        assert support <= spatial_targets
        assert support.isdisjoint(internal_targets)
