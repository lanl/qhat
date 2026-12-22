"""Hamiltonian terms for first-quantized systems."""

from abc import abstractmethod
from dataclasses import dataclass
from itertools import product
import math
from numbers import Integral, Number
from typing import ClassVar, Optional, Tuple

import numpy as np
import attrs
from qualtran import Bloq, BloqBuilder, QBit, Register, Side, Signature, SoquetT
from qualtran.bloqs.qft.qft_text_book import QFTTextBook

from qhat.common import controls
from qhat.common.commuting_pauli_string_evolution import CommutingPauliStringEvolution
from qhat.common.hermiticity import require_real_scalar
from qhat.common.pauli_string import PauliString
from qhat.common.terms.base_term import BaseTerm
from qhat.common.terms.first_quantized_circuits import RadialPairPotentialEvolution
from qhat.common.terms.spectral_data import SpectralData


def _positive_integer(name: str, value) -> int:
    if isinstance(value, bool) or not isinstance(value, Integral):
        raise TypeError(f"{name} must be an integer, not {value!r}.")
    if value < 1:
        raise ValueError(f"{name} must be positive, not {value!r}.")
    return int(value)


def _sign_control_pauli_strings(
    terms: dict[PauliString, float], total_qubits: int
) -> dict[PauliString, float]:
    """Transform ``T`` into ``-Z_0 T`` when qubit 0 is not used by ``T``."""
    result = {}
    for pauli, coefficient in terms.items():
        dense = pauli.to_dense()
        if len(dense) != total_qubits or dense[0] != "I":
            raise ValueError("A sign-controlled term requires an unused leading control qubit.")
        result[PauliString.from_dense("Z" + dense[1:])] = -coefficient
    return result


@dataclass(frozen=True)
class FirstQuantizedGeometry:
    """The spatial and internal geometry of one first-quantized particle.

    ``side_lengths`` gives the number of lattice sites along each spatial axis.  Each axis is
    encoded independently, so an axis of length ``L`` uses ``ceil(log2(L))`` qubits.  For example,
    a 5 x 5 x 5 lattice uses 3 + 3 + 3 = 9 spatial qubits, rather than packing its 125 sites into
    7 qubits.

    ``internal_degrees`` is an ordered tuple of ``(name, dimension)`` pairs, such as
    ``(("spin", 2), ("isospin", 2))``.  Each internal degree is also encoded independently.  The
    order of the spatial axes followed by the order of these pairs defines the logical qubit order
    for one particle.  Particle count is deliberately not part of the geometry.

    Dimensions need not be powers of two.  Their binary encodings may therefore contain unused
    computational-basis states; how an operator acts on those states is the operator's
    responsibility.
    """

    side_lengths: Tuple[int, ...]
    internal_degrees: Tuple[Tuple[str, int], ...] = ()

    def __post_init__(self) -> None:
        side_lengths = tuple(
            _positive_integer(f"side_lengths[{axis}]", length)
            for axis, length in enumerate(self.side_lengths)
        )
        if not side_lengths:
            raise ValueError("side_lengths must contain at least one spatial dimension.")

        normalized_internal_degrees = []
        names = set()
        for index, degree in enumerate(self.internal_degrees):
            try:
                name, dimension = degree
            except (TypeError, ValueError):
                raise TypeError(
                    "Each internal degree must be a (name, dimension) pair; "
                    f"got {degree!r} at index {index}.") from None
            if not isinstance(name, str):
                raise TypeError(f"Internal degree name must be a string, not {name!r}.")
            if not name:
                raise ValueError("Internal degree names must not be empty.")
            if name in names:
                raise ValueError(f"Internal degree name {name!r} occurs more than once.")
            names.add(name)
            normalized_internal_degrees.append(
                (name, _positive_integer(f"dimension of internal degree {name!r}", dimension)))

        object.__setattr__(self, "side_lengths", side_lengths)
        object.__setattr__(self, "internal_degrees", tuple(normalized_internal_degrees))

    @staticmethod
    def _qubits_for_dimension(dimension: int) -> int:
        return (dimension - 1).bit_length()

    @property
    def spatial_qubits(self) -> Tuple[int, ...]:
        """Qubit width of each spatial axis, in ``side_lengths`` order."""
        return tuple(self._qubits_for_dimension(length) for length in self.side_lengths)

    @property
    def internal_qubits(self) -> Tuple[Tuple[str, int], ...]:
        """Names and qubit widths of internal degrees, in their declared order."""
        return tuple(
            (name, self._qubits_for_dimension(dimension))
            for name, dimension in self.internal_degrees
        )

    @property
    def qubits_per_particle(self) -> int:
        return sum(self.spatial_qubits) + sum(width for _, width in self.internal_qubits)


class FirstQuantizedTerm(BaseTerm):
    """Common geometry and flat-register placement for a first-quantized term."""

    def __init__(self, geometry, num_particles, total_qubits, target_qubits):
        object.__setattr__(self, "_is_frozen", False)
        if not isinstance(geometry, FirstQuantizedGeometry):
            raise TypeError(f"geometry must be a FirstQuantizedGeometry, not {geometry!r}.")
        self._geometry = geometry
        self._num_particles = _positive_integer("num_particles", num_particles)
        self._total_qubits = _positive_integer("total_qubits", total_qubits)
        self._target_qubits = self._validate_target_qubits(target_qubits)

    def __setattr__(self, name, value):
        if getattr(self, "_is_frozen", False):
            raise AttributeError(f"{type(self).__name__} is immutable.")
        object.__setattr__(self, name, value)

    def _freeze(self) -> None:
        object.__setattr__(self, "_is_frozen", True)

    def _validate_target_qubits(self, target_qubits) -> Tuple[int, ...]:
        target_qubits = tuple(target_qubits)
        expected = self.num_particles * self.geometry.qubits_per_particle
        if len(target_qubits) != expected:
            raise ValueError(
                f"target_qubits must contain {expected} entries: {self.num_particles} particles "
                "times "
                f"{self.geometry.qubits_per_particle} qubits per particle; got "
                f"{len(target_qubits)}.")
        for index, qubit in enumerate(target_qubits):
            if isinstance(qubit, bool) or not isinstance(qubit, Integral):
                raise TypeError(
                    f"target_qubits[{index}] must be an integer, not {qubit!r}.")
            if qubit < 0 or qubit >= self.total_qubits:
                raise ValueError(
                    f"target_qubits[{index}]={qubit} is outside [0, {self.total_qubits}).")
        target_qubits = tuple(int(qubit) for qubit in target_qubits)
        if len(set(target_qubits)) != len(target_qubits):
            raise ValueError("target_qubits must not contain duplicate qubit indices.")
        return target_qubits

    @property
    def geometry(self) -> FirstQuantizedGeometry:
        return self._geometry

    @property
    def num_particles(self) -> int:
        return self._num_particles

    @property
    def total_qubits(self) -> int:
        return self._total_qubits

    @property
    def target_qubits(self) -> Tuple[int, ...]:
        return self._target_qubits

    def num_qubits(self) -> int:
        """The width of the complete flat register, including qubits this term does not use."""
        return self.total_qubits

    def particle_qubits(self, particle: int) -> Tuple[int, ...]:
        """Global qubit indices for one particle, in the geometry's logical order."""
        if isinstance(particle, bool) or not isinstance(particle, Integral):
            raise TypeError(f"particle must be an integer, not {particle!r}.")
        if particle < 0 or particle >= self.num_particles:
            raise IndexError(
                f"particle index {particle} is outside [0, {self.num_particles}).")
        width = self.geometry.qubits_per_particle
        start = int(particle) * width
        return self.target_qubits[start:start + width]

    def spatial_axis_qubits(self, particle: int, axis: int) -> Tuple[int, ...]:
        """Global qubit indices encoding one spatial axis of one particle."""
        particle_qubits = self.particle_qubits(particle)
        if isinstance(axis, bool) or not isinstance(axis, Integral):
            raise TypeError(f"axis must be an integer, not {axis!r}.")
        if axis < 0 or axis >= len(self.geometry.side_lengths):
            raise IndexError(
                f"spatial axis {axis} is outside [0, {len(self.geometry.side_lengths)}).")
        widths = self.geometry.spatial_qubits
        start = sum(widths[:int(axis)])
        return particle_qubits[start:start + widths[int(axis)]]

    def internal_degree_qubits(self, particle: int, name: str) -> Tuple[int, ...]:
        """Global qubit indices encoding a named internal degree of one particle."""
        if not isinstance(name, str):
            raise TypeError(f"Internal degree name must be a string, not {name!r}.")
        particle_qubits = self.particle_qubits(particle)
        start = sum(self.geometry.spatial_qubits)
        for degree_name, width in self.geometry.internal_qubits:
            if degree_name == name:
                return particle_qubits[start:start + width]
            start += width
        raise KeyError(f"Unknown internal degree {name!r}.")


class PotentialTerm(FirstQuantizedTerm):
    """Base class for first-quantized potential-energy terms.

    A potential term is a real function of particle positions and is diagonal in the position
    basis.  A term represents the complete contribution of one body order: subclasses sum their
    interaction over every applicable particle, pair, or triple rather than representing one
    particle tuple per Python object.

    The representation of the potential function is intentionally unspecified for now.  In
    particular, implementations should not require a dense table over every tuple of lattice
    sites, since that would use space exponential in the body order and lattice-register size.
    """

    body_order: ClassVar[int]

    @property
    def site_dimensions(self) -> Tuple[int, ...]:
        """Spatial followed by internal dimensions for one particle site."""
        return self.geometry.side_lengths + tuple(
            dimension for _, dimension in self.geometry.internal_degrees)

    def _validate_site(self, site, particle: int) -> Tuple[int, ...]:
        try:
            site = tuple(site)
        except TypeError:
            raise TypeError(
                f"Site for particle {particle} must be an iterable of coordinates, not "
                f"{site!r}.") from None
        dimensions = self.site_dimensions
        if len(site) != len(dimensions):
            raise ValueError(
                f"Site for particle {particle} must have {len(dimensions)} coordinates, got "
                f"{len(site)}: {site!r}.")
        normalized = []
        for coordinate, (value, dimension) in enumerate(zip(site, dimensions)):
            if isinstance(value, bool) or not isinstance(value, Integral):
                raise TypeError(
                    f"Coordinate {coordinate} of site for particle {particle} must be an integer, "
                    f"not {value!r}.")
            if value < 0 or value >= dimension:
                raise ValueError(
                    f"Coordinate {coordinate} of site for particle {particle} is {value}, outside "
                    f"[0, {dimension}).")
            normalized.append(int(value))
        return tuple(normalized)

    def _validate_positions(self, positions) -> Tuple[Tuple[int, ...], ...]:
        try:
            positions = tuple(positions)
        except TypeError:
            raise TypeError(
                "positions must be an iterable containing one site per particle, not "
                f"{positions!r}.") from None
        if len(positions) != self.num_particles:
            raise ValueError(
                f"positions must contain one site for each of {self.num_particles} particles; "
                f"got {len(positions)}.")
        return tuple(
            self._validate_site(site, particle)
            for particle, site in enumerate(positions)
        )

    def relative_displacement(
        self, first: Tuple[int, ...], second: Tuple[int, ...]
    ) -> Tuple[int, ...]:
        """Minimum-image spatial displacement ``second - first`` in lattice units."""
        displacement = []
        for left, right, length in zip(first, second, self.geometry.side_lengths):
            # This chooses -L/2 for the tied minimum-image displacement when L is even.
            displacement.append((right - left + length // 2) % length - length // 2)
        return tuple(displacement)

    def _decode_local_site(self, basis: int) -> Optional[Tuple[int, ...]]:
        """Decode one particle register, returning None for a padded basis state."""
        widths = self.geometry.spatial_qubits + tuple(
            width for _, width in self.geometry.internal_qubits)
        remaining = self.geometry.qubits_per_particle
        site = []
        for width, dimension in zip(widths, self.site_dimensions):
            remaining -= width
            value = (basis >> remaining) & ((1 << width) - 1) if width else 0
            if value >= dimension:
                return None
            site.append(value)
        return tuple(site)

    def _global_site(self, basis: int, particle: int) -> Optional[Tuple[int, ...]]:
        local_basis = 0
        for qubit in self.particle_qubits(particle):
            local_basis = (local_basis << 1) | ((basis >> (self.total_qubits - 1 - qubit)) & 1)
        return self._decode_local_site(local_basis)

    @abstractmethod
    def evaluate(self, positions) -> float:
        """Classically evaluate the term for a complete particle configuration.

        ``positions`` contains one lattice position per particle.  The result includes the sum
        over every particle tuple to which this term applies.
        """
        raise NotImplementedError

    @abstractmethod
    def to_dense_matrix(self):
        raise NotImplementedError

    @abstractmethod
    def generate_evolution_operator(
        self,
        t: float,
        hbar: float = 1.0,
        *,
        is_adjoint: bool = False,
        ctrl_values: Tuple[int, ...] = (),
        multi_control_method: str = controls.DEFAULT_MULTI_CONTROL_METHOD,
        controlled_rotation_method: str = controls.DEFAULT_CONTROLLED_ROTATION_METHOD,
        omit_control_phase: bool = False,
    ):
        raise NotImplementedError

    @abstractmethod
    def sign_controlled(self):
        raise NotImplementedError

    @abstractmethod
    def to_pauli_strings(self) -> dict[PauliString, float]:
        raise NotImplementedError

    @abstractmethod
    def is_hermitian(self) -> bool:
        raise NotImplementedError

    @abstractmethod
    def compute_spectral_data(self) -> SpectralData:
        raise NotImplementedError

    @abstractmethod
    def _stored_spectral_data(self) -> Optional[SpectralData]:
        raise NotImplementedError

    @abstractmethod
    def operator_key(self):
        raise NotImplementedError

    @abstractmethod
    def combine_with(self, other):
        raise NotImplementedError

    @abstractmethod
    def __str__(self) -> str:
        raise NotImplementedError

    @abstractmethod
    def __repr__(self) -> str:
        raise NotImplementedError


class OneBodyPotentialTerm(PotentialTerm):
    """The complete one-body potential, summed over all particles.

    Subclasses implement ``potential_at_site`` for one lattice site.  A site is a flat tuple of
    zero-based integer coordinates: first the spatial coordinates in
    ``geometry.side_lengths`` order, then the internal coordinates in
    ``geometry.internal_degrees`` order.  For example, a three-dimensional geometry with spin and
    isospin passes sites as ``(x, y, z, spin, isospin)``.

    The function is evaluated independently for every particle, and ``evaluate`` returns the sum
    of those values.  Values must be finite and real.
    """

    key_rank = 100
    body_order = 1

    @abstractmethod
    def potential_at_site(self, site: Tuple[int, ...]) -> float:
        """The one-particle potential at one validated physical lattice site."""
        raise NotImplementedError

    def evaluate(self, positions) -> float:
        positions = self._validate_positions(positions)
        total = 0.0
        for particle, site in enumerate(positions):
            value = self.potential_at_site(site)
            total += require_real_scalar(
                f"one-body potential at site {site!r} for particle {particle}", value)
        return total


class OneBodySinePotential(OneBodyPotentialTerm):
    r"""A separable sinusoidal potential over the spatial lattice axes.

    For a site with spatial coordinates ``x_d`` and side lengths ``L_d``, this is

        ``amplitude * sum_d sin(2*pi*x_d/L_d)``.

    Internal degrees do not affect the value.  Encoded basis states that do not correspond to a
    physical spatial or internal coordinate have potential zero.  Exact dense matrices and Pauli
    decompositions are intended for small systems; both necessarily grow exponentially in the
    relevant qubit count.
    """

    def __init__(self, amplitude, geometry, num_particles, total_qubits, target_qubits,
                 with_spectral_data: bool = True, *, _is_sign_controlled: bool = False):
        super().__init__(geometry, num_particles, total_qubits, target_qubits)
        if _is_sign_controlled and 0 in self.target_qubits:
            raise ValueError("Qubit 0 must be reserved for sign control.")
        self._amplitude = require_real_scalar("sine-potential amplitude", amplitude)
        self._is_sign_controlled = bool(_is_sign_controlled)
        self._spectral_data = self.compute_spectral_data() if with_spectral_data else None
        self._freeze()

    @property
    def amplitude(self) -> float:
        return self._amplitude

    def potential_at_site(self, site: Tuple[int, ...]) -> float:
        return self.amplitude * sum(
            math.sin(2 * math.pi * coordinate / length)
            for coordinate, length in zip(site, self.geometry.side_lengths)
        )

    def _decode_local_basis(self, basis: int) -> Optional[Tuple[int, ...]]:
        """Decode one particle's logical qubits; return None for a padded state."""
        return self._decode_local_site(basis)

    def _local_diagonal(self) -> np.ndarray:
        dimension = 1 << self.geometry.qubits_per_particle
        values = np.zeros(dimension, dtype=float)
        for basis in range(dimension):
            site = self._decode_local_basis(basis)
            if site is not None:
                values[basis] = self.potential_at_site(site)
        return values

    def to_dense_matrix(self):
        diagonal = np.zeros(1 << self.total_qubits, dtype=complex)
        for basis in range(len(diagonal)):
            for particle in range(self.num_particles):
                site = self._global_site(basis, particle)
                if site is not None:
                    diagonal[basis] += self.potential_at_site(site)
        if self._is_sign_controlled:
            half = len(diagonal) // 2
            diagonal[:half] *= -1
        return np.diag(diagonal)

    def to_pauli_strings(self) -> dict[PauliString, float]:
        # The diagonal Pauli coefficients are the normalized Walsh-Hadamard transform of the
        # one-particle diagonal.  Reuse those coefficients for each particle's target qubits.
        coefficients = self._local_diagonal().copy()
        block = 1
        while block < len(coefficients):
            for start in range(0, len(coefficients), 2 * block):
                left = coefficients[start:start + block].copy()
                right = coefficients[start + block:start + 2 * block].copy()
                coefficients[start:start + block] = left + right
                coefficients[start + block:start + 2 * block] = left - right
            block *= 2
        coefficients /= len(coefficients)

        result = {}
        local_width = self.geometry.qubits_per_particle
        for particle in range(self.num_particles):
            targets = self.particle_qubits(particle)
            for mask, coefficient in enumerate(coefficients):
                if coefficient == 0.0:
                    continue
                operators = tuple(
                    (targets[bit], "Z")
                    for bit in range(local_width)
                    if mask & (1 << (local_width - 1 - bit))
                )
                pauli = PauliString.from_sparse(operators, self.total_qubits)
                result[pauli] = result.get(pauli, 0.0) + float(coefficient)
        if self._is_sign_controlled:
            return _sign_control_pauli_strings(result, self.total_qubits)
        return result

    def generate_evolution_operator(
        self,
        t: float,
        hbar: float = 1.0,
        *,
        is_adjoint: bool = False,
        ctrl_values: Tuple[int, ...] = (),
        multi_control_method: str = controls.DEFAULT_MULTI_CONTROL_METHOD,
        controlled_rotation_method: str = controls.DEFAULT_CONTROLLED_ROTATION_METHOD,
        omit_control_phase: bool = False,
    ):
        terms = tuple(
            (pauli.to_dense(), coefficient)
            for pauli, coefficient in self.to_pauli_strings().items()
        )
        # Keep a zero identity term so the evolution still has a well-defined register when the
        # amplitude (and therefore every Pauli coefficient) is zero.
        if not terms:
            terms = (("I" * self.total_qubits, 0.0),)
        return CommutingPauliStringEvolution(
            pauli_terms=terms,
            time=t,
            hbar=hbar,
            is_adjoint=is_adjoint,
            ctrl_values=ctrl_values,
            multi_control_method=multi_control_method,
            controlled_rotation_method=controlled_rotation_method,
            omit_control_phase=omit_control_phase,
        )

    def is_hermitian(self) -> bool:
        return True

    def sign_controlled(self):
        if self._is_sign_controlled:
            raise ValueError("sign_controlled() was called on an already sign-controlled term.")
        return type(self)(
            self.amplitude, self.geometry, self.num_particles, self.total_qubits + 1,
            tuple(qubit + 1 for qubit in self.target_qubits),
            _is_sign_controlled=True,
        )

    def compute_spectral_data(self) -> SpectralData:
        # On each axis the sampled sine values are symmetric about zero.  Find the sample nearest
        # pi/2 without enumerating the lattice, then add the independent axis extrema.  Padded
        # states have value zero and therefore do not enlarge this symmetric interval.
        axis_maxima = []
        for length in self.geometry.side_lengths:
            lower = length // 4
            candidates = {lower, min(lower + 1, length - 1)}
            axis_maxima.append(max(
                math.sin(2 * math.pi * coordinate / length) for coordinate in candidates))
        half_width = self.num_particles * abs(self.amplitude) * sum(axis_maxima)
        return SpectralData.hermitian(midpoint=0.0, half_width=half_width)

    def _stored_spectral_data(self) -> Optional[SpectralData]:
        return self._spectral_data

    def operator_key(self):
        return (self.key_rank, type(self).__name__, self.geometry.side_lengths,
                self.geometry.internal_degrees, self.num_particles,
                self.total_qubits, self.target_qubits, self._is_sign_controlled)

    def combine_with(self, other):
        if other.operator_key() != self.operator_key():
            raise ValueError(f"{self!r} and {other!r} are not like terms.")
        return type(self)(
            self.amplitude + other.amplitude, self.geometry, self.num_particles,
            self.total_qubits, self.target_qubits,
            _is_sign_controlled=self._is_sign_controlled)

    def __eq__(self, other) -> bool:
        return (isinstance(other, OneBodySinePotential)
                and self.operator_key() == other.operator_key()
                and self.amplitude == other.amplitude)

    def __hash__(self) -> int:
        return hash((self.operator_key(), self.amplitude))

    def __str__(self) -> str:
        return f"{self.amplitude:10.3e} one-body sine potential"

    def __repr__(self) -> str:
        return (f"OneBodySinePotential({self.amplitude!r}, {self.geometry!r}, "
                f"{self.num_particles!r}, {self.total_qubits!r}, {self.target_qubits!r}, "
                f"_is_sign_controlled={self._is_sign_controlled!r})")


class TwoBodyPotentialTerm(PotentialTerm):
    """A relative-coordinate potential summed over all unordered particle pairs.

    Subclasses implement ``potential_at_displacement``.  Displacements are spatial only (internal
    degrees are spectators) and use the periodic minimum-image convention in lattice units.
    """

    key_rank = 110
    body_order = 2

    @abstractmethod
    def potential_at_displacement(self, displacement: Tuple[int, ...]) -> float:
        """The pair potential at one validated minimum-image displacement."""
        raise NotImplementedError

    def evaluate(self, positions) -> float:
        positions = self._validate_positions(positions)
        total = 0.0
        for first in range(self.num_particles):
            for second in range(first + 1, self.num_particles):
                displacement = self.relative_displacement(
                    positions[first], positions[second])
                value = self.potential_at_displacement(displacement)
                total += require_real_scalar(
                    f"two-body potential at displacement {displacement!r} for particles "
                    f"{first} and {second}", value)
        return total


class ThreeBodyPotentialTerm(PotentialTerm):
    """A relative-coordinate potential summed over all unordered particle triples.

    Subclasses implement ``potential_at_displacements`` using the minimum-image displacements from
    the first particle in a triple to the second and third.  These two vectors determine all three
    relative positions.  Internal degrees are spectators.
    """

    key_rank = 120
    body_order = 3

    @abstractmethod
    def potential_at_displacements(
        self, displacement_12: Tuple[int, ...], displacement_13: Tuple[int, ...]
    ) -> float:
        """The three-body potential at two validated relative displacements."""
        raise NotImplementedError

    def evaluate(self, positions) -> float:
        positions = self._validate_positions(positions)
        total = 0.0
        for first in range(self.num_particles):
            for second in range(first + 1, self.num_particles):
                displacement_12 = self.relative_displacement(
                    positions[first], positions[second])
                for third in range(second + 1, self.num_particles):
                    displacement_13 = self.relative_displacement(
                        positions[first], positions[third])
                    value = self.potential_at_displacements(
                        displacement_12, displacement_13)
                    total += require_real_scalar(
                        "three-body potential at displacements "
                        f"{displacement_12!r}, {displacement_13!r} for particles "
                        f"{first}, {second}, and {third}", value)
        return total


class RadialTwoBodyPotentialTerm(TwoBodyPotentialTerm):
    r"""Minimum-image lattice Coulomb interaction over all unordered particle pairs.

    In lattice units, a pair at nonzero displacement ``d`` contributes

        ``coupling / sqrt(sum(component**2 for component in d))``.

    Coincident particles contribute ``on_site``.  By default this is ``coupling``, the value at a
    nearest-neighbor separation.  The arithmetic evolution requires power-of-two side lengths;
    its action on padded internal states is unspecified.  The dense and Pauli representations are
    intended only for small-system analysis and retain zero on padded states for convenience.
    """

    @property
    @abstractmethod
    def radial_name(self) -> str:
        """Short name of the radial potential, supplied by a concrete subclass."""
        raise NotImplementedError

    def __init__(self, coupling, geometry, num_particles, total_qubits, target_qubits,
                 on_site=None, with_spectral_data: bool = True, *, precision_bits: int = 24,
                 _is_sign_controlled: bool = False):
        super().__init__(geometry, num_particles, total_qubits, target_qubits)
        if _is_sign_controlled and 0 in self.target_qubits:
            raise ValueError("Qubit 0 must be reserved for sign control.")
        self._coupling = require_real_scalar("Coulomb coupling", coupling)
        self._on_site = require_real_scalar(
            "Coulomb on-site value", self._coupling if on_site is None else on_site)
        self._precision_bits = _positive_integer("precision_bits", precision_bits)
        self._is_sign_controlled = bool(_is_sign_controlled)
        self._spectral_data = self.compute_spectral_data() if with_spectral_data else None
        self._freeze()

    @property
    def coupling(self) -> float:
        return self._coupling

    @property
    def on_site(self) -> float:
        return self._on_site

    @property
    def precision_bits(self) -> int:
        return self._precision_bits

    def potential_at_displacement(self, displacement: Tuple[int, ...]) -> float:
        squared_distance = sum(component * component for component in displacement)
        if squared_distance == 0:
            return self.on_site
        return self.coupling / math.sqrt(squared_distance)

    def _diagonal(self, *, apply_sign_control: bool = True) -> np.ndarray:
        diagonal = np.zeros(1 << self.total_qubits, dtype=float)
        for basis in range(len(diagonal)):
            sites = tuple(
                self._global_site(basis, particle)
                for particle in range(self.num_particles)
            )
            if all(site is not None for site in sites):
                diagonal[basis] = self.evaluate(sites)
        if self._is_sign_controlled and apply_sign_control:
            half = len(diagonal) // 2
            diagonal[:half] *= -1
        return diagonal

    def to_dense_matrix(self):
        if self.total_qubits > 12:
            raise ValueError(
                "Exact dense first-quantized radial potentials are limited to 12 qubits; "
                "use generate_evolution_operator() or resource estimation for larger systems.")
        return np.diag(self._diagonal().astype(complex))

    def to_pauli_strings(self) -> dict[PauliString, float]:
        if self.total_qubits > 12:
            raise ValueError(
                "Exact Pauli expansion of a first-quantized radial potential is limited to 12 "
                "qubits; specify an explicit Trotter step count for larger systems.")
        coefficients = self._diagonal(apply_sign_control=False)
        block = 1
        while block < len(coefficients):
            for start in range(0, len(coefficients), 2 * block):
                left = coefficients[start:start + block].copy()
                right = coefficients[start + block:start + 2 * block].copy()
                coefficients[start:start + block] = left + right
                coefficients[start + block:start + 2 * block] = left - right
            block *= 2
        coefficients /= len(coefficients)

        result = {}
        for mask, coefficient in enumerate(coefficients):
            if coefficient == 0.0:
                continue
            operators = tuple(
                (qubit, "Z")
                for qubit in range(self.total_qubits)
                if mask & (1 << (self.total_qubits - 1 - qubit))
            )
            result[PauliString.from_sparse(operators, self.total_qubits)] = float(coefficient)
        if self._is_sign_controlled:
            return _sign_control_pauli_strings(result, self.total_qubits)
        return result

    def generate_evolution_operator(
        self,
        t: float,
        hbar: float = 1.0,
        *,
        is_adjoint: bool = False,
        ctrl_values: Tuple[int, ...] = (),
        multi_control_method: str = controls.DEFAULT_MULTI_CONTROL_METHOD,
        controlled_rotation_method: str = controls.DEFAULT_CONTROLLED_ROTATION_METHOD,
        omit_control_phase: bool = False,
    ):
        non_power_of_two = [
            length for length in self.geometry.side_lengths if length & (length - 1)]
        if non_power_of_two:
            raise NotImplementedError(
                "Radial two-body evolution currently requires power-of-two side lengths; "
                f"got {self.geometry.side_lengths}.")
        spatial_indices = tuple(tuple(
            qubit for axis in range(len(self.geometry.side_lengths))
            for qubit in self.spatial_axis_qubits(particle, axis)
        ) for particle in range(self.num_particles))
        return RadialPairPotentialEvolution(
            total_qubits=self.total_qubits,
            particle_spatial_indices=spatial_indices,
            axis_widths=self.geometry.spatial_qubits,
            coupling=self.coupling,
            on_site=self.on_site,
            time=require_real_scalar("radial-potential evolution time", t),
            hbar=require_real_scalar("radial-potential evolution hbar", hbar),
            precision_bits=self.precision_bits,
            sign_control_index=0 if self._is_sign_controlled else None,
            is_adjoint=is_adjoint,
            ctrl_values=controls.validate_ctrl_values("RadialPairPotentialEvolution", ctrl_values),
            multi_control_method=multi_control_method,
            controlled_rotation_method=controlled_rotation_method,
            omit_control_phase=omit_control_phase,
        )

    def is_hermitian(self) -> bool:
        return True

    def compute_spectral_data(self) -> SpectralData:
        pair_count = self.num_particles * (self.num_particles - 1) // 2
        pair_values = [self.on_site]
        for displacement in product(*(
            range(-(length // 2), (length - 1) // 2 + 1)
            for length in self.geometry.side_lengths
        )):
            if any(displacement):
                pair_values.append(self.potential_at_displacement(displacement))
        lo = pair_count * min(pair_values)
        hi = pair_count * max(pair_values)
        if self._is_sign_controlled:
            half_width = max(abs(lo), abs(hi))
            return SpectralData.hermitian(
                midpoint=0.0,
                half_width=half_width,
                exact=self.num_particles <= 2,
            )
        # Every pair cannot generally attain an arbitrary extremum simultaneously, so this is an
        # enclosure for three or more particles rather than an exact interval.
        return SpectralData.hermitian(
            midpoint=(hi + lo) / 2,
            half_width=(hi - lo) / 2,
            exact=self.num_particles <= 2,
        )

    def _stored_spectral_data(self) -> Optional[SpectralData]:
        return self._spectral_data

    def sign_controlled(self):
        if self._is_sign_controlled:
            raise ValueError("sign_controlled() was called on an already sign-controlled term.")
        return type(self)(
            self.coupling, self.geometry, self.num_particles, self.total_qubits + 1,
            tuple(qubit + 1 for qubit in self.target_qubits), on_site=self.on_site,
            precision_bits=self.precision_bits,
            _is_sign_controlled=True,
        )

    def operator_key(self):
        return (self.key_rank, type(self).__name__, self.geometry.side_lengths,
                self.geometry.internal_degrees, self.num_particles,
                self.total_qubits, self.target_qubits, self._is_sign_controlled)

    def combine_with(self, other):
        if other.operator_key() != self.operator_key():
            raise ValueError(f"{self!r} and {other!r} are not like terms.")
        return type(self)(
            self.coupling + other.coupling, self.geometry, self.num_particles,
            self.total_qubits, self.target_qubits, on_site=self.on_site + other.on_site,
            precision_bits=max(self.precision_bits, other.precision_bits),
            _is_sign_controlled=self._is_sign_controlled)

    def __eq__(self, other) -> bool:
        return (isinstance(other, type(self))
                and self.operator_key() == other.operator_key()
                and self.coupling == other.coupling
                and self.on_site == other.on_site
                and self.precision_bits == other.precision_bits)

    def __hash__(self) -> int:
        return hash((self.operator_key(), self.coupling, self.on_site, self.precision_bits))

    def __str__(self) -> str:
        return (f"{self.coupling:10.3e} minimum-image {self.radial_name} potential "
                f"(on-site {self.on_site:10.3e})")

    def __repr__(self) -> str:
        return (f"{type(self).__name__}({self.coupling!r}, {self.geometry!r}, "
                f"{self.num_particles!r}, {self.total_qubits!r}, {self.target_qubits!r}, "
                f"on_site={self.on_site!r}, precision_bits={self.precision_bits!r}, "
                f"_is_sign_controlled={self._is_sign_controlled!r})")


class CoulombTerm(RadialTwoBodyPotentialTerm):
    """Arithmetic minimum-image Coulomb interaction over all unordered particle pairs."""

    @property
    def radial_name(self) -> str:
        return "Coulomb"


class KineticTerm(FirstQuantizedTerm):
    """Base class for a first-quantized kinetic-energy term.

    Subclasses define a dispersion relation through ``dispersion_at_momentum``.  A momentum index
    is a tuple with one zero-based integer per spatial axis.  ``evaluate`` sums the one-particle
    dispersion over all particles.  Internal degrees do not enter the momentum tuple.
    """

    key_rank = 200

    def _validate_momentum(self, momentum, particle: int) -> Tuple[int, ...]:
        try:
            momentum = tuple(momentum)
        except TypeError:
            raise TypeError(
                f"Momentum for particle {particle} must be an iterable of indices, not "
                f"{momentum!r}.") from None
        if len(momentum) != len(self.geometry.side_lengths):
            raise ValueError(
                f"Momentum for particle {particle} must have {len(self.geometry.side_lengths)} "
                f"indices, got {len(momentum)}: {momentum!r}.")
        normalized = []
        for axis, (value, length) in enumerate(zip(momentum, self.geometry.side_lengths)):
            if isinstance(value, bool) or not isinstance(value, Integral):
                raise TypeError(
                    f"Momentum index {axis} for particle {particle} must be an integer, not "
                    f"{value!r}.")
            if value < 0 or value >= length:
                raise ValueError(
                    f"Momentum index {axis} for particle {particle} is {value}, outside "
                    f"[0, {length}).")
            normalized.append(int(value))
        return tuple(normalized)

    @abstractmethod
    def dispersion_at_momentum(self, momentum: Tuple[int, ...]) -> float:
        """The energy of one particle at one validated lattice momentum."""
        raise NotImplementedError

    def evaluate(self, momenta) -> float:
        """Sum the dispersion over one momentum tuple per particle."""
        try:
            momenta = tuple(momenta)
        except TypeError:
            raise TypeError(
                f"momenta must be an iterable containing one momentum per particle, not "
                f"{momenta!r}.") from None
        if len(momenta) != self.num_particles:
            raise ValueError(
                f"momenta must contain one momentum for each of {self.num_particles} particles; "
                f"got {len(momenta)}.")
        total = 0.0
        for particle, raw_momentum in enumerate(momenta):
            momentum = self._validate_momentum(raw_momentum, particle)
            total += require_real_scalar(
                f"kinetic dispersion at momentum {momentum!r} for particle {particle}",
                self.dispersion_at_momentum(momentum),
            )
        return total

    @abstractmethod
    def to_dense_matrix(self):
        raise NotImplementedError

    @abstractmethod
    def generate_evolution_operator(
        self,
        t: float,
        hbar: float = 1.0,
        *,
        is_adjoint: bool = False,
        ctrl_values: Tuple[int, ...] = (),
        multi_control_method: str = controls.DEFAULT_MULTI_CONTROL_METHOD,
        controlled_rotation_method: str = controls.DEFAULT_CONTROLLED_ROTATION_METHOD,
        omit_control_phase: bool = False,
    ):
        raise NotImplementedError

    @abstractmethod
    def sign_controlled(self):
        raise NotImplementedError

    @abstractmethod
    def to_pauli_strings(self) -> dict[PauliString, float]:
        raise NotImplementedError

    @abstractmethod
    def is_hermitian(self) -> bool:
        raise NotImplementedError

    @abstractmethod
    def compute_spectral_data(self) -> SpectralData:
        raise NotImplementedError

    @abstractmethod
    def _stored_spectral_data(self) -> Optional[SpectralData]:
        raise NotImplementedError

    @abstractmethod
    def operator_key(self):
        raise NotImplementedError

    @abstractmethod
    def combine_with(self, other):
        raise NotImplementedError

    @abstractmethod
    def __str__(self) -> str:
        raise NotImplementedError

    @abstractmethod
    def __repr__(self) -> str:
        raise NotImplementedError


class DiscreteLaplacianKineticTerm(KineticTerm):
    r"""Periodic nearest-neighbor kinetic energy from the negative discrete Laplacian.

    With lattice shift ``S_d`` and hopping strength ``t_d`` on axis ``d``, the one-particle
    operator and dispersion are

        ``T = sum_d t_d (2 I - S_d - S_d^dagger)``

        ``epsilon(k) = 2 sum_d t_d [1 - cos(2*pi*k_d/L_d)]``.

    ``hopping`` may be one real value, used for every spatial axis, or one value per axis.  The
    operator is diagonal in momentum space, acts as identity on internal degrees, and is summed
    over particles.  Padded binary states outside the physical geometry are assigned zero and are
    decoupled from physical states.

    Exact dense matrices and Pauli decompositions are provided for small-system analysis.  An
    The evolution circuit uses one QFT and one diagonal Pauli expansion per spatial axis.
    """

    def __init__(self, hopping, geometry, num_particles, total_qubits, target_qubits,
                 with_spectral_data: bool = True, *, _is_sign_controlled: bool = False):
        super().__init__(geometry, num_particles, total_qubits, target_qubits)
        if _is_sign_controlled and 0 in self.target_qubits:
            raise ValueError("Qubit 0 must be reserved for sign control.")
        if isinstance(hopping, Number) and not isinstance(hopping, bool):
            hopping = (hopping,) * len(self.geometry.side_lengths)
        else:
            try:
                hopping = tuple(hopping)
            except TypeError:
                raise TypeError(
                    "hopping must be a real number or an iterable with one value per spatial "
                    f"axis, not {hopping!r}.") from None
        if len(hopping) != len(self.geometry.side_lengths):
            raise ValueError(
                f"hopping must contain {len(self.geometry.side_lengths)} values, got "
                f"{len(hopping)}.")
        self._hopping = tuple(
            require_real_scalar(f"hopping strength for axis {axis}", value)
            for axis, value in enumerate(hopping)
        )
        self._is_sign_controlled = bool(_is_sign_controlled)
        self._spectral_data = self.compute_spectral_data() if with_spectral_data else None
        self._freeze()

    @property
    def hopping(self) -> Tuple[float, ...]:
        return self._hopping

    def dispersion_at_momentum(self, momentum: Tuple[int, ...]) -> float:
        return 2 * sum(
            hopping * (1 - math.cos(2 * math.pi * index / length))
            for hopping, index, length in zip(
                self.hopping, momentum, self.geometry.side_lengths)
        )

    def _local_dimensions(self) -> Tuple[int, ...]:
        return self.geometry.side_lengths + tuple(
            dimension for _, dimension in self.geometry.internal_degrees)

    def _local_widths(self) -> Tuple[int, ...]:
        return self.geometry.spatial_qubits + tuple(
            width for _, width in self.geometry.internal_qubits)

    def _decode_local_basis(self, basis: int) -> Optional[Tuple[int, ...]]:
        remaining = self.geometry.qubits_per_particle
        values = []
        for width, dimension in zip(self._local_widths(), self._local_dimensions()):
            remaining -= width
            value = (basis >> remaining) & ((1 << width) - 1) if width else 0
            if value >= dimension:
                return None
            values.append(value)
        return tuple(values)

    def _encode_local_basis(self, values: Tuple[int, ...]) -> int:
        encoded = 0
        for value, width in zip(values, self._local_widths()):
            encoded = (encoded << width) | value
        return encoded

    def _local_matrix(self) -> np.ndarray:
        dimension = 1 << self.geometry.qubits_per_particle
        matrix = np.zeros((dimension, dimension), dtype=complex)
        spatial_dimensions = len(self.geometry.side_lengths)
        for column in range(dimension):
            site = self._decode_local_basis(column)
            if site is None:
                continue
            for axis, hopping in enumerate(self.hopping):
                matrix[column, column] += 2 * hopping
                for displacement in (-1, 1):
                    neighbor = list(site)
                    neighbor[axis] = (
                        neighbor[axis] + displacement) % self.geometry.side_lengths[axis]
                    row = self._encode_local_basis(tuple(neighbor))
                    matrix[row, column] -= hopping
            assert len(site) >= spatial_dimensions
        return matrix

    def _extract_local_basis(self, global_basis: int, particle: int) -> int:
        local_basis = 0
        for qubit in self.particle_qubits(particle):
            local_basis = ((local_basis << 1)
                           | ((global_basis >> (self.total_qubits - 1 - qubit)) & 1))
        return local_basis

    def _replace_local_basis(self, global_basis: int, particle: int, local_basis: int) -> int:
        result = global_basis
        width = self.geometry.qubits_per_particle
        for offset, qubit in enumerate(self.particle_qubits(particle)):
            bit = (local_basis >> (width - 1 - offset)) & 1
            mask = 1 << (self.total_qubits - 1 - qubit)
            result = (result | mask) if bit else (result & ~mask)
        return result

    def to_dense_matrix(self):
        local = self._local_matrix()
        dimension = 1 << self.total_qubits
        matrix = np.zeros((dimension, dimension), dtype=complex)
        for column in range(dimension):
            for particle in range(self.num_particles):
                local_column = self._extract_local_basis(column, particle)
                rows = np.flatnonzero(local[:, local_column])
                for local_row in rows:
                    row = self._replace_local_basis(column, particle, int(local_row))
                    matrix[row, column] += local[local_row, local_column]
        if self._is_sign_controlled:
            half = dimension // 2
            matrix[:half, :half] *= -1
        return matrix

    def _position_pauli_strings(self) -> dict[PauliString, float]:
        local = self._local_matrix()
        local_width = self.geometry.qubits_per_particle
        paulis = {
            "I": np.eye(2, dtype=complex),
            "X": np.array([[0, 1], [1, 0]], dtype=complex),
            "Y": np.array([[0, -1j], [1j, 0]], dtype=complex),
            "Z": np.array([[1, 0], [0, -1]], dtype=complex),
        }
        local_terms = []
        for symbols in product("IXYZ", repeat=local_width):
            pauli_matrix = np.eye(1, dtype=complex)
            for symbol in symbols:
                pauli_matrix = np.kron(pauli_matrix, paulis[symbol])
            coefficient = np.trace(pauli_matrix @ local) / (1 << local_width)
            coefficient = require_real_scalar(
                f"Pauli coefficient of {''.join(symbols)}", coefficient)
            if coefficient != 0.0:
                local_terms.append((symbols, coefficient))

        result = {}
        for particle in range(self.num_particles):
            targets = self.particle_qubits(particle)
            for symbols, coefficient in local_terms:
                operators = tuple(
                    (qubit, symbol)
                    for qubit, symbol in zip(targets, symbols)
                    if symbol != "I"
                )
                pauli = PauliString.from_sparse(operators, self.total_qubits)
                result[pauli] = result.get(pauli, 0.0) + coefficient
        return result

    def to_pauli_strings(self) -> dict[PauliString, float]:
        result = self._position_pauli_strings()
        if self._is_sign_controlled:
            return _sign_control_pauli_strings(result, self.total_qubits)
        return result

    def _momentum_pauli_strings(self) -> dict[PauliString, float]:
        """The dispersion as per-axis diagonal Pauli sums in the momentum basis.

        The dispersion is separable, so expanding an entire particle register would need
        ``2**qubits_per_particle`` coefficients and would unnecessarily inspect internal
        degrees.  Expanding each axis independently instead needs only
        ``sum(2**axis_width)`` coefficients.  How this circuit acts on padded internal states is
        deliberately unspecified; internal qubits are spectators.
        """
        result = {}
        for particle in range(self.num_particles):
            for axis, (length, width, hopping) in enumerate(zip(
                    self.geometry.side_lengths, self.geometry.spatial_qubits, self.hopping)):
                coefficients = np.array([
                    2 * hopping * (1 - math.cos(2 * math.pi * index / length))
                    for index in range(1 << width)
                ], dtype=float)
                block = 1
                while block < len(coefficients):
                    for start in range(0, len(coefficients), 2 * block):
                        left = coefficients[start:start + block].copy()
                        right = coefficients[start + block:start + 2 * block].copy()
                        coefficients[start:start + block] = left + right
                        coefficients[start + block:start + 2 * block] = left - right
                    block *= 2
                coefficients /= len(coefficients)

                targets = self.spatial_axis_qubits(particle, axis)
                for mask, coefficient in enumerate(coefficients):
                    if coefficient == 0.0:
                        continue
                    operators = tuple(
                        (targets[bit], "Z")
                        for bit in range(width)
                        if mask & (1 << (width - 1 - bit))
                    )
                    pauli = PauliString.from_sparse(operators, self.total_qubits)
                    result[pauli] = result.get(pauli, 0.0) + float(coefficient)
        if self._is_sign_controlled:
            return _sign_control_pauli_strings(result, self.total_qubits)
        return result

    def generate_evolution_operator(
        self,
        t: float,
        hbar: float = 1.0,
        *,
        is_adjoint: bool = False,
        ctrl_values: Tuple[int, ...] = (),
        multi_control_method: str = controls.DEFAULT_MULTI_CONTROL_METHOD,
        controlled_rotation_method: str = controls.DEFAULT_CONTROLLED_ROTATION_METHOD,
        omit_control_phase: bool = False,
    ):
        non_power_of_two = [
            length for length in self.geometry.side_lengths
            if length & (length - 1)
        ]
        if non_power_of_two:
            raise NotImplementedError(
                "DiscreteLaplacianKineticTerm evolution currently requires power-of-two side "
                f"lengths; got {self.geometry.side_lengths}.")
        return DiscreteLaplacianEvolution(
            term=self,
            time=require_real_scalar("kinetic evolution time", t),
            hbar=require_real_scalar("kinetic evolution hbar", hbar),
            is_adjoint=is_adjoint,
            ctrl_values=controls.validate_ctrl_values(
                "DiscreteLaplacianEvolution", ctrl_values),
            multi_control_method=multi_control_method,
            controlled_rotation_method=controlled_rotation_method,
            omit_control_phase=omit_control_phase,
        )

    def is_hermitian(self) -> bool:
        return True

    def sign_controlled(self):
        if self._is_sign_controlled:
            raise ValueError("sign_controlled() was called on an already sign-controlled term.")
        return type(self)(
            self.hopping, self.geometry, self.num_particles, self.total_qubits + 1,
            tuple(qubit + 1 for qubit in self.target_qubits),
            _is_sign_controlled=True,
        )

    def compute_spectral_data(self) -> SpectralData:
        lo = hi = 0.0
        for hopping, length in zip(self.hopping, self.geometry.side_lengths):
            max_factor = 2 * (1 - min(
                math.cos(2 * math.pi * index / length)
                for index in {length // 2, (length - 1) // 2}
            ))
            endpoint = hopping * max_factor
            lo += min(0.0, endpoint)
            hi += max(0.0, endpoint)
        # A many-particle sum has independent extrema for each particle.  Zero-valued padded
        # sectors are already included because every per-axis interval includes zero.
        lo *= self.num_particles
        hi *= self.num_particles
        if self._is_sign_controlled:
            return SpectralData.hermitian(
                midpoint=0.0, half_width=max(abs(lo), abs(hi)))
        return SpectralData.hermitian(midpoint=(hi + lo) / 2, half_width=(hi - lo) / 2)

    def _stored_spectral_data(self) -> Optional[SpectralData]:
        return self._spectral_data

    def operator_key(self):
        return (self.key_rank, type(self).__name__, self.geometry.side_lengths,
                self.geometry.internal_degrees, self.num_particles,
                self.total_qubits, self.target_qubits, self._is_sign_controlled)

    def combine_with(self, other):
        if other.operator_key() != self.operator_key():
            raise ValueError(f"{self!r} and {other!r} are not like terms.")
        return type(self)(
            tuple(left + right for left, right in zip(self.hopping, other.hopping)),
            self.geometry, self.num_particles, self.total_qubits, self.target_qubits,
            _is_sign_controlled=self._is_sign_controlled,
        )

    def __eq__(self, other) -> bool:
        return (isinstance(other, DiscreteLaplacianKineticTerm)
                and self.operator_key() == other.operator_key()
                and self.hopping == other.hopping)

    def __hash__(self) -> int:
        return hash((self.operator_key(), self.hopping))

    def __str__(self) -> str:
        return f"discrete-Laplacian kinetic term with hopping {self.hopping}"

    def __repr__(self) -> str:
        return (f"DiscreteLaplacianKineticTerm({self.hopping!r}, {self.geometry!r}, "
                f"{self.num_particles!r}, {self.total_qubits!r}, {self.target_qubits!r}, "
                f"_is_sign_controlled={self._is_sign_controlled!r})")


@attrs.frozen
class DiscreteLaplacianEvolution(Bloq):
    """Split-operator evolution: spatial QFTs, diagonal dispersion, then inverse QFTs."""

    term: DiscreteLaplacianKineticTerm
    time: float
    hbar: float = 1.0
    is_adjoint: bool = False
    ctrl_values: Tuple[int, ...] = ()
    multi_control_method: str = controls.DEFAULT_MULTI_CONTROL_METHOD
    controlled_rotation_method: str = controls.DEFAULT_CONTROLLED_ROTATION_METHOD
    omit_control_phase: bool = False

    @property
    def control_phase(self) -> float:
        """The diagonal momentum evolution's phase on an active control branch."""
        return self._diagonal_evolution().control_phase

    @property
    def signature(self) -> Signature:
        return Signature(controls.ctrl_registers(self.ctrl_values) + [
            Register("q", QBit(), shape=(self.term.total_qubits,), side=Side.THRU)
        ])

    def _diagonal_evolution(self) -> CommutingPauliStringEvolution:
        terms = tuple(
            (pauli.to_dense(), coefficient)
            for pauli, coefficient in self.term._momentum_pauli_strings().items()
        )
        if not terms:
            terms = (("I" * self.term.total_qubits, 0.0),)
        return CommutingPauliStringEvolution(
            pauli_terms=terms,
            time=self.time,
            hbar=self.hbar,
            is_adjoint=self.is_adjoint,
            ctrl_values=self.ctrl_values,
            multi_control_method=self.multi_control_method,
            controlled_rotation_method=self.controlled_rotation_method,
            omit_control_phase=self.omit_control_phase,
        )

    def build_composite_bloq(self, bb: BloqBuilder, **soqs: SoquetT):
        q = soqs["q"]
        for particle in range(self.term.num_particles):
            for axis, width in enumerate(self.term.geometry.spatial_qubits):
                indices = self.term.spatial_axis_qubits(particle, axis)
                axis_q = bb.join(np.asarray([q[index] for index in indices]))
                axis_q = bb.add(QFTTextBook(width), q=axis_q)
                split = bb.split(axis_q)
                for index, soquet in zip(indices, split):
                    q[index] = soquet

        diagonal_args = {"q": q}
        if self.ctrl_values:
            diagonal_args["ctrl"] = soqs["ctrl"]
        diagonal_out = bb.add_d(self._diagonal_evolution(), **diagonal_args)
        q = diagonal_out["q"]

        for particle in reversed(range(self.term.num_particles)):
            for axis in reversed(range(len(self.term.geometry.spatial_qubits))):
                width = self.term.geometry.spatial_qubits[axis]
                indices = self.term.spatial_axis_qubits(particle, axis)
                axis_q = bb.join(np.asarray([q[index] for index in indices]))
                axis_q = bb.add(QFTTextBook(width).adjoint(), q=axis_q)
                split = bb.split(axis_q)
                for index, soquet in zip(indices, split):
                    q[index] = soquet

        result = {"q": q}
        if self.ctrl_values:
            result["ctrl"] = diagonal_out["ctrl"]
        return result
