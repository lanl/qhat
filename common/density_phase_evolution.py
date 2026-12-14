"""
Density Phase Time Evolution Bloq

This module implements a Qualtran Bloq for time evolution under a product of orbital occupation
numbers (a "density" term), with one qubit per orbital and the qubit value as the occupation:
    U = exp(-i * coefficient * n_a n_b ... * t / ℏ)

U multiplies a basis state by exp(-i * coefficient * t / ℏ) when every orbital in `occupied` is
filled, and leaves every other state alone.  Orbitals that are not listed are spectators.
"""

from collections import Counter
from functools import cached_property
from numbers import Integral
from typing import TYPE_CHECKING, Dict, Set, Tuple

import attrs
import numpy as np

from numpy.typing import NDArray
from qualtran import Bloq, BloqBuilder, QBit, Register, Side, Signature, Soquet, SoquetT

from qhat.common import controls
from qhat.common.hermiticity import require_real_scalar

if TYPE_CHECKING:
    import quimb.tensor as qtn
    from qualtran.resource_counting import BloqCountT, SympySymbolAllocator


@attrs.frozen
class DensityPhaseEvolution(Bloq):
    """Time evolution operator for c * n_a n_b ... (a product of occupation numbers).

    Implements the unitary operator:
        U = exp(-i * coefficient * N * time / hbar),   N = product of n_p over `occupied`

    The qubits are the register `q`, in orbital order: orbital 0 is the first (most significant)
    qubit of the matrix.  No ancilla is allocated; the phase borrows the spectator qubits as dirty
    ancillas when it can (see `controls.add_controlled_phase`).

    Attributes:
        num_qubits: Number of orbitals (qubits), spectators included.
        occupied: Strictly increasing orbital labels that must all be filled, e.g. (0, 2).
            Nonempty (an empty product is the identity term, a global phase).
        coefficient: Real coefficient c.
        time: Evolution time parameter.
        hbar: Reduced Planck constant (default 1.0 for natural units).
        is_adjoint: If True, the operator is U^dagger (the phase has the opposite sign). `adjoint()`
            flips it; `time` is left as given.

    Example:
        On 3 orbitals, `occupied=(0, 2)` with coefficient 0.7 and time 0.3 multiplies |1x1> by
        exp(-i * 0.21) for x = 0 and x = 1, and leaves the other six basis states alone.
    """

    num_qubits: int
    occupied: Tuple[int, ...]
    coefficient: float
    time: float
    hbar: float = 1.0
    is_adjoint: bool = False

    def __attrs_post_init__(self):
        """Validate the orbitals and store coefficient, time and hbar as floats."""
        if isinstance(self.num_qubits, bool) or not isinstance(self.num_qubits, Integral):
            raise TypeError(f"DensityPhaseEvolution num_qubits must be an integer, "
                            f"not {self.num_qubits!r}.")
        if self.num_qubits < 1:
            raise ValueError(f"DensityPhaseEvolution num_qubits must be positive, "
                             f"not {self.num_qubits!r}.")
        object.__setattr__(self, "num_qubits", int(self.num_qubits))
        if not isinstance(self.occupied, tuple):
            raise TypeError(f"DensityPhaseEvolution occupied must be a tuple of orbital labels, "
                            f"not {self.occupied!r}.")
        for label in self.occupied:
            if isinstance(label, bool) or not isinstance(label, Integral):
                raise TypeError(f"DensityPhaseEvolution occupied must contain integers, "
                                f"got {label!r}.")
            if not 0 <= label < self.num_qubits:
                raise ValueError(f"DensityPhaseEvolution occupied label {label} is outside "
                                 f"range({self.num_qubits}).")
        occupied = tuple(int(label) for label in self.occupied)
        if not occupied or any(a >= b for a, b in zip(occupied, occupied[1:])):
            raise ValueError(f"DensityPhaseEvolution occupied must be nonempty and strictly "
                             f"increasing, got {occupied}.")
        object.__setattr__(self, "occupied", occupied)
        for name in ("coefficient", "time", "hbar"):
            value = require_real_scalar(f"DensityPhaseEvolution {name}", getattr(self, name))
            object.__setattr__(self, name, value)

    @cached_property
    def signature(self) -> Signature:
        """One qubit per orbital."""
        return Signature([Register('q', QBit(), shape=(self.num_qubits,), side=Side.THRU)])

    @cached_property
    def control_phase(self) -> float:
        """Angle phi of the phase exp(-i phi) on the filled pattern: c * t / hbar, negated for the
        adjoint."""
        sign = -1.0 if self.is_adjoint else 1.0
        return sign * self.coefficient * self.time / self.hbar

    @cached_property
    def _spectators(self) -> Tuple[int, ...]:
        return tuple(i for i in range(self.num_qubits) if i not in self.occupied)

    def _compute_unitary_matrix(self) -> np.ndarray:
        """The diagonal unitary: exp(-i phi) where every occupied orbital's qubit is 1."""
        diagonal = np.ones(2 ** self.num_qubits, dtype=complex)
        for index in range(len(diagonal)):
            # Orbital p is bit (num_qubits - 1 - p) of the index, so that orbital 0 is leftmost.
            if all(index >> (self.num_qubits - 1 - p) & 1 for p in self.occupied):
                diagonal[index] = np.exp(-1j * self.control_phase)
        return np.diag(diagonal)

    def add_my_tensors(
        self,
        tn: 'qtn.TensorNetwork',
        tag: object,
        *,
        incoming: Dict[str, 'SoquetT'],
        outgoing: Dict[str, 'SoquetT'],
    ):
        """Add tensors representing this bloq to the tensor network."""
        import quimb.tensor as qtn

        unitary = self._compute_unitary_matrix()
        import_idx = [incoming['q'][i] for i in range(self.num_qubits)]
        export_idx = [outgoing['q'][i] for i in range(self.num_qubits)]
        tn.add(
            qtn.Tensor(
                data=unitary.reshape([2] * (2 * self.num_qubits)),
                inds=tuple(export_idx + import_idx),
                tags=[self.pretty_name(), tag],
            )
        )

    def build_composite_bloq(self, bb: BloqBuilder, q: NDArray[Soquet]) -> Dict[str, SoquetT]:
        """Decompose exactly (global phase included) into rotations and CNOTs on the qubits.

        The phase exp(-i phi) on "every occupied qubit is 1" is `controls.add_controlled_phase`
        with the occupied qubits as the controls; the spectators are lent to it as dirty ancillas.
        """
        q = np.array(q)
        ctrl, dirty = controls.add_controlled_phase(
            bb, self.control_phase, [q[i] for i in self.occupied], (1,) * len(self.occupied),
            [q[i] for i in self._spectators])
        for i, soq in zip(self.occupied, ctrl):
            q[i] = soq
        for i, soq in zip(self._spectators, dirty):
            q[i] = soq
        return {'q': q}

    def build_call_graph(self, ssa: 'SympySymbolAllocator') -> Set['BloqCountT']:
        """The decomposition's gates and their counts, without building the decomposition."""
        counts = controls.controlled_phase_call_graph(
            self.control_phase, (1,) * len(self.occupied), len(self._spectators))
        return set(Counter(counts).items())

    def adjoint(self) -> 'DensityPhaseEvolution':
        """Return U^dagger as a DensityPhaseEvolution (flips `is_adjoint`; `time` is unchanged)."""
        return attrs.evolve(self, is_adjoint=not self.is_adjoint)

    def __str__(self) -> str:
        density = " ".join(f"n_{p}" for p in self.occupied)
        text = f"exp(-i * {self.coefficient} * {density} * {self.time} / {self.hbar})"
        return f"[{text}]†" if self.is_adjoint else text

    def __repr__(self) -> str:
        adjoint = ", is_adjoint=True" if self.is_adjoint else ""
        return (f"DensityPhaseEvolution(num_qubits={self.num_qubits}, occupied={self.occupied}, "
                f"coefficient={self.coefficient}, time={self.time}, hbar={self.hbar}{adjoint})")
