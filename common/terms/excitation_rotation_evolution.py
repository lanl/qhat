"""
Excitation Rotation Time Evolution Bloq

This module implements a Qualtran Bloq for time evolution under a Hermitian binomial
B(g) = g T + conj(g) T^+, with one qubit per orbital and the qubit value as the occupation:
    U = exp(-i * B(g) * t / ℏ)

T = n_occupied a+_create ... a_annihilate ... links two active patterns (source and destination)
for each spectator configuration, so U rotates only inside those two-dimensional blocks and leaves
every other state alone.  The Jordan-Wigner sign and the circuit layout come from
`jordan_wigner_transfer`.
"""

from collections import Counter
from functools import cached_property
from typing import TYPE_CHECKING, Dict, Set, Tuple

import attrs
import numpy as np

from numpy.typing import NDArray
from qualtran import Bloq, BloqBuilder, QBit, Register, Side, Signature, Soquet, SoquetT
from qualtran.bloqs.basic_gates import CNOT, Hadamard, Rz

from qhat.common import controls
from qhat.common.hermiticity import require_real_scalar
from qhat.common.terms.fermionic_term import validate_amplitude, validate_num_qubits, validate_transfer
from qhat.common.terms.jordan_wigner_transfer import JordanWignerTransfer, jordan_wigner_transfer

if TYPE_CHECKING:
    import quimb.tensor as qtn
    from qualtran.resource_counting import BloqCountT, SympySymbolAllocator


@attrs.frozen
class ExcitationRotationEvolution(Bloq):
    """Time evolution operator for the Hermitian binomial g T + conj(g) T^+ of a particle transfer.

    Implements the unitary operator:
        U = exp(-i * B(g) * time / hbar) = I + (cos(|g| tau) - 1) Pi - i sin(|g| tau) B(g) / |g|,
    with tau = time / hbar and Pi the projector onto the two active patterns (for the allowed
    spectators).  The qubits are the register `q`, in orbital order: orbital 0 is the first (most
    significant) qubit of the matrix.  No ancilla is allocated; the controlled rotation borrows
    the qubits that are not active or occupied as dirty ancillas.

    Circuit (with the layout of `jordan_wigner_transfer`): a Z conjugation of the pivot, controlled
    on the parity orbitals, flips the sign of the rotation axis; CNOTs from the pivot make the two
    patterns differ only on the pivot; the pivot is rotated about the equatorial axis
    (cos arg g, sin arg g, 0) by 2 |g| tau, controlled on the other active orbitals matching
    `enabled_pattern` and on `occupied` being filled; then the fan-out and the conjugation are undone.

    Attributes:
        num_qubits: Number of orbitals (qubits), spectators included.
        create: Strictly increasing orbitals that are empty in the source, filled in the destination.
        annihilate: Strictly increasing orbitals that are filled in the source.  `create` must sort
            before `annihilate` as tuples (canonical orientation).
        occupied: Strictly increasing spectator orbitals that must be filled for T to act.
        coefficient: Nonzero complex amplitude g.
        time: Evolution time parameter.
        hbar: Reduced Planck constant (default 1.0 for natural units).
        is_adjoint: If True, the operator is U^dagger (the rotation has the opposite sign).
            `adjoint()` flips it; `time` is left as given.

    Example:
        On 3 orbitals, `create=(0,), annihilate=(2,), occupied=(1,)` with g = 0.7 + 0.2j rotates
        |0 1 1> and |1 1 0> into each other (with a sign) and leaves the other six basis states
        alone.
    """

    num_qubits: int
    create: Tuple[int, ...]
    annihilate: Tuple[int, ...]
    occupied: Tuple[int, ...]
    coefficient: complex
    time: float
    hbar: float = 1.0
    is_adjoint: bool = False

    def __attrs_post_init__(self):
        """Validate the transfer and store coefficient, time and hbar."""
        num_qubits = validate_num_qubits(self.num_qubits)
        create, annihilate, occupied = validate_transfer(
            num_qubits, self.create, self.annihilate, self.occupied)
        object.__setattr__(self, "num_qubits", num_qubits)
        object.__setattr__(self, "create", create)
        object.__setattr__(self, "annihilate", annihilate)
        object.__setattr__(self, "occupied", occupied)
        object.__setattr__(self, "coefficient", validate_amplitude(
            "ExcitationRotationEvolution coefficient", self.coefficient))
        for name in ("time", "hbar"):
            value = require_real_scalar(f"ExcitationRotationEvolution {name}", getattr(self, name))
            object.__setattr__(self, name, value)

    @cached_property
    def signature(self) -> Signature:
        """One qubit per orbital."""
        return Signature([Register('q', QBit(), shape=(self.num_qubits,), side=Side.THRU)])

    @cached_property
    def control_phase(self) -> float:
        """The phase a parent bloq would apply once for this term: 0.0, since the rotation is
        exact without one (B(g) has no identity part)."""
        return 0.0

    @cached_property
    def layout(self) -> JordanWignerTransfer:
        """Pivot, fan-out, enabled pattern and signs of the transfer."""
        return jordan_wigner_transfer(
            self.num_qubits, self.create, self.annihilate, self.occupied)

    @cached_property
    def rotation_angle(self) -> float:
        """Angle alpha of the rotation Rx(alpha) on the pivot: 2 |g| tau times the constant sign,
        negated for the adjoint.  E.g. |g| = 0.5, tau = 0.3 gives 0.3 (or -0.3 if the constant
        sign is -1)."""
        sign = -1.0 if self.is_adjoint else 1.0
        return (sign * self.layout.constant_sign * 2.0 * abs(self.coefficient) * self.time
                / self.hbar)

    @cached_property
    def _axis_angle(self) -> float:
        """arg g: the angle from X to the rotation axis in the XY plane."""
        return float(np.angle(self.coefficient))

    @cached_property
    def _controls(self) -> Tuple[Tuple[int, ...], Tuple[int, ...]]:
        """The orbitals controlling the rotation and the value that enables each: the other active
        orbitals (`enabled_pattern`) and the filled spectators (1)."""
        layout = self.layout
        orbitals = layout.fan_out + layout.occupied
        values = layout.enabled_pattern + (1,) * len(layout.occupied)
        return orbitals, values

    @cached_property
    def _dirty(self) -> Tuple[int, ...]:
        """The orbitals that are neither the pivot nor a control: borrowed by the rotation."""
        used = {self.layout.pivot, *self._controls[0]}
        return tuple(p for p in range(self.num_qubits) if p not in used)

    def _compute_unitary_matrix(self) -> np.ndarray:
        """The block formula, state by state: for each enabled state with the pivot empty (in the
        fan-out frame) a 2 x 2 block cos(|g| tau) I - i sin(|g| tau) s (cos(arg g) X + sin(arg g) Y)
        with the transfer's sign s, then the fan-out permutation on both sides."""
        n = self.num_qubits
        layout = self.layout
        g = self.coefficient
        phase = abs(self.coefficient) * self.time / self.hbar * (-1.0 if self.is_adjoint else 1.0)
        orbitals, values = self._controls
        # Orbital p is bit (n - 1 - p) of the state index, so that orbital 0 is leftmost.
        bit = lambda index, p: index >> (n - 1 - p) & 1
        frame = np.eye(2 ** n, dtype=complex)
        for index in range(2 ** n):
            if bit(index, layout.pivot) or any(bit(index, p) != v for p, v in zip(orbitals, values)):
                continue
            partner = index | 1 << (n - 1 - layout.pivot)
            s = layout.sign([bit(index, p) for p in range(n)])
            axis = s * g / abs(g)
            frame[index, index] = frame[partner, partner] = np.cos(phase)
            frame[partner, index] = -1j * np.sin(phase) * axis
            frame[index, partner] = -1j * np.sin(phase) * np.conj(axis)
        fan_out = np.zeros((2 ** n,) * 2)
        for index in range(2 ** n):
            image = index
            if bit(index, layout.pivot):
                for p in layout.fan_out:
                    image ^= 1 << (n - 1 - p)
            fan_out[image, index] = 1.0
        return fan_out @ frame @ fan_out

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

    def _add_parity_conjugation(self, bb: BloqBuilder, q: NDArray[Soquet]) -> None:
        """Conjugate the pivot by Z for each filled `parity` orbital (a CZ each), written as a
        Hadamard pair around CNOTs from the parity orbitals; flips the sign of the rotation axis."""
        layout = self.layout
        if not layout.parity:
            return
        q[layout.pivot] = bb.add(Hadamard(), q=q[layout.pivot])
        for p in layout.parity:
            q[p], q[layout.pivot] = bb.add(CNOT(), ctrl=q[p], target=q[layout.pivot])
        q[layout.pivot] = bb.add(Hadamard(), q=q[layout.pivot])

    def _add_fan_out(self, bb: BloqBuilder, q: NDArray[Soquet]) -> None:
        """CNOT from the pivot onto each other active orbital (its own inverse)."""
        layout = self.layout
        for p in layout.fan_out:
            q[layout.pivot], q[p] = bb.add(CNOT(), ctrl=q[layout.pivot], target=q[p])

    def build_composite_bloq(self, bb: BloqBuilder, q: NDArray[Soquet]) -> Dict[str, SoquetT]:
        """Decompose exactly into rotations, Hadamards and CNOTs on the qubits.

        On the pivot the equatorial rotation is Rz(arg g) Rx(alpha) Rz(-arg g); only the Rx needs
        the controls, since the two Rz cancel on the rest.  Rx(alpha) is H Rz(alpha) H.
        """
        q = np.array(q)
        pivot = self.layout.pivot
        orbitals, values = self._controls
        self._add_parity_conjugation(bb, q)
        self._add_fan_out(bb, q)
        q[pivot] = bb.add(Rz(-self._axis_angle), q=q[pivot])
        q[pivot] = bb.add(Hadamard(), q=q[pivot])
        target, ctrl, dirty = controls.add_direct_controlled_rz(
            bb, self.rotation_angle, q[pivot], [q[p] for p in orbitals], values,
            [q[p] for p in self._dirty])
        q[pivot] = target
        for p, soq in zip(orbitals, ctrl):
            q[p] = soq
        for p, soq in zip(self._dirty, dirty):
            q[p] = soq
        q[pivot] = bb.add(Hadamard(), q=q[pivot])
        q[pivot] = bb.add(Rz(self._axis_angle), q=q[pivot])
        self._add_fan_out(bb, q)
        self._add_parity_conjugation(bb, q)
        return {'q': q}

    def build_call_graph(self, ssa: 'SympySymbolAllocator') -> Set['BloqCountT']:
        """The decomposition's gates and their counts, without building the decomposition."""
        layout = self.layout
        counts = Counter()
        if layout.parity:
            counts[Hadamard()] += 2
            counts[CNOT()] += len(layout.parity)
        counts[CNOT()] += 2 * len(layout.fan_out)
        counts[Rz(-self._axis_angle)] += 1
        counts[Rz(self._axis_angle)] += 1
        counts[Hadamard()] += 2
        if layout.parity:
            counts[CNOT()] += len(layout.parity)
            counts[Hadamard()] += 2
        counts += controls.direct_controlled_rz_call_graph(
            self.rotation_angle, self._controls[1], len(self._dirty))
        return set(counts.items())

    def adjoint(self) -> 'ExcitationRotationEvolution':
        """Return U^dagger as an ExcitationRotationEvolution (flips `is_adjoint`)."""
        return attrs.evolve(self, is_adjoint=not self.is_adjoint)

    def __str__(self) -> str:
        text = (f"exp(-i * B({self.coefficient:.3e}) create {self.create} annihilate "
                f"{self.annihilate} occupied {self.occupied} * {self.time} / {self.hbar})")
        return f"[{text}]†" if self.is_adjoint else text

    def __repr__(self) -> str:
        adjoint = ", is_adjoint=True" if self.is_adjoint else ""
        return (f"ExcitationRotationEvolution(num_qubits={self.num_qubits}, create={self.create}, "
                f"annihilate={self.annihilate}, occupied={self.occupied}, "
                f"coefficient={self.coefficient}, time={self.time}, hbar={self.hbar}{adjoint})")
