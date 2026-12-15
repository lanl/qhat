"""
Excitation Rotation Time Evolution Bloq

This module implements a Qualtran Bloq for time evolution under a Hermitian binomial
B(g) = g T + conj(g) T^+, with one qubit per orbital and the qubit value as the occupation:
    U = exp(-i * B(g) * t / ℏ)

T = n_occupied a+_create ... a_annihilate ... links two active patterns (source and destination)
for each spectator configuration, so U rotates only inside those two-dimensional blocks and leaves
every other state alone.  The Jordan-Wigner sign and the circuit layout come from
`jordan_wigner_transfer`.  The bloq can also be controlled (`ctrl_values`) and sign-controlled
(`num_sign_controls`, for the sign-controlled QPE of `BaseTerm.sign_controlled`).
"""

import numbers
from collections import Counter
from functools import cached_property
from typing import TYPE_CHECKING, Dict, Optional, Set, Tuple

import attrs
import numpy as np

from numpy.typing import NDArray
from qualtran import Bloq, BloqBuilder, CtrlSpec, QBit, Register, Side, Signature, Soquet, SoquetT
from qualtran.bloqs.basic_gates import CNOT, Hadamard, Rz
from qualtran.resource_counting import QubitCount

from qhat.common import controls
from qhat.common.hermiticity import require_real_scalar
from qhat.common.terms.fermionic_term import validate_amplitude, validate_num_qubits, validate_transfer
from qhat.common.terms.jordan_wigner_transfer import JordanWignerTransfer, jordan_wigner_transfer

if TYPE_CHECKING:
    import quimb.tensor as qtn
    from qualtran import AddControlledT
    from qualtran.resource_counting import BloqCountT, CostKey, SympySymbolAllocator


@attrs.frozen
class ExcitationRotationEvolution(Bloq):
    """Time evolution operator for the Hermitian binomial g T + conj(g) T^+ of a particle transfer.

    Implements the unitary operator:
        U = exp(-i * B(g) * time / hbar) = I + (cos(|g| tau) - 1) Pi - i sin(|g| tau) B(g) / |g|,
    with tau = time / hbar and Pi the projector onto the two active patterns (for the allowed
    spectators).  The qubits are the register `q`, in orbital order: orbital 0 is the first (most
    significant) qubit of the matrix.  No ancilla is allocated (except the AND ancillas of 2 or
    more controls with the "ancilla" method); the controlled rotation borrows the qubits that are
    not active or occupied as dirty ancillas.

    Circuit (with the layout of `jordan_wigner_transfer`): a Z conjugation of the pivot, controlled
    on the parity orbitals, flips the sign of the rotation axis; CNOTs from the pivot make the two
    patterns differ only on the pivot; the pivot is rotated about the equatorial axis
    (cos arg g, sin arg g, 0) by 2 |g| tau, controlled on the other active orbitals matching
    `enabled_pattern` and on `occupied` being filled; then the fan-out and the conjugation are undone.

    Under control, the controls join the rotation's controls, so it is exact and leaves no phase
    on the control.  With `num_sign_controls` = k, the register `q` starts with k sign qubits and
    the generator is (-1)^k Z_0 ... Z_{k-1} (x) B(g): a CNOT from each sign qubit onto the pivot,
    before and after the rotation, turns Z on the pivot into the parity, and the rotation angle
    gets the factor (-1)^k.  For k = 1 that is V^dagger on sign qubit |0> and V on |1>.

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
        ctrl_values: Controls, as in `PauliStringEvolution`: one entry per control qubit, 1 or 0;
            the `ctrl` register, before `q`.  `.controlled()` prepends one.
        multi_control_method: How 2 or more controls are built, "ancilla" (default) or "direct";
            see `common/controls.py`.
        controlled_rotation_method: Only "textbook" (the default) under control; "ancilla" raises
            (see `controls.reject_rotation_ancilla`).  Ignored without controls.
        num_sign_controls: Number of sign qubits at the start of `q` (default 0), e.g. 1 for
            `SignControlledFermionicTerm`.  The orbitals follow them.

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
    ctrl_values: Tuple[int, ...] = ()
    multi_control_method: str = controls.DEFAULT_MULTI_CONTROL_METHOD
    controlled_rotation_method: str = controls.DEFAULT_CONTROLLED_ROTATION_METHOD
    num_sign_controls: int = 0

    def __attrs_post_init__(self):
        """Validate the transfer and controls, and store coefficient, time and hbar."""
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
        owner = "ExcitationRotationEvolution"
        object.__setattr__(self, "ctrl_values",
                           controls.validate_ctrl_values(owner, self.ctrl_values))
        controls.validate_multi_control_method(owner, self.multi_control_method)
        controls.validate_controlled_rotation_method(
            owner, self.controlled_rotation_method, self.ctrl_values, self.multi_control_method)
        controls.reject_rotation_ancilla(owner, self.ctrl_values, self.controlled_rotation_method)
        object.__setattr__(self, "num_sign_controls",
                           controls.validate_num_sign_controls(owner, self.num_sign_controls))

    @cached_property
    def register_width(self) -> int:
        """Qubits in `q`: the sign qubits, then the orbitals."""
        return self.num_sign_controls + self.num_qubits

    @cached_property
    def signature(self) -> Signature:
        """The `ctrl` register (if controlled), then the sign qubits and one qubit per orbital."""
        return Signature(controls.ctrl_registers(self.ctrl_values)
                         + [Register('q', QBit(), shape=(self.register_width,), side=Side.THRU)])

    @cached_property
    def control_phase(self) -> float:
        """The phase a parent bloq would merge for this term: 0.0, since the rotation is exact
        under any control (B(g) has no identity part, and the "ancilla" rotation method, which
        leaves a phase, is not supported)."""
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

    def _orbital_matrix(self, sign: float) -> np.ndarray:
        """The block formula on the orbitals, for time sign * time, state by state: for each
        enabled state with the pivot empty (in the fan-out frame) a 2 x 2 block
        cos(|g| tau) I - i sin(|g| tau) s (cos(arg g) X + sin(arg g) Y) with the transfer's sign s,
        then the fan-out permutation on both sides."""
        n = self.num_qubits
        layout = self.layout
        g = self.coefficient
        phase = (sign * abs(self.coefficient) * self.time / self.hbar
                 * (-1.0 if self.is_adjoint else 1.0))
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

    def _compute_unitary_matrix(self) -> np.ndarray:
        """The matrix of the whole bloq: controls, then sign qubits, then orbitals."""
        unitary = controls.sign_controlled_matrix(self._orbital_matrix, self.num_sign_controls)
        return controls.controlled_matrix(unitary, self.ctrl_values)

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
        num_ctrls = len(self.ctrl_values)
        import_idx = ([incoming['ctrl'][i] for i in range(num_ctrls)]
                      + [incoming['q'][i] for i in range(self.register_width)])
        export_idx = ([outgoing['ctrl'][i] for i in range(num_ctrls)]
                      + [outgoing['q'][i] for i in range(self.register_width)])
        tn.add(
            qtn.Tensor(
                data=unitary.reshape([2] * (2 * (num_ctrls + self.register_width))),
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

    @cached_property
    def _signed_rotation_angle(self) -> float:
        """`rotation_angle` times (-1)^k for k sign qubits."""
        return (-1.0) ** self.num_sign_controls * self.rotation_angle

    def build_composite_bloq(
        self, bb: BloqBuilder, q: NDArray[Soquet], ctrl: Optional[NDArray[Soquet]] = None
    ) -> Dict[str, SoquetT]:
        """Decompose exactly into rotations, Hadamards and CNOTs on the qubits.

        On the pivot the equatorial rotation is Rz(arg g) Rx(alpha) Rz(-arg g); only the Rx needs
        the controls, since the two Rz cancel on the rest.  Rx(alpha) is H Rz(alpha) H.  Controls
        are added to the Rz's controls; sign qubits CNOT onto the pivot around it (and are lent
        to it as dirty ancillas).  With 2 or more controls and the "ancilla" method, the controls
        are first ANDed into one ancilla, which controls this bloq.
        """
        if controls.uses_and_ancilla(self.ctrl_values, self.multi_control_method):
            return controls.add_with_and_ancilla(bb, self, ctrl=ctrl, q=q)
        q = np.array(q)
        k = self.num_sign_controls
        num_ctrls = len(self.ctrl_values)
        orbitals = q[k:]   # a view: writing to it writes to q
        pivot = self.layout.pivot
        rotation_orbitals, values = self._controls
        self._add_parity_conjugation(bb, orbitals)
        self._add_fan_out(bb, orbitals)
        orbitals[pivot] = bb.add(Rz(-self._axis_angle), q=orbitals[pivot])
        orbitals[pivot] = bb.add(Hadamard(), q=orbitals[pivot])
        for i in range(k):
            q[i], orbitals[pivot] = bb.add(CNOT(), ctrl=q[i], target=orbitals[pivot])
        enabling = ([] if ctrl is None else list(ctrl)) + [orbitals[p] for p in rotation_orbitals]
        target, enabling, dirty = controls.add_direct_controlled_rz(
            bb, self._signed_rotation_angle, orbitals[pivot], enabling,
            self.ctrl_values + values, list(q[:k]) + [orbitals[p] for p in self._dirty])
        orbitals[pivot] = target
        for p, soq in zip(rotation_orbitals, enabling[num_ctrls:]):
            orbitals[p] = soq
        q[:k] = dirty[:k]
        for p, soq in zip(self._dirty, dirty[k:]):
            orbitals[p] = soq
        for i in reversed(range(k)):
            q[i], orbitals[pivot] = bb.add(CNOT(), ctrl=q[i], target=orbitals[pivot])
        orbitals[pivot] = bb.add(Hadamard(), q=orbitals[pivot])
        orbitals[pivot] = bb.add(Rz(self._axis_angle), q=orbitals[pivot])
        self._add_fan_out(bb, orbitals)
        self._add_parity_conjugation(bb, orbitals)
        if ctrl is None:
            return {'q': q}
        return {'ctrl': np.array(enabling[:num_ctrls]), 'q': q}

    def build_call_graph(self, ssa: 'SympySymbolAllocator') -> Set['BloqCountT']:
        """The decomposition's gates and their counts, without building the decomposition."""
        if controls.uses_and_ancilla(self.ctrl_values, self.multi_control_method):
            return controls.and_ancilla_call_graph(self)
        layout = self.layout
        counts = Counter()
        if layout.parity:
            counts[Hadamard()] += 2
            counts[CNOT()] += len(layout.parity)
        counts[CNOT()] += 2 * len(layout.fan_out) + 2 * self.num_sign_controls
        counts[Rz(-self._axis_angle)] += 1
        counts[Rz(self._axis_angle)] += 1
        counts[Hadamard()] += 2
        if layout.parity:
            counts[CNOT()] += len(layout.parity)
            counts[Hadamard()] += 2
        counts += controls.direct_controlled_rz_call_graph(
            self._signed_rotation_angle, self.ctrl_values + self._controls[1],
            self.num_sign_controls + len(self._dirty))
        return set(counts.items())

    def my_static_costs(self, cost_key: 'CostKey'):
        """`QubitCount` without decomposing: the register, the controls and any AND ancillas."""
        if isinstance(cost_key, QubitCount):
            return controls.peak_qubits(
                self.register_width, self.ctrl_values, self.multi_control_method)
        return NotImplemented

    def get_ctrl_system(
        self, ctrl_spec: Optional[CtrlSpec] = None
    ) -> Tuple['ExcitationRotationEvolution', 'AddControlledT']:
        """Controlled version: the same bloq with the new control value prepended to `ctrl_values`.

        Only single-qubit controls on |1> or |0> are supported; others raise ValueError.
        """
        return controls.get_ctrl_system(self, ctrl_spec)

    def adjoint(self) -> 'ExcitationRotationEvolution':
        """Return U^dagger as an ExcitationRotationEvolution (flips `is_adjoint`)."""
        return attrs.evolve(self, is_adjoint=not self.is_adjoint)

    def __pow__(self, power: int) -> 'ExcitationRotationEvolution':
        """U**k is the same evolution for k times the time (one circuit instead of k, since the
        bloq is the exact exponential of one term); U**(-k) is (U**k).adjoint().  The controls
        and sign qubits are kept: each branch is raised to the power.  This is exact only because
        the bloq evolves one term; a product of non-commuting terms (a Trotter step) must not be
        powered this way (`Trotterization.__pow__` scales the step count instead).

        Raises ValueError for 0 and for non-integer powers.
        """
        if isinstance(power, bool) or not isinstance(power, numbers.Integral) or power == 0:
            raise ValueError(f"Power must be a non-zero integer, got {power}")
        return attrs.evolve(
            self, time=self.time * abs(int(power)), is_adjoint=self.is_adjoint != (power < 0))

    def __str__(self) -> str:
        signs = f"(-Z)^{self.num_sign_controls} " if self.num_sign_controls else ""
        text = (f"exp(-i * {signs}B({self.coefficient:.3e}) create {self.create} annihilate "
                f"{self.annihilate} occupied {self.occupied} * {self.time} / {self.hbar})")
        return controls.ctrl_str(self.ctrl_values, f"[{text}]†" if self.is_adjoint else text)

    def __repr__(self) -> str:
        adjoint = ", is_adjoint=True" if self.is_adjoint else ""
        ctrl = controls.ctrl_repr(self.ctrl_values, self.multi_control_method,
                                  self.controlled_rotation_method)
        signs = (f", num_sign_controls={self.num_sign_controls}" if self.num_sign_controls
                 else "")
        return (f"ExcitationRotationEvolution(num_qubits={self.num_qubits}, create={self.create}, "
                f"annihilate={self.annihilate}, occupied={self.occupied}, "
                f"coefficient={self.coefficient}, time={self.time}, hbar={self.hbar}{adjoint}"
                f"{ctrl}{signs})")
