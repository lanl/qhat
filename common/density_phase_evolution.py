"""
Density Phase Time Evolution Bloq

This module implements a Qualtran Bloq for time evolution under a product of orbital occupation
numbers (a "density" term), with one qubit per orbital and the qubit value as the occupation:
    U = exp(-i * coefficient * n_a n_b ... * t / ℏ)

U multiplies a basis state by exp(-i * coefficient * t / ℏ) when every orbital in `occupied` is
filled, and leaves every other state alone.  Orbitals that are not listed are spectators.  The
bloq can also be controlled (`ctrl_values`) and sign-controlled (`num_sign_controls`, for the
sign-controlled QPE of `BaseTerm.sign_controlled`).
"""

import numbers
from collections import Counter
from functools import cached_property
from numbers import Integral
from typing import TYPE_CHECKING, Dict, Optional, Set, Tuple

import attrs
import numpy as np

from numpy.typing import NDArray
from qualtran import Bloq, BloqBuilder, CtrlSpec, QBit, Register, Side, Signature, Soquet, SoquetT
from qualtran.bloqs.basic_gates import CNOT
from qualtran.resource_counting import QubitCount

from qhat.common import controls
from qhat.common.hermiticity import require_real_scalar

if TYPE_CHECKING:
    import quimb.tensor as qtn
    from qualtran import AddControlledT
    from qualtran.resource_counting import BloqCountT, CostKey, SympySymbolAllocator


@attrs.frozen
class DensityPhaseEvolution(Bloq):
    """Time evolution operator for c * n_a n_b ... (a product of occupation numbers).

    Implements the unitary operator:
        U = exp(-i * coefficient * N * time / hbar),   N = product of n_p over `occupied`

    The qubits are the register `q`, in orbital order: orbital 0 is the first (most significant)
    qubit of the matrix.  No ancilla is allocated (except the AND ancillas of 2 or more controls
    with the "ancilla" method); the phase borrows the spectator qubits as dirty ancillas when it
    can (see `controls.add_controlled_phase`).

    Under control, the controls join the occupied qubits as controls of the same phase, so it is
    exact and leaves no phase on the control.  With `num_sign_controls` = k, the register `q`
    starts with k sign qubits and the generator is (-1)^k Z_0 ... Z_{k-1} (x) c N: CNOTs collect
    the sign qubits' parity on the first, which gets Rz((-1)^k 2 c tau) controlled on the occupied
    qubits (and any controls).  For k = 1 that is V^dagger on sign qubit |0> and V on |1>.

    Attributes:
        num_qubits: Number of orbitals (qubits), spectators included.
        occupied: Strictly increasing orbital labels that must all be filled, e.g. (0, 2).
            Nonempty (an empty product is the identity term, a global phase).
        coefficient: Real coefficient c.
        time: Evolution time parameter.
        hbar: Reduced Planck constant (default 1.0 for natural units).
        is_adjoint: If True, the operator is U^dagger (the phase has the opposite sign). `adjoint()`
            flips it; `time` is left as given.
        ctrl_values: Controls, as in `PauliStringEvolution`: one entry per control qubit, 1 or 0;
            the `ctrl` register, before `q`.  `.controlled()` prepends one.
        multi_control_method: How 2 or more controls are built, "ancilla" (default) or "direct";
            see `common/controls.py`.
        controlled_rotation_method: Only "textbook" (the default) under control; "ancilla" raises
            (see `controls.reject_rotation_ancilla`).  Ignored without controls.
        num_sign_controls: Number of sign qubits at the start of `q` (default 0), e.g. 1 for
            `SignControlledFermionicTerm`.  The orbitals follow them.

    Example:
        On 3 orbitals, `occupied=(0, 2)` with coefficient 0.7 and time 0.3 multiplies |1x1> by
        exp(-i * 0.21) for x = 0 and x = 1, and leaves the other six basis states alone.  With
        `num_sign_controls=1` it has 4 qubits and multiplies |0 1x1> by exp(+i * 0.21) instead
        and |1 1x1> by exp(-i * 0.21).
    """

    num_qubits: int
    occupied: Tuple[int, ...]
    coefficient: float
    time: float
    hbar: float = 1.0
    is_adjoint: bool = False
    ctrl_values: Tuple[int, ...] = ()
    multi_control_method: str = controls.DEFAULT_MULTI_CONTROL_METHOD
    controlled_rotation_method: str = controls.DEFAULT_CONTROLLED_ROTATION_METHOD
    num_sign_controls: int = 0

    def __attrs_post_init__(self):
        """Validate the orbitals and controls, and store coefficient, time and hbar as floats."""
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
        owner = "DensityPhaseEvolution"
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
    def phase_angle(self) -> float:
        """Angle phi of the phase exp(-i phi) on the filled pattern: c * t / hbar, negated for the
        adjoint."""
        sign = -1.0 if self.is_adjoint else 1.0
        return sign * self.coefficient * self.time / self.hbar

    @cached_property
    def control_phase(self) -> float:
        """The phase a parent bloq would merge for this term: 0.0, since the controls are part of
        the phase itself (the "ancilla" rotation method, which leaves one, is not supported)."""
        return 0.0

    @cached_property
    def _spectators(self) -> Tuple[int, ...]:
        return tuple(i for i in range(self.num_qubits) if i not in self.occupied)

    def _orbital_matrix(self, sign: float) -> np.ndarray:
        """The diagonal unitary on the orbitals: exp(-i sign phi) where every occupied orbital's
        qubit is 1."""
        diagonal = np.ones(2 ** self.num_qubits, dtype=complex)
        for index in range(len(diagonal)):
            # Orbital p is bit (num_qubits - 1 - p) of the index, so that orbital 0 is leftmost.
            if all(index >> (self.num_qubits - 1 - p) & 1 for p in self.occupied):
                diagonal[index] = np.exp(-1j * sign * self.phase_angle)
        return np.diag(diagonal)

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

    @cached_property
    def _phase_controls(self) -> Tuple[int, ...]:
        """The values that enable the phase: the controls, then 1 for each occupied orbital."""
        return self.ctrl_values + (1,) * len(self.occupied)

    @cached_property
    def _sign_rotation_angle(self) -> float:
        """Angle of the Rz on the first sign qubit: (-1)^k 2 phi."""
        return (-1.0) ** self.num_sign_controls * 2.0 * self.phase_angle

    def build_composite_bloq(
        self, bb: BloqBuilder, q: NDArray[Soquet], ctrl: Optional[NDArray[Soquet]] = None
    ) -> Dict[str, SoquetT]:
        """Decompose exactly (global phase included) into rotations and CNOTs on the qubits.

        The phase exp(-i phi) on "every occupied qubit is 1" is `controls.add_controlled_phase`
        with the controls and the occupied qubits as its controls; the spectators are lent to it
        as dirty ancillas.  With sign qubits it is instead an Rz on the first sign qubit,
        controlled the same way, between CNOTs that put the sign qubits' parity there (the other
        sign qubits are lent as well).  With 2 or more controls and the "ancilla" method, the
        controls are first ANDed into one ancilla, which controls this bloq.
        """
        if controls.uses_and_ancilla(self.ctrl_values, self.multi_control_method):
            return controls.add_with_and_ancilla(bb, self, ctrl=ctrl, q=q)
        q = np.array(q)
        k = self.num_sign_controls
        num_ctrls = len(self.ctrl_values)
        orbitals = q[k:]   # a view: writing to it writes to q
        enabling = ([] if ctrl is None else list(ctrl)) + [orbitals[p] for p in self.occupied]
        dirty = [orbitals[p] for p in self._spectators]
        if k == 0:
            enabling, dirty = controls.add_controlled_phase(
                bb, self.phase_angle, enabling, self._phase_controls, dirty)
        else:
            for i in range(1, k):
                q[i], q[0] = bb.add(CNOT(), ctrl=q[i], target=q[0])
            q[0], enabling, borrowed = controls.add_direct_controlled_rz(
                bb, self._sign_rotation_angle, q[0], enabling, self._phase_controls,
                list(q[1:k]) + dirty)
            q[1:k], dirty = borrowed[:k - 1], borrowed[k - 1:]
            for i in reversed(range(1, k)):
                q[i], q[0] = bb.add(CNOT(), ctrl=q[i], target=q[0])
        for p, soq in zip(self.occupied, enabling[num_ctrls:]):
            orbitals[p] = soq
        for p, soq in zip(self._spectators, dirty):
            orbitals[p] = soq
        if ctrl is None:
            return {'q': q}
        return {'ctrl': np.array(enabling[:num_ctrls]), 'q': q}

    def build_call_graph(self, ssa: 'SympySymbolAllocator') -> Set['BloqCountT']:
        """The decomposition's gates and their counts, without building the decomposition."""
        if controls.uses_and_ancilla(self.ctrl_values, self.multi_control_method):
            return controls.and_ancilla_call_graph(self)
        k = self.num_sign_controls
        if k == 0:
            counts = controls.controlled_phase_call_graph(
                self.phase_angle, self._phase_controls, len(self._spectators))
        else:
            counts = controls.direct_controlled_rz_call_graph(
                self._sign_rotation_angle, self._phase_controls, k - 1 + len(self._spectators))
            if k > 1:
                counts[CNOT()] += 2 * (k - 1)
        return set(Counter(counts).items())

    def my_static_costs(self, cost_key: 'CostKey'):
        """`QubitCount` without decomposing: the register, the controls and any AND ancillas."""
        if isinstance(cost_key, QubitCount):
            return controls.peak_qubits(
                self.register_width, self.ctrl_values, self.multi_control_method)
        return NotImplemented

    def get_ctrl_system(
        self, ctrl_spec: Optional[CtrlSpec] = None
    ) -> Tuple['DensityPhaseEvolution', 'AddControlledT']:
        """Controlled version: the same bloq with the new control value prepended to `ctrl_values`.

        Only single-qubit controls on |1> or |0> are supported; others raise ValueError.
        """
        return controls.get_ctrl_system(self, ctrl_spec)

    def adjoint(self) -> 'DensityPhaseEvolution':
        """Return U^dagger as a DensityPhaseEvolution (flips `is_adjoint`; `time` is unchanged)."""
        return attrs.evolve(self, is_adjoint=not self.is_adjoint)

    def __pow__(self, power: int) -> 'DensityPhaseEvolution':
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
        density = " ".join(f"n_{p}" for p in self.occupied)
        if self.num_sign_controls:
            density = f"(-Z)^{self.num_sign_controls} {density}"
        text = f"exp(-i * {self.coefficient} * {density} * {self.time} / {self.hbar})"
        return controls.ctrl_str(self.ctrl_values, f"[{text}]†" if self.is_adjoint else text)

    def __repr__(self) -> str:
        adjoint = ", is_adjoint=True" if self.is_adjoint else ""
        ctrl = controls.ctrl_repr(self.ctrl_values, self.multi_control_method,
                                  self.controlled_rotation_method)
        signs = (f", num_sign_controls={self.num_sign_controls}" if self.num_sign_controls
                 else "")
        return (f"DensityPhaseEvolution(num_qubits={self.num_qubits}, occupied={self.occupied}, "
                f"coefficient={self.coefficient}, time={self.time}, hbar={self.hbar}{adjoint}"
                f"{ctrl}{signs})")
