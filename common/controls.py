"""
Control qubits for QHAT's own bloqs

QHAT's evolution bloqs carry their controls in a field, `ctrl_values`, instead of being wrapped
in Qualtran's generic `Controlled`. `ctrl_values` holds one entry per control qubit: 1 means the
bloq acts when that qubit is |1>, 0 when it is |0>. For example, `ctrl_values=(1, 0)` applies U
when the first control is |1> and the second is |0>, and the identity otherwise.

The controls live in a register `ctrl` of shape `(len(ctrl_values),)`, placed before `q`. Each
`.controlled(...)` prepends one value, so `ctrl[0]` is the most recently added control.

With two or more controls, `multi_control_method` picks the circuit:
- "ancilla" (default): AND the controls into one ancilla once (Qualtran `And` / `MultiAnd`, k-1
  ancillas, about 4(k-1) T), run the singly-controlled bloq on it, then uncompute.
- "direct": no new ancilla; every rotation is k-controlled (`add_direct_controlled_rz`): 2
  rotations and two Toffoli-like gates each, borrowing k-2 idle qubits of the bloq as dirty
  ancillas (`add_toffoli_controlled_rz`), or 2^k rotations if too few are idle
  (`add_controlled_rz`).
With 0 or 1 controls it is ignored.

`controlled_rotation_method` picks the singly-controlled rotation of each Pauli term:
- "textbook" (default): Rz(theta/2) . CNOT . Rz(-theta/2) . CNOT, 2 rotations, no ancilla.
- "ancilla": AND the control and the parity qubit into an ancilla, rotate the ancilla, un-AND
  (`add_and_ancilla_rz`): 1 rotation + 4 T and 1 ancilla. It leaves out a phase exp(-i theta/2)
  on the control. A parent bloq (`CommutingPauliStringEvolution`, `Trotterization`) sums these
  phases over its terms and applies them once, as one rotation on the control; a standalone term
  applies its own. It needs one control per rotation, so with 2 or more controls it needs the
  "ancilla" multi-control method.
Without controls it is ignored.
"""

import numbers
from collections import Counter
from typing import TYPE_CHECKING, Callable, Dict, Iterable, List, Optional, Sequence, Set, Tuple

import attrs
import numpy as np

from qualtran import Bloq, BloqBuilder, CtrlSpec, QBit, Register, Side, Soquet, SoquetT
from qualtran.bloqs.basic_gates import CNOT, GlobalPhase, Hadamard, Rz, TGate, XGate
from qualtran.bloqs.mcmt import And, MultiAnd
from qualtran.cirq_interop.t_complexity_protocol import TComplexity, t_complexity

if TYPE_CHECKING:
    from qualtran import AddControlledT
    from qualtran.resource_counting import BloqCountT

MULTI_CONTROL_METHODS = ("ancilla", "direct")
DEFAULT_MULTI_CONTROL_METHOD = "ancilla"
CONTROLLED_ROTATION_METHODS = ("textbook", "ancilla")
DEFAULT_CONTROLLED_ROTATION_METHOD = "textbook"


def validate_ctrl_values(owner: str, ctrl_values: Iterable[int]) -> Tuple[int, ...]:
    """Return `ctrl_values` as a tuple of ints, each 0 or 1; raise ValueError for any other value."""
    values = tuple(ctrl_values)
    for value in values:
        if isinstance(value, bool) or not isinstance(value, numbers.Integral) or value not in (0, 1):
            raise ValueError(f"{owner} control values must be 0 or 1, got {values}.")
    return tuple(int(value) for value in values)


def validate_multi_control_method(owner: str, method: str) -> str:
    """Return `method` if it is one of `MULTI_CONTROL_METHODS`; raise ValueError otherwise."""
    if method not in MULTI_CONTROL_METHODS:
        raise ValueError(
            f"{owner} multi_control_method must be one of {MULTI_CONTROL_METHODS}, got {method!r}.")
    return method


def validate_controlled_rotation_method(
    owner: str, method: str, ctrl_values: Tuple[int, ...], multi_control_method: str
) -> str:
    """Return `method` if it is one of `CONTROLLED_ROTATION_METHODS` and fits the controls.

    Raises ValueError for an unknown method, and for "ancilla" with 2 or more controls and the
    "direct" multi-control method (every rotation would need k controls, not one).
    """
    if method not in CONTROLLED_ROTATION_METHODS:
        raise ValueError(f"{owner} controlled_rotation_method must be one of "
                         f"{CONTROLLED_ROTATION_METHODS}, got {method!r}.")
    if method == "ancilla" and len(ctrl_values) >= 2 and multi_control_method == "direct":
        raise ValueError(
            f"{owner}: controlled_rotation_method 'ancilla' needs one control per rotation, so it "
            f"can't be combined with multi_control_method 'direct' and {len(ctrl_values)} "
            "controls. Use multi_control_method 'ancilla' or controlled_rotation_method "
            "'textbook'.")
    return method


def validate_omit_control_phase(
    owner: str, omit: bool, ctrl_values: Tuple[int, ...], controlled_rotation_method: str
):
    """Raise ValueError unless `omit` is False, or the bloq has one control and the "ancilla"
    rotation method (the only case where a parent merges the control phases)."""
    if omit and not uses_rotation_ancilla(ctrl_values, controlled_rotation_method):
        raise ValueError(f"{owner} omit_control_phase needs one control and "
                         f"controlled_rotation_method 'ancilla', got ctrl_values={ctrl_values} "
                         f"and {controlled_rotation_method!r}.")


def reject_rotation_ancilla(owner: str, ctrl_values: Tuple[int, ...],
                            controlled_rotation_method: str):
    """Raise ValueError if a controlled bloq is asked for the "ancilla" rotation method.

    For bloqs whose rotation already has several controls of its own (the fermionic term
    circuits), so the single-control AND trick does not apply and the bloq leaves no phase on the
    control for a parent to merge. Without controls the method is ignored, as everywhere.
    """
    if ctrl_values and controlled_rotation_method == "ancilla":
        raise ValueError(
            f"{owner} does not support controlled_rotation_method 'ancilla' (its rotation is "
            "already multi-controlled, and it leaves no phase on the control); use 'textbook'.")


def uses_rotation_ancilla(ctrl_values: Tuple[int, ...], controlled_rotation_method: str) -> bool:
    """True if each rotation is controlled through an AND ancilla: one control and "ancilla".

    (With 2 or more controls the "ancilla" multi-control method first reduces them to one.)
    """
    return len(ctrl_values) == 1 and controlled_rotation_method == "ancilla"


def num_rotation_ancillas(ctrl_values: Tuple[int, ...], controlled_rotation_method: str) -> int:
    """Ancillas the controlled rotations add at the peak: 1 (reused by every term) for "ancilla"
    with any controls; else 0."""
    return 1 if ctrl_values and controlled_rotation_method == "ancilla" else 0


def uses_and_ancilla(ctrl_values: Tuple[int, ...], multi_control_method: str) -> bool:
    """True if the bloq ANDs its controls into an ancilla: 2 or more controls and "ancilla"."""
    return len(ctrl_values) >= 2 and multi_control_method == "ancilla"


def num_ancillas(ctrl_values: Tuple[int, ...], multi_control_method: str) -> int:
    """Ancillas the controls add at the peak: k-1 for "ancilla" with k >= 2 controls, else 0."""
    return len(ctrl_values) - 1 if uses_and_ancilla(ctrl_values, multi_control_method) else 0


def peak_qubits(num_qubits: int, ctrl_values: Tuple[int, ...], multi_control_method: str,
                rotation_ancillas: int = 0) -> int:
    """`QubitCount` of a controlled bloq whose own decomposition allocates nothing else.

    For example, 10 qubits with 3 controls: 10 + 3 + 2 = 15 for "ancilla", 13 for "direct";
    `rotation_ancillas` (see `num_rotation_ancillas`) adds to that.
    """
    return (num_qubits + len(ctrl_values) + num_ancillas(ctrl_values, multi_control_method)
            + rotation_ancillas)


def ctrl_value_from_spec(ctrl_spec: 'CtrlSpec | None') -> int:
    """The control value (0 or 1) of a single-qubit `CtrlSpec`; `None` means `CtrlSpec()`.

    Raises ValueError for any other `CtrlSpec`.
    """
    if ctrl_spec is None:
        return 1
    if (ctrl_spec.num_ctrl_reg == 1 and ctrl_spec.qdtypes[0] == QBit()
            and ctrl_spec.shapes[0] == () and int(ctrl_spec.cvs[0]) in (0, 1)):
        return int(ctrl_spec.cvs[0])
    raise ValueError(
        f"Only single-qubit controls on |1> or |0> are supported (CtrlSpec() or "
        f"CtrlSpec(cvs=0)), got {ctrl_spec}.")


def ctrl_registers(ctrl_values: Tuple[int, ...]) -> List[Register]:
    """The `ctrl` register for these controls, as a list (empty if there are none)."""
    if not ctrl_values:
        return []
    return [Register('ctrl', QBit(), shape=(len(ctrl_values),), side=Side.THRU)]


def get_ctrl_system(bloq: Bloq, ctrl_spec: 'CtrlSpec | None',
                    controlled: Optional[Bloq] = None) -> Tuple[Bloq, 'AddControlledT']:
    """`Bloq.get_ctrl_system` for a bloq with a `ctrl_values` field and a `ctrl` register.

    Returns the same kind of bloq with the new control value prepended, and an adder that wires
    the new control soquet into `ctrl[0]`.  A bloq that holds another bloq (and so has no
    `ctrl_values` field) passes its already controlled version as `controlled`; the spec is
    still validated.
    """
    value = ctrl_value_from_spec(ctrl_spec)
    if controlled is None:
        controlled = attrs.evolve(bloq, ctrl_values=(value,) + bloq.ctrl_values)
    reg_names = [reg.name for reg in bloq.signature]

    def add_controlled(
        bb: BloqBuilder, ctrl_soqs: Sequence[SoquetT], in_soqs: Dict[str, SoquetT]
    ) -> Tuple[Iterable[SoquetT], Iterable[SoquetT]]:
        (new_ctrl,) = ctrl_soqs
        soqs = dict(in_soqs)
        old_ctrls = list(soqs.pop('ctrl', []))
        out = bb.add_d(controlled, ctrl=np.array([new_ctrl] + old_ctrls), **soqs)
        ctrl_out = out.pop('ctrl')
        if old_ctrls:
            out['ctrl'] = ctrl_out[1:]
        return (ctrl_out[0],), [out[name] for name in reg_names]

    return controlled, add_controlled


def _and_ladder(ctrl_values: Tuple[int, ...]) -> Bloq:
    """The bloq that ANDs k >= 2 controls into one target: `And` for 2, `MultiAnd` for more."""
    if len(ctrl_values) == 2:
        return And(*ctrl_values)
    return MultiAnd(cvs=ctrl_values)


def add_with_and_ancilla(
    bb: BloqBuilder, bloq: Bloq, ctrl: SoquetT, **soqs: SoquetT
) -> Dict[str, SoquetT]:
    """Add `bloq` (with k >= 2 controls) as: AND the controls, the bloq on one control, un-AND.

    The AND target is |1> exactly when the controls match `bloq.ctrl_values`, so the inner bloq is
    `bloq` with `ctrl_values=(1,)`. Returns the output soquets, including `ctrl`.
    """
    ladder = _and_ladder(bloq.ctrl_values)
    if isinstance(ladder, And):
        ctrl, target = bb.add(ladder, ctrl=ctrl)
        junk = None
    else:
        ctrl, junk, target = bb.add(ladder, ctrl=ctrl)
    inner = attrs.evolve(bloq, ctrl_values=(1,))
    out = bb.add_d(inner, ctrl=np.array([target]), **soqs)
    (target,) = out.pop('ctrl')
    if junk is None:
        ctrl = bb.add(ladder.adjoint(), ctrl=ctrl, target=target)
    else:
        ctrl = bb.add(ladder.adjoint(), ctrl=ctrl, junk=junk, target=target)
    return {'ctrl': ctrl, **out}


def and_ancilla_call_graph(bloq: Bloq) -> Set['BloqCountT']:
    """Call graph of `add_with_and_ancilla(bloq)`: the AND, its uncompute, and the bloq on one
    control, each once."""
    ladder = _and_ladder(bloq.ctrl_values)
    return {(ladder, 1), (ladder.adjoint(), 1), (attrs.evolve(bloq, ctrl_values=(1,)), 1)}


def and_ancilla_t_complexity(bloq: Bloq) -> TComplexity:
    """T-complexity of `add_with_and_ancilla(bloq)`: the AND and its uncompute, plus the bloq
    on one control."""
    ladder = _and_ladder(bloq.ctrl_values)
    return (t_complexity(ladder) + t_complexity(ladder.adjoint())
            + t_complexity(attrs.evolve(bloq, ctrl_values=(1,))))


def _sign(value: int) -> int:
    """Z eigenvalue of the control state that activates: -1 for |1>, +1 for |0>."""
    return -1 if value == 1 else 1


def add_controlled_rz(
    bb: BloqBuilder, theta: float, target: Soquet, ctrl: Sequence[Soquet],
    ctrl_values: Tuple[int, ...]
) -> Tuple[Soquet, List[Soquet]]:
    """Add Rz(theta) on `target`, controlled on `ctrl` matching `ctrl_values`; exact, no ancilla.

    With projector Pi = prod_j (1 + s_j Z_j) / 2 onto the control pattern (s_j = -1 for |1>, +1
    for |0>), C^k Rz(theta) = exp(-i theta/2 Z_t Pi) = prod over subsets S of the controls of
    exp(-i theta/2^(k+1) prod_{j in S} s_j Z_t Z_S). The 2^k parity rotations are walked in Gray
    code order, one CNOT (control -> target) between rotations and one at the end, so the target
    parity returns to Z_t. That is 2^k Rz and 2^k CNOTs (none for k = 0).

    One control on |1> gives Rz(theta/2) . CNOT . Rz(-theta/2) . CNOT, the textbook circuit.

    Returns the target and control soquets.
    """
    ctrl = list(ctrl)
    k = len(ctrl_values)
    if k == 0:
        return bb.add(Rz(theta), q=target), ctrl
    gray = _gray_code(k)
    for step, (subset, angle) in enumerate(zip(gray, _controlled_rz_angles(theta, ctrl_values))):
        target = bb.add(Rz(angle), q=target)
        flipped = (subset ^ gray[(step + 1) % 2 ** k]).bit_length() - 1
        ctrl[flipped], target = bb.add(CNOT(), ctrl=ctrl[flipped], target=target)
    return target, ctrl


def _gray_code(k: int) -> List[int]:
    """The 2^k subsets of k controls in Gray-code order, as bit masks, e.g. [0, 1, 3, 2]."""
    return [i ^ (i >> 1) for i in range(2 ** k)]


def _controlled_rz_angles(theta: float, ctrl_values: Tuple[int, ...]) -> List[float]:
    """The Rz angles `add_controlled_rz` applies, in order (theta alone for no controls)."""
    k = len(ctrl_values)
    if k == 0:
        return [theta]
    return [float(np.prod([_sign(ctrl_values[j]) for j in range(k) if subset >> j & 1]))
            * theta / 2 ** k for subset in _gray_code(k)]


def controlled_rz_call_graph(theta: float, ctrl_values: Tuple[int, ...]) -> Counter:
    """The gates of `add_controlled_rz`, counted: its Rz rotations and 2^k CNOTs."""
    counts = Counter(Rz(angle) for angle in _controlled_rz_angles(theta, ctrl_values))
    if ctrl_values:
        counts[CNOT()] += 2 ** len(ctrl_values)
    return counts


def controlled_rz_t_complexity(num_ctrls: int) -> TComplexity:
    """T-complexity of `add_controlled_rz`: 2^k rotations and 2^k CNOTs (1 rotation for k = 0)."""
    if num_ctrls == 0:
        return TComplexity(rotations=1)
    return TComplexity(clifford=2 ** num_ctrls, rotations=2 ** num_ctrls)


def uses_toffoli_rz(num_ctrls: int, num_dirty: int) -> bool:
    """True if `add_direct_controlled_rz` uses the Toffoli circuit: 2 or more controls and at
    least k-2 idle qubits to borrow."""
    return num_ctrls >= 2 and num_dirty >= num_ctrls - 2


def _add_relative_phase_toffoli(
    bb: BloqBuilder, ctrl_a: Soquet, ctrl_b: Soquet, target: Soquet, adjoint: bool = False
) -> Tuple[Soquet, Soquet, Soquet]:
    """Add a Toffoli up to a diagonal phase: H, T, CNOT(b), T^dagger, CNOT(a), T, CNOT(b),
    T^dagger, H on `target` (4 T, 2 H, 3 CNOT, no ancilla); its inverse if `adjoint`."""
    t_signs = [False, True, False, True]
    cnot_ctrls = ['b', 'a', 'b']
    if adjoint:
        t_signs = [not sign for sign in reversed(t_signs)]
        cnot_ctrls = cnot_ctrls[::-1]
    soqs = {'a': ctrl_a, 'b': ctrl_b}
    target = bb.add(Hadamard(), q=target)
    for step, is_adjoint in enumerate(t_signs):
        target = bb.add(TGate(is_adjoint=is_adjoint), q=target)
        if step < 3:
            name = cnot_ctrls[step]
            soqs[name], target = bb.add(CNOT(), ctrl=soqs[name], target=target)
    target = bb.add(Hadamard(), q=target)
    return soqs['a'], soqs['b'], target


def _toffoli_ladder(num_ctrls: int) -> List[Tuple[str, int, str, int, str, int]]:
    """The relative-phase Toffolis of an X on the target controlled on k >= 2 qubits, up to a
    diagonal, as (kind, index) pairs for (control a, control b, target).

    k = 2: one Toffoli on (c0, c1 -> t). k >= 3 borrows k-2 dirty qubits d0..d(k-3), which can be
    in any state and are restored: with top = (c(k-1), d(k-3) -> t), chain_j = (c(j+2), d(j) ->
    d(j+1)) and bottom = (c0, c1 -> d0), the sequence is top, chain down, bottom, chain up, twice
    over, i.e. 4(k-2) Toffolis.
    """
    if num_ctrls == 2:
        return [('c', 0, 'c', 1, 't', 0)]
    top = ('c', num_ctrls - 1, 'd', num_ctrls - 3, 't', 0)
    chain = [('c', j + 2, 'd', j, 'd', j + 1) for j in range(num_ctrls - 3)]
    half = [top] + chain[::-1] + [('c', 0, 'c', 1, 'd', 0)] + chain
    return half + half


def add_toffoli_controlled_rz(
    bb: BloqBuilder, theta: float, target: Soquet, ctrl: Sequence[Soquet],
    ctrl_values: Tuple[int, ...], dirty: Sequence[Soquet]
) -> Tuple[Soquet, List[Soquet], List[Soquet]]:
    """Add Rz(theta) on `target`, controlled on k >= 2 `ctrl` matching `ctrl_values`; exact.

    The circuit (in time order) is M^dagger, Rz(-theta/2), M, Rz(theta/2), where M is an X on the
    target controlled on the k controls, times some diagonal phase. The diagonal commutes with the
    Rz and cancels, so M can use relative-phase Toffolis (`_toffoli_ladder`). When the controls
    match, M flips the target and the two half rotations add up to Rz(theta); otherwise they
    cancel. A control on |0> is X before and after the whole circuit. The first k-2 `dirty`
    qubits are borrowed (any state, restored); the rest are untouched.

    Cost: 2 rotations, 8 T and 10 Cliffords for k = 2; 2 rotations, 32(k-2) T and 40(k-2)
    Cliffords for k >= 3; plus 2 X per control on |0>. No ancilla.

    Returns the target, control and dirty soquets.
    """
    num_ctrls = len(ctrl_values)
    soqs = {'c': list(ctrl), 'd': list(dirty), 't': [target]}
    ladder = _toffoli_ladder(num_ctrls)

    def add_x_on_negative_controls():
        for j, value in enumerate(ctrl_values):
            if value == 0:
                soqs['c'][j] = bb.add(XGate(), q=soqs['c'][j])

    def add_m(adjoint):
        for kind_a, a, kind_b, b, kind_t, t in (ladder[::-1] if adjoint else ladder):
            soqs[kind_a][a], soqs[kind_b][b], soqs[kind_t][t] = _add_relative_phase_toffoli(
                bb, soqs[kind_a][a], soqs[kind_b][b], soqs[kind_t][t], adjoint)

    add_x_on_negative_controls()
    add_m(adjoint=True)
    soqs['t'][0] = bb.add(Rz(-theta / 2), q=soqs['t'][0])
    add_m(adjoint=False)
    add_x_on_negative_controls()
    soqs['t'][0] = bb.add(Rz(theta / 2), q=soqs['t'][0])
    return soqs['t'][0], soqs['c'], soqs['d']


def toffoli_controlled_rz_call_graph(theta: float, ctrl_values: Tuple[int, ...]) -> Counter:
    """The gates of `add_toffoli_controlled_rz`, counted."""
    num_toffolis = 2 * len(_toffoli_ladder(len(ctrl_values)))
    counts = Counter({Rz(-theta / 2): 1, TGate(): 2 * num_toffolis,
                      TGate(is_adjoint=True): 2 * num_toffolis, Hadamard(): 2 * num_toffolis,
                      CNOT(): 3 * num_toffolis})
    counts[Rz(theta / 2)] += 1
    num_negative = ctrl_values.count(0)
    if num_negative:
        counts[XGate()] = 2 * num_negative
    return counts


def toffoli_controlled_rz_t_complexity(ctrl_values: Tuple[int, ...]) -> TComplexity:
    """T-complexity of `add_toffoli_controlled_rz`: 2 rotations, 4 T and 5 Cliffords per
    relative-phase Toffoli, and 2 X per control on |0>."""
    num_toffolis = 2 * len(_toffoli_ladder(len(ctrl_values)))
    return TComplexity(t=4 * num_toffolis, clifford=5 * num_toffolis + 2 * ctrl_values.count(0),
                       rotations=2)


def add_direct_controlled_rz(
    bb: BloqBuilder, theta: float, target: Soquet, ctrl: Sequence[Soquet],
    ctrl_values: Tuple[int, ...], dirty: Sequence[Soquet] = ()
) -> Tuple[Soquet, List[Soquet], List[Soquet]]:
    """Add Rz(theta) on `target` controlled on `ctrl`, without allocating an ancilla.

    `add_toffoli_controlled_rz` if `uses_toffoli_rz` (2 or more controls, k-2 qubits in `dirty`
    to borrow), else `add_controlled_rz` (the Gray-code walk; for one control it is the textbook
    circuit). Returns the target, control and dirty soquets.
    """
    if uses_toffoli_rz(len(ctrl_values), len(dirty)):
        return add_toffoli_controlled_rz(bb, theta, target, ctrl, ctrl_values, dirty)
    target, ctrl = add_controlled_rz(bb, theta, target, ctrl, ctrl_values)
    return target, ctrl, list(dirty)


def direct_controlled_rz_call_graph(theta: float, ctrl_values: Tuple[int, ...],
                                    num_dirty: int = 0) -> Counter:
    """The gates of `add_direct_controlled_rz` with `num_dirty` qubits to borrow, counted."""
    if uses_toffoli_rz(len(ctrl_values), num_dirty):
        return toffoli_controlled_rz_call_graph(theta, ctrl_values)
    return controlled_rz_call_graph(theta, ctrl_values)


def direct_controlled_rz_t_complexity(ctrl_values: Tuple[int, ...],
                                      num_dirty: int = 0) -> TComplexity:
    """T-complexity of `add_direct_controlled_rz` with `num_dirty` qubits to borrow."""
    if uses_toffoli_rz(len(ctrl_values), num_dirty):
        return toffoli_controlled_rz_t_complexity(ctrl_values)
    return controlled_rz_t_complexity(len(ctrl_values))


def add_controlled_phase(
    bb: BloqBuilder, phi: float, ctrl: Sequence[Soquet], ctrl_values: Tuple[int, ...],
    dirty: Sequence[Soquet] = ()
) -> Tuple[List[Soquet], List[Soquet]]:
    """Add exp(-i phi) on the control pattern `ctrl_values` (identity elsewhere); exact, no ancilla.

    Peeling off the last control, with P = (1 + s Z) / 2 its projector:
    exp(-i phi Pi' P) = exp(-i phi/2 Pi') . exp(-i (s phi/2) Pi' Z), where the second factor is
    Rz(s phi) on the last control, controlled on the others (`add_direct_controlled_rz`, which may
    borrow `dirty` and the later controls), and the first is the same problem with one control
    fewer. With no controls it is a `GlobalPhase`.

    With the Gray-code walk only, k controls cost 2^k - 1 rotations and 2^k - 2 CNOTs. Returns the
    control and dirty soquets.
    """
    ctrl = list(ctrl)
    dirty = list(dirty)
    for last in reversed(range(len(ctrl_values))):
        borrowed = dirty + ctrl[last + 1:]
        ctrl[last], ctrl[:last], borrowed = add_direct_controlled_rz(
            bb, _sign(ctrl_values[last]) * phi, ctrl[last], ctrl[:last], ctrl_values[:last],
            borrowed)
        dirty, ctrl[last + 1:] = borrowed[:len(dirty)], borrowed[len(dirty):]
        phi = phi / 2
    bb.add(GlobalPhase(np.exp(-1j * phi)))
    return ctrl, dirty


def controlled_phase_call_graph(phi: float, ctrl_values: Tuple[int, ...],
                                num_dirty: int = 0) -> Counter:
    """The gates of `add_controlled_phase`, counted, following the same recursion."""
    counts = Counter()
    k = len(ctrl_values)
    for last in reversed(range(k)):
        counts += direct_controlled_rz_call_graph(
            _sign(ctrl_values[last]) * phi, ctrl_values[:last], num_dirty + k - 1 - last)
        phi = phi / 2
    counts[GlobalPhase(np.exp(-1j * phi))] += 1
    return counts


def controlled_phase_t_complexity(ctrl_values: Tuple[int, ...],
                                  num_dirty: int = 0) -> TComplexity:
    """T-complexity of `add_controlled_phase`; 2^k - 1 rotations and 2^k - 2 CNOTs for k <= 2."""
    total = TComplexity()
    k = len(ctrl_values)
    for last in range(k):
        total += direct_controlled_rz_t_complexity(ctrl_values[:last], num_dirty + k - 1 - last)
    return total


def add_and_ancilla_rz(
    bb: BloqBuilder, theta: float, target: Soquet, ctrl: Soquet, ctrl_value: int
) -> Tuple[Soquet, Soquet]:
    """Add Rz(theta) on `target` controlled on `ctrl`, through an AND ancilla, without the phase.

    `And` puts (ctrl matches, target is |1>) into a fresh ancilla, Rz(theta) and a
    `GlobalPhase(e^{i theta/2})` make diag(1, e^{i theta}) on it, and `And`^dagger (measurement
    based, 0 T) frees it. That is the controlled Rz(theta) times exp(+i theta/2) on the active
    control, so the caller must still apply exp(-i theta/2) there (`add_controlled_phase`), once
    for many terms if it likes. Cost: 1 rotation + the `And` pair (4 T); 1 ancilla.

    Returns the target and control soquets.
    """
    ladder = And(ctrl_value, 1)
    (ctrl, target), ancilla = bb.add(ladder, ctrl=np.array([ctrl, target]))
    ancilla = bb.add(Rz(theta), q=ancilla)
    bb.add(GlobalPhase(np.exp(0.5j * theta)))
    ctrl, target = bb.add(ladder.adjoint(), ctrl=np.array([ctrl, target]), target=ancilla)
    return target, ctrl


def and_ancilla_rz_call_graph(theta: float, ctrl_value: int) -> Counter:
    """The gates of `add_and_ancilla_rz`, counted."""
    ladder = And(ctrl_value, 1)
    return Counter({ladder: 1, ladder.adjoint(): 1, Rz(theta): 1,
                    GlobalPhase(np.exp(0.5j * theta)): 1})


def and_ancilla_rz_t_complexity(ctrl_value: int) -> TComplexity:
    """T-complexity of `add_and_ancilla_rz`: the `And` pair and 1 rotation.

    Qualtran 0.4: 4 T + 13 Cliffords for a control on |1>, 4 T + 17 for |0> (the `And` adds X
    gates for a 0 input).
    """
    ladder = And(ctrl_value, 1)
    return t_complexity(ladder) + t_complexity(ladder.adjoint()) + TComplexity(rotations=1)


def validate_num_sign_controls(owner: str, num_sign_controls) -> int:
    """Return `num_sign_controls` as an int; raise unless it is a non-negative integer."""
    if (isinstance(num_sign_controls, bool) or not isinstance(num_sign_controls, numbers.Integral)
            or num_sign_controls < 0):
        raise ValueError(f"{owner} num_sign_controls must be a non-negative integer, "
                         f"got {num_sign_controls!r}.")
    return int(num_sign_controls)


def sign_controlled_matrix(evolution: Callable[[float], np.ndarray],
                           num_sign_controls: int) -> np.ndarray:
    """The matrix of exp(-i tau (-1)^k Z_0 ... Z_{k-1} (x) H), with the k sign qubits first.

    `evolution(s)` must return exp(-i s tau H). On sign-qubit state b the generator is
    (-1)^(k + |b|) H, where |b| counts the qubits in |1>, so the result is block diagonal with
    blocks `evolution((-1)^(k + |b|))`. k = 0 is `evolution(1)`; k = 1 is [[V^dagger, 0], [0, V]],
    with V = `evolution(1)` (the sign-controlled V of `BaseTerm.sign_controlled`).
    """
    if num_sign_controls == 0:
        return evolution(1.0)
    blocks = {sign: evolution(sign) for sign in (1.0, -1.0)}
    dim = blocks[1.0].shape[0]
    result = np.zeros((dim * 2 ** num_sign_controls,) * 2, dtype=complex)
    for branch in range(2 ** num_sign_controls):
        sign = (-1.0) ** (num_sign_controls + bin(branch).count("1"))
        result[branch * dim:(branch + 1) * dim, branch * dim:(branch + 1) * dim] = blocks[sign]
    return result


def controlled_matrix(unitary: np.ndarray, ctrl_values: Tuple[int, ...]) -> np.ndarray:
    """The matrix of U controlled on `ctrl_values`: U on the matching block, identity elsewhere.

    The control qubits are the most significant, in order. For example, with one control on |0>
    the result is [[U, 0], [0, I]].
    """
    if not ctrl_values:
        return unitary
    dim = unitary.shape[0]
    block = int(''.join(str(value) for value in ctrl_values), 2)
    result = np.eye(dim * 2 ** len(ctrl_values), dtype=np.result_type(unitary, complex))
    result[block * dim:(block + 1) * dim, block * dim:(block + 1) * dim] = unitary
    return result


def ctrl_repr(ctrl_values: Tuple[int, ...], multi_control_method: str,
              controlled_rotation_method: str = DEFAULT_CONTROLLED_ROTATION_METHOD) -> str:
    """The `repr` suffix for the controls, e.g. ", ctrl_values=(1, 0)"; empty if there are none.

    `multi_control_method` and `controlled_rotation_method` are shown only when they aren't the
    defaults.
    """
    text = f", ctrl_values={ctrl_values}" if ctrl_values else ""
    if multi_control_method != DEFAULT_MULTI_CONTROL_METHOD:
        text += f", multi_control_method={multi_control_method!r}"
    if controlled_rotation_method != DEFAULT_CONTROLLED_ROTATION_METHOD:
        text += f", controlled_rotation_method={controlled_rotation_method!r}"
    return text


def ctrl_str(ctrl_values: Tuple[int, ...], text: str) -> str:
    """`text` marked with its controls, e.g. `C[1](text)`; `text` alone if there are none."""
    if not ctrl_values:
        return text
    return f"C[{','.join(str(value) for value in ctrl_values)}]({text})"
