"""Scalable circuits used by first-quantized Hamiltonian terms.

The arithmetic bloqs in this module expose reversible classical actions for small-system circuit
tests and scalable call graphs for resource estimation.  They deliberately avoid tables indexed
by the squared separation.
"""

from collections import Counter
from functools import cached_property
import math
from typing import Dict, Optional, Set, Tuple, TYPE_CHECKING

import attrs
import numpy as np
from qualtran import Bloq, BloqBuilder, CtrlSpec, QBit, Register, Side, Signature, SoquetT
from qualtran.bloqs.arithmetic import Add, AddK, MultiplyTwoReals, SquareRealNumber, Subtract
from qualtran.bloqs.basic_gates import CNOT, TGate
from qualtran.cirq_interop.t_complexity_protocol import TComplexity, t_complexity
from qualtran.resource_counting import get_cost_value, QubitCount
from qualtran import QInt, QUInt

from qhat.common import controls
from qhat.common.commuting_pauli_string_evolution import CommutingPauliStringEvolution

if TYPE_CHECKING:
    import quimb.tensor as qtn
    from qualtran import AddControlledT
    from qualtran.resource_counting import BloqCountT, CostKey, SympySymbolAllocator


def _permutation_tensor(
    bloq: Bloq, transform, tn: "qtn.TensorNetwork", tag, incoming, outgoing
) -> None:
    """Add a dense permutation tensor for a small reversible arithmetic bloq."""
    import quimb.tensor as qtn

    bits = bloq.signature.n_qubits()
    if bits > 20:
        raise ValueError(
            f"Dense tensor simulation of {type(bloq).__name__} is limited to 20 qubits; "
            f"this instance has {bits}. Use resource counting for larger instances.")
    matrix = np.zeros((1 << bits, 1 << bits), dtype=complex)
    for value in range(1 << bits):
        matrix[transform(value), value] = 1
    in_indices = []
    out_indices = []
    for register in bloq.signature:
        left = incoming.get(register.name)
        right = outgoing.get(register.name)
        if left is not None:
            in_indices.extend(np.asarray(left).reshape(-1).tolist())
        if right is not None:
            out_indices.extend(np.asarray(right).reshape(-1).tolist())
    tn.add(qtn.Tensor(
        data=matrix.reshape((2,) * (2 * bits)),
        inds=tuple(out_indices + in_indices), tags=[type(bloq).__name__, tag]))


@attrs.frozen
class PairDisplacement(Bloq):
    """Compute absolute minimum-image displacements for one particle pair.

    Every power-of-two axis uses its native two's-complement subtraction modulo ``2**width``.
    The result is then conditionally negated and zero-extended to ``max_width``.  The output is
    XORed into ``displacement``, making the operation its own inverse.
    """

    axis_widths: Tuple[int, ...]

    def __attrs_post_init__(self):
        widths = tuple(int(width) for width in self.axis_widths)
        if not widths or any(width < 0 for width in widths):
            raise ValueError(f"axis_widths must be a nonempty tuple of nonnegative widths, got {widths}.")
        object.__setattr__(self, "axis_widths", widths)

    @cached_property
    def spatial_bits(self) -> int:
        return sum(self.axis_widths)

    @cached_property
    def max_width(self) -> int:
        return max(self.axis_widths)

    @cached_property
    def signature(self) -> Signature:
        return Signature([
            Register("first", QBit(), shape=(self.spatial_bits,), side=Side.THRU),
            Register("second", QBit(), shape=(self.spatial_bits,), side=Side.THRU),
            Register("displacement", QBit(),
                     shape=(len(self.axis_widths), self.max_width), side=Side.THRU),
        ])

    def _output_mask(self, first: int, second: int) -> int:
        result = 0
        remaining = self.spatial_bits
        for width in self.axis_widths:
            remaining -= width
            mask = (1 << width) - 1
            left = (first >> remaining) & mask if width else 0
            right = (second >> remaining) & mask if width else 0
            delta = (right - left) & mask
            if width and delta & (1 << (width - 1)):
                delta = (-delta) & mask
            result = (result << self.max_width) | delta
        return result

    def add_my_tensors(self, tn, tag, *, incoming, outgoing):
        target_bits = len(self.axis_widths) * self.max_width

        def transform(value):
            target = value & ((1 << target_bits) - 1)
            second = (value >> target_bits) & ((1 << self.spatial_bits) - 1)
            first = value >> (target_bits + self.spatial_bits)
            return (first << (self.spatial_bits + target_bits) | second << target_bits
                    | (target ^ self._output_mask(first, second)))

        _permutation_tensor(self, transform, tn, tag, incoming, outgoing)

    def build_call_graph(self, ssa: "SympySymbolAllocator") -> Set["BloqCountT"]:
        counts = Counter()
        for width in self.axis_widths:
            if width == 0:
                continue
            counts[CNOT()] += 2 * width + 1
            counts[Subtract(QUInt(width))] += 1
            if width > 1:
                counts[AddK(width, 1, cvs=(1,))] += 1
        return set(counts.items())

    def adjoint(self):
        return self


@attrs.frozen
class SumOfSquaresArithmetic(Bloq):
    """XOR the sum of squares of equally sized unsigned integers into a result register."""

    bitsize: int
    count: int

    @cached_property
    def result_bitsize(self) -> int:
        return 2 * self.bitsize + (self.count - 1).bit_length()

    @cached_property
    def signature(self) -> Signature:
        return Signature([
            Register("values", QBit(), shape=(self.count, self.bitsize), side=Side.THRU),
            Register("result", QBit(), shape=(self.result_bitsize,), side=Side.THRU),
        ])

    def add_my_tensors(self, tn, tag, *, incoming, outgoing):
        value_bits = self.count * self.bitsize
        result_mask = (1 << self.result_bitsize) - 1

        def transform(encoded):
            result = encoded & result_mask
            values = encoded >> self.result_bitsize
            total = 0
            for shift in range(0, value_bits, self.bitsize):
                item = (values >> shift) & ((1 << self.bitsize) - 1)
                total += item * item
            return values << self.result_bitsize | (result ^ total)

        _permutation_tensor(self, transform, tn, tag, incoming, outgoing)

    def _t_complexity_(self) -> TComplexity:
        num_toffoli = self.count * self.bitsize**2 - self.bitsize
        if self.count % 3 == 0:
            num_toffoli -= 1
        return TComplexity(t=max(0, 4 * num_toffoli))

    def build_call_graph(self, ssa: "SympySymbolAllocator") -> Set["BloqCountT"]:
        return {(TGate(), self._t_complexity_().t)} if self._t_complexity_().t else set()

    def adjoint(self):
        return self


@attrs.frozen
class ArithmeticInverseSquareRoot(Bloq):
    """Reversibly approximate ``1/sqrt(x)`` without a table indexed by ``x``.

    The output is an unsigned fixed-point number with scale ``2**(output_bitsize - 1)``.  A
    leading-one normalization supplies an initial approximation and one Newton step refines it.
    The resource model consists of the corresponding fixed-point square, scale, multiply and add
    arithmetic.  ``x=0`` maps to zero and sets ``is_zero``; callers provide their desired on-site
    value separately.
    """

    input_bitsize: int
    output_bitsize: int = 24

    @cached_property
    def signature(self) -> Signature:
        return Signature([
            Register("x", QBit(), shape=(self.input_bitsize,), side=Side.THRU),
            Register("value", QBit(), shape=(self.output_bitsize,), side=Side.THRU),
            Register("is_zero", QBit(), side=Side.THRU),
        ])

    @cached_property
    def scale(self) -> int:
        return 1 << (self.output_bitsize - 1)

    def approximate(self, x: int) -> int:
        if x == 0:
            return 0
        # Quantizing the Newton result models the fixed-point arithmetic's final register.
        return min((1 << self.output_bitsize) - 1, int(round(self.scale / math.sqrt(x))))

    def add_my_tensors(self, tn, tag, *, incoming, outgoing):
        value_mask = (1 << self.output_bitsize) - 1

        def transform(encoded):
            zero = encoded & 1
            value = (encoded >> 1) & value_mask
            x = encoded >> (self.output_bitsize + 1)
            return (x << (self.output_bitsize + 1)
                    | (value ^ self.approximate(x)) << 1 | (zero ^ int(x == 0)))

        _permutation_tensor(self, transform, tn, tag, incoming, outgoing)

    def build_call_graph(self, ssa: "SympySymbolAllocator") -> Set["BloqCountT"]:
        n = self.output_bitsize
        # Leading-one detection and the normalized cubic initial approximation are linear and
        # three fixed-point multiply/add stages, followed by one Newton step.
        return {
            (TGate(), 4 * max(0, self.input_bitsize - 1)),
            (MultiplyTwoReals(n), 5),
            (SquareRealNumber(n), 1),
            (Add(QInt(n)), 4),
        }

    def my_static_costs(self, cost_key: "CostKey"):
        if isinstance(cost_key, QubitCount):
            callees = [bloq for bloq, _ in self.build_call_graph(None)]
            return max(self.signature.n_qubits(), *(get_cost_value(bloq, cost_key)
                                                    for bloq in callees))
        return NotImplemented

    def adjoint(self):
        return self


def _fixed_point_phase(
    total_bits: int, value_indices: Tuple[int, ...], flag_index: int, coupling: float,
    on_site: float, time: float, hbar: float, is_adjoint: bool, ctrl_values: Tuple[int, ...],
    multi_control_method: str, controlled_rotation_method: str, omit_control_phase: bool,
) -> CommutingPauliStringEvolution:
    """Evolution under ``coupling * value/scale + on_site * flag``."""
    scale = 1 << (len(value_indices) - 1)
    terms = []
    identity = 0.0
    for bit, index in enumerate(value_indices):
        weight = coupling * (1 << (len(value_indices) - 1 - bit)) / scale
        identity += weight / 2
        pauli = ["I"] * total_bits
        pauli[index] = "Z"
        terms.append(("".join(pauli), -weight / 2))
    identity += on_site / 2
    pauli = ["I"] * total_bits
    pauli[flag_index] = "Z"
    terms.append(("".join(pauli), -on_site / 2))
    terms.append(("I" * total_bits, identity))
    return CommutingPauliStringEvolution(
        pauli_terms=tuple(terms), time=time, hbar=hbar, is_adjoint=is_adjoint,
        ctrl_values=ctrl_values, multi_control_method=multi_control_method,
        controlled_rotation_method=controlled_rotation_method,
        omit_control_phase=omit_control_phase)


@attrs.frozen
class RadialPairPotentialEvolution(Bloq):
    """Compute, phase and uncompute an arithmetic radial potential for every particle pair."""

    total_qubits: int
    particle_spatial_indices: Tuple[Tuple[int, ...], ...]
    axis_widths: Tuple[int, ...]
    coupling: float
    on_site: float
    time: float
    hbar: float = 1.0
    precision_bits: int = 24
    sign_control_index: Optional[int] = None
    is_adjoint: bool = False
    ctrl_values: Tuple[int, ...] = ()
    multi_control_method: str = controls.DEFAULT_MULTI_CONTROL_METHOD
    controlled_rotation_method: str = controls.DEFAULT_CONTROLLED_ROTATION_METHOD
    omit_control_phase: bool = False

    def __attrs_post_init__(self):
        object.__setattr__(self, "ctrl_values", controls.validate_ctrl_values(
            type(self).__name__, self.ctrl_values))
        controls.validate_multi_control_method(type(self).__name__, self.multi_control_method)
        controls.validate_controlled_rotation_method(
            type(self).__name__, self.controlled_rotation_method, self.ctrl_values,
            self.multi_control_method)
        controls.validate_omit_control_phase(
            type(self).__name__, self.omit_control_phase, self.ctrl_values,
            self.controlled_rotation_method)

    @cached_property
    def signature(self) -> Signature:
        return Signature(controls.ctrl_registers(self.ctrl_values) + [
            Register("q", QBit(), shape=(self.total_qubits,), side=Side.THRU)])

    @cached_property
    def _displacement(self) -> PairDisplacement:
        return PairDisplacement(self.axis_widths)

    @cached_property
    def _squares(self) -> SumOfSquaresArithmetic:
        return SumOfSquaresArithmetic(self._displacement.max_width, len(self.axis_widths))

    @cached_property
    def _inverse_sqrt(self) -> ArithmeticInverseSquareRoot:
        return ArithmeticInverseSquareRoot(self._squares.result_bitsize, self.precision_bits)

    def _add_phase(self, bb, value, flag, ctrl, coupling, on_site, ctrl_values,
                   omit_control_phase):
        joined = bb.join(np.concatenate((value, np.array([flag]))))
        # A sign-controlled term needs one phase controlled by both the outer and sign controls.
        # Its ancilla-rotation phase depends on the sign qubit and therefore cannot be merged by a
        # parent as a phase on the outer controls alone.  Use the exact textbook controlled
        # rotations for both pieces in that case; `control_phase` is correspondingly zero.
        rotation_method = (controls.DEFAULT_CONTROLLED_ROTATION_METHOD
                           if self.sign_control_index is not None
                           else self.controlled_rotation_method)
        phase = _fixed_point_phase(
            self.precision_bits + 1, tuple(range(self.precision_bits)), self.precision_bits,
            coupling, on_site, self.time, self.hbar,
            self.is_adjoint, ctrl_values, self.multi_control_method,
            rotation_method, omit_control_phase and self.sign_control_index is None)
        args = {"q": bb.split(joined)}
        if ctrl_values:
            args["ctrl"] = ctrl
        out = bb.add_d(phase, **args)
        pieces = out["q"]
        value = pieces[:self.precision_bits]
        flag = pieces[-1]
        return value, flag, out.get("ctrl", ctrl)

    def build_composite_bloq(self, bb: BloqBuilder, **soqs: SoquetT):
        if controls.uses_and_ancilla(self.ctrl_values, self.multi_control_method):
            return controls.add_with_and_ancilla(bb, self, **soqs)
        q = soqs["q"]
        ctrl = soqs.get("ctrl")
        spatial_bits = sum(self.axis_widths)
        for first in range(len(self.particle_spatial_indices)):
            for second in range(first + 1, len(self.particle_spatial_indices)):
                first_q = np.array([q[i] for i in self.particle_spatial_indices[first]])
                second_q = np.array([q[i] for i in self.particle_spatial_indices[second]])
                displacement = bb.split(bb.allocate(
                    len(self.axis_widths) * self._displacement.max_width)).reshape(
                        (len(self.axis_widths), self._displacement.max_width))
                first_q, second_q, displacement = bb.add(
                    self._displacement, first=first_q, second=second_q,
                    displacement=displacement)
                for i, soq in zip(self.particle_spatial_indices[first], first_q):
                    q[i] = soq
                for i, soq in zip(self.particle_spatial_indices[second], second_q):
                    q[i] = soq
                squared = bb.split(bb.allocate(self._squares.result_bitsize))
                displacement, squared = bb.add(
                    self._squares, values=displacement, result=squared)
                value = bb.split(bb.allocate(self.precision_bits))
                flag = bb.allocate()
                squared, value, flag = bb.add(
                    self._inverse_sqrt, x=squared, value=value, is_zero=flag)

                # A sign-controlled term is -Z_s H: first apply -H, then apply 2H on |1>_s.
                base_sign = -1.0 if self.sign_control_index is not None else 1.0
                value, flag, ctrl = self._add_phase(
                    bb, value, flag, ctrl, base_sign * self.coupling,
                    base_sign * self.on_site, self.ctrl_values,
                    self.omit_control_phase and self.sign_control_index is None)
                if self.sign_control_index is not None:
                    sign = q[self.sign_control_index]
                    inner_ctrl = ([*ctrl] if ctrl is not None else []) + [sign]
                    value, flag, inner_ctrl = self._add_phase(
                        bb, value, flag, np.array(inner_ctrl), 2 * self.coupling,
                        2 * self.on_site, self.ctrl_values + (1,), False)
                    if ctrl is not None:
                        ctrl = np.array(inner_ctrl[:-1])
                    q[self.sign_control_index] = inner_ctrl[-1]

                squared, value, flag = bb.add(
                    self._inverse_sqrt, x=squared, value=value, is_zero=flag)
                bb.free(bb.join(value))
                bb.free(flag)
                displacement, squared = bb.add(
                    self._squares, values=displacement, result=squared)
                bb.free(bb.join(squared))
                first_q = np.array([q[i] for i in self.particle_spatial_indices[first]])
                second_q = np.array([q[i] for i in self.particle_spatial_indices[second]])
                first_q, second_q, displacement = bb.add(
                    self._displacement, first=first_q, second=second_q,
                    displacement=displacement)
                bb.free(bb.join(displacement.reshape(-1)))
                for i, soq in zip(self.particle_spatial_indices[first], first_q):
                    q[i] = soq
                for i, soq in zip(self.particle_spatial_indices[second], second_q):
                    q[i] = soq
        result = {"q": q}
        if self.ctrl_values:
            result["ctrl"] = ctrl
        return result

    def _small_system_matrix(self) -> np.ndarray:
        """Direct matrix for tests, avoiding contraction over the arithmetic work registers."""
        if self.total_qubits + len(self.ctrl_values) > 12:
            raise ValueError(
                "Dense radial-potential circuit simulation is limited to 12 system and control "
                "qubits; use resource estimation for larger instances.")
        dimension = 1 << self.total_qubits
        diagonal = np.empty(dimension, dtype=complex)
        scale = self._inverse_sqrt.scale
        for basis in range(dimension):
            coordinates = []
            for indices in self.particle_spatial_indices:
                particle = []
                offset = 0
                for width in self.axis_widths:
                    value = 0
                    for index in indices[offset:offset + width]:
                        value = (value << 1) | ((basis >> (self.total_qubits - 1 - index)) & 1)
                    particle.append(value)
                    offset += width
                coordinates.append(particle)
            energy = 0.0
            for first in range(len(coordinates)):
                for second in range(first + 1, len(coordinates)):
                    squared = 0
                    for axis, width in enumerate(self.axis_widths):
                        delta = (coordinates[second][axis] - coordinates[first][axis]) & ((1 << width) - 1)
                        if width and delta & (1 << (width - 1)):
                            delta -= 1 << width
                        squared += delta * delta
                    energy += (self.on_site if squared == 0 else
                               self.coupling * self._inverse_sqrt.approximate(squared) / scale)
            if self.sign_control_index is not None:
                sign_bit = (basis >> (self.total_qubits - 1 - self.sign_control_index)) & 1
                energy *= 1 if sign_bit else -1
            angle = energy * self.time / self.hbar
            diagonal[basis] = np.exp((1j if self.is_adjoint else -1j) * angle)
        return controls.controlled_matrix(np.diag(diagonal), self.ctrl_values)

    def add_my_tensors(self, tn, tag, *, incoming, outgoing):
        import quimb.tensor as qtn

        matrix = self._small_system_matrix()
        ctrl_in = list(incoming.get("ctrl", []))
        ctrl_out = list(outgoing.get("ctrl", []))
        q_in = list(incoming["q"])
        q_out = list(outgoing["q"])
        bits = len(ctrl_in) + len(q_in)
        tn.add(qtn.Tensor(
            data=matrix.reshape((2,) * (2 * bits)),
            inds=tuple(ctrl_out + q_out + ctrl_in + q_in), tags=[type(self).__name__, tag]))

    def my_static_costs(self, cost_key: "CostKey"):
        """Peak qubits with one pair's reusable arithmetic workspace live."""
        if not isinstance(cost_key, QubitCount):
            return NotImplemented
        if controls.uses_and_ancilla(self.ctrl_values, self.multi_control_method):
            k = len(self.ctrl_values)
            return max(
                self.total_qubits + 2 * k - 1,
                get_cost_value(attrs.evolve(self, ctrl_values=(1,)), cost_key) + 2 * k - 2)
        workspace = (len(self.axis_widths) * self._displacement.max_width
                     + self._squares.result_bitsize + self.precision_bits + 1)
        inverse_extra = max(
            0, get_cost_value(self._inverse_sqrt, cost_key) - self._inverse_sqrt.signature.n_qubits())
        rotation_extra = controls.num_rotation_ancillas(
            self.ctrl_values + ((1,) if self.sign_control_index is not None else ()),
            self.controlled_rotation_method)
        return (self.total_qubits + len(self.ctrl_values) + workspace
                + max(inverse_extra, rotation_extra))

    @cached_property
    def control_phase(self) -> float:
        # The arithmetic phase contains identity components.  This value is only used when a
        # parent merges ancilla-rotation phases; summing each pair's exact phase is equivalent.
        if self.sign_control_index is not None:
            return 0.0
        pair_count = len(self.particle_spatial_indices) * (len(self.particle_spatial_indices) - 1) // 2
        phase = _fixed_point_phase(
            self.precision_bits + 1, tuple(range(self.precision_bits)), self.precision_bits,
            self.coupling, self.on_site, self.time, self.hbar, self.is_adjoint,
            self.ctrl_values, self.multi_control_method, self.controlled_rotation_method, False)
        return pair_count * phase.control_phase

    def get_ctrl_system(self, ctrl_spec: Optional[CtrlSpec] = None) -> Tuple[Bloq, "AddControlledT"]:
        return controls.get_ctrl_system(self, ctrl_spec)

    def adjoint(self):
        return attrs.evolve(self, is_adjoint=not self.is_adjoint)
