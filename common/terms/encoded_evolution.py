"""
Encoded Evolution Bloq

Wraps the evolution bloq of a native fermionic term, which acts on occupation numbers (one qubit
per orbital, the Jordan-Wigner layout), so that it acts on a register in another encoding.  With E
the map from occupation states to encoded states, the wrapped unitary is E U E^dagger: a CNOT
network decodes the orbital qubits, the wrapped bloq runs, and the reversed network encodes again.
"""

from collections import Counter
from functools import cached_property
from typing import TYPE_CHECKING, Dict, Optional, Set, Tuple

import attrs
import numpy as np

from numpy.typing import NDArray
from qualtran import Bloq, BloqBuilder, CtrlSpec, Signature, Soquet, SoquetT
from qualtran.bloqs.basic_gates import CNOT
from qualtran.resource_counting import QubitCount, get_cost_value

from qhat.common import controls
from qhat.common.terms.fermion_encoding import FermionEncoding

if TYPE_CHECKING:
    from qualtran import AddControlledT
    from qualtran.resource_counting import BloqCountT, CostKey, SympySymbolAllocator


@attrs.frozen
class EncodedEvolution(Bloq):
    """E U E^dagger for the occupation-basis evolution bloq U of a fermionic term.

    `bloq` is a `DensityPhaseEvolution` or `ExcitationRotationEvolution`.  Its register `q` is the
    sign qubits (`num_sign_controls`, left alone) and then the orbitals; E acts on the orbitals
    only.  Controls go on U alone: with the control off, E and E^dagger cancel.  The CNOTs add no
    ancilla, so the qubit count is that of `bloq`.

    E.g. for BK on 4 orbitals, E sends occupations (n_0, n_1, n_2, n_3) to the qubits
    (n_0, n_0 + n_1, n_2, n_0 + n_1 + n_2 + n_3) mod 2.

    Attributes:
        bloq: The evolution bloq in the occupation basis.
        encoding: The encoding of the register.  A custom mapping raises NotImplementedError here.
    """

    bloq: Bloq
    encoding: FermionEncoding

    def __attrs_post_init__(self):
        """Fail now, with the diagnostic, if the encoding has no circuit."""
        self.decoding

    @cached_property
    def decoding(self) -> Tuple[Tuple[int, int], ...]:
        """The (control, target) CNOTs on the orbitals that decode the register, in order."""
        return tuple(self.encoding.decoding_cnots(self.bloq.num_qubits, "a circuit"))

    @cached_property
    def signature(self) -> Signature:
        """The same registers as the wrapped bloq."""
        return self.bloq.signature

    @property
    def ctrl_values(self) -> Tuple[int, ...]:
        return self.bloq.ctrl_values

    def build_composite_bloq(
        self, bb: BloqBuilder, q: NDArray[Soquet], ctrl: Optional[NDArray[Soquet]] = None
    ) -> Dict[str, SoquetT]:
        """Decode the orbital qubits, run the wrapped bloq, and encode them again."""
        q = np.array(q)
        orbitals = q[self.bloq.num_sign_controls:]   # a view: writing to it writes to q
        for control, target in self.decoding:
            orbitals[control], orbitals[target] = bb.add(
                CNOT(), ctrl=orbitals[control], target=orbitals[target])
        registers = {'q': q} if ctrl is None else {'ctrl': ctrl, 'q': q}
        registers = bb.add_d(self.bloq, **registers)
        q = np.array(registers['q'])
        orbitals = q[self.bloq.num_sign_controls:]
        for control, target in reversed(self.decoding):
            orbitals[control], orbitals[target] = bb.add(
                CNOT(), ctrl=orbitals[control], target=orbitals[target])
        if ctrl is None:
            return {'q': q}
        return {'ctrl': registers['ctrl'], 'q': q}

    def build_call_graph(self, ssa: 'SympySymbolAllocator') -> Set['BloqCountT']:
        """The wrapped bloq once and each decoding CNOT twice."""
        counts = Counter({self.bloq: 1})
        if self.decoding:
            counts[CNOT()] += 2 * len(self.decoding)
        return set(counts.items())

    def my_static_costs(self, cost_key: 'CostKey'):
        """`QubitCount` of the wrapped bloq: the CNOTs need no ancilla."""
        if isinstance(cost_key, QubitCount):
            return get_cost_value(self.bloq, cost_key)
        return NotImplemented

    def get_ctrl_system(
        self, ctrl_spec: Optional[CtrlSpec] = None
    ) -> Tuple['EncodedEvolution', 'AddControlledT']:
        """Controlled version: the wrapped bloq with the new control prepended."""
        value = controls.ctrl_value_from_spec(ctrl_spec)
        inner = attrs.evolve(self.bloq, ctrl_values=(value,) + self.bloq.ctrl_values)
        return controls.get_ctrl_system(
            self, ctrl_spec, controlled=EncodedEvolution(inner, self.encoding))

    def adjoint(self) -> 'EncodedEvolution':
        """E U^dagger E^dagger, the adjoint of this bloq."""
        return EncodedEvolution(self.bloq.adjoint(), self.encoding)

    def __pow__(self, power: int) -> 'EncodedEvolution':
        """(E U E^dagger)^k = E U^k E^dagger, so the power goes inside (exact for one term)."""
        return EncodedEvolution(self.bloq ** power, self.encoding)

    def __str__(self) -> str:
        return f"{self.encoding}-encoded {self.bloq}"
