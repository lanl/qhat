"""Jordan-Wigner bookkeeping for the evolution circuit of one particle transfer.

A transfer T = n_occupied a+_create ... a_annihilate ... links two active patterns for each
spectator configuration: the source (every `annihilate` orbital filled, every `create` orbital
empty) and the destination (the reverse).  T maps the source to the destination with a sign
+1 or -1 that depends only on the free spectators (orbitals that are neither active nor
occupied).  `jordan_wigner_transfer` works out that sign and the circuit layout that isolates the
two patterns on one qubit, so the rotation circuit needs no sign logic of its own.
"""

from typing import NamedTuple, Sequence, Tuple

from qhat.common.terms.fermionic_term import validate_num_qubits, validate_transfer


class JordanWignerTransfer(NamedTuple):
    """Circuit layout and sign of one transfer, with one qubit per orbital (qubit value =
    occupation).

    pivot: The `create` orbital the rotation acts on (the first one).  It is 0 in the source and
        1 in the destination.
    fan_out: The other active orbitals, in increasing order.  A CNOT from the pivot onto each of
        them makes the two patterns differ only on the pivot.
    enabled_pattern: The source value of each `fan_out` orbital (0 for `create`, 1 for
        `annihilate`).  After the fan-out both patterns show these values.
    occupied: The spectators that must be filled (value 1) for T to act.
    constant_sign: The sign of <destination|T|source> when every free spectator is empty.
    parity: The free spectators that each flip the sign when filled (those with an odd number of
        active orbitals above them).

    Example: on 3 orbitals, create (0,), annihilate (2,) gives pivot 0, fan_out (2,),
    enabled_pattern (1,), occupied (), constant_sign 1, parity (1,).  So a+_0 a_2 |001> = |100>
    and a+_0 a_2 |011> = -|110>.
    """

    pivot: int
    fan_out: Tuple[int, ...]
    enabled_pattern: Tuple[int, ...]
    occupied: Tuple[int, ...]
    constant_sign: int
    parity: Tuple[int, ...]

    def sign(self, occupations: Sequence[int]) -> int:
        """The sign of <destination|T|source> for a source state with these orbital occupations
        (one 0 or 1 per orbital).  Only the `parity` orbitals are read."""
        filled = sum(1 for p in self.parity if occupations[p])
        return -self.constant_sign if filled % 2 else self.constant_sign


def jordan_wigner_transfer(num_qubits: int, create: Tuple[int, ...], annihilate: Tuple[int, ...],
                           occupied: Tuple[int, ...]) -> JordanWignerTransfer:
    """The `JordanWignerTransfer` of T = n_occupied a+_create ... a_annihilate ..., validated
    like a binomial term's orbitals (canonical orientation, `create` sorting first).

    E.g. on 9 orbitals, create (1, 4), annihilate (3, 7), occupied (5,) gives pivot 1,
    fan_out (3, 4, 7), enabled_pattern (1, 0, 1), constant_sign -1 and parity (2, 6).
    """
    num_qubits = validate_num_qubits(num_qubits)
    create, annihilate, occupied = validate_transfer(num_qubits, create, annihilate, occupied)
    active = create + annihilate
    pivot = create[0]
    fan_out = tuple(sorted(p for p in active if p != pivot))
    enabled_pattern = tuple(int(p in annihilate) for p in fan_out)

    # Apply the written word right to left (first `annihilate` label first, `create` in reverse)
    # to the source with every free spectator empty.  Each step on orbital j gets a factor -1 per
    # occupied orbital below j.
    state = set(annihilate) | set(occupied)
    constant_sign = 1
    for j in annihilate:
        state.remove(j)
        constant_sign *= (-1) ** sum(1 for p in state if p < j)
    for j in reversed(create):
        constant_sign *= (-1) ** sum(1 for p in state if p < j)
        state.add(j)

    # A filled free spectator p is below every step on an active orbital above p, once each.
    free = (p for p in range(num_qubits) if p not in active and p not in occupied)
    parity = tuple(p for p in free if sum(1 for j in active if j > p) % 2)
    return JordanWignerTransfer(pivot, fan_out, enabled_pattern, occupied, constant_sign, parity)
