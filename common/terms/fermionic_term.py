from abc import abstractmethod
from numbers import Integral
from typing import NamedTuple, Tuple

import numpy as np

from qhat.common.terms.base_term import BaseTerm
from qhat.common.terms.identity_term import IdentityTerm

class WeightedWord(NamedTuple):
    """One directed product: weight * n_occupied * a+_create ... a_annihilate.

    E.g. `WeightedWord(-2.0, (0, 3), (), ())` is -2 n_0 n_3.  It is a tuple, so it also unpacks as
    `weight, occupied, create, annihilate = word`.  See `FermionicTerm._weighted_words`.
    """

    weight: complex
    occupied: Tuple[int, ...]
    create: Tuple[int, ...]
    annihilate: Tuple[int, ...]


def validate_num_qubits(num_qubits) -> int:
    """`num_qubits` as an int, raising TypeError or ValueError unless it is a positive integer."""
    if isinstance(num_qubits, bool) or not isinstance(num_qubits, Integral):
        raise TypeError(f"num_qubits must be an integer, not {num_qubits!r}.")
    if num_qubits < 1:
        raise ValueError(f"num_qubits must be a positive integer, not {num_qubits!r}.")
    return int(num_qubits)


def validate_orbitals(name: str, labels, num_qubits: int) -> Tuple[int, ...]:
    """`labels` as a tuple of ints, raising unless it is a tuple of strictly increasing orbital
    labels in range(num_qubits).  E.g. (0, 3) is valid for 4 qubits; (3, 0) and (1, 1) are not."""
    if not isinstance(labels, tuple):
        raise TypeError(f"{name} must be a tuple of orbital labels, not {labels!r}.")
    for label in labels:
        if isinstance(label, bool) or not isinstance(label, Integral):
            raise TypeError(f"{name} must contain integers, got {label!r}.")
        if not 0 <= label < num_qubits:
            raise ValueError(f"{name} label {label} is outside range({num_qubits}).")
    labels = tuple(int(label) for label in labels)
    if any(a >= b for a, b in zip(labels, labels[1:])):
        raise ValueError(f"{name} must be strictly increasing, got {labels}.")
    return labels


class FermionicTerm(BaseTerm):
    """Abstract base of the number-conserving fermionic terms (key_rank 200-299).

    A subclass stores its coefficient in a field named `coefficient` and the register width in
    `_num_qubits`, and describes itself to the shared code as a list of weighted, directed products
    (`_weighted_words`).  This base then provides `num_qubits`, `combine_with` and
    `to_dense_matrix` once.

    The dense matrix uses the occupation basis: orbital p is qubit p, and qubit 0 is the leftmost
    tensor factor (the same as Jordan-Wigner).  Other encodings are not implemented yet.
    """

    @abstractmethod
    def _weighted_words(self) -> Tuple[WeightedWord, ...]:
        """The complete operator as a tuple of `WeightedWord` directed products.

        The weight already includes the physical coefficient.  Each tuple is in increasing order.
        The product is written n_occupied * a+_create[0] a+_create[1] ... a_annihilate[-1] ...
        a_annihilate[0] and applied right to left, so the first annihilate label acts first.
        E.g. -2 n_0 n_3 is `(WeightedWord(-2.0, (0, 3), (), ()),)`.
        """

    @abstractmethod
    def _with_coefficient(self, coefficient):
        """A new term like this one with the given (nonzero) coefficient."""

    def num_qubits(self) -> int:
        return self._num_qubits

    def combine_with(self, other):
        if other.operator_key() != self.operator_key():
            raise ValueError(f"{self!r} and {other!r} are not like terms.")
        total = self.coefficient + other.coefficient
        if total == 0:
            # An exactly cancelled sum is zero, which no fermionic term can hold.
            return IdentityTerm(self._num_qubits, 0.0)
        return self._with_coefficient(total)

    def to_dense_matrix(self):
        return dense_matrix_from_words(self._num_qubits, self._weighted_words())


def dense_matrix_from_words(num_qubits: int, words) -> np.ndarray:
    """The sum of the weighted directed products `words` as a 2^n x 2^n complex matrix.

    Each product acts on every occupation state by single ladder steps, right to left.  A step on
    orbital j gets the sign (-1)^(number of occupied orbitals below j), and an impossible step
    (filling an occupied orbital, emptying an empty one, or a failed occupation check) gives zero.
    """
    dimension = 2 ** num_qubits
    matrix = np.zeros((dimension, dimension), dtype=complex)
    # Orbital p is bit (num_qubits - 1 - p) of the basis index, so that qubit 0 is leftmost.
    bit = [1 << (num_qubits - 1 - p) for p in range(num_qubits)]
    for word in words:
        steps = ([(j, False) for j in word.annihilate]
                 + [(j, True) for j in reversed(word.create)])
        for column in range(dimension):
            if any(not column & bit[p] for p in word.occupied):
                continue
            state, sign = column, 1
            for j, creating in steps:
                if bool(state & bit[j]) == creating:
                    sign = 0
                    break
                below = sum(1 for p in range(j) if state & bit[p])
                if below % 2:
                    sign = -sign
                state ^= bit[j]
            if sign:
                matrix[state, column] += sign * word.weight
    return matrix
