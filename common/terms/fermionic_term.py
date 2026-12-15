from abc import abstractmethod
from numbers import Integral, Number
from typing import NamedTuple, Tuple

import numpy as np

from qhat.common.terms.base_term import BaseTerm
from qhat.common.terms.encoded_evolution import EncodedEvolution
from qhat.common.terms.fermion_encoding import JW
from qhat.common.terms.fermion_expression import FermionExpression
from qhat.common.terms.fermion_words import pack_weighted_words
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


def validate_amplitude(name: str, amplitude, allow_zero: bool = False) -> complex:
    """`amplitude` as a complex number, raising unless it is a finite number, nonzero unless
    `allow_zero` (the factories accept zero and return an empty contribution)."""
    if isinstance(amplitude, np.ndarray) and amplitude.ndim == 0:
        amplitude = amplitude[()]
    if isinstance(amplitude, bool) or not isinstance(amplitude, Number):
        raise TypeError(f"{name} must be a number, got {type(amplitude).__name__} {amplitude!r}.")
    amplitude = complex(amplitude)
    if not np.isfinite(amplitude):
        raise ValueError(f"{name} must be finite, got {amplitude}.")
    if amplitude == 0 and not allow_zero:
        raise ValueError(f"{name} must be nonzero.")
    return amplitude


def validate_transfer(num_qubits: int, create, annihilate, occupied):
    """The `(create, annihilate, occupied)` tuples of a transfer, validated in canonical form.

    Each is a strictly increasing tuple in range.  The active tuples are nonempty, of equal length
    and in canonical orientation (`create < annihilate` as tuples, e.g. (0, 3) < (1, 4)).  No label
    has two roles.  E.g. `create=(0,), annihilate=(2,), occupied=(1,)` is a hop from 2 to 0 past a
    spectator.  Use `orient_transfer` first if the orientation is not known.
    """
    create = validate_orbitals("create", create, num_qubits)
    annihilate = validate_orbitals("annihilate", annihilate, num_qubits)
    occupied = validate_orbitals("occupied", occupied, num_qubits)
    if not create or len(create) != len(annihilate):
        raise ValueError(f"create {create} and annihilate {annihilate} must be nonempty and of "
                         f"equal length.")
    labels = create + annihilate + occupied
    if len(set(labels)) != len(labels):
        raise ValueError(f"create {create}, annihilate {annihilate} and occupied {occupied} "
                         f"must not share an orbital.")
    if not create < annihilate:
        raise ValueError(f"create {create} must sort before annihilate {annihilate}; swap them "
                         f"and use the reverse amplitude (the term factories do this).")
    return create, annihilate, occupied


def orient_transfer(create, annihilate):
    """`(create, annihilate, swapped)` with the smaller tuple first.  `swapped` says the two were
    exchanged, so the amplitude must change to its reverse weight.  E.g. ((1, 4), (0, 3)) gives
    ((0, 3), (1, 4), True).  Equal tuples are returned unswapped (validation rejects them)."""
    create, annihilate = tuple(create), tuple(annihilate)
    if annihilate < create:
        return annihilate, create, True
    return create, annihilate, False


def transfer_words(amplitude, create, annihilate, occupied, reverse_sign: int):
    """The two directed products of `amplitude * T + reverse_sign * conj(amplitude) * T^+`.

    `reverse_sign` is +1 for the Hermitian binomial and -1 for the anti-Hermitian one.  E.g. for
    amplitude g, create (0,), annihilate (1,): `g a+_0 a_1` and `reverse_sign conj(g) a+_1 a_0`.
    """
    return (WeightedWord(amplitude, occupied, create, annihilate),
            WeightedWord(reverse_sign * amplitude.conjugate(), occupied, annihilate, create))


class FermionicTerm(BaseTerm):
    """Abstract base of the number-conserving fermionic terms (key_rank 200-299).

    A subclass stores its coefficient in a field named `coefficient` and the register width in
    `_num_qubits`, and describes itself to the shared code as a list of weighted, directed products
    (`_weighted_words`).  This base then provides `num_qubits`, `combine_with`,
    `to_fermion_expression` and `to_dense_matrix` once.

    A subclass also stores `encoding` (a `FermionEncoding`, JW unless set).  The words are always
    on occupation numbers.  The dense matrix and the evolution circuit are in the encoding: orbital
    p is qubit p for JW, and qubit 0 is the leftmost tensor factor.  BK has both; a custom mapping
    raises NotImplementedError naming the operation.  Like terms must share the encoding.
    """

    term_families = frozenset({"fermionic", "second_quantization"})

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
        if other.encoding != self.encoding:
            raise ValueError(f"{self!r} and {other!r} use different fermion encodings "
                             f"({self.encoding} and {other.encoding}).")
        total = self.coefficient + other.coefficient
        if total == 0:
            # An exactly cancelled sum is zero, which no fermionic term can hold.
            return IdentityTerm(self._num_qubits, 0.0)
        return self._with_coefficient(total)

    def to_fermion_expression(self) -> FermionExpression:
        """This term as an expression of the full register width, for commutators.  E.g. a
        monomial -2 n_0 n_3 on 4 orbitals is {PackedWord(0, 0, 0b1001, 0): -2}."""
        return FermionExpression(self._num_qubits, pack_weighted_words(self._weighted_words()))

    def to_dense_matrix(self):
        """The matrix in this term's encoding.  E.g. BK on 2 orbitals swaps rows and columns 2
        and 3 of the occupation-basis matrix."""
        matrix = dense_matrix_from_words(self._num_qubits, self._weighted_words())
        if self.encoding == JW:
            return matrix
        image = self.encoding.basis_permutation(self._num_qubits, "a dense matrix")
        encoded = np.zeros_like(matrix)
        encoded[np.ix_(image, image)] = matrix
        return encoded

    def _in_encoding(self, bloq):
        """The occupation-basis evolution `bloq` as a circuit in this term's encoding: `bloq`
        itself for JW, `EncodedEvolution` otherwise (a custom mapping raises NotImplementedError)."""
        if self.encoding == JW:
            return bloq
        return EncodedEvolution(bloq, self.encoding)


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
