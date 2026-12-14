"""A fermionic operator as a sum of packed words, and the commutators between such operators.

`FermionExpression` is what a fermionic term, a bracket of terms or a scalar becomes before its
commutators are taken.  Unlike a QHAT term it may be zero, anti-Hermitian, or have an imaginary
diagonal, e.g. [B(1), B(i)] = -2i (n_0 - n_1).  It always keeps the register width.
"""

from numbers import Number
from typing import Dict, Mapping

from qhat.common.terms.fermion_words import (
    PackedWord, adjoint_word, bracket_words, collect_nonzero, expand_empty_checks)
from qhat.common.terms.identity_term import IdentityTerm


class FermionExpression:
    """An immutable operator on `num_qubits` orbitals: a map from `PackedWord` to complex weight.

    Equality compares the operators (after `expand_empty_checks`), so the order of insertion and
    unexpanded empty checks do not matter.  It is not hashable.  E.g. the empty expression of
    width 4 is the zero operator on 4 orbitals; `terms.to_fermion_expression()` makes the others.
    """

    __slots__ = ("_num_qubits", "_words")
    __hash__ = None

    def __init__(self, num_qubits: int, words: Mapping[PackedWord, complex]):
        object.__setattr__(self, "_num_qubits", int(num_qubits))
        object.__setattr__(self, "_words", collect_nonzero(words))

    def __setattr__(self, name, value):
        raise AttributeError("FermionExpression is immutable.")

    @property
    def num_qubits(self) -> int:
        return self._num_qubits

    @property
    def words(self) -> Dict[PackedWord, complex]:
        """A copy of the word -> weight map (no zero weights)."""
        return dict(self._words)

    def canonical(self) -> "FermionExpression":
        """The same operator with every empty check expanded; it is empty iff the operator is 0."""
        return FermionExpression(self._num_qubits, expand_empty_checks(self._words))

    def is_zero(self) -> bool:
        """Whether the operator is exactly zero (cancellation after hole expansion counts)."""
        return not expand_empty_checks(self._words)

    def adjoint(self) -> "FermionExpression":
        """The Hermitian conjugate: each word reversed and its weight conjugated."""
        out = {}
        for word, weight in self._words.items():
            flipped, sign = adjoint_word(word)
            out[flipped] = out.get(flipped, 0) + sign * complex(weight).conjugate()
        return FermionExpression(self._num_qubits, out)

    def __add__(self, other):
        other = as_expression(other, self._num_qubits)
        out = dict(self._words)
        for word, weight in other._words.items():
            out[word] = out.get(word, 0) + weight
        return FermionExpression(self._num_qubits, out)

    __radd__ = __add__

    def __neg__(self):
        return self * -1

    def __sub__(self, other):
        return self + (-as_expression(other, self._num_qubits))

    def __mul__(self, scalar):
        if isinstance(scalar, bool) or not isinstance(scalar, Number):
            return NotImplemented
        return FermionExpression(self._num_qubits,
                                 {word: weight * scalar for word, weight in self._words.items()})

    __rmul__ = __mul__

    def __eq__(self, other):
        if not isinstance(other, FermionExpression):
            return NotImplemented
        return (self._num_qubits == other._num_qubits
                and expand_empty_checks(self._words) == expand_empty_checks(other._words))

    def __repr__(self):
        return f"FermionExpression({self._num_qubits}, {self._words!r})"


def as_expression(operand, num_qubits: int = None) -> FermionExpression:
    """`operand` as a `FermionExpression`, checking its width against `num_qubits` if given.

    Accepts an expression, an `IdentityTerm` (a scalar on the empty word, at its own width), or
    any term with `to_fermion_expression()`.  E.g. `IdentityTerm(4, 3.0)` is {PackedWord(0,0,0,0): 3}.
    """
    if isinstance(operand, FermionExpression):
        expression = operand
    elif isinstance(operand, IdentityTerm):
        expression = FermionExpression(operand.num_qubits(),
                                       {PackedWord(0, 0, 0, 0): operand.coefficient})
    elif hasattr(operand, "to_fermion_expression"):
        expression = operand.to_fermion_expression()
    else:
        raise TypeError(f"Cannot use {type(operand).__name__} as a fermionic operand.")
    if num_qubits is not None and expression.num_qubits != num_qubits:
        raise ValueError(f"Operand width {expression.num_qubits} does not match {num_qubits}.")
    return expression


def commutator(left, right) -> FermionExpression:
    """[left, right] = left right - right left, with empty checks expanded (canonical).

    The operands are expressions, fermionic terms or identity terms of the same width, including
    when one is the identity.  E.g. [n_0 n_2, B_01] = n_2 K_01.  The result may be zero.
    """
    left = as_expression(left)
    right = as_expression(right, left.num_qubits)
    return FermionExpression(left.num_qubits,
                             expand_empty_checks(bracket_words(left._words, right._words)))


def nested_commutator(*operands) -> FermionExpression:
    """Right-nested commutator: `nested_commutator(A, B, C)` is [A, [B, C]].

    A single operand is returned as an expression.  Empty checks stay compact between levels and
    are expanded once at the end.
    """
    if not operands:
        raise ValueError("nested_commutator needs at least one operand.")
    accumulated = as_expression(operands[-1])
    for operand in reversed(operands[:-1]):
        operand = as_expression(operand, accumulated.num_qubits)
        accumulated = FermionExpression(
            accumulated.num_qubits, bracket_words(operand._words, accumulated._words))
    return accumulated.canonical()
