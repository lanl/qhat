"""Shared helpers for building Hamiltonian terms in tests."""

import attrs

from qhat.common.pauli_string import PauliString
from qhat.common.pauli_utils import pauli_string_to_matrix
from qhat.common.terms.base_term import BaseTerm
from qhat.common.terms.single_pauli_term import SinglePauliTerm


def single_pauli_terms(pauli_terms):
    """Convert a sequence of (pauli_string, coefficient) tuples to a tuple of SinglePauliTerm."""
    return tuple(SinglePauliTerm(pauli, coefficient) for pauli, coefficient in pauli_terms)


@attrs.frozen(init=False, repr=False)
class FakeNonHermitianTerm(BaseTerm):
    """A test-only non-Hermitian term: a Pauli string times a non-real coefficient.

    No real term type is non-Hermitian yet, so this lets tests check that code needing Hermitian
    terms rejects it.  E.g. `FakeNonHermitianTerm("XZ", 0.5j)`; summed with
    `FakeNonHermitianTerm("XZ", -0.5j)` it gives a Hermitian (zero) operator.
    """

    pauli_string: PauliString
    coefficient: complex

    def __init__(self, pauli_string, coefficient):
        coefficient = complex(coefficient)
        if coefficient.imag == 0.0:
            raise ValueError("FakeNonHermitianTerm needs a non-real coefficient.")
        self.__attrs_init__(PauliString.from_dense(pauli_string), coefficient)

    def num_qubits(self) -> int:
        return self.pauli_string.num_qubits

    def is_hermitian(self) -> bool:
        return False

    def to_dense_matrix(self):
        return self.coefficient * pauli_string_to_matrix(self.pauli_string.to_dense())

    # As `BaseTerm` requires, the methods that need a Hermitian term raise ValueError.

    def generate_evolution_operator(self, t, hbar=1.0, **kwargs):
        raise ValueError(f"{self!r} is not Hermitian, so its evolution is not unitary.")

    def sign_controlled(self):
        raise ValueError(f"{self!r} is not Hermitian, so it cannot be sign-controlled.")

    def to_pauli_strings(self):
        raise ValueError(f"{self!r} is not Hermitian, so its Pauli coefficients are not real.")

    def __str__(self) -> str:
        return f"{self.coefficient} {self.pauli_string.to_dense()}"

    def __repr__(self) -> str:
        return f"FakeNonHermitianTerm({self.pauli_string.to_dense()}, {self.coefficient})"
