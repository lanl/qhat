"""Shared helpers for building Hamiltonian terms in tests."""

from typing import Optional

import attrs
import numpy as np

from qhat.common.pauli_string import PauliString
from qhat.common.pauli_utils import pauli_string_to_matrix
from qhat.common.terms.base_term import BaseTerm
from qhat.common.terms.single_pauli_term import pauli_term
from qhat.common.terms.spectral_data import SpectralData


def pauli_terms(terms):
    """Convert (pauli_string, coefficient) tuples to a tuple of terms (see `pauli_term`)."""
    return tuple(pauli_term(pauli, coefficient) for pauli, coefficient in terms)


@attrs.frozen(init=False, repr=False)
class FakeNonHermitianTerm(BaseTerm):
    """A test-only non-Hermitian term: a Pauli string times a non-real coefficient.

    No real term type is non-Hermitian yet, so this lets tests check that code needing Hermitian
    terms rejects it.  E.g. `FakeNonHermitianTerm("XZ", 0.5j)`.  (Like terms combine,
    so only a sum that is still non-real is allowed.)
    """

    key_rank = 1_000_000_001
    term_families = frozenset({"pauli"})

    pauli_string: PauliString
    coefficient: complex
    _spectral_data: Optional[SpectralData] = attrs.field(default=None, eq=False, repr=False)

    def __init__(self, pauli_string, coefficient, with_spectral_data=True):
        coefficient = complex(coefficient)
        if coefficient.imag == 0.0:
            raise ValueError("FakeNonHermitianTerm needs a non-real coefficient.")
        pauli_string = PauliString.from_dense(pauli_string)
        spectral_data = (
            SpectralData.non_hermitian(abs(coefficient)) if with_spectral_data else None)
        self.__attrs_init__(pauli_string, coefficient, spectral_data)

    def compute_spectral_data(self) -> SpectralData:
        # A Pauli string is unitary, so all its singular values are 1.
        return SpectralData.non_hermitian(abs(self.coefficient))

    def _stored_spectral_data(self) -> Optional[SpectralData]:
        return self._spectral_data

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

    def operator_key(self):
        return (self.key_rank, self.pauli_string)

    def combine_with(self, other):
        if other.operator_key() != self.operator_key():
            raise ValueError(f"{self!r} and {other!r} are not like terms.")
        return FakeNonHermitianTerm(
            self.pauli_string.to_dense(), self.coefficient + other.coefficient)

    def __str__(self) -> str:
        return f"{self.coefficient} {self.pauli_string.to_dense()}"

    def __repr__(self) -> str:
        return f"FakeNonHermitianTerm({self.pauli_string.to_dense()}, {self.coefficient})"


@attrs.frozen(init=False, repr=False)
class FakeNumberTerm(BaseTerm):
    """A test-only Hermitian term whose spectrum is not symmetric: c * |1><1| on one qubit.

    Its eigenvalues are 0 and c, so the midpoint is c/2 and the half-width is |c|/2, like a
    fermionic number operator.  Real Pauli terms always have a symmetric spectrum (midpoint 0), so
    this lets tests exercise a nonzero midpoint.  Only what spectral-data tests need is
    implemented.
    """

    key_rank = 1_000_000_002
    term_families = frozenset({"pauli"})   # stands in for a Pauli-like term

    qubit: int
    total_qubits: int
    coefficient: float
    _spectral_data: Optional[SpectralData] = attrs.field(default=None, eq=False, repr=False)

    def __init__(self, qubit, total_qubits, coefficient, with_spectral_data=True):
        coefficient = float(coefficient)
        spectral_data = (
            self._compute(coefficient) if with_spectral_data else None)
        self.__attrs_init__(qubit, total_qubits, coefficient, spectral_data)

    @staticmethod
    def _compute(coefficient):
        return SpectralData.hermitian(midpoint=coefficient / 2, half_width=abs(coefficient) / 2)

    def compute_spectral_data(self) -> SpectralData:
        return self._compute(self.coefficient)

    def _stored_spectral_data(self) -> Optional[SpectralData]:
        return self._spectral_data

    def num_qubits(self) -> int:
        return self.total_qubits

    def is_hermitian(self) -> bool:
        return True

    def to_dense_matrix(self):
        projector = np.diag([0.0, 1.0]).astype(complex)
        identity = np.eye(2, dtype=complex)
        matrix = np.eye(1, dtype=complex)
        for q in range(self.total_qubits):
            matrix = np.kron(matrix, projector if q == self.qubit else identity)
        return self.coefficient * matrix

    def generate_evolution_operator(self, t, hbar=1.0, **kwargs):
        raise NotImplementedError

    def sign_controlled(self):
        raise NotImplementedError

    def to_pauli_strings(self):
        raise NotImplementedError

    def operator_key(self):
        return (self.key_rank, self.qubit, self.total_qubits)

    def combine_with(self, other):
        return FakeNumberTerm(self.qubit, self.total_qubits, self.coefficient + other.coefficient)

    def __str__(self) -> str:
        return f"{self.coefficient} n_{self.qubit}"

    def __repr__(self) -> str:
        return f"FakeNumberTerm({self.qubit}, {self.total_qubits}, {self.coefficient})"
