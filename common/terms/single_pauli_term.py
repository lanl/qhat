from typing import Optional, Tuple

import attrs
import numpy as np

from qhat.common import controls
from qhat.common.hermiticity import require_real_scalar
from qhat.common.pauli_string import PAULI_MATRICES, PauliString, as_pauli_string
from qhat.common.pauli_string_evolution import PauliStringEvolution
from qhat.common.terms.base_term import BaseTerm
from qhat.common.terms.identity_term import IdentityTerm
from qhat.common.terms.spectral_data import SpectralData


def pauli_bitmasks(pauli_string: PauliString) -> Tuple[int, int]:
    """Return `(x_mask, z_mask)`, Python ints with bit q set where qubit q has an X or Y (x_mask)
    or a Z or Y (z_mask).  Python ints have no width limit, so any number of qubits works.

    E.g. "XYZ" gives x_mask = 0b011 and z_mask = 0b110.
    """
    x_mask = 0
    z_mask = 0
    for qubit, letter in pauli_string.to_sparse():
        if letter != "Z":
            x_mask |= 1 << qubit
        if letter != "X":
            z_mask |= 1 << qubit
    return x_mask, z_mask


@attrs.frozen(init=False, repr=False)
class SinglePauliTerm(BaseTerm):
    """A single Pauli string as a term in a Hamiltonian.

    Specifically, this holds a Pauli string with a real-valued coefficient, guaranteeing
    hermiticity.

    Immutable, with equality and hash based on the Pauli string and coefficient; to change the
    coefficient, replace the term with a new one.

    The identity is not allowed (the constructor raises ValueError); use `IdentityTerm`, or
    `pauli_term` to choose the right type for incoming data.

    Spectral data (see `BaseTerm`): the eigenvalues of a Pauli string P are +1 and -1, so c*P has
    midpoint 0, half-width |c| and norm |c|.
    """

    key_rank = 10
    term_families = frozenset({"pauli", "qubit"})

    pauli_string: PauliString
    coefficient: float
    _spectral_data: Optional[SpectralData] = attrs.field(default=None, eq=False, repr=False)
    # Bitmasks of the Pauli string (see `pauli_bitmasks`), computed once at construction so that
    # `commutes` is a few integer operations.  Derived from `pauli_string`, so left out of
    # equality, hash and repr.  They have no default, so building a term without them fails
    # instead of giving masks of 0, which would make `commutes` report every pair as commuting.
    _x_mask: int = attrs.field(eq=False, repr=False, kw_only=True)
    _z_mask: int = attrs.field(eq=False, repr=False, kw_only=True)

    def __init__(self, pauli_string, coefficient, num_qubits: Optional[int] = None,
                 with_spectral_data: bool = True):
        """`pauli_string` is a PauliString, a dense string, or sparse operators (which need
        `num_qubits`).  `with_spectral_data=False` skips computing the spectral data at
        construction (it is then computed on demand); it does not affect equality."""
        pauli_string = as_pauli_string(pauli_string, num_qubits)
        if pauli_string.is_identity():
            raise ValueError(
                f"SinglePauliTerm cannot be the identity ({pauli_string}); use IdentityTerm, or "
                "pauli_term to choose the right type.")
        # Ensure coefficient is real (else Hamiltonian cannot be Hermitian) and force to a real
        # data type before storing
        coefficient = require_real_scalar(f"coefficient of {pauli_string}", coefficient)
        spectral_data = (
            self._compute_spectral_data(pauli_string, coefficient) if with_spectral_data else None)
        x_mask, z_mask = pauli_bitmasks(pauli_string)
        self.__attrs_init__(pauli_string, coefficient, spectral_data, x_mask=x_mask, z_mask=z_mask)

    @staticmethod
    def _compute_spectral_data(pauli_string: PauliString, coefficient: float) -> SpectralData:
        return SpectralData.hermitian(midpoint=0.0, half_width=abs(coefficient))

    def compute_spectral_data(self) -> SpectralData:
        return self._compute_spectral_data(self.pauli_string, self.coefficient)

    def _stored_spectral_data(self) -> Optional[SpectralData]:
        return self._spectral_data

    def num_qubits(self) -> int:
        return self.pauli_string.num_qubits

    def to_dense_matrix(self):
        dense_str = self.pauli_string.to_dense()
        result = self.coefficient * PAULI_MATRICES[dense_str[0]]
        # Sequential Kronecker products build intermediate matrices, but each is a quarter the size
        # of the next, so together they add only about 1/3 to the cost of the final 2^n x 2^n
        # matrix, which dominates anyway.  A Pauli string has one nonzero per row, so a bit-mask
        # construction could avoid the intermediates, but it is not worth the added complexity
        # unless profiling shows this is a hot spot.
        for char in dense_str[1:]:
            result = np.kron(result, PAULI_MATRICES[char])
        return result

    def generate_evolution_operator(
        self,
        t: float,
        hbar: float = 1.0,
        *,
        is_adjoint: bool = False,
        ctrl_values: Tuple[int, ...] = (),
        multi_control_method: str = controls.DEFAULT_MULTI_CONTROL_METHOD,
        controlled_rotation_method: str = controls.DEFAULT_CONTROLLED_ROTATION_METHOD,
        omit_control_phase: bool = False,
    ):
        # Single Pauli string terms with real coefficients (which is what this type models) are
        # always Hermitian, so no need to re-verify hermiticity.
        return PauliStringEvolution(
            self.dense_string(), self.coefficient, t, hbar,
            is_adjoint=is_adjoint,
            ctrl_values=ctrl_values,
            multi_control_method=multi_control_method,
            controlled_rotation_method=controlled_rotation_method,
            omit_control_phase=omit_control_phase,
        )

    def sign_controlled(self):
        # Always Hermitian (see generate_evolution_operator), so no need to re-verify hermiticity.
        return SinglePauliTerm('Z' + self.dense_string(), -self.coefficient)

    def to_pauli_strings(self) -> dict[PauliString, float]:
        # Always Hermitian (see generate_evolution_operator), so no need to re-verify hermiticity.
        return {self.pauli_string : self.coefficient}

    def dense_string(self) -> str:
        return self.pauli_string.to_dense()

    def is_hermitian(self) -> bool:
        return True

    def operator_key(self):
        return (self.key_rank, self.pauli_string)

    def combine_with(self, other):
        if other.operator_key() != self.operator_key():
            raise ValueError(f"{self!r} and {other!r} are not like terms.")
        return SinglePauliTerm(self.pauli_string, self.coefficient + other.coefficient)

    def __str__(self) -> str:
        return f"{self.coefficient:10.3e} {self.dense_string()}"

    def __repr__(self) -> str:
        return f"SinglePauliTerm({self.dense_string()}, {self.coefficient})"



def pauli_term(pauli_string, coefficient, num_qubits: Optional[int] = None,
               with_spectral_data: bool = True):
    """Build an `IdentityTerm` if the Pauli string is the identity, else a `SinglePauliTerm`.

    `pauli_string` is a PauliString, a dense string, or sparse operators (which need `num_qubits`).
    """
    pauli_string = as_pauli_string(pauli_string, num_qubits)
    if pauli_string.is_identity():
        return IdentityTerm(
            pauli_string.num_qubits, coefficient, with_spectral_data=with_spectral_data)
    return SinglePauliTerm(pauli_string, coefficient, with_spectral_data=with_spectral_data)
