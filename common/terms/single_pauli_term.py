from typing import Optional, Tuple

import attrs
import numpy as np

from qhat.common import controls
from qhat.common.hermiticity import require_real_scalar
from qhat.common.pauli_string import PAULI_MATRICES, PauliString
from qhat.common.pauli_string_evolution import PauliStringEvolution
from qhat.common.terms.base_term import BaseTerm
from qhat.common.terms.spectral_data import SpectralData

@attrs.frozen(init=False, repr=False)
class SinglePauliTerm(BaseTerm):
    """A single Pauli string as a term in a Hamiltonian.

    Specifically, this holds a Pauli string with a real-valued coefficient, guaranteeing
    hermiticity.

    Immutable, with equality and hash based on the Pauli string and coefficient; to change the
    coefficient, replace the term with a new one.

    Spectral data (see `BaseTerm`): for the identity string the term is c*I, with midpoint c and
    half-width 0.  For any other Pauli string P the eigenvalues are +1 and -1, so c*P has midpoint
    0 and half-width |c|.  Either way the norm is |c|.
    """

    pauli_string: PauliString
    coefficient: float
    _spectral_data: Optional[SpectralData] = attrs.field(default=None, eq=False, repr=False)

    def __init__(self, pauli_string, coefficient, num_qubits: Optional[int] = None,
                 with_spectral_data: bool = True):
        """`pauli_string` is a PauliString, a dense string, or sparse operators (which need
        `num_qubits`).  `with_spectral_data=False` skips computing the spectral data at
        construction (it is then computed on demand); it does not affect equality."""
        # Verify the Pauli string
        if isinstance(pauli_string, str):
            pauli_string = PauliString.from_dense(pauli_string)
        elif not isinstance(pauli_string, PauliString):
            if num_qubits is None:
                raise ValueError("num_qubits is required for a sparse Pauli string.")
            # PauliString.from_sparse will flag any invalid formats for us
            pauli_string = PauliString.from_sparse(pauli_string, num_qubits)
        # Ensure coefficient is real (else Hamiltonian cannot be Hermitian) and force to a real
        # data type before storing
        coefficient = require_real_scalar(f"coefficient of {pauli_string}", coefficient)
        spectral_data = (
            self._compute_spectral_data(pauli_string, coefficient) if with_spectral_data else None)
        self.__attrs_init__(pauli_string, coefficient, spectral_data)

    @staticmethod
    def _compute_spectral_data(pauli_string: PauliString, coefficient: float) -> SpectralData:
        if pauli_string.to_sparse() == ():
            return SpectralData.hermitian(midpoint=coefficient, half_width=0.0)
        return SpectralData.hermitian(midpoint=0.0, half_width=abs(coefficient))

    def compute_spectral_data(self) -> SpectralData:
        return self._compute_spectral_data(self.pauli_string, self.coefficient)

    def _stored_spectral_data(self) -> Optional[SpectralData]:
        return self._spectral_data

    def like_term_key(self):
        return self.pauli_string

    def combined_with(self, other: "SinglePauliTerm") -> "SinglePauliTerm":
        if not isinstance(other, SinglePauliTerm) or other.pauli_string != self.pauli_string:
            raise ValueError(f"Cannot combine {self!r} with {other!r}.")
        return SinglePauliTerm(self.pauli_string, self.coefficient + other.coefficient)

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

    def __str__(self) -> str:
        return f"{self.coefficient:10.3e} {self.dense_string()}"

    def __repr__(self) -> str:
        return f"SinglePauliTerm({self.dense_string()}, {self.coefficient})"

