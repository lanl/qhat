from numbers import Integral
from typing import Optional, Tuple

import attrs
import numpy as np

from qhat.common import controls
from qhat.common.hermiticity import require_real_scalar
from qhat.common.pauli_string import PauliString
from qhat.common.pauli_string_evolution import PauliStringEvolution
from qhat.common.terms.base_term import BaseTerm
from qhat.common.terms.spectral_data import SpectralData

@attrs.frozen(init=False, repr=False)
class IdentityTerm(BaseTerm):
    """The identity times a real coefficient, c*I, as a term in a Hamiltonian.

    The identity is its own type so that every identity contribution combines into one term, which
    can be handled specially (it commutes with everything).  Other term types reject the identity;
    use a term factor to build the right type from incoming data (see SinglePauliTerm for an
    example of how to handle this).

    Immutable, with equality and hash based on the number of qubits and the coefficient.

    Spectral data (see `BaseTerm`): the only eigenvalue is c, so the midpoint is c, the half-width
    is 0 and the norm is |c|.
    """

    key_rank = 0
    term_families = None   # the identity belongs to every family

    _num_qubits: int
    coefficient: float
    _spectral_data: Optional[SpectralData] = attrs.field(default=None, eq=False, repr=False)

    def __init__(self, num_qubits: int, coefficient, with_spectral_data: bool = True):
        """`with_spectral_data=False` skips computing the spectral data at construction (it is
        then computed on demand); it does not affect equality."""
        if isinstance(num_qubits, bool) or not isinstance(num_qubits, Integral):
            raise TypeError(f"num_qubits must be an integer, not {num_qubits!r}.")
        if num_qubits < 1:
            raise ValueError(f"num_qubits must be a positive integer, not {num_qubits!r}.")
        coefficient = require_real_scalar("coefficient of the identity term", coefficient)
        spectral_data = self._compute_spectral_data(coefficient) if with_spectral_data else None
        self.__attrs_init__(int(num_qubits), coefficient, spectral_data)

    @staticmethod
    def _compute_spectral_data(coefficient: float) -> SpectralData:
        return SpectralData.hermitian(midpoint=coefficient, half_width=0.0)

    def compute_spectral_data(self) -> SpectralData:
        return self._compute_spectral_data(self.coefficient)

    def _stored_spectral_data(self) -> Optional[SpectralData]:
        return self._spectral_data

    def num_qubits(self) -> int:
        return self._num_qubits

    def is_hermitian(self) -> bool:
        return True

    def to_dense_matrix(self):
        return self.coefficient * np.eye(2 ** self._num_qubits, dtype=complex)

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
        # An all-identity string adds only a global (or controlled) phase, and no other gates.
        # `Trotterization` factors the identity out of its sequence (`identity_coefficient`) and
        # applies this once, for the full time.
        return PauliStringEvolution(
            "I" * self._num_qubits, self.coefficient, t, hbar,
            is_adjoint=is_adjoint,
            ctrl_values=ctrl_values,
            multi_control_method=multi_control_method,
            controlled_rotation_method=controlled_rotation_method,
            omit_control_phase=omit_control_phase,
        )

    def sign_controlled(self):
        # -Z_c (x) c*I is a Pauli term.  Imported here because `single_pauli_term` imports this
        # module (for `pauli_term`).
        from qhat.common.terms.single_pauli_term import SinglePauliTerm
        return SinglePauliTerm("Z" + "I" * self._num_qubits, -self.coefficient)

    def to_pauli_strings(self) -> dict[PauliString, float]:
        return {PauliString.from_dense("I" * self._num_qubits): self.coefficient}

    def operator_key(self):
        return (self.key_rank, self._num_qubits)

    def combine_with(self, other):
        if other.operator_key() != self.operator_key():
            raise ValueError(f"{self!r} and {other!r} are not like terms.")
        return IdentityTerm(self._num_qubits, self.coefficient + other.coefficient)

    def __str__(self) -> str:
        return f"{self.coefficient:10.3e} {'I' * self._num_qubits}"

    def __repr__(self) -> str:
        return f"IdentityTerm({self._num_qubits}, {self.coefficient})"
