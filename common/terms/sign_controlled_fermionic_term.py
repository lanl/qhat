from numbers import Integral
from typing import Optional, Tuple

import attrs
import numpy as np

from qhat.common import controls
from qhat.common.pauli_string import PauliString
from qhat.common.terms.base_term import BaseTerm
from qhat.common.terms.fermionic_term import FermionicTerm
from qhat.common.terms.identity_term import IdentityTerm
from qhat.common.terms.spectral_data import SpectralData


@attrs.frozen(init=False, repr=False)
class SignControlledFermionicTerm(BaseTerm):
    """The sign-controlled form -Z_c (x) T of a Hermitian fermionic term T (see
    `BaseTerm.sign_controlled`), with the sign qubit c first.

    -Z_c (x) T = 2 n_c T - T is a sum of two fermionic terms, so it needs its own type.  Its
    evolution over time t is exp(+i T t / hbar) on c = |0> and exp(-i T t / hbar) on c = |1>; the
    half time of sign-controlled QPE is the caller's (`Trotterization.square_root`), not applied
    here.  Calling `sign_controlled` again adds another sign qubit in front: with k of them the
    term is (-1)^k Z_0 ... Z_{k-1} (x) T.

    E.g. `HermitianMonomialTerm(3, (0, 2), 0.7).sign_controlled()` is this term with
    `num_sign_controls=1` on 4 qubits: -0.7 Z_0 n_1 n_3 in the qubits of the result.

    Spectral data (see `BaseTerm`): the eigenvalues are those of T and their negatives (and 0), so
    the midpoint is 0 and the half-width is the norm of T.
    """

    key_rank = 210
    term_families = frozenset({"fermionic", "second_quantization"})

    term: FermionicTerm
    num_sign_controls: int
    _spectral_data: Optional[SpectralData] = attrs.field(default=None, eq=False, repr=False)

    def __init__(self, term: FermionicTerm, num_sign_controls: int = 1,
                 with_spectral_data: bool = True):
        """`term` is a Hermitian fermionic term with an evolution circuit (a monomial or a
        Hermitian binomial).  `with_spectral_data=False` skips computing the spectral data at
        construction (it is then computed on demand); it does not affect equality."""
        if not isinstance(term, FermionicTerm):
            raise TypeError(f"SignControlledFermionicTerm needs a fermionic term, not {term!r}.")
        if not term.is_hermitian():
            raise ValueError(f"Cannot sign-control {term!r}: it is not Hermitian.")
        if (isinstance(num_sign_controls, bool) or not isinstance(num_sign_controls, Integral)
                or num_sign_controls < 1):
            raise ValueError(f"num_sign_controls must be a positive integer, "
                             f"not {num_sign_controls!r}.")
        num_sign_controls = int(num_sign_controls)
        spectral_data = self._compute_spectral_data(term) if with_spectral_data else None
        self.__attrs_init__(term, num_sign_controls, spectral_data)

    @staticmethod
    def _compute_spectral_data(term: FermionicTerm) -> SpectralData:
        return SpectralData.hermitian(midpoint=0.0, half_width=term.spectral_norm())

    def compute_spectral_data(self) -> SpectralData:
        return self._compute_spectral_data(self.term)

    def _stored_spectral_data(self) -> Optional[SpectralData]:
        return self._spectral_data

    def num_qubits(self) -> int:
        return self.num_sign_controls + self.term.num_qubits()

    def is_hermitian(self) -> bool:
        return True

    def to_dense_matrix(self):
        result = self.term.to_dense_matrix()
        for _ in range(self.num_sign_controls):
            result = np.kron(np.diag([-1.0, 1.0]), result)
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
        # The term's own circuit with sign qubits in front (see `DensityPhaseEvolution` and
        # `ExcitationRotationEvolution`).
        controls.validate_omit_control_phase(
            "SignControlledFermionicTerm", omit_control_phase, tuple(ctrl_values),
            controlled_rotation_method)
        return self.term._evolution_bloq(
            t, hbar, is_adjoint=is_adjoint, ctrl_values=ctrl_values,
            multi_control_method=multi_control_method,
            controlled_rotation_method=controlled_rotation_method,
            num_sign_controls=self.num_sign_controls)

    def sign_controlled(self):
        return SignControlledFermionicTerm(self.term, self.num_sign_controls + 1)

    def to_pauli_strings(self) -> dict[PauliString, float]:
        raise NotImplementedError("Fermionic terms do not support conversion to Pauli strings.")

    def operator_key(self):
        return (self.key_rank, self.num_sign_controls, self.term.operator_key())

    def combine_with(self, other):
        if other.operator_key() != self.operator_key():
            raise ValueError(f"{self!r} and {other!r} are not like terms.")
        combined = self.term.combine_with(other.term)
        if isinstance(combined, IdentityTerm):
            return IdentityTerm(self.num_qubits(), 0.0)
        return SignControlledFermionicTerm(combined, self.num_sign_controls)

    def __str__(self) -> str:
        return f"(-Z)^{self.num_sign_controls} x [{self.term}]"

    def __repr__(self) -> str:
        return f"SignControlledFermionicTerm({self.term!r}, {self.num_sign_controls})"
