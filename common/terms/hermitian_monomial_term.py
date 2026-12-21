from typing import Optional, Tuple

import attrs

from qhat.common import controls
from qhat.common.density_phase_evolution import DensityPhaseEvolution
from qhat.common.hermiticity import require_real_scalar
from qhat.common.pauli_string import PauliString
from qhat.common.terms.fermion_encoding import JW, FermionEncoding, as_encoding
from qhat.common.terms.fermionic_term import (
    FermionicTerm, WeightedWord, validate_num_qubits, validate_orbitals)
from qhat.common.terms.identity_term import IdentityTerm
from qhat.common.terms.sign_controlled_fermionic_term import SignControlledFermionicTerm
from qhat.common.terms.spectral_data import SpectralData


@attrs.frozen(init=False, repr=False)
class HermitianMonomialTerm(FermionicTerm):
    """A real energy c that applies when every orbital in `occupied` is filled: c n_a n_b ....

    E.g. -0.7 n_0 n_3 on 12 orbitals is `HermitianMonomialTerm(12, (0, 3), -0.7)`.  The register
    width is stored, so the term reports `num_qubits() == 12` whatever orbitals it names.

    `occupied` must be nonempty and `coefficient` nonzero, so the term is never a multiple of the
    identity (use `IdentityTerm` for that).  Immutable, with equality and hash based on all three
    fields (`encoding`, JW unless given, is one of them).

    Spectral data (see `BaseTerm`): the eigenvalues are 0 and c, so the midpoint is c/2 and the
    half-width is |c|/2.
    """

    key_rank = 200

    _num_qubits: int
    occupied: Tuple[int, ...]
    coefficient: float
    _spectral_data: Optional[SpectralData] = attrs.field(default=None, eq=False, repr=False)
    encoding: FermionEncoding = JW

    def __init__(self, num_qubits: int, occupied: Tuple[int, ...], coefficient,
                 with_spectral_data: bool = True, encoding=JW):
        """`with_spectral_data=False` skips computing the spectral data at construction (it is
        then computed on demand); it does not affect equality.  `encoding` is "JW", "BK", a
        `FermionEncoding` or a mapping function."""
        num_qubits = validate_num_qubits(num_qubits)
        occupied = validate_orbitals("occupied", occupied, num_qubits)
        if not occupied:
            raise ValueError(
                "occupied must name at least one orbital; use IdentityTerm for a constant.")
        coefficient = require_real_scalar("coefficient of a monomial term", coefficient)
        if coefficient == 0.0:
            raise ValueError("The coefficient of a monomial term must be nonzero.")
        spectral_data = self._compute_spectral_data(coefficient) if with_spectral_data else None
        self.__attrs_init__(num_qubits, occupied, coefficient, spectral_data, as_encoding(encoding))

    @staticmethod
    def _compute_spectral_data(coefficient: float) -> SpectralData:
        return SpectralData.hermitian(midpoint=coefficient / 2, half_width=abs(coefficient) / 2)

    def compute_spectral_data(self) -> SpectralData:
        return self._compute_spectral_data(self.coefficient)

    def _stored_spectral_data(self) -> Optional[SpectralData]:
        return self._spectral_data

    def _weighted_words(self) -> Tuple[WeightedWord, ...]:
        return (WeightedWord(self.coefficient, self.occupied, (), ()),)

    def _with_coefficient(self, coefficient):
        return HermitianMonomialTerm(
            self._num_qubits, self.occupied, coefficient, encoding=self.encoding)

    def is_hermitian(self) -> bool:
        return True

    def operator_key(self):
        return (self.key_rank, self._num_qubits, self.occupied)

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
        controls.validate_omit_control_phase(
            type(self).__name__, omit_control_phase, tuple(ctrl_values), controlled_rotation_method)
        return self._evolution_bloq(
            t, hbar, is_adjoint=is_adjoint, ctrl_values=ctrl_values,
            multi_control_method=multi_control_method,
            controlled_rotation_method=controlled_rotation_method)

    def _evolution_bloq(self, t, hbar, *, num_sign_controls=0, **options):
        """The `DensityPhaseEvolution` of this term; `SignControlledFermionicTerm` passes
        `num_sign_controls`.  `options` are the bloq's adjoint and control fields."""
        return self._in_encoding(DensityPhaseEvolution(
            self._num_qubits, self.occupied, self.coefficient, t, hbar,
            num_sign_controls=num_sign_controls, **options))

    def sign_controlled(self):
        return SignControlledFermionicTerm(self)

    # The Pauli bridge stays unsupported for native terms (the plan's decision 3).
    def to_pauli_strings(self) -> dict[PauliString, float]:
        raise NotImplementedError("Fermionic terms do not support conversion to Pauli strings.")

    def __str__(self) -> str:
        return f"{self.coefficient:10.3e} " + " ".join(f"n_{p}" for p in self.occupied)

    def __repr__(self) -> str:
        encoding = "" if self.encoding == JW else f", encoding={self.encoding.name!r}"
        return (f"HermitianMonomialTerm({self._num_qubits}, {self.occupied}, "
                f"{self.coefficient}{encoding})")


def monomial_term(num_qubits: int, occupied: Tuple[int, ...], coefficient, encoding=JW):
    """A tuple with the term for `coefficient * n_a n_b ...`, or an empty tuple if it is zero.

    An empty `occupied` is the identity, so it gives `IdentityTerm(num_qubits, coefficient)`.
    The identity has no encoding.  E.g. `monomial_term(4, (1,), 0.3)` is `(HermitianMonomialTerm(4, (1,), 0.3),)`,
    `monomial_term(4, (), 0.3)` is `(IdentityTerm(4, 0.3),)` and a zero gives `()`.
    """
    num_qubits = validate_num_qubits(num_qubits)
    occupied = validate_orbitals("occupied", occupied, num_qubits)
    coefficient = require_real_scalar("coefficient of a monomial term", coefficient)
    if coefficient == 0.0:
        return ()
    if not occupied:
        return (IdentityTerm(num_qubits, coefficient),)
    return (HermitianMonomialTerm(num_qubits, occupied, coefficient, encoding=encoding),)
