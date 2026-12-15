from typing import Optional, Tuple

import attrs

from qhat.common import controls
from qhat.common.pauli_string import PauliString
from qhat.common.terms.excitation_rotation_evolution import ExcitationRotationEvolution
from qhat.common.terms.fermion_encoding import JW, FermionEncoding, as_encoding
from qhat.common.terms.fermionic_term import (
    FermionicTerm, WeightedWord, orient_transfer, transfer_words, validate_amplitude,
    validate_num_qubits, validate_transfer)
from qhat.common.terms.sign_controlled_fermionic_term import SignControlledFermionicTerm
from qhat.common.terms.spectral_data import SpectralData


@attrs.frozen(init=False, repr=False)
class HermitianBinomialTerm(FermionicTerm):
    """A hop g T + conj(g) T^+, where T = n_occupied a+_create ... a_annihilate ... moves particles.

    E.g. `HermitianBinomialTerm(12, (0,), (2,), (1,), 0.5 - 0.3j)` is
    g n_1 a+_0 a_2 + conj(g) n_1 a+_2 a_0 with g = 0.5 - 0.3j, on 12 orbitals.

    `create` must sort before `annihilate` (as tuples), so each operator has one form; use
    `hermitian_binomial_term` to build from either orientation.  `occupied` may be empty, the
    amplitude must be nonzero.  Immutable, with equality and hash based on all fields.

    Spectral data (see `BaseTerm`): the eigenvalues lie in -|g|, 0, |g|, so the midpoint is 0 and
    the half-width is |g|.
    """

    key_rank = 201

    _num_qubits: int
    create: Tuple[int, ...]
    annihilate: Tuple[int, ...]
    occupied: Tuple[int, ...]
    coefficient: complex
    _spectral_data: Optional[SpectralData] = attrs.field(default=None, eq=False, repr=False)
    encoding: FermionEncoding = JW

    def __init__(self, num_qubits: int, create: Tuple[int, ...], annihilate: Tuple[int, ...],
                 occupied: Tuple[int, ...], coefficient, with_spectral_data: bool = True,
                 encoding=JW):
        """`coefficient` is the amplitude g.  `with_spectral_data=False` skips computing the
        spectral data at construction (it is then computed on demand); it does not affect
        equality.  `encoding` is "JW", "BK", a `FermionEncoding` or a mapping function."""
        num_qubits = validate_num_qubits(num_qubits)
        create, annihilate, occupied = validate_transfer(num_qubits, create, annihilate, occupied)
        coefficient = validate_amplitude("coefficient of a binomial term", coefficient)
        spectral_data = self._compute_spectral_data(coefficient) if with_spectral_data else None
        self.__attrs_init__(num_qubits, create, annihilate, occupied, coefficient, spectral_data,
                             as_encoding(encoding))

    @staticmethod
    def _compute_spectral_data(coefficient: complex) -> SpectralData:
        return SpectralData.hermitian(midpoint=0.0, half_width=abs(coefficient))

    def compute_spectral_data(self) -> SpectralData:
        return self._compute_spectral_data(self.coefficient)

    def _stored_spectral_data(self) -> Optional[SpectralData]:
        return self._spectral_data

    def _weighted_words(self) -> Tuple[WeightedWord, ...]:
        return transfer_words(
            self.coefficient, self.create, self.annihilate, self.occupied, reverse_sign=1)

    def _with_coefficient(self, coefficient):
        return HermitianBinomialTerm(
            self._num_qubits, self.create, self.annihilate, self.occupied, coefficient,
            encoding=self.encoding)

    def is_hermitian(self) -> bool:
        return True

    def operator_key(self):
        return (self.key_rank, self._num_qubits, self.create, self.annihilate, self.occupied)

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
        """The `ExcitationRotationEvolution` of this term; `SignControlledFermionicTerm` passes
        `num_sign_controls`.  `options` are the bloq's adjoint and control fields."""
        return self._in_encoding(ExcitationRotationEvolution(
            self._num_qubits, self.create, self.annihilate, self.occupied, self.coefficient, t,
            hbar, num_sign_controls=num_sign_controls, **options))

    def sign_controlled(self):
        return SignControlledFermionicTerm(self)

    # The Pauli bridge stays unsupported for native terms (the plan's decision 3).
    def to_pauli_strings(self) -> dict[PauliString, float]:
        raise NotImplementedError("Fermionic terms do not support conversion to Pauli strings.")

    def __str__(self) -> str:
        return (f"B({self.coefficient:.3e}) create {self.create} annihilate {self.annihilate}"
                f" occupied {self.occupied}")

    def __repr__(self) -> str:
        encoding = "" if self.encoding == JW else f", encoding={self.encoding.name!r}"
        return (f"HermitianBinomialTerm({self._num_qubits}, {self.create}, {self.annihilate}, "
                f"{self.occupied}, {self.coefficient}{encoding})")


def hermitian_binomial_term(num_qubits: int, create: Tuple[int, ...], annihilate: Tuple[int, ...],
                            occupied: Tuple[int, ...], coefficient, encoding=JW):
    """A tuple with the term for `g n_occupied a+_create a_annihilate + conj(g) (the reverse)`,
    or an empty tuple if g = 0 (an empty contribution to a sum).

    Accepts either orientation.  If `annihilate` sorts before `create`, the two are swapped and g
    becomes conj(g), which describes the same operator.  E.g. g = 1 + 2j on create (1,),
    annihilate (0,) is the term with create (0,), annihilate (1,) and amplitude 1 - 2j.
    """
    num_qubits = validate_num_qubits(num_qubits)
    create, annihilate, swapped = orient_transfer(create, annihilate)
    create, annihilate, occupied = validate_transfer(num_qubits, create, annihilate, occupied)
    coefficient = validate_amplitude("coefficient of a binomial term", coefficient, allow_zero=True)
    if coefficient == 0:
        return ()
    if swapped:
        coefficient = coefficient.conjugate()
    return (HermitianBinomialTerm(num_qubits, create, annihilate, occupied, coefficient, encoding=encoding),)
