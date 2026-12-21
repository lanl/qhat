from abc import ABC, abstractmethod
from typing import ClassVar, FrozenSet, Iterable, Optional, Tuple

from qhat.common import controls
from qhat.common.pauli_string import PauliString
from qhat.common.terms.spectral_data import SpectralData

# Term key_rank values:
# -- Test-only term types should use values > 1,000,000,000.
# -- Leave gaps for term families and new types that interpose between existing types.
# -- The actual _value_ of a key_rank should never matter in any persistent sense, only its
#    relative rank compared to other term types.  That way key_rank values can be changed with no
#    impact so long as they retain the same ordering.
# -- Table of non-test values in use:
#    0: identity (identity terms can be treated specially so they always sort first)
#    10: single Pauli strings
#    200-299: pure-fermionic second-quantization terms (200: Hermitian monomial, 201: Hermitian binomial,
#         202: anti-Hermitian binomial, 210: sign-controlled form of a Hermitian fermionic term)

def shared_term_families(terms: Iterable["BaseTerm"]) -> Optional[FrozenSet[str]]:
    """The families that every term belongs to, ignoring terms that belong to every family.

    E.g. a fermionic and a Pauli term share none, so this raises ValueError; a fermionic and a
    bosonic term share {"second_quantization"}.  Returns None if every term is in every family
    (such as only identities).
    """
    shared = None
    first = {}   # family -> first term seen, for the error message
    for term in terms:
        families = term.term_families
        if families is None:
            continue
        first.setdefault(families, term)
        shared = families if shared is None else shared & families
        if not shared:
            raise ValueError(
                "The terms do not share a term family: " + " and ".join(
                    f"{term} (in {sorted(fams)})" for fams, term in first.items()) + ".")
    return shared


class BaseTerm(ABC):
    """The abstract base class that defines the generic interface for Hamiltonian terms.

    Each subclass sets the class attribute `key_rank`, a unique integer that orders the term types
    among themselves (see `operator_key`).  The comment above this class lists the values in use and
    the conventions for choosing one.

    Terms must be immutable value objects with `__eq__` and `__hash__`, because bloqs such as
    `Trotterization` hold them and need to compare and hash equal when built from equal terms.
    The simplest way to meet this is to make each term class `@attrs.frozen` (see
    `SinglePauliTerm`, which keeps a custom `__init__` with `init=False` and `__attrs_init__`);
    its fields must themselves be immutable and hashable (e.g. tuples, not lists).

    Adding a new term type:
    -- Define the class in a module under `common/terms/`, which is where the tests look for
       term classes.
    -- Register it in `TERM_EXAMPLES` in `common/tests/test_terms.py`: add an entry that maps the
       class to a function returning a list of at least two different terms (the function is
       called several times, and separately built terms must compare equal; it takes keyword
       arguments and passes them to each constructor).  That runs the
       generic tests in `TestTermContract` on your class, which check that:
          -- terms built separately from the same values are equal and hash the same, different
             terms are not equal, and terms work as set members and dict keys;
          -- attributes cannot be reassigned or added;
          -- `num_qubits`, `is_hermitian`, `str` and `repr` return sensible values;
          -- `to_dense_matrix` returns a 2^n x 2^n matrix, which is Hermitian for a term that
             says it is Hermitian;
          -- for a Hermitian term, `sign_controlled` returns a Hermitian term with one more qubit;
          -- for a Hermitian term, `generate_evolution_operator` returns a bloq with a `q`
             register of `num_qubits()` qubits, a `control_phase`, a unitary matrix, an adjoint
             that is the conjugate transpose, and a `ctrl` register when controlled;
          -- for a Hermitian term, `to_pauli_strings` has real coefficients;
          -- for a non-Hermitian term, `sign_controlled`, `generate_evolution_operator` and
             `to_pauli_strings` raise ValueError;
          -- for a Hermitian term, the spectral norm, midpoint and half-width match a dense
             eigenvalue computation and satisfy norm = |midpoint| + half-width; for a
             non-Hermitian term, the midpoint and half-width raise ValueError;
          -- a term built with `with_spectral_data=False` gives the same values on demand and
             compares and hashes equal to one built by default;
          -- `operator_key` is hashable and equal for equal terms, and keys can be sorted; for terms
             with equal keys, `combine_with` returns either a term with the same key or, on exact
             cancellation, a zero `IdentityTerm` (see `combine_with`), and in both cases its matrix
             is the sum of the two matrices; and no key is shared by two term classes, and no
             `key_rank` by two classes.
    -- Term family: set `term_families` (see the attribute below).
    -- Combining like terms and ordering (see "Combining like terms" below): choose an unused
       `key_rank`, and implement `operator_key` and `combine_with`.  A type whose operator could
       be the identity rejects it in its constructor and offers a factory (like `pauli_term`)
       that returns an `IdentityTerm` in that case.
    -- Spectral data (see "Spectral data" below): implement `compute_spectral_data`, add a field
       `_spectral_data` that is excluded from equality, hashing and the repr, accept a
       `with_spectral_data` argument in the constructor, and return the field from
       `_stored_spectral_data`.  `SinglePauliTerm` is the model.
       `test_every_term_class_is_registered` fails if a term class under `common/terms/` has no
       entry.
    -- Put tests for behavior specific to your class in its own class in that file, like
       `TestSinglePauliTerm`.
    """

    key_rank: ClassVar[int]

    # The term families this type belongs to, from narrow to broad, as a frozenset of names; `None`
    # means every family (the identity).  A Hamiltonian needs one family that all its terms share,
    # so a family can sit inside a larger one: a pure-fermionic term is in both "fermionic" and
    # "second_quantization", so it can join a bosonic term in the larger family.  See
    # `shared_term_families`.
    term_families: ClassVar[Optional[FrozenSet[str]]]

    @abstractmethod
    def num_qubits(self) -> int:
        pass

    # TODO: What should the sparse / matrix-free version look like?
    #       -- to_sparse_operator: create a new thing that you can do
    #          > sparse_op = term.to_sparse_operator()
    #          > result = sparse_op @ vector
    #       -- __matmul__: the term itself can do matrix-free operations
    #          > result = term @ vector
    #       This is a future design decision, because we can do a lot already with a dense matrix,
    #       but that doesn't scale well so matrix-free operations will be needed to scale certain
    #       analyses.  So for now we explicitly build a dense matrix (for the "simple" but
    #       poorly-scaling versions of these analyses), and later on we'll address matrix-free
    #       operations.
    @abstractmethod
    def to_dense_matrix(self):
        """The term itself (coefficient included) as a dense complex matrix.

        The matrix is 2^n x 2^n, where n is `num_qubits()`.  Qubit 0 is the leftmost tensor
        factor, so the matrix of "XZ" is kron(X, Z).  It is Hermitian whenever `is_hermitian()` is
        True.  The size grows as 4^n, so this suits small systems only.
        """
        pass

    @abstractmethod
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
        """The bloq for exp(-i * term * t / hbar), or its adjoint, under the given controls.

        The bloq has a `q` register of `num_qubits()` qubits and, if `ctrl_values` is not empty, a
        `ctrl` register (see `common/controls.py`). `Trotterization` also needs the bloq to have
        a `control_phase` attribute, and to support `tensor_contract()`.

        In order to generate a unitary time-evolution operator (which is what this method is
        assumed to do), the term itself must be Hermitian.  Therefore this method should raise
        ValueError for non-Hermitian terms.
        """
        pass

    # TODO: I'm not sure if this sign_controlled method is the right approach for QHAT, but
    #       discussing the issue with QHAT suggests that in a number of cases we care about the
    #       sign-controlled approach may be less expensive than a controlled operation.  It's just
    #       a matter of deciding if this method is the right approach or if we should consider some
    #       other way to implement the idea of a sign-controlled variant.
    @abstractmethod
    def sign_controlled(self):
        """
        Return the sign-controlled version of this Hermitian term T.

        The returned term is
            R_s = -Z_c ⊗ R,
        where Z_c is the Pauli Z operator on qubit c and R is an operator discussed below.  Let
            V = exp(-i * R * t / hbar).
        Then evolution under R_s is
            exp(-i R_s t / hbar) = |0><0| ⊗ exp(+i R t / hbar) + |1><1| ⊗ exp(-i R t / hbar)
                                 = |0><0| ⊗ V† + |1><1| ⊗ V
                                 = S[V].
        In applications such as QPE, S[V] can replace a controlled unitary C[U] when V**2 = U,
        because
            S[V] = (I ⊗ V†) C[U],
        where C[U] is controlled on qubit c.  Thus S[V] and C[U] have the same relative evolution
        between the control-|0> and control-|1> branches.  They give the same phase-register
        measurement distribution in QPE, although S[V] also applies the target-only operation V†.

        This avoids directly implementing C[U]; instead, it evolves under the enlarged generator
        -Z_c ⊗ R.  Whether this is cheaper depends on whether that enlarged generator can be
        simulated efficiently.

        For U = exp(-i T t / hbar), an exact continuous-time choice is R = T / 2.  For an
        approximated circuit (such as a product formula), construct V so that its implemented
        circuit satisfies V**2 = U.

        The derivation above needs T (and therefore R) to be Hermitian: exp(+i R t / hbar) = V†
        only holds for Hermitian R.  Therefore this method should raise ValueError for
        non-Hermitian terms.  The returned term -Z_c ⊗ R is then also Hermitian.
        """
        pass

    @abstractmethod
    def to_pauli_strings(self) -> dict[PauliString, float]:
        """The term as {Pauli string: real coefficient}.

        The coefficients are only all real for a Hermitian term, so this method should raise
        ValueError for non-Hermitian terms.  (A non-Hermitian term can be part of a Hermitian
        Hamiltonian, but only the Hamiltonian's summed coefficients are then real.)
        """
        # TODO: This is a temporary bridge method to be removed once Pauli-based analyses
        #       (eigenvalue bounds, nested-commutator bounds, etc) are updated to use the term
        #       interface.
        pass

    @abstractmethod
    def is_hermitian(self) -> bool:
        """
        Is this term Hermitian (T = T†, aka self-adjoint)?

        For many term types, this will be hard-coded.  But it is implemented as a function for term
        types where it could be Hermitian or not depending on parameter values.
        """
        pass
    # For future development:
    # -- I think is_real_scaled_self_inverse will be needed for qDRIFT: the term is an involutive
    #    (V = V⁻¹, aka self-inverse) operator multiplied by a real, non-zero constant (c ∈ ℝ, c ≠
    #    0); T = c V.
    # -- I think is_unitary will be needed for LCU: the term is unitary (T† = T⁻¹).

    # ---------------------------------------------------------------------------------------------
    # Spectral data
    #
    # Each term can report its spectral norm, midpoint and half-width (see `SpectralData`).  A
    # term stores them when it is built, unless its constructor was told to skip the computation
    # (so that code building many temporary terms can do so cheaply).  A value that is not stored
    # is computed on demand and is not cached, because terms are immutable.  The stored data is
    # derived from the term's other fields, so it must not take part in equality or hashing.

    @abstractmethod
    def compute_spectral_data(self) -> SpectralData:
        """Compute the spectral data of this term from scratch.

        This is the one per-type computation, used both when the term is built and when a value is
        requested but not stored.  For a Hermitian term, return `SpectralData.hermitian(...)`,
        which makes norm = |midpoint| + half-width true by construction.  For a non-Hermitian term,
        return `SpectralData.non_hermitian(largest singular value)`, or raise ValueError if the
        type cannot compute it.
        """
        pass

    @abstractmethod
    def _stored_spectral_data(self) -> Optional[SpectralData]:
        """The spectral data stored at construction, or None if the computation was skipped."""
        pass

    def spectral_data(self) -> SpectralData:
        """The stored spectral data if present, else freshly computed (and not cached)."""
        data = self._stored_spectral_data()
        return self.compute_spectral_data() if data is None else data

    def spectral_norm(self) -> float:
        """The spectral norm (largest singular value; for a Hermitian term, the largest absolute
        eigenvalue)."""
        return self.spectral_data().norm

    def spectral_midpoint(self) -> float:
        """Half the sum of the largest and smallest eigenvalues.  Raises ValueError if the term
        is not Hermitian, because the eigenvalues are then complex and this is undefined."""
        self._require_hermitian_for_spectrum("midpoint")
        return self.spectral_data().midpoint

    def spectral_half_width(self) -> float:
        """Half the difference of the largest and smallest eigenvalues.  Raises ValueError if the
        term is not Hermitian, because the eigenvalues are then complex and this is undefined."""
        self._require_hermitian_for_spectrum("half-width")
        return self.spectral_data().half_width

    def spectral_data_is_exact(self) -> bool:
        """True if the spectral data are the true values, False if they are an enclosure."""
        return self.spectral_data().exact

    def _require_hermitian_for_spectrum(self, name: str) -> None:
        # Decide on Hermiticity here, rather than inferring it from the data, so that a
        # non-Hermitian term can never return a number for these.
        if not self.is_hermitian():
            raise ValueError(
                f"The spectral {name} of {self!r} is undefined because the term is not Hermitian.")

    # ---------------------------------------------------------------------------------------------
    # Combining like terms
    #
    # Terms such as +P and -P that are multiples of the same operator are like terms, and can be
    # replaced by a single term.  This can improve circuit depths in multiple ways, including
    # tighter eigenvalue bounds and less terms in expansion methods such as Trotterization.

    @abstractmethod
    def operator_key(self):
        """A hashable, ordered value that identifies the operator this term is a multiple of.

        Terms with equal keys are like terms and can be combined with `combine_with`.  The keys of
        all terms, of any type, are totally ordered, so sorting by this key gives the lexicographic
        order of the operators (ignoring coefficients).  Build it as `(self.key_rank, payload)`:
        `key_rank` is the class's own number, so terms of different types never combine and
        compare by rank, and the payload is compared only between terms of the same type, so it
        need only be ordered within the type.
        """
        pass

    @abstractmethod
    def combine_with(self, other):
        """The sum of this term and a like term `other` (one with the same `operator_key`).

        The result has the same key.  Its coefficient may be zero: the calling site, not the term,
        decides whether to drop it.  A term that cannot hold a zero coefficient (such as the
        fermionic terms) instead returns `IdentityTerm(num_qubits, 0.0)` when the sum is exactly
        zero; the caller (`_combine_like_terms`) treats that as an exact cancellation.  Raises
        ValueError if `other` is not a like term.
        """
        pass

    @abstractmethod
    def __str__(self) -> str:
        pass

    @abstractmethod
    def __repr__(self) -> str:
        pass

