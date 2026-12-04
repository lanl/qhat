from abc import ABC, abstractmethod
from typing import Hashable, Optional, Tuple

from qhat.common import controls
from qhat.common.pauli_string import PauliString
from qhat.common.terms.spectral_data import SpectralData

class BaseTerm(ABC):
    """The abstract base class that defines the generic interface for Hamiltonian terms.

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
          -- a term built with `compute_spectral_data=False` gives the same values on demand and
             compares and hashes equal to one built by default;
          -- terms with the same non-None `like_term_key` combine into a term with that key whose
             matrix is the sum of theirs.
    -- Spectral data (see "Spectral data" below): implement `compute_spectral_data`, add a field
       `_spectral_data` that is excluded from equality, hashing and the repr, accept a
       `compute_spectral_data` argument in the constructor, and return the field from
       `_stored_spectral_data`.  `SinglePauliTerm` is the model.
    -- Optionally, override `like_term_key` and `combined_with` if terms of the type can be
       combined into one (the tests check the combined term's matrix is the sum of the two).
       `test_every_term_class_is_registered` fails if a term class under `common/terms/` has no
       entry.
    -- Put tests for behavior specific to your class in its own class in that file, like
       `TestSinglePauliTerm`.
    """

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
    # Terms such as +P and -P that are multiples of the same operator can be replaced by a single
    # term.  This matters for bounds on the spectrum: summing the norms of +P and -P gives 2|c|
    # even though they cancel.  A term type opts in by overriding both methods below; the default is
    # that terms of that type cannot be combined.
    #
    # TODO: PROVISIONAL.  This interface was added only so that `Hamiltonian.compute_spectrum_bounds`
    #       can combine terms of any type, and it has not been designed against the other places
    #       that combine terms.  A general term-combining design must account for all of them:
    #       -- `Hamiltonian.from_pauli_strings` merges duplicate Pauli strings at construction.
    #          Other constructors, including `Hamiltonian(...)` itself, do not combine anything.
    #       -- `Hamiltonian.to_pauli_strings` (a temporary bridge) sums coefficients per string.
    #       -- `Hamiltonian.shift_energy` finds the identity term (a SinglePauliTerm with the
    #          empty string) and adds to its coefficient; it also drops the term if the shift
    #          cancels it.
    #       -- `Hamiltonian.compute_spectrum_bounds` combines like terms via this interface and
    #          separates the identity (recognized by type) before doing so.  For a Hamiltonian
    #          built by `from_pauli_strings` this repeats work that was already done, which was
    #          accepted to avoid changing the term list that Trotterization sees.
    #       -- `Trotterization` (`combine_terms`, in `common/trotter_flattened.py`) merges
    #          *adjacent* identical terms in the expanded step sequence.  That depends on the
    #          order of terms, unlike the order-independent combining here.
    #       Open questions: should combining happen once, in the `Hamiltonian` constructor?  Is
    #       the identity a distinct term type?  Should combining be allowed to change the term
    #       order used by Trotterization?  Should combining across types (e.g. two diagonal
    #       operators) be possible?

    def like_term_key(self) -> Optional[Hashable]:
        """A hashable key such that two terms of the same type with equal keys can be combined
        with `combined_with`, or None (the default) if this term cannot be combined."""
        return None

    def combined_with(self, other: "BaseTerm") -> "BaseTerm":
        """A single term equal to the sum of this term and `other`, which must be of the same
        type and have the same `like_term_key()`."""
        raise NotImplementedError(f"{type(self).__name__} does not define a combining rule.")

    @abstractmethod
    def __str__(self) -> str:
        pass

    @abstractmethod
    def __repr__(self) -> str:
        pass

