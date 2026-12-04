from abc import ABC, abstractmethod
from typing import Tuple

from qhat.common import controls
from qhat.common.pauli_string import PauliString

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
       called several times, and separately built terms must compare equal).  That runs the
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
             `to_pauli_strings` raise ValueError.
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

    @abstractmethod
    def __str__(self) -> str:
        pass

    @abstractmethod
    def __repr__(self) -> str:
        pass

