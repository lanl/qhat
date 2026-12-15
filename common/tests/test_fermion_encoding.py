"""
The Bravyi-Kitaev (BK) encoding of the native fermionic terms: matrices and circuits.

The matrix oracle is OpenFermion: each term is rewritten here as a `FermionOperator` and mapped
with `jordan_wigner` or `bravyi_kitaev`, sharing no code with the terms' own dense reader.  The
circuit oracle is `expm` of that matrix.  Values are non-special (complex amplitudes, negative
coefficients and times, hbar != 1, widths that are not powers of two).
"""

import attrs
import numpy as np
import pytest
from openfermion import FermionOperator, bravyi_kitaev, get_sparse_operator, jordan_wigner
from openfermion.transforms import bravyi_kitaev_code
from scipy.linalg import expm

from qualtran import CtrlSpec
from qualtran.resource_counting import QubitCount, get_cost_value

from qhat.analysis.hamiltonian import Hamiltonian
from qhat.common.controls import peak_qubits
from qhat.common.density_phase_evolution import DensityPhaseEvolution
from qhat.common.terms.anti_hermitian_binomial_term import (
    AntiHermitianBinomialTerm, anti_hermitian_binomial_term)
from qhat.common.terms.encoded_evolution import EncodedEvolution
from qhat.common.terms.excitation_rotation_evolution import ExcitationRotationEvolution
from qhat.common.terms.fermion_encoding import BK, JW, FermionEncoding, as_encoding
from qhat.common.terms.hermitian_binomial_term import HermitianBinomialTerm, hermitian_binomial_term
from qhat.common.terms.hermitian_monomial_term import HermitianMonomialTerm, monomial_term
from qhat.common.terms.identity_term import IdentityTerm
from qhat.common.terms.sign_controlled_fermionic_term import SignControlledFermionicTerm
from qhat.common.trotter_flattened import Trotterization
from .test_multi_control import block_matrix, decomposition_width

TIME, HBAR = 0.41, 1.3


def ladder_product(term, create, annihilate):
    """n_occupied a+_create[0] ... a_annihilate[-1] ... a_annihilate[0] as a FermionOperator."""
    operator = FermionOperator(())
    for p in term.occupied:
        operator = operator * FermionOperator(((p, 1), (p, 0)))
    operator = operator * FermionOperator(
        tuple((p, 1) for p in create) + tuple((p, 0) for p in reversed(annihilate)))
    return operator


def fermion_operator(term):
    """The term written directly in OpenFermion from its documented formula."""
    if isinstance(term, HermitianMonomialTerm):
        operator = FermionOperator(())
        for p in term.occupied:
            operator = operator * FermionOperator(((p, 1), (p, 0)))
        return term.coefficient * operator
    forward = ladder_product(term, term.create, term.annihilate)
    backward = ladder_product(term, term.annihilate, term.create)
    reverse_sign = 1 if isinstance(term, HermitianBinomialTerm) else -1
    return term.coefficient * forward + reverse_sign * np.conj(term.coefficient) * backward


def mapped_matrix(term, mapping):
    n = term.num_qubits()
    # bravyi_kitaev needs the register width (its tree depends on it); jordan_wigner takes none
    options = {"n_qubits": n} if mapping is bravyi_kitaev else {}
    return get_sparse_operator(mapping(fermion_operator(term), **options), n_qubits=n).toarray()


def with_encoding(term, encoding):
    """The same term in another encoding (the classes have custom constructors, so no evolve)."""
    if isinstance(term, HermitianMonomialTerm):
        return HermitianMonomialTerm(term.num_qubits(), term.occupied, term.coefficient,
                                     encoding=encoding)
    return type(term)(term.num_qubits(), term.create, term.annihilate, term.occupied,
                      term.coefficient, encoding=encoding)


# 5 orbitals, not a power of two: densities, a nonadjacent complex hop past an occupied and a free
# spectator, a double excitation, an imaginary hop and an anti-Hermitian one.
TERMS = [
    HermitianMonomialTerm(5, (0, 3), -0.73),
    HermitianMonomialTerm(5, (2,), 0.58),
    HermitianBinomialTerm(5, (0,), (3,), (1,), 0.62 - 0.35j),
    HermitianBinomialTerm(5, (0, 2), (1, 4), (3,), -0.27 + 0.44j),
    HermitianBinomialTerm(5, (1,), (2,), (), -0.4j),
    AntiHermitianBinomialTerm(5, (0,), (4,), (2,), 0.3 + 0.8j),
]
HERMITIAN_TERMS = [term for term in TERMS if term.is_hermitian()]


def evolution(matrix, time=TIME, adjoint=False):
    """expm(-+i time / hbar * matrix), leaving `matrix` untouched.  `np.multiply` instead of `*`:
    numpy 1.26 on Python 3.14 (GitHub CI) can treat an argument of 256 KiB or more as a
    temporary and write `scalar * matrix` into it, which corrupted the oracle of a second call."""
    sign = 1.0 if adjoint else -1.0
    return expm(np.multiply(sign * 1j * time / HBAR, matrix))


# -------------------------------------------------------------------------------------------------
# The encoding object
# -------------------------------------------------------------------------------------------------

class TestEncoding:
    @pytest.mark.parametrize("n", range(1, 9))
    def test_bk_matrix_is_openfermions(self, n):
        np.testing.assert_array_equal(
            BK.binary_matrix(n, "a test"), bravyi_kitaev_code(n).encoder.toarray())

    def test_jw_is_the_identity(self):
        np.testing.assert_array_equal(JW.binary_matrix(4, "a test"), np.eye(4, dtype=int))
        assert JW.decoding_cnots(4, "a test") == []

    def test_basis_permutation_example(self):
        np.testing.assert_array_equal(BK.basis_permutation(2, "a test"), [0, 1, 3, 2])

    @pytest.mark.parametrize("n", range(1, 9))
    def test_decoding_cnots_undo_the_encoding_and_reversed_redo_it(self, n):
        """Run the gates on every encoded basis state, as bit vectors."""
        matrix = BK.binary_matrix(n, "a test")
        gates = BK.decoding_cnots(n, "a test")
        for index in range(2 ** n):
            occupations = np.array([(index >> (n - 1 - p)) & 1 for p in range(n)])
            state = matrix @ occupations % 2
            for control, target in gates:
                state[target] ^= state[control]
            np.testing.assert_array_equal(state, occupations)
            for control, target in reversed(gates):
                state[target] ^= state[control]
            np.testing.assert_array_equal(state, matrix @ occupations % 2)

    def test_custom_mapping_names_the_operation(self):
        custom = as_encoding(lambda operator: operator)
        with pytest.raises(NotImplementedError, match=r"<lambda>.*a circuit"):
            custom.decoding_cnots(3, "a circuit")
        with pytest.raises(NotImplementedError, match="a dense matrix"):
            custom.basis_permutation(3, "a dense matrix")

    def test_as_encoding(self):
        assert as_encoding("JW") is JW and as_encoding(BK) is BK and as_encoding("BK") is BK
        # OpenFermion's own functions are the named encodings, so they get matrices and circuits
        assert as_encoding(jordan_wigner) is JW and as_encoding(bravyi_kitaev) is BK
        assert as_encoding(my_mapping).mapping is my_mapping
        assert as_encoding(my_mapping) == as_encoding(my_mapping)
        assert as_encoding(my_mapping) != as_encoding(lambda operator: operator)
        with pytest.raises(ValueError, match="Unknown fermion encoding"):
            as_encoding("bk")
        with pytest.raises(TypeError):
            as_encoding(3)


# -------------------------------------------------------------------------------------------------
# Matrices
# -------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("term", TERMS, ids=repr)
class TestMatrix:
    def test_jw_matches_openfermion(self, term):
        """Checks the oracle itself against the existing occupation-basis reader."""
        np.testing.assert_allclose(term.to_dense_matrix(), mapped_matrix(term, jordan_wigner),
                                   atol=1e-12)

    @pytest.mark.parametrize("encoding", ["BK", BK])
    def test_bk_matches_openfermion(self, term, encoding):
        np.testing.assert_allclose(with_encoding(term, encoding).to_dense_matrix(),
                                   mapped_matrix(term, bravyi_kitaev), atol=1e-12)

    def test_bk_differs_from_jw(self, term):
        """So the permutation is really applied.  The density on orbital 2 is the exception: BK
        stores qubit 2 as n_2 alone."""
        same = isinstance(term, HermitianMonomialTerm) and term.occupied == (2,)
        assert np.allclose(with_encoding(term, "BK").to_dense_matrix(),
                           term.to_dense_matrix()) == same

    def test_spectrum_is_unchanged(self, term):
        bk = with_encoding(term, "BK").to_dense_matrix()
        np.testing.assert_allclose(np.linalg.svd(bk, compute_uv=False),
                                   np.linalg.svd(term.to_dense_matrix(), compute_uv=False),
                                   atol=1e-10)


class TestTermBookkeeping:
    def test_default_is_jw_and_encoding_is_part_of_equality(self):
        term = HermitianMonomialTerm(4, (0, 2), 0.7)
        assert term.encoding == JW
        assert term != with_encoding(term, "BK")
        assert hash(with_encoding(term, "BK")) == hash(with_encoding(term, BK))
        assert "encoding='BK'" in repr(with_encoding(term, "BK"))
        assert "encoding" not in repr(term)

    def test_factories_pass_the_encoding(self):
        assert monomial_term(4, (1,), 0.3, "BK")[0].encoding == BK
        assert hermitian_binomial_term(4, (1,), (0,), (), 1 + 2j, "BK")[0].encoding == BK
        assert anti_hermitian_binomial_term(4, (1,), (0,), (), 1 + 2j, "BK")[0].encoding == BK

    @pytest.mark.parametrize("a, b, total", [
        (HermitianMonomialTerm(4, (0, 2), 0.5), HermitianMonomialTerm(4, (0, 2), -0.2), 0.3),
        (HermitianBinomialTerm(4, (0,), (3,), (1,), 0.5 - 0.2j),
         HermitianBinomialTerm(4, (0,), (3,), (1,), 0.3 + 0.7j), 0.8 + 0.5j),
        (AntiHermitianBinomialTerm(4, (0,), (3,), (1,), 0.5 - 0.2j),
         AntiHermitianBinomialTerm(4, (0,), (3,), (1,), 0.3 + 0.7j), 0.8 + 0.5j)], ids=repr)
    def test_combine_keeps_the_encoding_and_rejects_a_mismatch(self, a, b, total):
        a, b = with_encoding(a, "BK"), with_encoding(b, "BK")
        combined = a.combine_with(b)
        assert combined.encoding == BK and combined.coefficient == pytest.approx(total)
        with pytest.raises(ValueError, match="different fermion encodings"):
            a.combine_with(with_encoding(b, "JW"))
        # an exact cancellation is still the zero identity
        assert isinstance(a.combine_with(a._with_coefficient(-a.coefficient)), IdentityTerm)

    def test_hamiltonian_rejects_mixed_encodings_even_without_like_terms(self):
        terms = [HermitianMonomialTerm(4, (0,), 0.3, encoding="BK"),
                 HermitianMonomialTerm(4, (1,), 0.4)]
        with pytest.raises(ValueError, match="share a fermion encoding"):
            Hamiltonian(terms, 4)

    def test_identity_does_not_set_the_encoding(self):
        terms = [IdentityTerm(4, 0.2), HermitianMonomialTerm(4, (0,), 0.3, encoding="BK")]
        assert len(Hamiltonian(terms, 4).terms()) == 2

    def test_hamiltonian_matrix_is_the_sum_of_bk_matrices(self):
        terms = [with_encoding(term, "BK") for term in TERMS if term.is_hermitian()]
        H = Hamiltonian(terms, 5)
        np.testing.assert_allclose(
            H.to_dense_matrix(), sum(mapped_matrix(t, bravyi_kitaev) for t in HERMITIAN_TERMS),
            atol=1e-12)


# -------------------------------------------------------------------------------------------------
# Circuits
# -------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("term", HERMITIAN_TERMS, ids=repr)
class TestCircuit:
    def bloq(self, term, **options):
        return with_encoding(term, "BK").generate_evolution_operator(TIME, HBAR, **options)

    @pytest.mark.parametrize("adjoint", [False, True])
    def test_matches_expm_of_the_openfermion_matrix(self, term, adjoint):
        bloq = self.bloq(term, is_adjoint=adjoint)
        assert isinstance(bloq, EncodedEvolution)
        expected = evolution(mapped_matrix(term, bravyi_kitaev), adjoint=adjoint)
        np.testing.assert_allclose(bloq.tensor_contract(), expected, atol=1e-10)
        np.testing.assert_allclose(bloq.decompose_bloq().tensor_contract(), expected, atol=1e-10)

    def test_jw_term_gets_the_unwrapped_bloq(self, term):
        assert not isinstance(term.generate_evolution_operator(TIME, HBAR), EncodedEvolution)

    @pytest.mark.parametrize("ctrl_values", [(1,), (0,), (1, 0)])
    @pytest.mark.parametrize("method", ["ancilla", "direct"])
    def test_controls_act_on_the_evolution_alone(self, term, ctrl_values, method):
        """With the control off, the decoding and encoding cancel to the identity."""
        bloq = self.bloq(term, ctrl_values=ctrl_values, multi_control_method=method)
        expected = block_matrix(evolution(mapped_matrix(term, bravyi_kitaev)), ctrl_values)
        np.testing.assert_allclose(bloq.tensor_contract(), expected, atol=1e-10)
        np.testing.assert_allclose(bloq.decompose_bloq().tensor_contract(), expected, atol=1e-10)

    def test_get_ctrl_system_and_adjoint_and_power_keep_the_wrapper(self, term):
        bloq = self.bloq(term)
        controlled, _ = bloq.get_ctrl_system(CtrlSpec(cvs=0))
        assert isinstance(controlled, EncodedEvolution) and controlled.ctrl_values == (0,)
        assert isinstance(bloq.adjoint(), EncodedEvolution)
        matrix = mapped_matrix(term, bravyi_kitaev)
        np.testing.assert_allclose((bloq ** 3).tensor_contract(),
                                   evolution(matrix, 3 * TIME), atol=1e-10)
        np.testing.assert_allclose((bloq ** -2).tensor_contract(),
                                   evolution(matrix, 2 * TIME, adjoint=True), atol=1e-10)

    def test_qubit_count_is_the_unwrapped_peak(self, term):
        """No ancilla for the CNOTs, so the count is the bloq's (ancillas of controls included),
        and equals the count worked out from the decomposition."""
        jw = term.generate_evolution_operator(TIME, HBAR, ctrl_values=(1, 0, 1))
        bk = self.bloq(term, ctrl_values=(1, 0, 1))
        assert get_cost_value(bk, QubitCount()) == get_cost_value(jw, QubitCount())
        assert get_cost_value(bk, QubitCount()) == peak_qubits(5, (1, 0, 1), "ancilla")
        assert decomposition_width(bk) == get_cost_value(bk, QubitCount())

    @pytest.mark.parametrize("signs", [1, 2])
    def test_sign_controlled_acts_on_the_orbitals_only(self, term, signs):
        """(-1)^k Z_0 ... Z_{k-1} (x) T in BK, with the sign qubits outside the encoding."""
        signed = with_encoding(term, "BK").sign_controlled()
        for _ in range(signs - 1):
            signed = signed.sign_controlled()
        assert isinstance(signed, SignControlledFermionicTerm)
        z = np.diag([1.0, -1.0])
        generator = mapped_matrix(term, bravyi_kitaev)
        for _ in range(signs):
            generator = -np.kron(z, generator)
        np.testing.assert_allclose(signed.to_dense_matrix(), generator, atol=1e-12)
        bloq = signed.generate_evolution_operator(TIME, HBAR)
        expected = evolution(generator)
        np.testing.assert_allclose(bloq.tensor_contract(), expected, atol=1e-10)
        np.testing.assert_allclose(bloq.decompose_bloq().tensor_contract(), expected, atol=1e-10)


def test_wrapper_is_not_applied_to_the_wrong_register():
    """A hop whose BK decoding touches the sign qubit would break this: it must stay put."""
    term = HermitianBinomialTerm(3, (0,), (2,), (), 0.4 - 0.9j, encoding="BK")
    bloq = term.sign_controlled().generate_evolution_operator(TIME, HBAR)
    d = 2 ** 3
    result = bloq.tensor_contract()
    assert np.allclose(result[:d, d:], 0) and np.allclose(result[d:, :d], 0)


# -------------------------------------------------------------------------------------------------
# One complete Trotter step
# -------------------------------------------------------------------------------------------------

def test_second_order_step_matches_independent_bk_operators():
    """A full second-order Trotterization with an identity, two steps: each factor's matrix comes
    from OpenFermion, and the identity phase over the full time."""
    terms = [IdentityTerm(5, 0.37)] + [with_encoding(t, "BK") for t in HERMITIAN_TERMS]
    tr = Trotterization.from_method(terms, "second order", TIME, 2, hbar=HBAR)
    dt = tr.time / tr.num_steps
    expected = np.eye(2 ** 5, dtype=complex)
    for i, c in tr.expanded_sequence:
        term = tr.hamiltonian_terms[i]
        expected = expm(-1j * c * dt / HBAR * mapped_matrix(term, bravyi_kitaev)) @ expected
    expected = np.exp(-1j * TIME / HBAR * tr.identity_coefficient) * expected
    np.testing.assert_allclose(tr.tensor_contract(), expected, atol=1e-10)
    gates = attrs.evolve(tr, tensor_contraction_method="qualtran")
    np.testing.assert_allclose(gates.tensor_contract(), expected, atol=1e-10)


# -------------------------------------------------------------------------------------------------
# A custom mapping
# -------------------------------------------------------------------------------------------------

def my_mapping(operator):
    return operator


class TestCustomMapping:
    term = HermitianBinomialTerm(4, (0,), (3,), (1,), 0.5 - 0.2j, encoding=my_mapping)

    def test_circuit_request_names_the_mapping_and_the_operation(self):
        with pytest.raises(NotImplementedError, match="my_mapping.*a circuit"):
            self.term.generate_evolution_operator(TIME, HBAR)
        with pytest.raises(NotImplementedError, match="my_mapping.*a circuit"):
            self.term.sign_controlled().generate_evolution_operator(TIME, HBAR)

    def test_matrix_request_names_the_mapping_and_the_operation(self):
        with pytest.raises(NotImplementedError, match="my_mapping.*a dense matrix"):
            self.term.to_dense_matrix()

    def test_algebra_does_not_need_the_mapping(self):
        other = HermitianMonomialTerm(4, (1, 2), 0.3, encoding=my_mapping)
        assert self.term.combine_with(self.term).coefficient == 2 * self.term.coefficient
        assert self.term.to_fermion_expression().num_qubits == 4
        assert other.operator_key() != self.term.operator_key()
