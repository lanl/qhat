"""
Tests for building a Hamiltonian from second-quantization tensors with `term_family="fermionic"`.

The native terms are compared with the default Pauli construction and with ladder-operator
matrices built directly from the tensors.  Tensors are random non-special values, or come from a
real tensor file.
"""

from pathlib import Path

import numpy as np
import pytest

from openfermion import InteractionOperator, bravyi_kitaev, jordan_wigner

from qhat.analysis.hamiltonian import (
    Hamiltonian, _convert_to_openfermion, _directed_word, _fermionic_terms)
from qhat.common.terms.hermitian_binomial_term import HermitianBinomialTerm
from qhat.common.terms.hermitian_monomial_term import HermitianMonomialTerm
from qhat.common.terms.identity_term import IdentityTerm

TENSOR_FILE = Path(__file__).parent.parent / "examples/Be-H_1.30_sto-6g_as-003-003.tensors.npz"


def ladder_matrices(n):
    """Dense a_p in the occupation basis, qubit 0 leftmost, Jordan-Wigner signs."""
    z = np.diag([1.0, -1.0])
    lower = np.array([[0.0, 1.0], [0.0, 0.0]])        # |0> <- |1>
    ladders = []
    for p in range(n):
        factors = [z] * p + [lower] + [np.eye(2)] * (n - p - 1)
        matrix = np.eye(1)
        for f in factors:
            matrix = np.kron(matrix, f)
        ladders.append(matrix)
    return ladders


def dense_from_tensors(constant, one_body, two_body):
    """sum h[pq] a+_p a_q + sum h[pqrs] a+_p a+_q a_r a_s + constant, from the written entries."""
    n = one_body.shape[0]
    a = ladder_matrices(n)
    matrix = constant * np.eye(2 ** n, dtype=complex)
    for p, q in np.argwhere(one_body != 0):
        matrix += one_body[p, q] * a[p].T @ a[q]
    for p, q, r, s in np.argwhere(two_body != 0):
        matrix += two_body[p, q, r, s] * a[p].T @ a[q].T @ a[r] @ a[s]
    return matrix


def random_hermitian_tensors(n, seed, complex_values=True, density=1.0):
    """Non-special Hermitian tensors, with a two-body tensor that is not antisymmetrized."""
    rng = np.random.default_rng(seed)
    def noise(shape):
        x = rng.normal(size=shape)
        if complex_values:
            x = x + 1j * rng.normal(size=shape)
        return x * (rng.random(shape) < density)
    h1 = noise((n, n))
    h1 = (h1 + h1.conj().T) / 2
    h2 = noise((n,) * 4)
    h2 = (h2 + h2.transpose(3, 2, 1, 0).conj()) / 2
    return 0.37, h1, h2


def native(constant, h1, h2):
    return Hamiltonian.from_fermionic_second_quantization(
        constant, h1, h2, "JW", term_family="fermionic")


@pytest.mark.parametrize("n, complex_values, density", [(3, True, 1.0), (4, True, 0.4),
                                                        (4, False, 1.0), (5, True, 0.15)])
def test_dense_matrix_matches_ladder_operators_and_pauli_default(n, complex_values, density):
    constant, h1, h2 = random_hermitian_tensors(n, 11 + n, complex_values, density)
    H = native(constant, h1, h2)
    dense = H.to_dense_matrix()
    assert np.allclose(dense, dense_from_tensors(constant, h1, h2), atol=1e-12)
    default = Hamiltonian.from_fermionic_second_quantization(constant, h1, h2, "JW")
    assert np.allclose(dense, default.to_dense_matrix(), atol=1e-12)


def test_terms_are_native_with_identity_first_and_core_retained():
    constant, h1, h2 = random_hermitian_tensors(4, 5)
    H = native(constant, h1, h2)
    terms = H.terms()
    assert isinstance(terms[0], IdentityTerm) and terms[0].coefficient == constant
    assert all(isinstance(t, (HermitianMonomialTerm, HermitianBinomialTerm)) for t in terms[1:])
    assert all(t.num_qubits() == 4 for t in terms)
    core = H.core_operator()
    assert isinstance(core, InteractionOperator)
    assert core.constant == constant
    assert np.array_equal(core.one_body_tensor, h1)
    assert np.array_equal(core.two_body_tensor, h2)


def test_each_excitation_appears_once_with_canonical_orientation():
    constant, h1, h2 = random_hermitian_tensors(4, 6)
    keys = [t.operator_key() for t in native(constant, h1, h2).terms()]
    assert len(keys) == len(set(keys))
    for t in native(constant, h1, h2).terms()[1:]:
        if isinstance(t, HermitianBinomialTerm):
            assert t.create < t.annihilate


def test_two_mode_example_from_the_plan():
    h1 = np.zeros((2, 2), dtype=complex)
    h1[0, 1], h1[1, 0] = 2 + 3j, 2 - 3j
    H = native(0.0, h1, np.zeros((2,) * 4))
    (term,) = H.terms()
    assert isinstance(term, HermitianBinomialTerm)
    assert (term.create, term.annihilate, term.occupied) == ((0,), (1,), ())
    assert term.coefficient == 2 + 3j


def test_order_is_first_appearance_and_reproducible():
    h1 = np.zeros((4, 4), dtype=complex)
    h1[2, 2] = 0.7
    h1[0, 3], h1[3, 0] = 0.2 - 0.1j, 0.2 + 0.1j
    h1[1, 1] = -0.4
    h1[0, 1], h1[1, 0] = 0.3, 0.3
    h2 = np.zeros((4,) * 4)
    keys = [t.operator_key() for t in native(0.1, h1, h2).terms()]
    assert keys == [t.operator_key() for t in native(0.1, h1, h2).terms()]
    # Row-major tensor order: [0,1], [0,3], [1,1], [2,2]
    assert keys[1:] == [(201, 4, (0,), (1,), ()), (201, 4, (0,), (3,), ()), (200, 4, (1,)),
                        (200, 4, (2,))]


def test_zero_constant_has_no_identity_term():
    constant, h1, h2 = random_hermitian_tensors(3, 8)
    H = native(0.0, h1, h2)
    assert not any(isinstance(t, IdentityTerm) for t in H.terms())


def test_repeated_entries_collect_into_one_term():
    # Two entries of the unsymmetrized two-body tensor give the same operator.
    h1 = np.zeros((3, 3))
    h1[0, 0] = 0.9
    h2 = np.zeros((3,) * 4)
    h2[0, 1, 1, 0] = 0.3
    h2[1, 0, 0, 1] = 0.3          # a+_1 a+_0 a_0 a_1 = a+_0 a+_1 a_1 a_0 = n_0 n_1
    H = native(0.0, h1, h2)
    assert np.allclose(H.to_dense_matrix(), dense_from_tensors(0.0, h1, h2))
    keys = {t.operator_key(): t for t in H.terms()}
    assert keys[(200, 3, (0, 1))].coefficient == pytest.approx(0.6)


def test_spectator_words_reduce_with_the_right_sign():
    # a+_0 a+_2 a_2 a_1 = n_2 a+_0 a_1;  a+_2 a+_0 a_2 a_1 = -n_2 a+_0 a_1
    assert _directed_word(0.5, (0, 2), (2, 1)) == (0.5, (2,), (0,), (1,))
    assert _directed_word(0.5, (2, 0), (2, 1)) == (-0.5, (2,), (0,), (1,))
    # a+_0 a+_1 a_0 a_1 = -n_0 n_1
    assert _directed_word(1.0, (0, 1), (0, 1)) == (-1.0, (0, 1), (), ())
    # repeated labels give zero
    assert _directed_word(1.0, (1, 1), (0, 2)) is None
    assert _directed_word(1.0, (0, 2), (3, 3)) is None
    # written annihilators in ascending order are reversed: a+_0 a+_1 a_2 a_3 = -a+_0 a+_1 a_3 a_2
    assert _directed_word(1.0, (0, 1), (2, 3)) == (-1.0, (), (0, 1), (2, 3))
    assert _directed_word(1.0, (1, 0), (3, 2)) == (-1.0, (), (0, 1), (2, 3))


def test_non_hermitian_inputs_are_rejected_with_the_orbitals_named():
    n = 3
    h1 = np.zeros((n, n), dtype=complex)
    h1[0, 1] = 0.4 + 0.2j
    h1[1, 0] = 0.4 + 0.2j                     # should be the conjugate
    with pytest.raises(ValueError, match="Hermitian"):
        native(0.0, h1, np.zeros((n,) * 4))
    # Bypass the earlier tensor check to reach the reduction's own pair check.
    with pytest.raises(ValueError, match=r"create \(0,\).*annihilate \(1,\)"):
        _fermionic_terms(0.0, h1, np.zeros((n,) * 4))
    h1 = np.zeros((n, n), dtype=complex)
    h1[2, 2] = 0.3 + 0.1j
    with pytest.raises(ValueError, match=r"orbitals \(2,\).*not real"):
        _fermionic_terms(0.0, h1, np.zeros((n,) * 4))


def test_round_off_asymmetry_is_averaged():
    h1 = np.zeros((2, 2), dtype=complex)
    h1[0, 1] = 0.3 + 0.4j
    h1[1, 0] = (0.3 - 0.4j) * (1 + 1e-13)
    (term,) = _fermionic_terms(0.0, h1, np.zeros((2,) * 4))
    expected = (h1[0, 1] + h1[1, 0].conjugate()) / 2
    assert term.coefficient == pytest.approx(expected, rel=1e-15, abs=0)
    assert abs(term.coefficient - h1[0, 1]) > 1e-15


def test_unknown_term_family_and_mapping_are_errors():
    constant, h1, h2 = random_hermitian_tensors(3, 2)
    with pytest.raises(ValueError, match="term_family"):
        Hamiltonian.from_fermionic_second_quantization(
            constant, h1, h2, "JW", term_family="bosonic")
    with pytest.raises(ValueError, match="Unknown fermion mapping"):
        Hamiltonian.from_fermionic_second_quantization(
            constant, h1, h2, "XX", term_family="fermionic")


@pytest.mark.parametrize("mapping, name", [
    ("JW", "JW"), ("BK", "BK"), (jordan_wigner, "JW"), (bravyi_kitaev, "BK")])
def test_fermionic_family_stores_the_mapping_as_the_encoding(mapping, name):
    """A user's mapping must reach every native term, not be dropped."""
    constant, h1, h2 = random_hermitian_tensors(3, 2)
    H = Hamiltonian.from_fermionic_second_quantization(
        constant, h1, h2, mapping, term_family="fermionic")
    native_terms = [t for t in H.terms() if not isinstance(t, IdentityTerm)]
    assert native_terms and all(t.encoding.name == name for t in native_terms)


def test_default_is_still_pauli():
    constant, h1, h2 = random_hermitian_tensors(3, 2)
    H = Hamiltonian.from_fermionic_second_quantization(constant, h1, h2, "JW")
    assert "pauli" in next(t for t in H.terms() if not isinstance(t, IdentityTerm)).term_families


def test_real_tensor_file():
    data = np.load(TENSOR_FILE)
    h1, h2 = _convert_to_openfermion(data["one_body"], data["two_body"], "openfermion")
    constant = 0.0
    H = native(constant, h1, h2)
    assert H.num_qubits() == 6
    default = Hamiltonian.from_fermionic_second_quantization(constant, h1, h2, "JW")
    assert np.allclose(H.to_dense_matrix(), default.to_dense_matrix(), atol=1e-10)
    lo, hi = H.compute_spectrum_bounds()
    eigenvalues = np.linalg.eigvalsh(H.to_dense_matrix())
    assert lo <= eigenvalues[0] and eigenvalues[-1] <= hi
