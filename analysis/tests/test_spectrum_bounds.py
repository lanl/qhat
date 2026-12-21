"""Tests of `Hamiltonian.compute_spectrum_bounds` and its use in the initial energy bounds."""

import numpy as np
import pytest

from qhat.analysis.config_types import HamiltonianConfiguration
from qhat.analysis.hamiltonian import Hamiltonian
from qhat.analysis.ordering import reorder_terms
from qhat.common.terms.identity_term import IdentityTerm
from qhat.common.terms.single_pauli_term import SinglePauliTerm, pauli_term
from .term_helpers import FakeNonHermitianTerm, FakeNumberTerm

PAULI_LETTERS = "IXYZ"


def random_pauli_terms(rng, num_qubits, num_terms, with_identity=True):
    strings = set()
    while len(strings) < num_terms:
        strings.add("".join(rng.choice(list(PAULI_LETTERS), size=num_qubits)))
    terms = [pauli_term(s, rng.normal()) for s in sorted(strings)]
    if with_identity:
        terms.append(IdentityTerm(num_qubits, rng.normal()))
    return terms


def pauli_one_norm_bounds(hamiltonian):
    """[c - K, c + K] from the Pauli strings: c the identity coefficient, K the sum of the other
    |coefficients|."""
    pauli_sum = {p.to_sparse(): c for p, c in hamiltonian.to_pauli_strings().items()}
    shift = pauli_sum.get((), 0.0)
    dE = sum(abs(c) for c in pauli_sum.values()) - abs(shift)
    return shift - dE, shift + dE


def assert_encloses_spectrum(hamiltonian, bounds):
    eigenvalues = np.linalg.eigvalsh(hamiltonian.to_dense_matrix())
    assert bounds[0] <= eigenvalues[0] + 1e-12
    assert eigenvalues[-1] <= bounds[1] + 1e-12


class TestPauliOnly:
    @pytest.mark.parametrize("seed", range(10))
    def test_matches_pauli_one_norm_bounds_and_encloses_spectrum(self, seed):
        rng = np.random.default_rng(seed)
        H = Hamiltonian(random_pauli_terms(rng, 3, 8, with_identity=seed % 2 == 0), 3)
        bounds = H.compute_spectrum_bounds()
        np.testing.assert_allclose(bounds, pauli_one_norm_bounds(H), rtol=1e-12, atol=1e-12)
        assert_encloses_spectrum(H, bounds)

    def test_duplicate_strings_are_merged_before_summing(self):
        H = Hamiltonian([SinglePauliTerm("XZ", 0.5), SinglePauliTerm("XZ", -0.5),
                         IdentityTerm(2, 1.5), SinglePauliTerm("ZZ", 0.25)], 2)
        assert H.compute_spectrum_bounds() == (1.25, 1.75)

    def test_duplicate_strings_with_same_sign_add(self):
        H = Hamiltonian([SinglePauliTerm("XZ", 0.5), SinglePauliTerm("XZ", 0.25)], 2)
        np.testing.assert_allclose(H.compute_spectrum_bounds(), (-0.75, 0.75))

    def test_multiple_identity_terms_are_summed(self):
        H = Hamiltonian(
            [IdentityTerm(2, 1.0), SinglePauliTerm("ZZ", 0.5), IdentityTerm(2, -3.0)], 2)
        np.testing.assert_allclose(H.compute_spectrum_bounds(), (-2.5, -1.5))


class TestMixedTerms:
    def make_hamiltonian(self, rng, num_qubits=3):
        terms = random_pauli_terms(rng, num_qubits, 4)
        # Number-like terms have an asymmetric spectrum, with both signs of midpoint.
        terms += [FakeNumberTerm(q, num_qubits, rng.normal()) for q in range(num_qubits)]
        return Hamiltonian(terms, num_qubits)

    @pytest.mark.parametrize("seed", range(10))
    def test_bounds_enclose_spectrum_and_are_tighter_than_norm_bound(self, seed):
        H = self.make_hamiltonian(np.random.default_rng(seed))
        lo, hi = H.compute_spectrum_bounds()
        assert_encloses_spectrum(H, (lo, hi))
        norm_lo, norm_hi = self.norm_interval(H)
        assert norm_lo - 1e-12 <= lo and hi <= norm_hi + 1e-12

    def test_midpoint_interval_is_strictly_tighter_when_midpoints_are_nonzero(self):
        # Number terms with positive coefficients: spectrum [0, sum c], norm bound [-sum c, sum c].
        H = Hamiltonian([FakeNumberTerm(0, 2, 1.0), FakeNumberTerm(1, 2, 2.0)], 2)
        np.testing.assert_allclose(H.compute_spectrum_bounds(), (0.0, 3.0))

    def test_identity_offset_is_not_shifted_by_midpoints(self):
        H = Hamiltonian([IdentityTerm(2, 10.0), FakeNumberTerm(0, 2, 1.0)], 2)
        np.testing.assert_allclose(H.compute_spectrum_bounds(), (10.0, 11.0))

    @staticmethod
    def norm_interval(H):
        c = sum(t.coefficient for t in H.terms() if isinstance(t, IdentityTerm))
        K = sum(t.spectral_norm() for t in H.terms() if not isinstance(t, IdentityTerm))
        return c - K, c + K


def test_non_hermitian_term_raises():
    H = Hamiltonian([FakeNonHermitianTerm("ZZ", 0.5j), FakeNonHermitianTerm("XX", 0.5j)], 2)
    with pytest.raises(ValueError, match="not Hermitian"):
        H.compute_spectrum_bounds()


class TestInitialEnergyBounds:
    def test_limits_clip_the_computed_bounds(self):
        H = Hamiltonian([IdentityTerm(2, 1.0), SinglePauliTerm("ZZ", 2.0)], 2)
        config = HamiltonianConfiguration()
        assert H.compute_initial_energy_bounds(config) == (-1.0, 3.0)
        config.lower_bound = 0.0
        config.upper_bound = 5.0
        assert H.compute_initial_energy_bounds(config) == (0.0, 3.0)

    def test_midpoint_bounds_are_used(self):
        H = Hamiltonian([FakeNumberTerm(0, 2, 1.0), FakeNumberTerm(1, 2, 2.0)], 2)
        np.testing.assert_allclose(
            H.compute_initial_energy_bounds(HamiltonianConfiguration()), (0.0, 3.0))


def test_magnitude_ordering_follows_spectral_norm():
    terms = [pauli_term(s, c) for s, c in
             [("ZI", 0.1), ("XI", -2.0), ("IZ", 1.5), ("II", -0.7), ("YY", 2.0)]]
    ordered = reorder_terms(terms, "magnitude")
    non_identity = [term for term in ordered if not isinstance(term, IdentityTerm)]
    norms = [term.spectral_norm() for term in non_identity]
    assert norms == sorted(norms, reverse=True)
    assert isinstance(ordered[-1], IdentityTerm)
