"""Tests of `Hamiltonian.compute_spectrum_bounds` and its use in the initial energy bounds."""

import logging

import numpy as np
import pytest

from qhat.analysis.config_types import HamiltonianConfiguration
from openfermion import QubitOperator, get_sparse_operator

from qhat.analysis import hamiltonian as hamiltonian_module
from qhat.analysis.hamiltonian import Hamiltonian, _fermionic_terms_to_qubit_operator
from qhat.common.hermiticity import real_pauli_coefficients
from qhat.analysis.ordering import reorder_terms
from qhat.common.terms.fermion_encoding import BK, JW
from qhat.common.terms.hermitian_binomial_term import hermitian_binomial_term
from qhat.common.terms.hermitian_monomial_term import monomial_term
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


@pytest.fixture
def hamiltonian_log(caplog):
    """Capture INFO records of the Hamiltonian module's logger.  QHAT's logging setup stops the
    "qhat" logger from propagating, so `caplog` only sees records when attached directly."""
    logger = logging.getLogger("qhat.analysis.hamiltonian")
    old_level = logger.level
    logger.setLevel(logging.INFO)
    logger.addHandler(caplog.handler)
    yield caplog
    logger.removeHandler(caplog.handler)
    logger.setLevel(old_level)


def term_list(*factory_results):
    """Flatten the tuples of terms that the term factories return (empty for a zero amplitude)."""
    return [term for result in factory_results for term in result]


def random_native_terms(rng, num_orbitals, encoding, with_identity=False):
    """Hopping, pair-excitation, number and number-product terms on `num_orbitals`, plus an
    optional constant.  E.g. for 4 orbitals: 2 hops, one 0,1 <- 2,3 excitation, n_0 n_2, n_1."""
    n = num_orbitals
    pairs = [tuple(int(i) for i in sorted(rng.choice(n, 2, replace=False))) for _ in range(3)]
    terms = term_list(
        *(hermitian_binomial_term(n, (i,), (j,), (), rng.normal(), encoding=encoding)
          for i, j in pairs),
        hermitian_binomial_term(n, (0, 1), (n - 2, n - 1), (), rng.normal(), encoding=encoding),
        monomial_term(n, (0, n - 2), rng.normal(), encoding=encoding),
        monomial_term(n, (1,), rng.normal(), encoding=encoding))
    if with_identity:
        terms.insert(0, IdentityTerm(n, rng.normal()))
    return terms


def qubit_operator_matrix(qubit_operator, num_orbitals):
    return get_sparse_operator(qubit_operator, n_qubits=num_orbitals).toarray()


class TestNativeFermionicTerms:
    def test_collecting_pauli_strings_tightens_the_native_interval(self):
        # H = n_0 + n_1 - 2 n_0 n_1 has spectrum {0, 1}.  Bounding its three native terms
        # separately gives [-2, 2], while collecting its JW Pauli strings gives
        # H = (I - Z_0 Z_1) / 2 and hence [0, 1].
        H = Hamiltonian(term_list(
            monomial_term(2, (0,), 1.0),
            monomial_term(2, (1,), 1.0),
            monomial_term(2, (0, 1), -2.0)), 2)
        native = Hamiltonian._termwise_spectrum_bounds(H.terms())
        np.testing.assert_allclose(native[:2], (-2.0, 2.0))
        np.testing.assert_allclose(H.compute_spectrum_bounds(), (0.0, 1.0))

    @pytest.mark.parametrize("encoding", [JW, BK], ids=lambda e: e.name)
    @pytest.mark.parametrize("seed", range(6))
    def test_encloses_spectrum_and_is_no_wider_than_either_interval(self, encoding, seed):
        rng = np.random.default_rng(seed)
        H = Hamiltonian(random_native_terms(rng, 4, encoding, with_identity=seed % 2 == 0), 4)
        bounds = H.compute_spectrum_bounds()
        assert_encloses_spectrum(H, bounds)

        native = Hamiltonian._termwise_spectrum_bounds(H.terms())[:2]
        converted = Hamiltonian.from_pauli_strings(
            real_pauli_coefficients(_fermionic_terms_to_qubit_operator(H.terms()).terms), 4)
        pauli = Hamiltonian._termwise_spectrum_bounds(converted.terms())[:2]
        np.testing.assert_allclose(
            bounds, (max(native[0], pauli[0]), min(native[1], pauli[1])), atol=1e-12)

    @pytest.mark.parametrize("encoding", [JW, BK], ids=lambda e: e.name)
    @pytest.mark.parametrize("num_orbitals", [4, 6])
    def test_conversion_reproduces_the_dense_matrix(self, encoding, num_orbitals):
        # The strongest check of operator order and signs: the Pauli sum must be the same matrix
        # as the term's own dense matrix, in the same encoding.
        rng = np.random.default_rng(num_orbitals)
        terms = random_native_terms(rng, num_orbitals, encoding, with_identity=True)
        H = Hamiltonian(terms, num_orbitals)
        qubit_operator = _fermionic_terms_to_qubit_operator(H.terms())
        np.testing.assert_allclose(
            qubit_operator_matrix(qubit_operator, num_orbitals), H.to_dense_matrix(), atol=1e-12)

    def test_bk_conversion_uses_the_register_width_not_the_highest_orbital(self):
        # Only orbitals 1 and 4 appear, so OpenFermion would infer a 5-qubit BK tree, but the
        # register has 6 qubits and the BK strings differ.
        terms = term_list(hermitian_binomial_term(6, (1,), (4,), (), 0.7, encoding=BK),
                          monomial_term(6, (4,), -0.4, encoding=BK))
        H = Hamiltonian(terms, 6)
        qubit_operator = _fermionic_terms_to_qubit_operator(H.terms())
        np.testing.assert_allclose(
            qubit_operator_matrix(qubit_operator, 6), H.to_dense_matrix(), atol=1e-12)
        assert_encloses_spectrum(H, H.compute_spectrum_bounds())

    def test_identity_shifts_the_interval(self):
        rng = np.random.default_rng(3)
        terms = random_native_terms(rng, 4, JW)
        base = Hamiltonian(terms, 4).compute_spectrum_bounds()
        shifted = Hamiltonian([IdentityTerm(4, 1.75)] + terms, 4).compute_spectrum_bounds()
        np.testing.assert_allclose(shifted, (base[0] + 1.75, base[1] + 1.75), atol=1e-12)

    def test_log_reports_both_intervals_and_their_intersection(self, hamiltonian_log):
        H = Hamiltonian(term_list(monomial_term(2, (0,), 1.0), monomial_term(2, (1,), 1.0),
                                  monomial_term(2, (0, 1), -2.0)), 2)
        lo, hi = H.compute_spectrum_bounds()
        lines = [r.getMessage() for r in hamiltonian_log.records]
        assert any(l.startswith("-- fermionic-operator eigenenergy bounds") and "-2.0" in l
                   for l in lines)
        assert any(l.startswith("-- converted Pauli-string eigenenergy bounds") for l in lines)
        assert any(l.startswith("-- intersected eigenenergy bounds") and str((lo, hi)) in l
                   for l in lines)

    def test_pauli_hamiltonian_does_not_convert_or_intersect(self, hamiltonian_log):
        H = Hamiltonian(random_pauli_terms(np.random.default_rng(0), 3, 5), 3)
        H.compute_spectrum_bounds()
        assert "intersected" not in hamiltonian_log.text
        assert "converted" not in hamiltonian_log.text

    def test_disjoint_intervals_raise(self, monkeypatch):
        # A broken conversion (here, a constant added to the operator) must not be hidden.
        H = Hamiltonian(term_list(monomial_term(2, (0,), 1.0), monomial_term(2, (1,), 1.0)), 2)
        real = hamiltonian_module._fermionic_terms_to_qubit_operator
        monkeypatch.setattr(hamiltonian_module, "_fermionic_terms_to_qubit_operator",
                            lambda terms: real(terms) + QubitOperator((), 100.0))
        with pytest.raises(ValueError, match="do not overlap"):
            H.compute_spectrum_bounds()


class TestIntersectSpectrumBounds:
    intersect = staticmethod(Hamiltonian._intersect_spectrum_bounds)

    def test_overlapping_intervals(self):
        assert self.intersect((-2.0, 2.0), (0.5, 3.0)) == (0.5, 2.0)

    def test_nested_interval_is_returned(self):
        assert self.intersect((-2.0, 2.0), (-0.5, 0.25)) == (-0.5, 0.25)

    def test_rounding_sized_gap_is_widened_and_warned(self, hamiltonian_log):
        gap = 4 * np.finfo(float).eps
        lo, hi = self.intersect((-1.0, 1.0), (1.0 + gap, 3.0))
        assert lo <= 1.0 <= 1.0 + gap <= hi      # both endpoints stay enclosed
        assert "numerical guard" in hamiltonian_log.text

    def test_large_gap_raises(self):
        with pytest.raises(ValueError, match="do not overlap"):
            self.intersect((-1.0, 1.0), (1.5, 3.0))

    @pytest.mark.parametrize("bad", [(np.nan, 1.0), (0.0, np.inf), (2.0, 1.0)])
    def test_invalid_interval_raises(self, bad):
        with pytest.raises(ValueError, match="not a finite interval"):
            self.intersect(bad, (0.0, 1.0))


class TestFermionicConversionErrors:
    def test_no_terms(self):
        with pytest.raises(ValueError, match="at least one term"):
            _fermionic_terms_to_qubit_operator([])

    def test_identity_only(self):
        with pytest.raises(ValueError, match="at least one fermionic term"):
            _fermionic_terms_to_qubit_operator([IdentityTerm(2, 1.0)])

    def test_pauli_term_is_rejected(self):
        with pytest.raises(TypeError, match="fermionic terms"):
            _fermionic_terms_to_qubit_operator([pauli_term("ZZ", 0.5)])

    def test_mixed_encodings_are_rejected(self):
        terms = term_list(monomial_term(2, (0,), 1.0, encoding=JW),
                          monomial_term(2, (1,), 1.0, encoding=BK))
        with pytest.raises(ValueError, match="common encoding"):
            _fermionic_terms_to_qubit_operator(terms)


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
