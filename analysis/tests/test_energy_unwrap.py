"""
Tests for the physical (never shifted) Hamiltonian and the U -> H phase unwrap.

The identity coefficient c is applied outside the Trotter sequence and the Hamiltonian is never
shifted.  Converting U = exp(-i H t) back to H unwraps each phase into the window
[E_c - pi/t, E_c + pi/t), where E_c is the midpoint of the QPE energy window.
"""

import sys
from pathlib import Path

import numpy as np
import pytest
import scipy.linalg

from qhat.analysis.config_types import HamiltonianConfiguration, UnitaryConfiguration
from qhat.analysis.hamiltonian import Hamiltonian, get_physical_hamiltonian
from qhat.analysis.operators import OperatorRepresentation
from qhat.analysis.unitary import encode_ramped_trotter
from qhat.common.terms.identity_term import IdentityTerm
from qhat.common.terms.single_pauli_term import SinglePauliTerm
from qhat.common.trotter_flattened import Trotterization

DATA_PAULI = Path(__file__).parent / "data_pauli.json"


# =================================================================================================
# U -> H unwrap in OperatorRepresentation
# =================================================================================================

def random_hermitian(eigenvalues, seed=7):
    """Dense Hermitian matrix with the given eigenvalues and a random eigenbasis."""
    rng = np.random.default_rng(seed)
    n = len(eigenvalues)
    q, _ = np.linalg.qr(rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)))
    return q @ np.diag(eigenvalues) @ q.conj().T


def recovered_energies(H, window, phase_scale=1.13):
    """H -> U (dense) -> eigendecomposition -> H with the unwrap centered on the window midpoint.

    Returns the sorted recovered eigenvalues and t.
    """
    lo, hi = window
    t = 2 * np.pi / (phase_scale * (hi - lo))
    U = OperatorRepresentation(H, 'hamiltonian', 'dense_matrix', tevol_hbar=t).get(
        'time_evolution', 'dense_matrix')
    op = OperatorRepresentation(U, 'time_evolution', 'dense_matrix', tevol_hbar=t,
                                energy_center=(lo + hi) / 2)
    return np.sort(op.get('hamiltonian', 'eigendecomposition')['eigenvalues'].real), t


class TestUnwrap:

    def test_large_identity_coefficient_wraps_many_times(self):
        """c is 10 window widths, so the phases wrap about 10 times, yet H is recovered."""
        spectrum = np.array([-1.7, -1.1, -0.4, 0.05, 0.62, 1.15, 1.58])
        width = 3.9
        c = 10 * width + 0.37
        H = random_hermitian(spectrum + c)
        window = (c - width / 2 + 0.05, c + width / 2 + 0.05)  # contains the spectrum
        found, t = recovered_energies(H, window)
        assert c * t > 2 * np.pi * 8  # the physical phase wraps many times
        np.testing.assert_allclose(found, spectrum + c, atol=1e-10)

    def test_negative_large_identity_coefficient(self):
        spectrum = np.array([-1.3, -0.2, 0.4, 0.9])
        c = -37.3
        found, _ = recovered_energies(random_hermitian(spectrum + c, seed=3), (c - 1.5, c + 1.2))
        np.testing.assert_allclose(found, spectrum + c, atol=1e-10)

    def test_window_midpoint_not_c_plus_spectrum_midpoint(self):
        """User bounds clip the window: it is centered away from the spectrum's midpoint.

        Energies inside [lo, hi) are recovered exactly; the rest only need to land inside the
        unwrap interval (they alias).
        """
        spectrum = np.linspace(-2.0, 2.0, 9) + 0.013
        c = 25.1
        H = random_hermitian(spectrum + c, seed=11)
        lo, hi = c - 1.6, c + 0.45  # midpoint c - 0.575, the spectrum midpoint is about c
        found, t = recovered_energies(H, (lo, hi))
        exact = spectrum + c
        inside = (exact >= lo) & (exact < hi)
        assert 3 <= inside.sum() < len(exact)
        # Every recovered energy lies in the unwrap interval ...
        center = (lo + hi) / 2
        assert np.all(found >= center - np.pi / t - 1e-10)
        assert np.all(found < center + np.pi / t + 1e-10)
        # ... and the ones in the window are exact.
        for e in exact[inside]:
            assert np.min(np.abs(found - e)) < 1e-10

    def test_without_center_wrapped_energies_differ(self):
        """Sanity check that the center matters: E_c = 0 does not recover a large c."""
        spectrum = np.array([-0.8, 0.3, 0.7])
        c = 20.0
        H = random_hermitian(spectrum + c, seed=5)
        t = 2 * np.pi / (1.1 * 2.0)
        U = OperatorRepresentation(H, 'hamiltonian', tevol_hbar=t).get('time_evolution')
        wrong = OperatorRepresentation(U, 'time_evolution', tevol_hbar=t, energy_center=0.0)
        eigenvalues = wrong.get('hamiltonian', 'eigendecomposition')['eigenvalues'].real
        assert np.max(np.abs(eigenvalues)) <= np.pi / t + 1e-10
        assert not np.allclose(np.sort(eigenvalues), spectrum + c)

    def test_time_evolution_to_hamiltonian_requires_center(self):
        H = random_hermitian(np.array([-0.8, 0.3, 0.7, 1.4]), seed=2)
        t = 0.77
        U = OperatorRepresentation(H, 'hamiltonian', tevol_hbar=t).get('time_evolution')
        op = OperatorRepresentation(U, 'time_evolution', tevol_hbar=t)
        with pytest.raises(ValueError, match="energy_center"):
            op.get('hamiltonian', 'eigendecomposition')
        with pytest.raises(ValueError, match="energy_center"):
            op.get('hamiltonian', 'dense_matrix')

    def test_everything_else_works_without_center(self):
        spectrum = np.array([-0.8, 0.3, 0.7, 1.4])
        H = random_hermitian(spectrum, seed=2)
        t = 0.77
        # H -> U
        op_h = OperatorRepresentation(H, 'hamiltonian', tevol_hbar=t)
        U = op_h.get('time_evolution', 'dense_matrix')
        np.testing.assert_allclose(U, scipy.linalg.expm(-1j * t * H), atol=1e-10)
        # time-evolution dense matrix and eigendecomposition (no conversion)
        op_u = OperatorRepresentation(U, 'time_evolution', tevol_hbar=t)
        np.testing.assert_allclose(op_u.get('time_evolution', 'dense_matrix'), U)
        lam = op_u.get('time_evolution', 'eigendecomposition')['eigenvalues']
        np.testing.assert_allclose(np.sort(np.angle(lam)), np.sort(np.angle(
            np.exp(-1j * spectrum * t))), atol=1e-10)

    @pytest.mark.parametrize("center", [0.0, -3.3, 41.7])
    def test_invariant_to_how_the_raw_phase_is_taken(self, center):
        """numpy angles in (-pi, pi], QPE turns in [0, 1) and angle + 2 pi k all give the same E."""
        t = 0.83
        half = np.pi / t
        energies = center + np.linspace(-0.97 * half, 0.93 * half, 23)
        lam = np.exp(-1j * energies * t)

        def unwrap(eigenvalues):
            op = OperatorRepresentation(
                {'eigenvalues': eigenvalues, 'eigenvectors': np.eye(len(eigenvalues))},
                'time_evolution', 'eigendecomposition', tevol_hbar=t, energy_center=center)
            return op.get('hamiltonian', 'eigendecomposition')['eigenvalues']

        expected = unwrap(lam)
        np.testing.assert_allclose(expected, energies, atol=1e-10)

        angle = np.angle(lam)                       # numpy: (-pi, pi]
        turns = (-angle / (2 * np.pi)) % 1.0        # QPE: lambda = exp(-2 pi i x), x in [0, 1)
        assert turns.min() >= 0 and turns.max() < 1
        np.testing.assert_allclose(unwrap(np.exp(-2j * np.pi * turns)), expected, atol=1e-10)
        for k in (-3, -1, 2, 5):
            np.testing.assert_allclose(unwrap(np.exp(1j * (angle + 2 * np.pi * k))), expected,
                                       atol=1e-10)

    def test_energy_just_inside_window_edges(self):
        t = 1.3
        center = 7.0
        half = np.pi / t
        energies = center + np.array([-0.999 * half, 0.0, 0.999 * half])
        op = OperatorRepresentation(
            {'eigenvalues': np.exp(-1j * energies * t), 'eigenvectors': np.eye(3)},
            'time_evolution', 'eigendecomposition', tevol_hbar=t, energy_center=center)
        np.testing.assert_allclose(
            op.get('hamiltonian', 'eigendecomposition')['eigenvalues'], energies, atol=1e-10)


# =================================================================================================
# Driver / analysis on a real input file with a nonzero constant term
# =================================================================================================

class TestDriverPhysicalEigenvalues:
    """data_pauli.json has an identity coefficient of 2.5."""

    @staticmethod
    def exact_matrix():
        config_ham = HamiltonianConfiguration()
        config_ham.load_pauli_strings(str(DATA_PAULI))
        H = get_physical_hamiltonian(config_ham)
        return H, H.to_dense_matrix()

    def run_driver(self, monkeypatch, tmp_path, unitary_options=""):
        from qhat.analysis import driver
        config_file = tmp_path / "config.py"
        config_file.write_text(
            f'general.output_directory = "{tmp_path}"\n'
            f'hamiltonian.load_pauli_strings("{DATA_PAULI}")\n'
            'unitary.encode_ramped_trotter(energy_error=1e-1, trotter_order="second order", '
            f'trotter_steps=3, ordering_method="lexicographical"{unitary_options})\n'
            'algorithm.method = "time evolution"\n'
            'analysis.enable_eigenvalue_errors = True\n'
            'analysis.error_matrix_norms = ["frobenius", "spectral"]\n'
            'analysis.save_operator_to_file(filename="H_exact_eig.npz", source="exact", '
            'operator_type="hamiltonian", representation="eigendecomposition")\n'
            'analysis.save_operator_to_file(filename="H_approx_eig.npz", source="approximate", '
            'operator_type="hamiltonian", representation="eigendecomposition")\n')
        monkeypatch.setattr(sys, 'argv', ['driver.py', str(config_file)])
        driver.run()

    def test_saved_eigenvalues_are_physical_and_errors_consistent(self, monkeypatch, tmp_path):
        self.run_driver(monkeypatch, tmp_path)
        _, matrix = self.exact_matrix()
        exact = np.linalg.eigvalsh(matrix)
        assert matrix.trace().real / matrix.shape[0] == pytest.approx(2.5)  # c I is in H

        saved_exact = np.load(tmp_path / "H_exact_eig.npz")["eigenenergies"]
        saved_approx = np.load(tmp_path / "H_approx_eig.npz")["eigenenergies"]
        np.testing.assert_allclose(saved_exact.real, exact, atol=1e-10)

        errors = np.load(tmp_path / "error_analysis.npz")
        abs_err = errors["eigenenergy_absolute_errors"]  # ordered by exact energy
        assert len(abs_err) == len(exact)
        assert 0 < np.max(np.abs(abs_err)) < 0.02  # Trotter error: small but not zero
        # The errors are approximate minus exact energy, so they reproduce the approximate H
        # eigenvalues (which contain the same physical c).
        np.testing.assert_allclose(np.sort(exact + abs_err), np.sort(saved_approx.real),
                                   atol=1e-8)
        # relative error uses the physical (c-included) exact energies
        np.testing.assert_allclose(errors["eigenenergy_relative_errors"],
                                   abs_err / np.abs(exact), rtol=1e-8)
        # Matrix norms: small but nonzero, and spectral <= Frobenius
        frob = float(errors["matrix_frobenius_error"])
        spec = float(errors["matrix_spectral_error"])
        assert 0 < spec <= frob < 0.1
        # the default timestep fits the window
        assert "more than one phase turn" not in (tmp_path / "analysis.log").read_text()

    def test_large_user_timestep_warns(self, monkeypatch, tmp_path):
        """A timestep that wraps the phase inside the energy window is logged as a warning."""
        self.run_driver(monkeypatch, tmp_path, unitary_options=", timestep=3.7")
        log = (tmp_path / "analysis.log").read_text()
        assert "more than one phase turn" in log


class TestDriverTimeAndBinLogging:
    """The verbose log distinguishes recommended from used evolution time and gives the QPE bin."""

    @staticmethod
    def run_log(monkeypatch, tmp_path, algorithm_lines, unitary_options=""):
        from qhat.analysis import driver
        config_file = tmp_path / "config.py"
        config_file.write_text(
            f'general.output_directory = "{tmp_path}"\n'
            'general.print_verbose()\n'
            f'hamiltonian.load_pauli_strings("{DATA_PAULI}")\n'
            'unitary.encode_ramped_trotter(energy_error=1e-1, trotter_order="second order", '
            f'trotter_steps=3, ordering_method="lexicographical"{unitary_options})\n'
            f'{algorithm_lines}\n'
            'analysis.resource_estimator = "pyLIQTR"\n')
        monkeypatch.setattr(sys, 'argv', ['driver.py', str(config_file)])
        driver.run()
        return (tmp_path / "analysis.log").read_text()

    @staticmethod
    def logged_values(log, label):
        line = next(x for x in log.splitlines() if label in x)
        return float(line.split("= ")[1].split(" *")[0])

    @pytest.mark.parametrize("energy_error", [None, 0.037])
    def test_qpe_bin_line(self, monkeypatch, tmp_path, energy_error):
        lines = ('algorithm.method = "QPE: QHAT flexible"\n'
                 'algorithm.num_phase_qubits = 5')
        if energy_error is not None:
            lines += f'\nalgorithm.energy_error = {energy_error}'
            lines += '\nalgorithm.probability_of_failure = 0.3'
        log = self.run_log(monkeypatch, tmp_path, lines)
        t = self.logged_values(log, "evolution time used")
        line = next(x for x in log.splitlines() if "QPE energy bin" in x)
        width = 2 * np.pi / (t * 2 ** 5)
        assert f"= {width:.4g} (t = {t:.5g} hbar, P = 5 phase qubits; " in line
        if energy_error is None:
            assert line.endswith("algorithm.energy_error not set)")
        else:
            assert line.endswith(f"algorithm.energy_error = {energy_error})")

    def test_no_bin_line_for_time_evolution(self, monkeypatch, tmp_path):
        log = self.run_log(monkeypatch, tmp_path, 'algorithm.method = "time evolution"')
        assert "QPE energy bin" not in log

    def test_recommended_and_used_agree_without_override(self, monkeypatch, tmp_path):
        log = self.run_log(monkeypatch, tmp_path, 'algorithm.method = "time evolution"')
        assert (self.logged_values(log, "recommended evolution time")
                == self.logged_values(log, "evolution time used"))
        assert "user timestep override" not in log

    def test_used_shows_the_override(self, monkeypatch, tmp_path):
        log = self.run_log(monkeypatch, tmp_path, 'algorithm.method = "time evolution"',
                           unitary_options=", timestep=0.83")
        assert self.logged_values(log, "evolution time used") == 0.83
        assert self.logged_values(log, "recommended evolution time") != 0.83
        assert self.logged_values(log, "user timestep override") == 0.83


# =================================================================================================
# Hamiltonian constructor: identity rules
# =================================================================================================

class TestIdentityCombining:
    """Rules not covered in test_pauli_hamiltonian.py::TestCombineLikeTerms."""

    def test_identities_cancelling_to_zero_are_dropped(self):
        H = Hamiltonian([IdentityTerm(2, 1.5), SinglePauliTerm("ZZ", 1.0),
                         IdentityTerm(2, -1.5)], 2)
        assert H.terms() == (SinglePauliTerm("ZZ", 1.0),)

    def test_identity_cancelling_within_tolerance_is_dropped(self):
        H = Hamiltonian([IdentityTerm(2, 1.0), SinglePauliTerm("ZZ", 1.0),
                         IdentityTerm(2, -1.0 + 1e-14)], 2)
        assert H.terms() == (SinglePauliTerm("ZZ", 1.0),)

    def test_identity_from_pauli_strings_is_first(self):
        H = Hamiltonian.from_pauli_strings({"XI": 0.5, "II": 2.0, "ZZ": 1.0}, 2)
        assert H.terms()[0] == IdentityTerm(2, 2.0)
        assert len(H.terms()) == 3


# =================================================================================================
# Encoder: identity is factored out of the Trotter sequence and the C1/C2 estimate
# =================================================================================================

class TestEncoderIdentity:

    PAULIS = [("XIZ", 0.5), ("ZZI", 1.0), ("IYY", -0.7), ("XXX", 0.3)]

    def encode(self, monkeypatch, terms, **kwargs):
        captured = []

        def fake_estimator(operators, *args, **kw):
            captured.append(sorted(str(op) for op in operators))
            return 0.3, 0.04

        monkeypatch.setattr("qhat.analysis.trotter_coefficients_fast.trotter_error_estimator_fast",
                            fake_estimator)
        config = UnitaryConfiguration()
        config.encode_ramped_trotter(energy_error=1e-2, trotter_order="second order", **kwargs)
        H = Hamiltonian.from_pauli_strings(dict(terms), 3)
        return encode_ramped_trotter(config, H, 0.61), captured

    def test_identity_goes_to_identity_coefficient(self, monkeypatch):
        with_identity, captured_with = self.encode(monkeypatch, self.PAULIS + [("III", 3.7)])
        without, captured_without = self.encode(monkeypatch, self.PAULIS)

        assert isinstance(with_identity, Trotterization)
        assert with_identity.identity_coefficient == 3.7
        assert not any(isinstance(term, IdentityTerm) for term in with_identity.hamiltonian_terms)
        assert without.identity_coefficient == 0

        # The estimator saw the same operators with and without the identity ...
        assert captured_with == captured_without
        assert len(captured_with[0]) == len(self.PAULIS)
        # ... so the step count and the other terms agree.
        assert with_identity.hamiltonian_terms == without.hamiltonian_terms
        assert with_identity.num_steps == without.num_steps
