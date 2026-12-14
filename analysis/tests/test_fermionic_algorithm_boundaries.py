"""
Where native fermionic terms meet the algorithms that consume a Hamiltonian: Trotter factors,
the energy interval, and the block encodings that read the retained fermionic core.

The Hamiltonians come from a real tensor file through `load_numpy`, with non-special values
(complex hopping, integrals scaled by 1.7).  The circuit builder and the double-factorization
library are replaced by recorders: native terms have no circuits yet, and the point here is what
each entry point accepts or rejects and what it is handed.  qDRIFT and `PauliStringLCU` are not
touched (decision 3 of the plan).
"""

import numpy as np
import pytest

import qhat.analysis.unitary as unitary
import qhat.common.trotter_flattened as flattened
from qhat.analysis.config_types import HamiltonianConfiguration, UnitaryConfiguration
from qhat.analysis.hamiltonian import Hamiltonian, load_numpy
from qhat.analysis.unitary import encode_double_factorization, encode_ramped_trotter
from qhat.common.terms.anti_hermitian_binomial_term import AntiHermitianBinomialTerm
from qhat.common.terms.hermitian_binomial_term import HermitianBinomialTerm
from qhat.common.terms.hermitian_monomial_term import HermitianMonomialTerm
from qhat.common.terms.identity_term import IdentityTerm
from qhat.common.trotter_flattened import build_ramped_trotterized_unitary

TIME = 0.47
ENERGY_ERROR = 0.013
NUM_ORBITALS = 4


def tensors(complex_values):
    """Hermitian one- and two-body tensors (chemist-symmetric when real), scaled by 1.7."""
    rng = np.random.default_rng(23)
    h1 = rng.normal(size=(NUM_ORBITALS,) * 2)
    h2 = rng.normal(size=(NUM_ORBITALS,) * 4)
    if complex_values:
        h1 = h1 + 1j * rng.normal(size=h1.shape)
        h2 = h2 + 1j * rng.normal(size=h2.shape)
        h1 = (h1 + h1.conj().T) / 2
        h2 = (h2 + h2.transpose(3, 2, 1, 0).conj()) / 2
    else:
        h1 = (h1 + h1.T) / 2
        h2 = h2 + h2.transpose(1, 0, 2, 3)
        h2 = h2 + h2.transpose(0, 1, 3, 2)
        h2 = h2 + h2.transpose(2, 3, 0, 1)
    return 1.7 * 0.37, 1.7 * h1, 1.7 * h2


def load(tmp_path, term_family, complex_values=True):
    constant, h1, h2 = tensors(complex_values)
    filename = tmp_path / "tensors.npz"
    np.savez(filename, ecore=np.array(constant), h1e=h1, eri=h2)
    config = HamiltonianConfiguration()
    config.load_second_quantization(str(filename), term_family=term_family)
    return config, load_numpy(config)


class BuilderRecorder:
    def __init__(self):
        self.calls = []

    def __call__(self, terms, method, tevol_hbar, nsteps, **kwargs):
        self.calls.append(list(terms))
        return "circuit"


@pytest.fixture
def builder(monkeypatch):
    recorder = BuilderRecorder()
    monkeypatch.setattr(flattened, "build_ramped_trotterized_unitary", recorder)
    return recorder


def anti_hermitian_hamiltonian():
    """A lone K(g) next to a density: its sum is not Hermitian, so a Trotter factor is wrong."""
    return Hamiltonian([HermitianMonomialTerm(3, (0,), 0.7),
                        AntiHermitianBinomialTerm(3, (0,), (1,), (), 0.3 + 0.2j)], 3)


def configure_trotter(**options):
    config = UnitaryConfiguration()
    config.encode_ramped_trotter(energy_error=ENERGY_ERROR, trotter_order="second order",
                                 **options)
    return config


class TestTrotterFactors:

    def test_direct_entry_rejects_a_lone_k(self):
        terms = anti_hermitian_hamiltonian().terms()
        with pytest.raises(ValueError, match="must be Hermitian.*K\\("):
            build_ramped_trotterized_unitary(terms, "second order", TIME, 3)

    def test_configured_entry_rejects_a_lone_k_with_automatic_steps(self, builder):
        """The coefficient evaluator refuses it, so no step count or circuit is attempted."""
        with pytest.raises(ValueError, match="not Hermitian"):
            encode_ramped_trotter(configure_trotter(), anti_hermitian_hamiltonian(), TIME)
        assert builder.calls == []

    def test_configured_entry_rejects_a_lone_k_with_explicit_steps(self):
        """No estimator runs here; the real builder's own validation refuses it."""
        with pytest.raises(ValueError, match="must be Hermitian.*K\\("):
            encode_ramped_trotter(configure_trotter(trotter_steps=3),
                                  anti_hermitian_hamiltonian(), TIME)

    def test_hermitian_native_factors_reach_the_real_builder(self, tmp_path):
        _, hamiltonian = load(tmp_path, "fermionic")
        bloq = build_ramped_trotterized_unitary(hamiltonian.terms(), "second order", TIME, 3)
        assert bloq.identity_coefficient == pytest.approx(1.7 * 0.37)
        assert not any(isinstance(t, IdentityTerm) for t in bloq.hamiltonian_terms)
        assert len(bloq.hamiltonian_terms) == len(hamiltonian.terms()) - 1

    def test_configured_entry_passes_hermitian_factors_unchanged(self, tmp_path, builder):
        _, hamiltonian = load(tmp_path, "fermionic")
        encode_ramped_trotter(configure_trotter(), hamiltonian, TIME)
        (terms,) = builder.calls
        assert all(t.is_hermitian() for t in terms)
        assert any(isinstance(t, HermitianBinomialTerm) for t in terms)
        assert any(isinstance(t, HermitianMonomialTerm) for t in terms)


class TestEnergyInterval:

    def test_interval_encloses_the_dense_spectrum(self, tmp_path):
        config, hamiltonian = load(tmp_path, "fermionic")
        low, high = hamiltonian.compute_initial_energy_bounds(config)
        eigenvalues = np.linalg.eigvalsh(hamiltonian.to_dense_matrix())
        assert low <= eigenvalues[0] + 1e-12
        assert eigenvalues[-1] <= high + 1e-12

    def test_constant_shifts_the_interval_exactly(self, tmp_path):
        """The identity coefficient moves both ends by the same amount and nothing else does."""
        _, hamiltonian = load(tmp_path, "fermionic")
        core = hamiltonian.core_operator()
        shifted = Hamiltonian.from_fermionic_second_quantization(
            core.constant + 0.913, core.one_body_tensor, core.two_body_tensor, "JW",
            term_family="fermionic")
        low, high = hamiltonian.compute_spectrum_bounds()
        shifted_low, shifted_high = shifted.compute_spectrum_bounds()
        assert shifted_low - low == pytest.approx(0.913)
        assert shifted_high - high == pytest.approx(0.913)

    def test_a_lone_k_is_rejected(self):
        with pytest.raises(ValueError, match="Cannot bound the spectrum"):
            anti_hermitian_hamiltonian().compute_spectrum_bounds()


class RecordingFactorization:
    """Stands in for `DoubleFactorized`, which needs the (slow) pyLIQTR machinery."""
    def __init__(self, ProblemInstance, energy_error):
        self.problem = ProblemInstance
        self.energy_error = energy_error


class RecordingProblem:
    def __init__(self, mol_ham, mol_name):
        self.mol_ham = mol_ham


class TestFermionicCoreConsumer:

    @pytest.fixture(autouse=True)
    def stub_library(self, monkeypatch):
        monkeypatch.setattr(unitary, "DoubleFactorized", RecordingFactorization)
        monkeypatch.setattr(unitary, "ChemicalHamiltonian", RecordingProblem)

    def double_factorization(self, hamiltonian):
        config = UnitaryConfiguration()
        config.encode_double_factorization(energy_error=ENERGY_ERROR)
        return encode_double_factorization(config, hamiltonian)

    @pytest.mark.parametrize("term_family", ["fermionic", "pauli"])
    def test_core_holds_the_tensors_of_the_file(self, tmp_path, term_family):
        constant, h1, h2 = tensors(complex_values=False)
        _, hamiltonian = load(tmp_path, term_family, complex_values=False)
        core = self.double_factorization(hamiltonian).problem.mol_ham
        assert core.constant == pytest.approx(constant)
        np.testing.assert_allclose(core.one_body_tensor, h1)
        np.testing.assert_allclose(core.two_body_tensor, h2)

    def test_consumer_asks_for_no_per_term_evolution(self, tmp_path, monkeypatch):
        _, hamiltonian = load(tmp_path, "fermionic", complex_values=False)
        for term in hamiltonian.terms():
            for name in ("generate_evolution_operator", "to_pauli_strings", "to_dense_matrix"):
                monkeypatch.setattr(type(term), name, _fail(name), raising=True)
        self.double_factorization(hamiltonian)

    def test_both_directions_of_a_complex_hop_survive_in_the_core(self, tmp_path):
        _, hamiltonian = load(tmp_path, "fermionic")
        core = hamiltonian.core_operator()
        _, h1, _ = tensors(complex_values=True)
        assert core.one_body_tensor[0, 1] == pytest.approx(h1[0, 1])
        assert core.one_body_tensor[1, 0] == pytest.approx(np.conj(h1[0, 1]))
        assert abs(h1[0, 1].imag) > 0.1

    def test_hamiltonian_without_a_core_gets_the_missing_core_diagnostic(self):
        hamiltonian = Hamiltonian([HermitianMonomialTerm(3, (0,), 0.7),
                                   HermitianMonomialTerm(3, (1, 2), -0.4)], 3)
        with pytest.raises(ValueError, match="not generated with a core operator"):
            self.double_factorization(hamiltonian)


def _fail(name):
    def fail(self, *args, **kwargs):
        raise AssertionError(f"{name} was called")
    return fail
