"""
Controlled and sign-controlled evolution of the native fermionic terms, and their use in QPE.

Every expected matrix is built here from `expm` of the terms' dense matrices (the Jordan-Wigner
ladder matrices of `to_dense_matrix`, which share no code with the circuits), with the controls
added by `block_matrix`.  Values are non-special: complex amplitudes, negative coefficients and
times, hbar != 1, and more than one Trotter step.  The Trotterization and QPE tests use a native
Hamiltonian loaded from a tensor file.
"""

import attrs
import numpy as np
import pytest
from scipy.linalg import expm

from qualtran import CtrlSpec
from qualtran.resource_counting import QubitCount, get_cost_value

from qhat.analysis.config_types import HamiltonianConfiguration
from qhat.analysis.hamiltonian import load_numpy
from qhat.common.density_phase_evolution import DensityPhaseEvolution
from qhat.common.flexible_qpe import FlexibleQPE
from qhat.common.terms.anti_hermitian_binomial_term import AntiHermitianBinomialTerm
from qhat.common.terms.excitation_rotation_evolution import ExcitationRotationEvolution
from qhat.common.terms.hermitian_binomial_term import HermitianBinomialTerm
from qhat.common.terms.hermitian_monomial_term import HermitianMonomialTerm
from qhat.common.terms.identity_term import IdentityTerm
from qhat.common.terms.sign_controlled_fermionic_term import SignControlledFermionicTerm
from qhat.common.terms.single_pauli_term import SinglePauliTerm
from qhat.common.trotter_flattened import Trotterization
from .test_multi_control import block_matrix, decomposition_width
from .test_sign_controlled_qpe import phase_distribution, reference

TIME, HBAR = 0.41, 1.3
Z = np.diag([1.0, -1.0])

# 5 orbitals: densities with and without spectators, a nonadjacent complex hop past an occupied
# and a free spectator (so the parity conjugation is used), a double excitation and an imaginary
# hop.
TERMS = [
    HermitianMonomialTerm(5, (0, 3), -0.73),
    HermitianMonomialTerm(5, (2,), 0.58),
    HermitianBinomialTerm(5, (0,), (3,), (1,), 0.62 - 0.35j),
    HermitianBinomialTerm(5, (0, 2), (1, 4), (3,), -0.27 + 0.44j),
    HermitianBinomialTerm(5, (1,), (2,), (), -0.4j),
]
CONTROLS = [(1,), (0,), (1, 0), (0, 1, 1)]


def evolution(term, time=TIME, adjoint=False):
    """exp(-i term time / hbar), or its adjoint, from the term's dense matrix."""
    sign = 1.0 if adjoint else -1.0
    return expm(sign * 1j * time / HBAR * term.to_dense_matrix())


# -------------------------------------------------------------------------------------------------
# Ordinary controls
# -------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("term", TERMS, ids=repr)
@pytest.mark.parametrize("ctrl_values", CONTROLS)
@pytest.mark.parametrize("method", ["ancilla", "direct"])
class TestControlledEvolution:
    @pytest.mark.parametrize("adjoint", [False, True])
    def test_both_branches_match_expm(self, term, ctrl_values, method, adjoint):
        """The evolution on the matching control pattern and the identity everywhere else, for
        the bloq's matrix and its decomposition."""
        bloq = term.generate_evolution_operator(
            TIME, HBAR, is_adjoint=adjoint, ctrl_values=ctrl_values, multi_control_method=method)
        expected = block_matrix(evolution(term, adjoint=adjoint), ctrl_values)
        np.testing.assert_allclose(bloq.tensor_contract(), expected, atol=1e-10)
        np.testing.assert_allclose(bloq.decompose_bloq().tensor_contract(), expected, atol=1e-10)

    def test_ancillas_are_counted_and_returned(self, term, ctrl_values, method):
        """2 or more controls with the "ancilla" method AND them into k-1 ancillas, which the
        decomposition frees again (its contraction above would not be unitary otherwise)."""
        bloq = term.generate_evolution_operator(
            TIME, HBAR, ctrl_values=ctrl_values, multi_control_method=method)
        k = len(ctrl_values)
        ancillas = k - 1 if method == "ancilla" else 0
        width = term.num_qubits() + k
        assert get_cost_value(bloq, QubitCount()) == width + ancillas
        assert decomposition_width(bloq) == width + ancillas

    def test_call_graph_matches_the_decomposition(self, term, ctrl_values, method):
        bloq = term.generate_evolution_operator(
            TIME, HBAR, ctrl_values=ctrl_values, multi_control_method=method)
        from_decomposition = {}
        for binst in bloq.decompose_bloq().bloq_instances:
            from_decomposition[binst.bloq] = from_decomposition.get(binst.bloq, 0) + 1
        assert dict(bloq.build_call_graph(None)) == from_decomposition


@pytest.mark.parametrize("term", TERMS[:3], ids=repr)
class TestControlConventions:
    def test_qualtran_controlled_prepends_the_control(self, term):
        bloq = term.generate_evolution_operator(TIME, HBAR, ctrl_values=(1,))
        assert bloq.controlled() == term.generate_evolution_operator(
            TIME, HBAR, ctrl_values=(1, 1))
        assert bloq.controlled(CtrlSpec(cvs=0)) == term.generate_evolution_operator(
            TIME, HBAR, ctrl_values=(0, 1))

    def test_no_phase_is_left_on_the_control(self, term):
        bloq = term.generate_evolution_operator(TIME, HBAR, ctrl_values=(1,))
        assert bloq.control_phase == 0.0

    def test_ancilla_rotation_method_is_rejected_under_control(self, term):
        with pytest.raises(ValueError, match="controlled_rotation_method 'ancilla'"):
            term.generate_evolution_operator(
                TIME, HBAR, ctrl_values=(1,), controlled_rotation_method="ancilla")
        with pytest.raises(ValueError, match="controlled_rotation_method 'ancilla'"):
            term.sign_controlled().generate_evolution_operator(
                TIME, HBAR, ctrl_values=(1,), controlled_rotation_method="ancilla")

    def test_ancilla_rotation_method_is_ignored_without_controls(self, term):
        # As for Pauli terms: an uncontrolled Trotterization passes its method to every term.
        bloq = term.generate_evolution_operator(TIME, HBAR, controlled_rotation_method="ancilla")
        np.testing.assert_allclose(bloq.tensor_contract(), evolution(term), atol=1e-10)


# -------------------------------------------------------------------------------------------------
# Sign control
# -------------------------------------------------------------------------------------------------

def shifted(labels, k=1):
    return tuple(p + k for p in labels)


def expanded_sign_controlled(term):
    """-Z_0 (x) T written as 2 n_0 T - T with native terms on one more orbital (orbital 0 is the
    sign qubit; T has an even number of ladder operators, so it gets no extra Jordan-Wigner
    sign)."""
    n = term.num_qubits() + 1
    if isinstance(term, HermitianMonomialTerm):
        parts = [HermitianMonomialTerm(n, (0,) + shifted(term.occupied), 2 * term.coefficient),
                 HermitianMonomialTerm(n, shifted(term.occupied), -term.coefficient)]
    else:
        transfer = (shifted(term.create), shifted(term.annihilate))
        parts = [HermitianBinomialTerm(n, *transfer, (0,) + shifted(term.occupied),
                                       2 * term.coefficient),
                 HermitianBinomialTerm(n, *transfer, shifted(term.occupied), -term.coefficient)]
    return sum(part.to_dense_matrix() for part in parts)


@pytest.mark.parametrize("term", TERMS, ids=repr)
class TestSignControlledTerm:
    def test_dense_matrix_is_minus_z_times_the_term(self, term):
        signed = term.sign_controlled()
        assert signed == SignControlledFermionicTerm(term, 1)
        assert signed.num_qubits() == term.num_qubits() + 1
        np.testing.assert_allclose(signed.to_dense_matrix(),
                                   np.kron(-Z, term.to_dense_matrix()), atol=1e-12)
        np.testing.assert_allclose(signed.to_dense_matrix(), expanded_sign_controlled(term),
                                   atol=1e-12)

    @pytest.mark.parametrize("adjoint", [False, True])
    def test_branches_are_v_dagger_and_v_over_the_full_time(self, term, adjoint):
        """Sign qubit |0>: V^dagger = exp(+i T t / hbar); |1>: V = exp(-i T t / hbar).  The term
        does not halve t (the caller's `square_root` does that once)."""
        bloq = term.sign_controlled().generate_evolution_operator(TIME, HBAR, is_adjoint=adjoint)
        v = evolution(term, adjoint=adjoint)
        d = v.shape[0]
        expected = np.zeros((2 * d, 2 * d), dtype=complex)
        expected[:d, :d] = v.conj().T
        expected[d:, d:] = v
        np.testing.assert_allclose(bloq.tensor_contract(), expected, atol=1e-10)
        np.testing.assert_allclose(bloq.decompose_bloq().tensor_contract(), expected, atol=1e-10)

    def test_relative_phase_between_branches_is_twice_the_time(self, term):
        unitary = term.sign_controlled().generate_evolution_operator(
            TIME, HBAR).decompose_bloq().tensor_contract()
        d = 2 ** term.num_qubits()
        relative = unitary[d:, d:] @ unitary[:d, :d].conj().T
        np.testing.assert_allclose(relative, evolution(term, 2 * TIME), atol=1e-10)

    def test_controlled_sign_controlled_evolution(self, term):
        bloq = term.sign_controlled().generate_evolution_operator(
            TIME, HBAR, ctrl_values=(0, 1), multi_control_method="ancilla")
        expected = block_matrix(evolution(term.sign_controlled()), (0, 1))
        np.testing.assert_allclose(bloq.decompose_bloq().tensor_contract(), expected, atol=1e-10)

    def test_twice_adds_a_second_sign_qubit(self, term):
        twice = term.sign_controlled().sign_controlled()
        assert twice == SignControlledFermionicTerm(term, 2)
        np.testing.assert_allclose(twice.to_dense_matrix(),
                                   np.kron(Z, np.kron(Z, term.to_dense_matrix())), atol=1e-12)
        bloq = twice.generate_evolution_operator(TIME, HBAR)
        np.testing.assert_allclose(bloq.decompose_bloq().tensor_contract(), evolution(twice),
                                   atol=1e-10)

    def test_no_ancilla(self, term):
        bloq = term.sign_controlled().generate_evolution_operator(TIME, HBAR)
        assert get_cost_value(bloq, QubitCount()) == term.num_qubits() + 1
        assert decomposition_width(bloq) == term.num_qubits() + 1


@pytest.mark.parametrize("term", TERMS[2:], ids=repr)
def test_sign_control_of_a_hop_costs_two_cnots_and_no_rotation(term):
    plain = dict(term.generate_evolution_operator(TIME, HBAR).build_call_graph(None))
    signed = dict(term.sign_controlled().generate_evolution_operator(
        TIME, HBAR).build_call_graph(None))
    rotations = lambda counts: sum(n for b, n in counts.items() if type(b).__name__ == "Rz")
    cnots = lambda counts: sum(n for b, n in counts.items() if type(b).__name__ == "CNOT")
    assert rotations(signed) == rotations(plain)
    assert cnots(signed) == cnots(plain) + 2


def test_sign_controlled_density_is_one_controlled_rz():
    """exp(-i tau c (-Z_0) n_1) is Rz(-2 c tau) on the sign qubit, controlled on orbital 1: the
    textbook circuit, 2 Rz."""
    counts = dict(HermitianMonomialTerm(3, (1,), 0.58).sign_controlled()
                  .generate_evolution_operator(TIME, HBAR).build_call_graph(None))
    assert sum(n for b, n in counts.items() if type(b).__name__ == "Rz") == 2


class TestSignControlledValidation:
    def test_anti_hermitian_term_is_rejected(self):
        k_term = AntiHermitianBinomialTerm(3, (0,), (2,), (), 0.3 + 0.2j)
        with pytest.raises(ValueError, match="not Hermitian"):
            SignControlledFermionicTerm(k_term)

    def test_pauli_term_is_rejected(self):
        with pytest.raises(TypeError):
            SignControlledFermionicTerm(SinglePauliTerm("XZ", 0.3))

    @pytest.mark.parametrize("count", [0, -1, True, 1.0])
    def test_sign_count_must_be_a_positive_integer(self, count):
        with pytest.raises(ValueError, match="num_sign_controls"):
            SignControlledFermionicTerm(TERMS[0], count)

    def test_pauli_bridge_is_unsupported(self):
        with pytest.raises(NotImplementedError):
            TERMS[0].sign_controlled().to_pauli_strings()

    @pytest.mark.parametrize("bloq_class, args", [
        (DensityPhaseEvolution, (3, (0,), 0.7)),
        (ExcitationRotationEvolution, (3, (0,), (2,), (), 0.7))])
    @pytest.mark.parametrize("count", [-1, True])
    def test_bloq_sign_count_must_be_non_negative(self, bloq_class, args, count):
        with pytest.raises(ValueError, match="num_sign_controls"):
            bloq_class(*args, TIME, num_sign_controls=count)


# -------------------------------------------------------------------------------------------------
# Trotterization and QPE, for a Hamiltonian loaded from a tensor file
# -------------------------------------------------------------------------------------------------

@pytest.fixture(scope="module")
def native_terms(tmp_path_factory):
    """A native 3-orbital Hamiltonian with an identity: complex hopping, integrals scaled by 1.7."""
    n = 3
    rng = np.random.default_rng(5)
    h1 = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    h1 = (h1 + h1.conj().T) / 2
    h2 = rng.normal(size=(n,) * 4) + 1j * rng.normal(size=(n,) * 4)
    h2 = (h2 + h2.transpose(3, 2, 1, 0).conj()) / 2
    filename = tmp_path_factory.mktemp("native") / "tensors.npz"
    np.savez(filename, ecore=np.array(1.7 * 0.37), h1e=1.7 * h1, eri=1.7 * 0.3 * h2)
    config = HamiltonianConfiguration()
    config.load_second_quantization(str(filename), term_family="fermionic")
    terms = tuple(load_numpy(config).terms())
    assert any(isinstance(term, IdentityTerm) for term in terms)
    assert any(isinstance(term, HermitianBinomialTerm) for term in terms)
    return terms


def native_trotter(terms, num_steps):
    return Trotterization.from_method(terms, "second order", TIME, num_steps, hbar=HBAR)


class TestNativeTrotterization:
    @pytest.mark.parametrize("adjoint", [False, True])
    def test_sign_controlled_blocks_are_v_dagger_and_v(self, native_terms, adjoint):
        """From the matrices and through the decomposition ("qualtran" contraction), the identity
        phase included."""
        v = native_trotter(native_terms, 3)
        v = v.adjoint() if adjoint else v
        signed = v.sign_controlled()
        assert all(isinstance(term, SignControlledFermionicTerm)
                   for term in signed.hamiltonian_terms)
        d = 2 ** v.num_qubits
        expected = np.zeros((2 * d, 2 * d), dtype=complex)
        expected[:d, :d] = reference(v).conj().T
        expected[d:, d:] = reference(v)
        np.testing.assert_allclose(signed.tensor_contract(), expected, atol=1e-10)
        gates = attrs.evolve(signed, tensor_contraction_method="qualtran")
        np.testing.assert_allclose(gates.tensor_contract(), expected, atol=1e-10)

    @pytest.mark.parametrize("ctrl_values, method", [
        ((1,), "ancilla"), ((0,), "ancilla"), ((1, 0), "ancilla"), ((1, 0), "direct")])
    def test_controlled_trotterization(self, native_terms, ctrl_values, method):
        v = attrs.evolve(native_trotter(native_terms, 2), ctrl_values=ctrl_values,
                         multi_control_method=method, tensor_contraction_method="qualtran")
        np.testing.assert_allclose(v.tensor_contract(), block_matrix(reference(
            attrs.evolve(v, ctrl_values=())), ctrl_values), atol=1e-10)


class TestNativeSignQPE:
    def test_half_time_is_applied_once(self, native_terms):
        """For U = 4 steps over t, phase bit 0 uses V = 2 steps over t/2, and the |1> branch of
        the sign-controlled V squares to U."""
        u = native_trotter(native_terms, 4)
        signed = FlexibleQPE(u, 2, controlled_power_method="sign").sign_controlled_power(0)
        assert signed.time == TIME / 2 and signed.num_steps == 2
        d = 2 ** u.num_qubits
        branch = signed.tensor_contract()[d:, d:]
        np.testing.assert_allclose(branch @ branch, reference(u), atol=1e-10)

    @pytest.mark.parametrize("m", [1, 2])
    def test_same_phase_distribution_as_controlled_qpe(self, native_terms, m):
        """Both QPE circuits, decomposed into their phase kickbacks, read out the same phase
        distribution for random target states."""
        u = native_trotter(native_terms, 4)
        standard = FlexibleQPE(u, m).decompose_bloq().tensor_contract()
        sign = FlexibleQPE(u, m, controlled_power_method="sign").decompose_bloq().tensor_contract()
        rng = np.random.default_rng(17)
        for _ in range(3):
            psi = rng.normal(size=2 ** u.num_qubits) + 1j * rng.normal(size=2 ** u.num_qubits)
            psi /= np.linalg.norm(psi)
            np.testing.assert_allclose(phase_distribution(sign, m, psi),
                                       phase_distribution(standard, m, psi), atol=1e-10)


# -------------------------------------------------------------------------------------------------
# Powers
# -------------------------------------------------------------------------------------------------

def power_cases():
    """(id, bloq) for each term: plain, controlled on (0, 1), and sign-controlled."""
    for term in TERMS:
        yield f"{term!r}", term.generate_evolution_operator(TIME, HBAR)
        yield f"C01 {term!r}", term.generate_evolution_operator(
            TIME, HBAR, ctrl_values=(0, 1), multi_control_method="direct")
        yield f"S {term!r}", term.sign_controlled().generate_evolution_operator(TIME, HBAR)


POWER_CASES = list(power_cases())


@pytest.mark.parametrize("bloq", [bloq for _, bloq in POWER_CASES],
                         ids=[name for name, _ in POWER_CASES])
class TestPower:
    @pytest.mark.parametrize("power", [3, -2])
    def test_power_is_the_repeated_circuit(self, bloq, power):
        """U**k against the k-th matrix power of U's own decomposition (k < 0: of U^dagger)."""
        unitary = bloq.decompose_bloq().tensor_contract()
        expected = np.linalg.matrix_power(
            unitary if power > 0 else unitary.conj().T, abs(power))
        raised = bloq**power
        assert type(raised) is type(bloq)
        np.testing.assert_allclose(raised.tensor_contract(), expected, atol=1e-10)
        np.testing.assert_allclose(raised.decompose_bloq().tensor_contract(), expected,
                                   atol=1e-10)

    def test_power_costs_one_circuit(self, bloq):
        counts = lambda b: sorted(
            (type(gate).__name__, n) for gate, n in b.build_call_graph(None))
        assert counts(bloq**4) == counts(bloq)
        assert get_cost_value(bloq**4, QubitCount()) == get_cost_value(bloq, QubitCount())

    def test_first_power_and_inverse(self, bloq):
        assert bloq**1 == bloq
        assert bloq**-1 == bloq.adjoint()

    @pytest.mark.parametrize("power", [0, 1.5, True])
    def test_invalid_power_is_rejected(self, bloq, power):
        with pytest.raises(ValueError, match="non-zero integer"):
            bloq**power
