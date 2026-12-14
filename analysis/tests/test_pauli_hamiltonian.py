"""
Tests for Pauli string Hamiltonian loading and Hamiltonian.from_pauli_strings.

Tests cover:
- Hamiltonian.from_pauli_strings functionality
- File loading (dense and sparse formats)
- Hermitian validation
- Integration with Hamiltonian API
"""

import os
import tempfile
import pytest
import numpy as np

from qhat.analysis.config_types import (
    GeneralConfiguration,
    GeneralConfigurationUser,
    HamiltonianConfiguration,
)
from qhat.analysis.hamiltonian import (
    Hamiltonian,
    load_pauli,
)
from qhat.common.hermiticity import DEFAULT_RTOL
from qhat.common.pauli_string import PauliString
from qhat.common.terms.anti_hermitian_binomial_term import AntiHermitianBinomialTerm
from qhat.common.terms.base_term import BaseTerm
from qhat.common.terms.hermitian_binomial_term import HermitianBinomialTerm
from qhat.common.terms.hermitian_monomial_term import HermitianMonomialTerm
from qhat.common.terms.identity_term import IdentityTerm
from qhat.common.terms.single_pauli_term import SinglePauliTerm
from qhat.common.trotter_flattened import Trotterization

from .term_helpers import FakeNonHermitianTerm, FakeNumberTerm


class CancellingTerm(FakeNumberTerm):
    """A `FakeNumberTerm` whose exact cancellation gives `IdentityTerm(width, 0.0)`."""
    key_rank = 1_000_000_003

    def combine_with(self, other):
        total = self.coefficient + other.coefficient
        if total == 0.0:
            return IdentityTerm(self.total_qubits, 0.0)
        return CancellingTerm(self.qubit, self.total_qubits, total)


def dense_pauli_dict(H):
    """Return the Pauli strings of a Hamiltonian as {dense string: coefficient}."""
    return {pauli.to_dense(): coef for pauli, coef in H.to_pauli_strings().items()}


def sparse_pauli_dict(H):
    """Return the Pauli strings of a Hamiltonian as {sparse tuple: coefficient}."""
    return {pauli.to_sparse(): coef for pauli, coef in H.to_pauli_strings().items()}


# ==================================================================================
# Shared fixtures
# ==================================================================================

@pytest.fixture(scope="session")
def general_config():
    """Create a single GeneralConfiguration for the entire test session."""
    user_config = GeneralConfigurationUser()
    return GeneralConfiguration(user_config)


# ==================================================================================
# Test: Hamiltonian.from_pauli_strings
# ==================================================================================

class TestFromPauliStrings:
    """Test constructing a Hamiltonian with Hamiltonian.from_pauli_strings."""

    def test_dense_format_init(self):
        """Test initialization with dense format."""
        data = {"IIII": 1.0, "XIII": 0.5}
        H = Hamiltonian.from_pauli_strings(data, 4)
        assert H.num_qubits() == 4
        pauli_dict = H.to_pauli_strings()
        assert len(pauli_dict) == 2
        assert all(isinstance(pauli, PauliString) for pauli in pauli_dict)
        assert pauli_dict[PauliString.from_dense("XIII")] == 0.5

    def test_sparse_format_init(self):
        """Test initialization with sparse format."""
        data = {tuple(): 1.0, ((0, 'X'),): 0.5}
        H = Hamiltonian.from_pauli_strings(data, 4)
        assert H.num_qubits() == 4
        pauli_dict = H.to_pauli_strings()
        assert len(pauli_dict) == 2
        assert all(isinstance(pauli, PauliString) for pauli in pauli_dict)
        assert pauli_dict[PauliString.from_dense("XIII")] == 0.5

    def test_pauli_string_format_init(self):
        """Test initialization with PauliString keys."""
        data = {PauliString.from_dense("IIII"): 1.0, PauliString.from_dense("XIII"): 0.5}
        H = Hamiltonian.from_pauli_strings(data, 4)
        assert H.num_qubits() == 4
        assert H.to_pauli_strings() == data

    def test_no_data_raises_error(self):
        """Test that initialization without data raises ValueError."""
        with pytest.raises(ValueError, match="at least one term"):
            Hamiltonian.from_pauli_strings({}, 4)

    def test_get_dense_from_dense(self):
        """Test getting dense format when constructed from dense."""
        data = {"IIII": 1.0, "XIII": 0.5}
        H = Hamiltonian.from_pauli_strings(data, 4)
        assert dense_pauli_dict(H) == data

    def test_get_sparse_from_sparse(self):
        """Test getting sparse format when constructed from sparse."""
        data = {tuple(): 1.0, ((0, 'X'),): 0.5}
        H = Hamiltonian.from_pauli_strings(data, 4)
        assert sparse_pauli_dict(H) == data

    def test_get_sparse_from_dense(self):
        """Test converting dense to sparse."""
        dense_data = {"IIII": 1.0, "XIII": 0.5, "IXZI": 0.3}
        H = Hamiltonian.from_pauli_strings(dense_data, 4)
        sparse_result = sparse_pauli_dict(H)

        expected = {
            tuple(): 1.0,
            ((0, 'X'),): 0.5,
            ((1, 'X'), (2, 'Z')): 0.3
        }
        assert sparse_result == expected

    def test_get_dense_from_sparse(self):
        """Test converting sparse to dense."""
        sparse_data = {tuple(): 1.0, ((0, 'X'),): 0.5, ((1, 'X'), (2, 'Z')): 0.3}
        H = Hamiltonian.from_pauli_strings(sparse_data, 4)
        dense_result = dense_pauli_dict(H)

        expected = {"IIII": 1.0, "XIII": 0.5, "IXZI": 0.3}
        assert dense_result == expected

    def test_equivalent_sparse_keys_are_combined(self):
        """Equivalent sparse orderings represent one Pauli string."""
        sparse_data = {
            ((0, 'X'), (1, 'Y'), (2, 'Z')): 0.25,
            ((2, 'Z'), (1, 'Y'), (0, 'X')): -0.15,
        }
        H = Hamiltonian.from_pauli_strings(sparse_data, 4)

        assert dense_pauli_dict(H) == {"XYZI": pytest.approx(0.10)}

    def test_equivalent_mixed_format_keys_are_combined(self):
        """Dense, sparse, and PauliString keys for one Pauli string are combined."""
        data = {
            "XYZI": 0.25,
            ((2, 'Z'), (1, 'Y'), (0, 'X')): -0.15,
            PauliString.from_dense("XYZI"): 0.05,
        }
        H = Hamiltonian.from_pauli_strings(data, 4)

        assert dense_pauli_dict(H) == {"XYZI": pytest.approx(0.15)}
        assert len(H.terms()) == 1

# ==================================================================================
# Test: File loading
# ==================================================================================

class TestFileLoading:
    """Test loading Pauli string Hamiltonians from files."""

    @pytest.fixture
    def config(self, general_config):
        """Create configuration objects for testing."""
        config_ham = HamiltonianConfiguration()
        return general_config, config_ham

    def test_load_dense_format(self, config, tmp_path):
        """Test loading dense format Pauli file."""
        # Create test file
        test_file = tmp_path / "test_dense.txt"
        test_file.write_text("""# Test Hamiltonian
2.5 IIII
0.5 XIII
-0.3 IXII
1.2 XXII
""")

        config_gen, config_ham = config
        config_ham.load_pauli_strings(str(test_file))
        H = load_pauli(config_ham)

        assert H.num_qubits() == 4
        pauli_dict = dense_pauli_dict(H)
        assert len(pauli_dict) == 4
        assert pauli_dict["IIII"] == 2.5
        assert pauli_dict["XIII"] == 0.5
        assert pauli_dict["IXII"] == -0.3
        assert pauli_dict["XXII"] == 1.2

    def test_load_sparse_format(self, config, tmp_path):
        """Test loading sparse format Pauli file."""
        # Create test file
        test_file = tmp_path / "test_sparse.dat"
        test_file.write_text("""# Test Hamiltonian
(2.5) []+
(0.5) [X0]+
(-0.3) [X1]+
(1.2) [X0 X1]+
""")

        config_gen, config_ham = config
        config_ham.load_pauli_strings(str(test_file))
        H = load_pauli(config_ham)

        assert H.num_qubits() == 2
        pauli_dict = sparse_pauli_dict(H)
        assert len(pauli_dict) == 4
        assert pauli_dict[tuple()] == 2.5
        assert pauli_dict[((0, 'X'),)] == 0.5
        assert pauli_dict[((1, 'X'),)] == -0.3
        assert pauli_dict[((0, 'X'), (1, 'X'))] == 1.2

    def test_load_empty_lines_and_comments(self, config, tmp_path):
        """Test that empty lines and comments are handled correctly."""
        test_file = tmp_path / "test_comments.txt"
        test_file.write_text("""# This is a comment
1.0 IIII

# Another comment

0.5 XIII
# Yet another comment
""")

        config_gen, config_ham = config
        config_ham.load_pauli_strings(str(test_file))
        H = load_pauli(config_ham)

        pauli_dict = dense_pauli_dict(H)
        assert len(pauli_dict) == 2

    def test_inconsistent_qubit_count_dense(self, config, tmp_path):
        """Test that inconsistent qubit counts raise error in dense format."""
        test_file = tmp_path / "test_inconsistent.txt"
        test_file.write_text("""1.0 IIII
0.5 XIII
0.3 IXI
""")

        config_gen, config_ham = config
        config_ham.load_pauli_strings(str(test_file))

        with pytest.raises(ValueError, match="Inconsistent dense Pauli string length"):
            load_pauli(config_ham)

    def test_mixed_format_raises_error(self, config, tmp_path):
        """Test that mixing dense and sparse formats raises error."""
        test_file = tmp_path / "test_mixed.txt"
        test_file.write_text("""1.0 IIII
(0.5) [X0]+
""")

        config_gen, config_ham = config
        config_ham.load_pauli_strings(str(test_file))

        with pytest.raises(ValueError, match="Inconsistent Pauli string file format"):
            load_pauli(config_ham)

    def test_load_json_format(self, config, tmp_path):
        """Test loading JSON format Pauli file."""
        import json
        test_file = tmp_path / "test.json"
        data = {
            "n_qubits": 4,
            "terms": [
                {"ops": [], "coeff": 2.5},
                {"ops": [[0, "X"]], "coeff": 0.5},
                {"ops": [[1, "X"]], "coeff": -0.3},
                {"ops": [[0, "X"], [1, "X"]], "coeff": 1.2}
            ]
        }
        test_file.write_text(json.dumps(data))

        config_gen, config_ham = config
        config_ham.load_pauli_strings(str(test_file))
        H = load_pauli(config_ham)

        assert H.num_qubits() == 4
        pauli_dict = sparse_pauli_dict(H)
        assert len(pauli_dict) == 4
        assert pauli_dict[tuple()] == 2.5
        assert pauli_dict[((0, 'X'),)] == 0.5
        assert pauli_dict[((1, 'X'),)] == -0.3
        assert pauli_dict[((0, 'X'), (1, 'X'))] == 1.2

    def test_json_missing_n_qubits(self, config, tmp_path):
        """Test that JSON without n_qubits raises error."""
        import json
        test_file = tmp_path / "test.json"
        data = {"terms": [{"ops": [], "coeff": 1.0}]}
        test_file.write_text(json.dumps(data))

        config_gen, config_ham = config
        config_ham.load_pauli_strings(str(test_file))

        with pytest.raises(ValueError, match="must contain 'n_qubits'"):
            load_pauli(config_ham)

    def test_json_missing_terms(self, config, tmp_path):
        """Test that JSON without terms raises error."""
        import json
        test_file = tmp_path / "test.json"
        data = {"n_qubits": 4}
        test_file.write_text(json.dumps(data))

        config_gen, config_ham = config
        config_ham.load_pauli_strings(str(test_file))

        with pytest.raises(ValueError, match="must contain 'terms'"):
            load_pauli(config_ham)

    def test_json_term_missing_fields(self, config, tmp_path):
        """Test that JSON terms must have ops and coeff."""
        import json
        test_file = tmp_path / "test.json"
        data = {
            "n_qubits": 4,
            "terms": [{"ops": [[0, "X"]]}]  # missing coeff
        }
        test_file.write_text(json.dumps(data))

        config_gen, config_ham = config
        config_ham.load_pauli_strings(str(test_file))

        with pytest.raises(ValueError, match="must have 'ops' and 'coeff'"):
            load_pauli(config_ham)


# ==================================================================================
# Test: Hermitian validation
# ==================================================================================

class TestHermitianValidation:
    """Test validation that Hamiltonian coefficients are real."""

    @pytest.fixture
    def config(self, general_config):
        """Create configuration objects for testing."""
        config_ham = HamiltonianConfiguration()
        return general_config, config_ham

    def test_real_coefficients_pass(self, config, tmp_path):
        """Test that real coefficients pass validation."""
        test_file = tmp_path / "test_real.txt"
        test_file.write_text("""1.0 IIII
0.5 XIII
-0.3 IXII
""")

        config_gen, config_ham = config
        config_ham.load_pauli_strings(str(test_file))
        H = load_pauli(config_ham)

        # Should not raise
        assert H.num_qubits() == 4

    def test_small_imaginary_passes(self, config, tmp_path):
        """Test that negligible imaginary parts pass (< 1e-8 relative)."""
        test_file = tmp_path / "test_small_imag.txt"
        # 1e-9 relative imaginary part should pass
        test_file.write_text("""(1.0+1e-9j) IIII
(0.5+5e-10j) XIII
""")

        config_gen, config_ham = config
        config_ham.load_pauli_strings(str(test_file))
        H = load_pauli(config_ham)

        # Should not raise
        assert H.num_qubits() == 4

    def test_large_imaginary_fails(self, config, tmp_path):
        """Test that significant imaginary parts fail validation."""
        test_file = tmp_path / "test_large_imag.txt"
        test_file.write_text("""1.0 IIII
(0.5+0.1j) XIII
""")

        config_gen, config_ham = config
        config_ham.load_pauli_strings(str(test_file))

        with pytest.raises(ValueError, match="Hamiltonian must be Hermitian"):
            load_pauli(config_ham)

    def test_relative_tolerance_small_coefficients(self, config, tmp_path):
        """Test that relative tolerance works for small coefficients."""
        test_file = tmp_path / "test_small_coef.txt"
        # 1e-12 + 1e-11j has 90% imaginary component, should fail
        test_file.write_text("""(1e-12+1e-11j) IIII
""")

        config_gen, config_ham = config
        config_ham.load_pauli_strings(str(test_file))

        with pytest.raises(ValueError, match="Hamiltonian must be Hermitian"):
            load_pauli(config_ham)

    def test_converted_to_float(self, config, tmp_path):
        """Test that validated coefficients are converted to float."""
        test_file = tmp_path / "test_float.txt"
        test_file.write_text("""1.0 IIII
0.5 XIII
""")

        config_gen, config_ham = config
        config_ham.load_pauli_strings(str(test_file))
        H = load_pauli(config_ham)

        pauli_dict = dense_pauli_dict(H)
        # Check that values are float, not complex
        for val in pauli_dict.values():
            assert isinstance(val, float)


# ==================================================================================
# Test: Hamiltonian integration
# ==================================================================================

class TestHamiltonianIntegration:
    """Test integration with Hamiltonian class and analysis pipeline."""

    @pytest.fixture
    def config(self, general_config):
        """Create configuration objects for testing."""
        config_ham = HamiltonianConfiguration()
        return general_config, config_ham

    @pytest.fixture
    def sample_hamiltonian(self, config, tmp_path):
        """Create a sample Hamiltonian for testing."""
        test_file = tmp_path / "test_ham.txt"
        test_file.write_text("""2.5 IIII
0.5 XIII
-0.3 IXII
0.7 IIZI
1.2 XXII
-0.8 YYII
0.6 ZZII
0.4 IXZI
0.25 XYZI
-0.15 ZYXI
""")

        config_gen, config_ham = config
        config_ham.load_pauli_strings(str(test_file))
        return load_pauli(config_ham), config_gen, config_ham

    def test_to_pauli_strings_sparse(self, sample_hamiltonian):
        """Test getting Pauli strings as sparse tuples."""
        H, _, _ = sample_hamiltonian
        pauli_dict = sparse_pauli_dict(H)

        assert len(pauli_dict) == 10
        assert pauli_dict[tuple()] == 2.5
        assert pauli_dict[((0, 'X'),)] == 0.5

    def test_to_pauli_strings_dense(self, sample_hamiltonian):
        """Test getting Pauli strings as dense strings."""
        H, _, _ = sample_hamiltonian
        pauli_dict = dense_pauli_dict(H)

        assert len(pauli_dict) == 10
        assert pauli_dict["IIII"] == 2.5
        assert pauli_dict["XIII"] == 0.5

    def test_to_pauli_strings_objects(self, sample_hamiltonian):
        """Test getting representation-independent PauliString keys."""
        H, _, _ = sample_hamiltonian
        pauli_dict = H.to_pauli_strings()

        assert len(pauli_dict) == 10
        assert all(isinstance(pauli, PauliString) for pauli in pauli_dict)
        assert pauli_dict[PauliString.from_dense("IIII")] == 2.5
        assert pauli_dict[PauliString.from_sparse(((0, 'X'),), 4)] == 0.5

    def test_energy_bounds(self, sample_hamiltonian):
        """Test energy bounds computation."""
        H, config_gen, config_ham = sample_hamiltonian
        bounds = H.compute_initial_energy_bounds(config_ham)

        # Bounds should be [E_0 - sum|c_i|, E_0 + sum|c_i|]
        # where E_0 is the identity coefficient
        assert len(bounds) == 2
        assert bounds[0] < bounds[1]

        # Verify calculation
        pauli_dict = sparse_pauli_dict(H)
        identity = pauli_dict[tuple()]
        total_abs = sum(abs(c) for c in pauli_dict.values())
        dE = total_abs - abs(identity)

        assert abs(bounds[0] - (identity - dE)) < 1e-10
        assert abs(bounds[1] - (identity + dE)) < 1e-10

    def test_terms(self, sample_hamiltonian):
        """Test getting the terms of the Hamiltonian."""
        H, _, _ = sample_hamiltonian
        terms = H.terms()

        assert len(terms) == 10
        for term in terms:
            assert isinstance(term, BaseTerm)
            assert term.num_qubits() == 4

    def test_core_operator(self, sample_hamiltonian):
        """Test that a Pauli string Hamiltonian has no core operator."""
        H, _, _ = sample_hamiltonian

        with pytest.raises(ValueError, match="core operator"):
            H.core_operator()


# ==================================================================================
# Test: Edge cases
# ==================================================================================

class TestEdgeCases:
    """Test edge cases and boundary conditions."""

    @pytest.fixture
    def config(self, general_config):
        """Create configuration objects for testing."""
        config_ham = HamiltonianConfiguration()
        return general_config, config_ham

    def test_single_qubit(self, config, tmp_path):
        """Test with single qubit system."""
        test_file = tmp_path / "test_1q.txt"
        test_file.write_text("""1.0 I
0.5 X
""")

        config_gen, config_ham = config
        config_ham.load_pauli_strings(str(test_file))
        H = load_pauli(config_ham)

        assert H.num_qubits() == 1

    def test_large_qubit_count(self, config, tmp_path):
        """Test with larger qubit systems."""
        test_file = tmp_path / "test_10q.txt"
        test_file.write_text(f"""1.0 {"I" * 10}
0.5 {"X" + "I" * 9}
""")

        config_gen, config_ham = config
        config_ham.load_pauli_strings(str(test_file))
        H = load_pauli(config_ham)

        assert H.num_qubits() == 10

    def test_only_identity(self, config, tmp_path):
        """A Hamiltonian with only an identity term is rejected."""
        test_file = tmp_path / "test_identity.txt"
        test_file.write_text("""5.0 IIII
""")

        config_gen, config_ham = config
        config_ham.load_pauli_strings(str(test_file))
        with pytest.raises(ValueError, match="just the identity"):
            load_pauli(config_ham)

    def test_no_identity_term(self, config, tmp_path):
        """Test Hamiltonian without identity term."""
        test_file = tmp_path / "test_no_identity.txt"
        test_file.write_text("""0.5 XIII
0.3 IXII
""")

        config_gen, config_ham = config
        config_ham.load_pauli_strings(str(test_file))
        H = load_pauli(config_ham)

        pauli_dict = sparse_pauli_dict(H)
        # Identity should be 0.0 (or not present)
        identity = pauli_dict.get(tuple(), 0.0)
        assert identity == 0.0

    def test_json_complex_hamiltonian(self, config, tmp_path):
        """Test loading a more complex JSON Hamiltonian."""
        import json
        test_file = tmp_path / "test_complex.json"
        data = {
            "n_qubits": 3,
            "terms": [
                {"ops": [[0, "X"], [1, "Y"], [2, "Z"]], "coeff": 0.5},
                {"ops": [[0, "Z"]], "coeff": 1.5},
                {"ops": [[1, "Z"]], "coeff": 1.5},
                {"ops": [[2, "Z"]], "coeff": 1.5}
            ]
        }
        test_file.write_text(json.dumps(data))

        config_gen, config_ham = config
        config_ham.load_pauli_strings(str(test_file))
        H = load_pauli(config_ham)

        assert H.num_qubits() == 3
        pauli_dict = dense_pauli_dict(H)
        assert pauli_dict["XYZ"] == 0.5
        assert pauli_dict["ZII"] == 1.5

    def test_invalid_extension(self, config, tmp_path):
        """Test that invalid file extension raises ValueError."""
        test_file = tmp_path / "test.xyz"
        test_file.write_text("""1.0 IIII""")

        config_gen, config_ham = config
        config_ham.load_pauli_strings(str(test_file))

        with pytest.raises(ValueError, match="Invalid file extension"):
            load_pauli(config_ham)

    def test_load_json_test_file(self, config):
        """Test loading the data_pauli.json file."""
        test_file = os.path.join(
            os.path.dirname(os.path.abspath(__file__)),
            "data_pauli.json"
        )

        config_gen, config_ham = config
        config_ham.load_pauli_strings(test_file)
        H = load_pauli(config_ham)

        # Verify basic properties
        assert H.num_qubits() == 4
        pauli_dict = sparse_pauli_dict(H)
        assert len(pauli_dict) == 9

        # Verify specific terms
        assert pauli_dict[tuple()] == 2.5
        assert pauli_dict[((0, 'X'),)] == 0.5
        assert pauli_dict[((0, 'X'), (1, 'X'))] == 1.2
        assert pauli_dict[((0, 'X'), (1, 'Y'), (2, 'Z'))] == pytest.approx(0.10)


# ==================================================================================
# Test: combining like terms in Hamiltonian.__init__
# ==================================================================================

class TestCombineLikeTerms:
    """Test the combining, ordering and dropping done by the Hamiltonian constructor."""

    def test_combined_term_takes_first_position(self):
        H = Hamiltonian([SinglePauliTerm("XI", 0.5), SinglePauliTerm("ZZ", 1.0),
                         SinglePauliTerm("XI", 0.25)], 2)
        assert H.terms() == (SinglePauliTerm("XI", 0.75), SinglePauliTerm("ZZ", 1.0))

    def test_identity_moves_to_front_even_when_last(self):
        H = Hamiltonian([SinglePauliTerm("XI", 0.5), SinglePauliTerm("ZZ", 1.0),
                         IdentityTerm(2, 2.0)], 2)
        assert H.terms() == (IdentityTerm(2, 2.0), SinglePauliTerm("XI", 0.5),
                             SinglePauliTerm("ZZ", 1.0))

    def test_multiple_identities_are_summed(self):
        H = Hamiltonian([IdentityTerm(2, 1.0), SinglePauliTerm("XI", 0.5),
                         IdentityTerm(2, 2.5)], 2)
        assert H.terms() == (IdentityTerm(2, 3.5), SinglePauliTerm("XI", 0.5))

    def test_exact_zero_term_is_dropped(self):
        H = Hamiltonian([SinglePauliTerm("XI", 0.0), SinglePauliTerm("ZZ", 1.0),
                         IdentityTerm(2, 0.0)], 2)
        assert H.terms() == (SinglePauliTerm("ZZ", 1.0),)

    def test_exact_cancellation_is_dropped(self):
        H = Hamiltonian([SinglePauliTerm("XI", 0.5), SinglePauliTerm("ZZ", 1.0),
                         SinglePauliTerm("XI", -0.5)], 2)
        assert H.terms() == (SinglePauliTerm("ZZ", 1.0),)

    def test_near_cancellation_within_tolerance_is_dropped(self):
        H = Hamiltonian([SinglePauliTerm("XI", 1.0), SinglePauliTerm("ZZ", 1.0),
                         SinglePauliTerm("XI", -(1.0 - 0.5 * DEFAULT_RTOL))], 2)
        assert H.terms() == (SinglePauliTerm("ZZ", 1.0),)

    def test_near_cancellation_above_tolerance_is_kept(self):
        H = Hamiltonian([SinglePauliTerm("XI", 1.0), SinglePauliTerm("ZZ", 1.0),
                         SinglePauliTerm("XI", -(1.0 - 2 * DEFAULT_RTOL))], 2)
        assert len(H.terms()) == 2
        assert H.terms()[0].pauli_string == PauliString.from_dense("XI")

    def test_tolerance_uses_largest_input_norm(self):
        # The sum is small compared with the largest input, though not with the other input.
        H = Hamiltonian([SinglePauliTerm("XI", 1e6), SinglePauliTerm("ZZ", 1.0),
                         SinglePauliTerm("XI", -1e6 + 0.5 * DEFAULT_RTOL * 1e6)], 2)
        assert H.terms() == (SinglePauliTerm("ZZ", 1.0),)

    def test_different_types_never_combine(self):
        terms = [FakeNumberTerm(0, 2, 1.0), SinglePauliTerm("ZI", 1.0), FakeNumberTerm(1, 2, 2.0)]
        H = Hamiltonian(terms, 2)
        assert H.terms() == tuple(terms)

    def test_like_terms_of_another_type_combine(self):
        H = Hamiltonian([FakeNumberTerm(0, 2, 1.0), SinglePauliTerm("ZI", 1.0),
                         FakeNumberTerm(0, 2, 2.0)], 2)
        assert H.terms() == (FakeNumberTerm(0, 2, 3.0), SinglePauliTerm("ZI", 1.0))

    # Exact cancellation of a term whose `combine_with` returns an `IdentityTerm`, as the
    # fermionic terms will do.  The group stays empty at its position until the next like term.
    def test_cancelled_group_restarts_with_next_like_term(self):
        a, b = 0.37, 1.9
        H = Hamiltonian([CancellingTerm(0, 2, a), SinglePauliTerm("ZZ", b),
                         CancellingTerm(0, 2, -a), CancellingTerm(0, 2, a)], 2)
        assert H.terms() == (CancellingTerm(0, 2, a), SinglePauliTerm("ZZ", b))

    def test_cancelled_group_keeps_first_position(self):
        a = 0.37
        H = Hamiltonian([CancellingTerm(0, 2, a), SinglePauliTerm("ZZ", 1.9),
                         CancellingTerm(0, 2, -a), SinglePauliTerm("XI", 0.6),
                         CancellingTerm(0, 2, 0.81)], 2)
        assert H.terms() == (CancellingTerm(0, 2, 0.81), SinglePauliTerm("ZZ", 1.9),
                             SinglePauliTerm("XI", 0.6))

    def test_cancelled_group_is_dropped_at_the_end(self):
        a = 0.37
        H = Hamiltonian([CancellingTerm(0, 2, a), SinglePauliTerm("ZZ", 1.9),
                         CancellingTerm(0, 2, -a)], 2)
        assert H.terms() == (SinglePauliTerm("ZZ", 1.9),)

    def test_restarted_group_uses_largest_norm_for_tolerance(self):
        # After A, -A the sum restarts with the small remainder; it is small compared with the
        # largest input (1e6), so the final relative tolerance drops it.
        big, small = 1e6, 0.5 * DEFAULT_RTOL * 1e6
        H = Hamiltonian([CancellingTerm(0, 2, big), SinglePauliTerm("ZZ", 1.9),
                         CancellingTerm(0, 2, -big), CancellingTerm(0, 2, small)], 2)
        assert H.terms() == (SinglePauliTerm("ZZ", 1.9),)

    def test_restarted_group_above_tolerance_is_kept(self):
        big, kept = 1e6, 2 * DEFAULT_RTOL * 1e6
        H = Hamiltonian([CancellingTerm(0, 2, big), SinglePauliTerm("ZZ", 1.9),
                         CancellingTerm(0, 2, -big), CancellingTerm(0, 2, kept)], 2)
        assert H.terms() == (CancellingTerm(0, 2, kept), SinglePauliTerm("ZZ", 1.9))

    def test_identity_a_minus_a_a_still_sums(self):
        H = Hamiltonian([IdentityTerm(2, 0.37), SinglePauliTerm("ZZ", 1.9),
                         IdentityTerm(2, -0.37), IdentityTerm(2, 0.37)], 2)
        assert H.terms() == (IdentityTerm(2, 0.37), SinglePauliTerm("ZZ", 1.9))

    def test_all_terms_cancel_raises(self):
        with pytest.raises(ValueError, match="cancel"):
            Hamiltonian([SinglePauliTerm("XI", 0.5), SinglePauliTerm("XI", -0.5)], 2)

    def test_identity_only_raises(self):
        with pytest.raises(ValueError, match="just the identity"):
            Hamiltonian([IdentityTerm(2, 1.0)], 2)

    def test_identity_only_from_pauli_strings_raises(self):
        with pytest.raises(ValueError, match="just the identity"):
            Hamiltonian.from_pauli_strings({"II": 1.0}, 2)

    def test_identity_plus_cancelling_pair_raises(self):
        with pytest.raises(ValueError, match="just the identity"):
            Hamiltonian([IdentityTerm(2, 1.0), SinglePauliTerm("XI", 0.5),
                         SinglePauliTerm("XI", -0.5)], 2)

    def test_empty_raises(self):
        with pytest.raises(ValueError, match="at least one term"):
            Hamiltonian([], 2)

    def test_wrong_type_raises(self):
        with pytest.raises(TypeError, match="BaseTerm"):
            Hamiltonian([SinglePauliTerm("XI", 0.5), "ZZ"], 2)

    def test_qubit_mismatch_raises(self):
        with pytest.raises(ValueError, match="Mismatch in number of qubits"):
            Hamiltonian([SinglePauliTerm("XI", 0.5), SinglePauliTerm("ZZZ", 0.5)], 2)

    def test_terms_returns_a_tuple(self):
        H = Hamiltonian([SinglePauliTerm("XI", 0.5)], 2)
        assert isinstance(H.terms(), tuple)

    def test_dense_matrix_is_sum_of_input_terms(self):
        terms = [SinglePauliTerm("XI", 0.5), IdentityTerm(2, 1.0), SinglePauliTerm("ZZ", -0.3),
                 SinglePauliTerm("XI", 0.25), IdentityTerm(2, 0.5), SinglePauliTerm("YX", 0.1)]
        H = Hamiltonian(terms, 2)
        expected = sum(term.to_dense_matrix() for term in terms)
        np.testing.assert_allclose(H.to_dense_matrix(), expected, atol=1e-14)




class TestTermFamilyCompatibility:
    """`Hamiltonian` accepts one term family, with the identity allowed in either."""

    PAULI = SinglePauliTerm("ZZI", 0.37)
    MONOMIAL = HermitianMonomialTerm(3, (0, 2), -2.3)
    HERMITIAN = HermitianBinomialTerm(3, (0,), (1,), (), 0.8 + 0.3j)
    ANTI = AntiHermitianBinomialTerm(3, (0,), (2,), (1,), 0.4 - 0.7j)

    def test_all_three_native_kinds_coexist(self):
        terms = [self.MONOMIAL, self.HERMITIAN, self.ANTI]
        assert Hamiltonian(terms, 3).terms() == tuple(terms)

    @pytest.mark.parametrize("identity_first", [True, False])
    @pytest.mark.parametrize("native", [MONOMIAL, HERMITIAN, ANTI])
    def test_identity_accompanies_native_terms(self, native, identity_first):
        identity = IdentityTerm(3, 0.61)
        terms = [identity, native] if identity_first else [native, identity]
        assert Hamiltonian(terms, 3).terms() == (identity, native)

    @pytest.mark.parametrize("identity_first", [True, False])
    def test_identity_accompanies_pauli_terms(self, identity_first):
        identity = IdentityTerm(3, 0.61)
        terms = [identity, self.PAULI] if identity_first else [self.PAULI, identity]
        assert Hamiltonian(terms, 3).terms() == (identity, self.PAULI)

    @pytest.mark.parametrize("native", [MONOMIAL, HERMITIAN, ANTI])
    @pytest.mark.parametrize("pauli_first", [True, False])
    def test_pauli_native_mixture_raises(self, native, pauli_first):
        terms = [self.PAULI, native] if pauli_first else [native, self.PAULI]
        with pytest.raises(ValueError, match="do not share a term family"):
            Hamiltonian(terms, 3)

    def test_mixture_raises_with_identity_between(self):
        with pytest.raises(ValueError, match="do not share a term family"):
            Hamiltonian([self.PAULI, IdentityTerm(3, 0.61), self.MONOMIAL], 3)

    def test_mixture_raises_even_if_one_term_cancels(self):
        cancelling = [self.MONOMIAL, SinglePauliTerm("XII", 0.5), SinglePauliTerm("XII", -0.5)]
        with pytest.raises(ValueError, match="do not share a term family"):
            Hamiltonian(cancelling, 3)

    def test_native_width_mismatch_raises(self):
        with pytest.raises(ValueError, match="Mismatch in number of qubits"):
            Hamiltonian([self.MONOMIAL, HermitianMonomialTerm(4, (1,), 0.5)], 3)

    def test_identity_only_raises(self):
        with pytest.raises(ValueError, match="just the identity"):
            Hamiltonian([IdentityTerm(3, 0.61)], 3)

    def test_identity_plus_cancelling_native_pair_raises(self):
        negated = HermitianMonomialTerm(3, (0, 2), 2.3)
        with pytest.raises(ValueError, match="just the identity"):
            Hamiltonian([IdentityTerm(3, 0.61), self.MONOMIAL, negated], 3)
