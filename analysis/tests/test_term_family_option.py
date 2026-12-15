"""The `term_family` option of `hamiltonian` configuration: TOML contents, loading, and errors.

Inputs are written to a real tensor file and read back by `load_numpy`, with non-special complex
values.  The fermionic family is compared with the default Pauli construction through the dense
matrix.
"""

import logging

import numpy as np
import pytest

from qhat.analysis.config_types import HamiltonianConfiguration
from qhat.analysis.hamiltonian import load_numpy
from qhat.common.terms.hermitian_binomial_term import HermitianBinomialTerm
from qhat.common.terms.hermitian_monomial_term import HermitianMonomialTerm
from qhat.common.terms.identity_term import IdentityTerm
from qhat.common.terms.single_pauli_term import SinglePauliTerm


def hermitian_tensors(n, seed):
    rng = np.random.default_rng(seed)
    h1 = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    h1 = (h1 + h1.conj().T) / 2
    h2 = rng.normal(size=(n,) * 4) + 1j * rng.normal(size=(n,) * 4)
    h2 = (h2 + h2.transpose(3, 2, 1, 0).conj()) / 2
    return 0.37, h1, h2


def load(tmp_path, term_family=None, max_bosons_per_state=None, **arrays):
    config = configure(tmp_path, term_family, max_bosons_per_state, **arrays)
    return config, load_numpy(config)


def configure(tmp_path, term_family=None, max_bosons_per_state=None, **arrays):
    filename = tmp_path / "hamiltonian.npz"
    np.savez(filename, **arrays)
    config = HamiltonianConfiguration()
    config.load_second_quantization(str(filename), term_family=term_family,
                                    max_bosons_per_state=max_bosons_per_state)
    return config


@pytest.fixture
def pure_fermion_arrays():
    constant, h1, h2 = hermitian_tensors(3, 7)
    return dict(ecore=np.array(constant), h1e=h1, eri=h2)


class TestToml:

    def test_unset_is_not_in_toml(self, tmp_path, pure_fermion_arrays):
        config = configure(tmp_path, **pure_fermion_arrays)
        assert config.term_family is None
        assert "term_family" not in config._generate_TOML_table()

    @pytest.mark.parametrize("value", ["fermionic", "pauli"])
    def test_set_value_is_in_toml(self, tmp_path, pure_fermion_arrays, value):
        """The TOML records what the user set, including the value that is the default."""
        config = configure(tmp_path, term_family=value, **pure_fermion_arrays)
        assert config._generate_TOML_table()["term_family"] == value


class TestConstruction:

    def test_unset_builds_pauli_terms(self, tmp_path, pure_fermion_arrays):
        _, H = load(tmp_path, **pure_fermion_arrays)
        others = [t for t in H.terms() if not isinstance(t, IdentityTerm)]
        assert others and all(isinstance(t, SinglePauliTerm) for t in others)

    def test_explicit_fermionic_builds_native_terms(self, tmp_path, pure_fermion_arrays):
        _, H = load(tmp_path, term_family="fermionic", **pure_fermion_arrays)
        terms = H.terms()
        assert isinstance(terms[0], IdentityTerm)
        others = terms[1:]
        assert others
        assert all(isinstance(t, (HermitianMonomialTerm, HermitianBinomialTerm)) for t in others)

    def test_both_families_give_the_same_dense_matrix(self, tmp_path, pure_fermion_arrays):
        _, pauli = load(tmp_path, **pure_fermion_arrays)
        _, native = load(tmp_path, term_family="fermionic", **pure_fermion_arrays)
        assert np.allclose(native.to_dense_matrix(), pauli.to_dense_matrix(), atol=1e-12)

    def test_choice_is_logged(self, tmp_path, pure_fermion_arrays, caplog):
        with caplog.at_level(logging.INFO, logger="qhat.analysis.hamiltonian"):
            load(tmp_path, term_family="fermionic", **pure_fermion_arrays)
        assert 'term family "fermionic"' in caplog.text
        assert "Mapped fermionic operators" not in caplog.text

    def test_fermionic_with_bk_uses_the_bk_encoding(self, tmp_path, pure_fermion_arrays, caplog):
        """The native matrix in BK equals the mapped Pauli Hamiltonian's, and the log says BK."""
        filename = tmp_path / "hamiltonian.npz"
        np.savez(filename, **pure_fermion_arrays)
        config = HamiltonianConfiguration()
        config.load_second_quantization(str(filename), fermion_to_qubit_transform="BK",
                                        term_family="fermionic")
        with caplog.at_level(logging.INFO, logger="qhat.analysis.hamiltonian"):
            native = load_numpy(config)
        config = HamiltonianConfiguration()
        config.load_second_quantization(str(filename), fermion_to_qubit_transform="BK")
        pauli = load_numpy(config)
        assert np.allclose(native.to_dense_matrix(), pauli.to_dense_matrix(), atol=1e-12)
        assert "BK encoding" in caplog.text

    def test_unknown_value_is_an_error_naming_the_option(self, tmp_path, pure_fermion_arrays):
        with pytest.raises(ValueError, match="term_family"):
            load(tmp_path, term_family="bosonic", **pure_fermion_arrays)


class TestMixedFermionBoson:

    @pytest.fixture
    def mixed_arrays(self, pure_fermion_arrays):
        rng = np.random.default_rng(3)
        n = 3
        fb = rng.normal(size=(n, n, 2)) + 1j * rng.normal(size=(n, n, 2))
        fb = (fb + fb.conj().transpose(1, 0, 2)) / 2
        return dict(pure_fermion_arrays, bosonic_scalar=np.array(0.4), fb_interaction=fb)

    def test_fermionic_request_is_an_error_naming_the_option(self, tmp_path, mixed_arrays):
        with pytest.raises(ValueError, match='term_family="fermionic"'):
            load(tmp_path, term_family="fermionic", max_bosons_per_state=2, **mixed_arrays)

    def test_unset_still_builds_the_mixed_pauli_hamiltonian(self, tmp_path, mixed_arrays):
        config, H = load(tmp_path, max_bosons_per_state=2, **mixed_arrays)
        assert config.term_family is None
        assert all(isinstance(t, (SinglePauliTerm, IdentityTerm)) for t in H.terms())
