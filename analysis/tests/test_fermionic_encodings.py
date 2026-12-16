"""
Native error coefficients and step selection do not depend on the fermion encoding.

The error bound is computed on occupation-number words, so Jordan-Wigner (JW), Bravyi-Kitaev (BK)
and a custom mapping, which has no matrix or circuit here, must give the same terms up to the
`encoding` field, the same coefficients and the same step count.  The input is a real tensor file
loaded through QHAT's loader.  For BK the dense brackets, built from the BK matrices, check that the
bound still covers them.
"""

import math
from pathlib import Path

import numpy as np
import pytest
from openfermion import bravyi_kitaev

import qhat.common.trotter_flattened as flattened
from qhat.analysis.config_types import HamiltonianConfiguration, UnitaryConfiguration
from qhat.analysis.fermionic_trotter_coefficients import (
    coefficient_sums, fermionic_trotter_error_coefficients)
from qhat.analysis.hamiltonian import Hamiltonian, load_numpy
from qhat.analysis.unitary import encode_ramped_trotter
from qhat.common.terms.fermion_encoding import BK
from qhat.common.terms.identity_term import IdentityTerm

from .test_fermionic_trotter_coefficients import dense_exact_sums, step_errors

TENSOR_FILE = Path(__file__).parent.parent / "examples/Be-H_1.30_sto-6g_as-003-003.tensors.npz"


def load(mapping):
    config = HamiltonianConfiguration()
    config.load_second_quantization(
        str(TENSOR_FILE), term_family="fermionic", fermion_to_qubit_transform=mapping)
    return load_numpy(config)


def custom_mapping(operator):
    return bravyi_kitaev(operator)


@pytest.fixture(scope="module")
def jw():
    return load("JW")


@pytest.fixture(scope="module")
def bk():
    return load("BK")


@pytest.fixture(scope="module")
def custom(jw):
    core = jw.core_operator()
    return Hamiltonian.from_fermionic_second_quantization(
        0.37, core.one_body_tensor, core.two_body_tensor, custom_mapping, term_family="fermionic")


def test_terms_differ_only_in_the_encoding(jw, bk):
    assert len(jw.terms()) == len(bk.terms()) > 10
    for a, b in zip(jw.terms(), bk.terms()):
        assert a.operator_key() == b.operator_key()
        assert b.encoding == BK and a != b


def test_coefficients_are_identical_in_jw_and_bk(jw, bk):
    assert coefficient_sums(bk.terms()) == coefficient_sums(jw.terms())
    assert (fermionic_trotter_error_coefficients(bk.terms())
            == fermionic_trotter_error_coefficients(jw.terms()))
    # in the other order too: the sums do depend on the order
    assert (fermionic_trotter_error_coefficients(bk.terms()[::-1])
            == fermionic_trotter_error_coefficients(jw.terms()[::-1]))
    assert (fermionic_trotter_error_coefficients(bk.terms())
            != fermionic_trotter_error_coefficients(bk.terms()[::-1]))


def test_custom_mapping_has_the_same_coefficients_without_a_matrix(jw, custom):
    """The estimator never asks for a matrix, so the mapping callable is never called."""
    jw_terms = [t for t in jw.terms() if not isinstance(t, IdentityTerm)]
    custom_terms = [t for t in custom.terms() if not isinstance(t, IdentityTerm)]
    assert (fermionic_trotter_error_coefficients(custom_terms)
            == fermionic_trotter_error_coefficients(jw_terms))
    with pytest.raises(NotImplementedError, match="custom_mapping.*a dense matrix"):
        custom.to_dense_matrix()


def test_bk_bounds_cover_the_dense_bk_brackets_and_steps(bk):
    terms = bk.terms()
    sums = coefficient_sums(terms)
    dense = dense_exact_sums(terms)
    assert all(native >= exact * (1 - 1e-12) for native, exact in zip(sums, dense))
    c1, c2 = fermionic_trotter_error_coefficients(terms)
    for tau in (0.023, -0.41):
        lie, strang = step_errors(terms, tau)
        assert lie <= tau ** 2 * c1 and strang <= abs(tau) ** 3 * c2


def test_bk_dense_matrix_is_the_mapped_pauli_hamiltonian(bk):
    """The native BK Hamiltonian equals the one the Pauli path builds from the same file."""
    config = HamiltonianConfiguration()
    config.load_second_quantization(str(TENSOR_FILE), fermion_to_qubit_transform="BK")
    pauli = load_numpy(config)
    np.testing.assert_allclose(bk.to_dense_matrix(), pauli.to_dense_matrix(), atol=1e-10)


@pytest.mark.parametrize("order", ["first order", "second order"])
def test_step_count_and_terms_through_the_configured_path(jw, bk, monkeypatch, order):
    calls = {}
    def record(terms, method, tevol_hbar, nsteps, **kwargs):
        calls[len(calls)] = (list(terms), nsteps)
        return "circuit"
    monkeypatch.setattr(flattened, "build_ramped_trotterized_unitary", record)
    for hamiltonian in (jw, bk):
        config = UnitaryConfiguration()
        config.encode_ramped_trotter(energy_error=0.013, trotter_order=order, random_seed=7)
        encode_ramped_trotter(config, hamiltonian, 0.47)
    (jw_terms, jw_steps), (bk_terms, bk_steps) = calls[0], calls[1]
    assert jw_steps == bk_steps > 1
    assert [t.operator_key() for t in jw_terms] == [t.operator_key() for t in bk_terms]
    assert all(t.encoding == BK for t in bk_terms)
