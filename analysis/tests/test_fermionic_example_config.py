"""The example `examples/fermionic_native.config`: it runs as written, and what it loads and reports
matches the native fixture of `test_fermionic_trotter_dispatch.py`.

The configuration is executed as the driver executes it.  The dense checks use matrices built from
the tensor file (`dense_from_tensors`), not the terms under test.
"""

import logging
import re
from pathlib import Path

import numpy as np
import pytest

from qhat.analysis.config_types import (
    AlgorithmConfiguration,
    AnalysisConfiguration,
    GeneralConfigurationUser,
    HamiltonianConfiguration,
    UnitaryConfiguration,
)
from qhat.analysis.hamiltonian import load_numpy
from qhat.analysis.ordering import reorder_terms
from qhat.analysis.unitary import encode_ramped_trotter
from qhat.common.terms.fermionic_term import FermionicTerm
from qhat.common.terms.identity_term import IdentityTerm

from .test_fermionic_hamiltonian import TENSOR_FILE, dense_from_tensors

CONFIG = Path(__file__).parent.parent / "examples/fermionic_native.config"
TIME = 0.47          # t / hbar, as in test_fermionic_trotter_dispatch.py
ENERGY_ERROR = 0.013  # as in test_fermionic_trotter_dispatch.py


@pytest.fixture
def example(monkeypatch):
    """Execute the configuration from the analysis directory, as the driver does."""
    monkeypatch.chdir(CONFIG.parent.parent)
    namespace = dict(
        general=GeneralConfigurationUser(),
        hamiltonian=HamiltonianConfiguration(),
        unitary=UnitaryConfiguration(),
        algorithm=AlgorithmConfiguration(),
        analysis=AnalysisConfiguration(),
    )
    exec(CONFIG.read_text(), namespace)
    return namespace


def test_configuration_selects_native_terms_and_jw(example):
    assert example["hamiltonian"].term_family == "fermionic"
    assert example["hamiltonian"].fermion_to_qubit_transform == "JW"
    assert example["unitary"].ordering_method == "lexicographical"
    assert example["energy_error"] == ENERGY_ERROR


def test_loaded_terms_are_native_with_no_identity(example):
    terms = list(load_numpy(example["hamiltonian"]).terms())
    assert len(terms) == 41
    assert all(isinstance(term, FermionicTerm) for term in terms)
    assert not any(isinstance(term, IdentityTerm) for term in terms)


def test_matrix_matches_the_tensor_file(example):
    tensors = np.load(TENSOR_FILE)
    expected = dense_from_tensors(0.0, tensors["one_body"], tensors["two_body"])
    matrix = load_numpy(example["hamiltonian"]).to_dense_matrix()
    assert np.allclose(matrix, expected, rtol=0, atol=1e-12)


def test_reported_coefficients_and_step_count(example, caplog):
    with caplog.at_level(logging.INFO, logger="qhat.analysis.unitary"):
        encode_ramped_trotter(example["unitary"], load_numpy(example["hamiltonian"]), TIME)
    c1, c2 = (float(x) for x in re.search(r"C1 = (\S+), C2 = (\S+)", caplog.text).groups())
    # Pinned from the run: the logged values are C1/2 and C21/12 + C22/24 (the same convention as
    # the Pauli estimator).  The step count follows from C2 at t = 0.47 and energy_error = 0.013.
    assert c1 == pytest.approx(2.084674324661166, rel=1e-12)
    assert c2 == pytest.approx(1.4942670352666365, rel=1e-12)
    assert "second order formula with 6 steps" in caplog.text
    assert "do not apply to native fermionic terms and were not used" in caplog.text


def test_reported_c1_bounds_the_dense_pair_sum(example):
    ordered = reorder_terms(load_numpy(example["hamiltonian"]).terms(), "lexicographical")
    matrices = [term.to_dense_matrix() for term in ordered]
    dense_pair_sum = sum(
        np.linalg.norm(matrices[j] @ matrices[k] - matrices[k] @ matrices[j], 2)
        for k in range(len(matrices)) for j in range(k + 1, len(matrices)))
    reported_pair_sum = 2 * 2.084674324661166     # the logged C1 is half the pair sum
    assert reported_pair_sum >= dense_pair_sum
    # The bound overestimates the norms by about 2 percent for this input.
    assert reported_pair_sum <= 1.05 * dense_pair_sum
