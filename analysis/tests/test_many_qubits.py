"""
Tests that the fast Trotter-coefficient code has no qubit-count limit.

Pauli masks are stored as (N, W) uint64 arrays, W = ceil(n_qubits / 64), so
qubits in different 64-bit words (and bit 63 of a word) must behave exactly
like the same strings relabeled onto a few low qubits.
"""

import numpy as np
import pytest
from openfermion import QubitOperator

from qhat.analysis import trotter_coefficients_fast as tcf
from qhat.analysis.trotter_coefficients_fast import (
    encode_pauli_string,
    pauli_anticommute,
    preprocess_pauli_terms,
    trotter_error_estimator_fast,
)


def _random_terms(rng, N, n_qubits, complex_coeffs=True):
    """N single-string terms on qubits 0..n_qubits-1, generic coefficients."""
    terms = []
    for n in range(N):
        string = ' '.join(
            f'{rng.choice(list("XYZ"))}{q}'
            for q in range(n_qubits) if rng.random() < 0.7
        ) or f'X{int(rng.integers(n_qubits))}'
        c = rng.uniform(0.3, 1.7)
        if complex_coeffs and n % 3 == 0:
            c = c * np.exp(1j * rng.uniform(0.2, 2.9))
        terms.append(QubitOperator(string, c))
    return terms


def _relabel(terms, qmap):
    out = []
    for t in terms:
        (key, coeff), = t.terms.items()
        out.append(QubitOperator(tuple((qmap[q], op) for q, op in key), coeff))
    return out


def _run(terms, mode):
    np.random.seed(7)
    return trotter_error_estimator_fast(terms, 3, batch_size=500, mode=mode)


# Includes strings straddling word boundaries (63/64, 127/128) and bit 63.
QUBIT_MAPS = [
    {0: 3, 1: 63, 2: 64, 3: 130},
    {0: 62, 1: 63, 2: 64, 3: 65},
    {0: 127, 1: 128, 2: 200, 3: 63},
    {0: 64, 1: 65, 2: 66, 3: 67},
]


@pytest.mark.parametrize("qmap", QUBIT_MAPS)
@pytest.mark.parametrize("mode", ['exact', 'monte_carlo'])
@pytest.mark.parametrize("seed", [0, 1])
def test_relabeling_invariance(qmap, mode, seed):
    rng = np.random.default_rng(100 + seed)
    terms = _random_terms(rng, 8, 4)
    ref = _run(terms, 'exact')
    got = _run(_relabel(terms, qmap), mode)
    assert got[0] == pytest.approx(ref[0], rel=1e-12)
    assert got[1] == pytest.approx(ref[1], rel=1e-12)


def test_straddling_word_boundary_terms():
    # X63 Y64 straddles the word boundary; compare against low labels
    terms = [QubitOperator('X63 Y64', 0.9), QubitOperator('Z63', 1.3),
             QubitOperator('X64', 0.5), QubitOperator('Y63 Z64', 1.1),
             QubitOperator('Z64 X127', 0.7)]
    qmap = {63: 0, 64: 1, 127: 2}
    low = _relabel(terms, qmap)
    assert _run(terms, 'exact') == pytest.approx(_run(low, 'exact'), rel=1e-12)


def test_150_qubits_matches_low_qubit_relabeling():
    rng = np.random.default_rng(5)
    # 30 terms, each on a random subset of 4 "logical" qubits
    terms = _random_terms(rng, 30, 4)
    qmap = {0: 5, 1: 70, 2: 149, 3: 63}
    wide = _relabel(terms, qmap)
    x, z, c, n = preprocess_pauli_terms(wide)
    assert n == 150 and x.shape == (30, 3) and x.dtype == np.uint64
    ref = _run(terms, 'exact')
    got = _run(wide, 'exact')
    assert got[0] == pytest.approx(ref[0], rel=1e-12)
    assert got[1] == pytest.approx(ref[1], rel=1e-12)


def test_many_distinct_qubits_all_words():
    # Terms that really use ~150 different qubits: nonzero, exact == tracked MC
    rng = np.random.default_rng(9)
    terms = _random_terms(rng, 30, 150)
    ex = _run(terms, 'exact')
    mc = _run(terms, 'monte_carlo')
    assert ex[0] > 0 and ex[1] > 0
    assert mc[0] == pytest.approx(ex[0], rel=1e-12)
    assert mc[1] == pytest.approx(ex[1], rel=1e-12)


def _py_anticommute(a, b):
    """a, b: dicts qubit -> 'X'/'Y'/'Z'."""
    return sum(1 for q in a if q in b and a[q] != b[q]) % 2 == 1


@pytest.mark.parametrize("n_qubits", [1, 64, 65, 100, 128, 129, 300])
def test_pauli_anticommute_matches_python(n_qubits):
    rng = np.random.default_rng(n_qubits)
    for _ in range(300):
        strings = []
        for _ in range(2):
            d = {int(q): str(rng.choice(list("XYZ")))
                 for q in range(n_qubits) if rng.random() < 0.3}
            strings.append(d)
        enc = [encode_pauli_string(tuple(sorted(d.items())), n_qubits)
               for d in strings]
        for x, z in enc:
            assert x.dtype == np.uint64 and z.dtype == np.uint64
            assert x.shape == (max(1, -(-n_qubits // 64)),)
        got = pauli_anticommute(enc[0][0], enc[0][1], enc[1][0], enc[1][1])
        assert bool(got) == _py_anticommute(*strings)


def test_pauli_anticommute_single_qubit_words():
    # qubit 63 (top bit) and qubit 64 (first bit of word 1)
    for q in (0, 63, 64, 127, 128):
        n = q + 1
        X = encode_pauli_string(((q, 'X'),), n)
        Y = encode_pauli_string(((q, 'Y'),), n)
        assert pauli_anticommute(*X, *Y)
        assert not pauli_anticommute(*X, *X)


def test_preprocess_shapes():
    terms = [QubitOperator('X0', 1.0), QubitOperator('Y200', 0.7)]
    x, z, c, n = preprocess_pauli_terms(terms)
    assert n == 201 and x.shape == z.shape == (2, 4)
    terms = [QubitOperator('X0', 1.0), QubitOperator('Y5', 0.7)]
    x, z, c, n = preprocess_pauli_terms(terms)
    assert x.shape == (2, 1) and x.dtype == np.uint64
