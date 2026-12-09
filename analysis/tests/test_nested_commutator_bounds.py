"""
Tests for the nested-commutator coefficients C1, C21, C22 of Childs, Su, Tran,
Wiebe, Zhu, "A Theory of Trotter Error" (arXiv:1912.08854v3), Eqs. (145), (152).

The code relaxes the inner sums with the triangle inequality, so the domains are
  C1  = sum_{k<j}              ||[H_j, H_k]||
  C21 = sum_k sum_{i>k, j>k}   ||[H_i, [H_j, H_k]]||   (ordered (i, j), i == j allowed)
  C22 = sum_{k<j}              ||[H_k, [H_k, H_j]]||
and the returned values are C1/2 and C21/12 + C22/24.

An independent oracle builds dense matrices and takes spectral norms.
"""

import numpy as np
import pytest
from openfermion import QubitOperator, get_sparse_operator

from qhat.analysis import trotter_coefficients_fast as tcf
from qhat.analysis import trotter_coefficients as tc
from qhat.analysis.trotter_coefficients_fast import (
    trotter_error_estimator_fast,
    generate_all_triples,
    should_use_exact_tracking,
)


# =============================================================================
# Helpers
# =============================================================================

def _dense(term, n_qubits):
    return get_sparse_operator(term, n_qubits=n_qubits).toarray()


def _comm(a, b):
    return a @ b - b @ a


def _norm(m):
    return np.linalg.norm(m, 2)


def oracle(terms):
    """Brute-force (C1/2, C21/12 + C22/24) from dense matrices."""
    N = len(terms)
    n_qubits = 1
    for t in terms:
        for key in t.terms:
            for q, _ in key:
                n_qubits = max(n_qubits, q + 1)
    H = [_dense(t, n_qubits) for t in terms]
    c1 = c21 = c22 = 0.0
    for k in range(N):
        for j in range(k + 1, N):
            c1 += _norm(_comm(H[j], H[k]))
            c22 += _norm(_comm(H[k], _comm(H[k], H[j])))
            for i in range(k + 1, N):
                # ordered (i, j), including i == j
                c21 += _norm(_comm(H[i], _comm(H[j], H[k])))
    # j loop above only covers j > k, which is exactly the C21 domain too
    return c1 / 2, c21 / 12 + c22 / 24


def random_terms(rng, N, n_qubits, complex_coeffs=False):
    terms = []
    for n in range(N):
        string = ' '.join(
            f'{rng.choice(list("XYZ"))}{q}'
            for q in range(n_qubits) if rng.random() < 0.6
        ) or f'X{int(rng.integers(n_qubits))}'
        c = rng.uniform(0.3, 1.7)
        if complex_coeffs and n % 3 == 0:
            c = c * np.exp(1j * rng.uniform(0.2, 2.9))
        terms.append(QubitOperator(string, c))
    return terms


def _seeded_run(terms, seed, **kw):
    np.random.seed(seed)
    return trotter_error_estimator_fast(terms, 3, batch_size=200,
                                        mode='monte_carlo', **kw)


# =============================================================================
# Oracle comparison
# =============================================================================

@pytest.mark.parametrize("seed,N,nq,cplx", [(11, 6, 3, False), (12, 8, 4, False),
                                            (13, 7, 3, True), (14, 8, 4, True)])
def test_exact_matches_dense_oracle(seed, N, nq, cplx):
    rng = np.random.default_rng(seed)
    terms = random_terms(rng, N, nq, cplx)
    c1_o, c2_o = oracle(terms)
    c1, c2 = trotter_error_estimator_fast(terms, 10, mode='exact')
    assert c1 == pytest.approx(c1_o, rel=1e-9)
    assert c2 == pytest.approx(c2_o, rel=1e-9)


def test_reference_implementation_matches_oracle_statistically():
    """Reference sampler (trotter_coefficients.py) must be unbiased too."""
    rng = np.random.default_rng(21)
    terms = random_terms(rng, 7, 3)
    c1_o, c2_o = oracle(terms)
    np.random.seed(5)
    c1, c2 = tc.trotter_error_estimator(terms, 3, batch_size=2000)
    assert c1 == pytest.approx(c1_o, rel=0.05)
    assert c2 == pytest.approx(c2_o, rel=0.08)


# =============================================================================
# Seed independence of "exact" MC with tracking
# =============================================================================

def test_tracked_monte_carlo_is_seed_independent_and_exact():
    rng = np.random.default_rng(31)
    terms = random_terms(rng, 7, 3)
    c1_ex, c2_ex = trotter_error_estimator_fast(terms, 10, mode='exact')
    c1_o, c2_o = oracle(terms)
    assert c2_ex == pytest.approx(c2_o, rel=1e-9)
    results = [_seeded_run(terms, seed) for seed in range(100, 108)]
    for c1, c2 in results:
        assert c1 == pytest.approx(c1_ex, rel=1e-12)
        assert c2 == pytest.approx(c2_ex, rel=1e-12)


# =============================================================================
# Ordering matters: [A,[B,C]] != [B,[A,C]]
# =============================================================================

@pytest.mark.parametrize("swap", [False, True])
def test_asymmetric_ordered_triples(swap):
    """
    C = Z0 (k=0); A = Y1 and B = X0 X1 in either order.
    [B, C] ~ Y0 X1 anticommutes with A, but [A, C] = 0, so only one
    ordering (i, j) of {A, B} contributes.
    """
    C = QubitOperator('Z0', 0.7)
    A = QubitOperator('Y1', 1.3)
    B = QubitOperator('X0 X1', 0.9)
    terms = [C, B, A] if swap else [C, A, B]
    c1_o, c2_o = oracle(terms)
    assert c2_o > 0
    c1, c2 = trotter_error_estimator_fast(terms, 10, mode='exact')
    assert c1 == pytest.approx(c1_o, rel=1e-9)
    assert c2 == pytest.approx(c2_o, rel=1e-9)
    for seed in (1, 2, 3, 4):
        c1m, c2m = _seeded_run(terms, seed)
        assert c2m == pytest.approx(c2_o, rel=1e-12)


# =============================================================================
# i == j terms
# =============================================================================

def test_i_equals_j_terms():
    """N=2 with C=Z0, A=X0: the only C21 contribution is i=j=1, [A,[A,C]]."""
    terms = [QubitOperator('Z0', 0.8), QubitOperator('X0', 1.4)]
    c1_o, c2_o = oracle(terms)
    # C21 = ||[A,[A,C]]|| = 4 a^2 c; C22 = ||[C,[C,A]]|| = 4 c^2 a (hand-derived)
    a, c = 1.4, 0.8
    assert c2_o == pytest.approx(4 * a**2 * c / 12 + 4 * c**2 * a / 24, rel=1e-9)
    c1, c2 = trotter_error_estimator_fast(terms, 10, mode='exact')
    assert c2 == pytest.approx(c2_o, rel=1e-9)
    c1m, c2m = _seeded_run(terms, 3)
    assert c2m == pytest.approx(c2_o, rel=1e-12)


def test_triple_domain_size():
    for N in range(0, 8):
        t = generate_all_triples(N)
        assert len(t) == sum(m * m for m in range(1, N))
        assert len({tuple(x) for x in t}) == len(t)
        for i, j, k in t:
            assert i > k and j > k


# =============================================================================
# Sampler bias (no tracking)
# =============================================================================

def test_untracked_sampler_is_unbiased():
    rng = np.random.default_rng(41)
    terms = random_terms(rng, 12, 3)
    c1_o, c2_o = oracle(terms)
    x, z, c, _ = tcf.preprocess_pauli_terms(terms)
    np.random.seed(2024)
    c1s, c2s = [], []
    for _ in range(12):
        c1, c2 = tcf._compute_monte_carlo_path(x, z, c, len(terms), 0.3, 20000,
                                               False, False)
        c1s.append(c1)
        c2s.append(c2)
    for vals, ref in ((c1s, c1_o), (c2s, c2_o)):
        mean = np.mean(vals)
        sem = np.std(vals, ddof=1) / np.sqrt(len(vals))
        assert abs(mean - ref) < 4 * sem + 0.01 * ref


# =============================================================================
# Edge cases and validation
# =============================================================================

@pytest.mark.parametrize("N", [0, 1, 2, 3])
def test_small_N(N):
    rng = np.random.default_rng(50 + N)
    terms = random_terms(rng, N, 2)
    c1_o, c2_o = (0.0, 0.0) if N == 0 else oracle(terms)
    c1, c2 = trotter_error_estimator_fast(terms, 3, mode='exact')
    assert c1 == pytest.approx(c1_o, rel=1e-9, abs=1e-12)
    assert c2 == pytest.approx(c2_o, rel=1e-9, abs=1e-12)
    c1m, c2m = trotter_error_estimator_fast(terms, 3, batch_size=100,
                                            mode='monte_carlo')
    assert c1m == pytest.approx(c1_o, rel=1e-9, abs=1e-12)
    assert c2m == pytest.approx(c2_o, rel=1e-9, abs=1e-12)


def test_multi_string_term_raises():
    terms = [QubitOperator('X0', 1.0) + QubitOperator('Z1', 0.5),
             QubitOperator('Y0', 0.7)]
    with pytest.raises(ValueError):
        trotter_error_estimator_fast(terms, 3, mode='exact')


def test_more_than_64_qubits_supported():
    terms = [QubitOperator('X0', 1.0), QubitOperator('Y63', 0.7),
             QubitOperator('Z63 X70', 0.4), QubitOperator('Y70', 0.9)]
    c1, c2 = trotter_error_estimator_fast(terms, 3, mode='exact')
    assert c1 > 0 and c2 > 0


def test_should_use_exact_tracking_uses_ordered_count():
    # Ordered C21 count grows like N^3/3: tiny memory budget must reject sooner
    assert should_use_exact_tracking(10, time_budget=60)
    assert not should_use_exact_tracking(10, time_budget=60, memory_limit_mb=1e-3)


@pytest.mark.parametrize("N", [2, 6, 10])
def test_c21_k_sampler_matches_weights(N):
    """k is drawn with probability proportional to (N-1-k)^2 (fixed seed)."""
    cdf = tcf._build_c21_k_cdf(N)
    np.random.seed(12345)
    n = 200_000
    k = tcf._draw_c21_k(cdf, n)
    assert k.min() >= 0 and k.max() <= N - 2
    counts = np.bincount(k, minlength=N - 1)
    w = (N - 1 - np.arange(N - 1)) ** 2.0
    expected = n * w / w.sum()
    chi2 = np.sum((counts - expected) ** 2 / expected)
    # df = N-2; threshold far above the 99.99% quantile for df <= 8 (~29)
    assert chi2 < 40.0


def test_c21_k_sampler_clamps_when_cdf_short_of_one():
    cdf = np.array([0.5, 0.9])  # last entry < 1 as after rounding
    np.random.seed(0)
    k = tcf._draw_c21_k(cdf, 10_000)
    assert k.max() == 1 and k.min() == 0


def test_c21_sampler_and_totals_large_N_no_overflow():
    N = 5_000_000
    assert tcf._count_c21_triples(N) == sum_sq_closed_form(N)
    assert tcf._count_c21_triples(np.int64(N)) == sum_sq_closed_form(N)
    cdf = tcf._build_c21_k_cdf(N)
    assert cdf.shape == (N - 1,)
    assert np.all(np.diff(cdf) >= 0)  # tail steps round to 0 in float64
    assert cdf[-1] == 1.0
    np.random.seed(1)
    k = tcf._draw_c21_k(cdf, 10_000)
    assert k.min() >= 0 and k.max() <= N - 2
    # P(k < N/2) = 1 - ((N/2)/N)^3 = 7/8 for weights ~ (N-k)^2
    assert abs(np.mean(k < N // 2) - 7 / 8) < 0.02


def sum_sq_closed_form(N):
    return (N - 1) * N * (2 * N - 1) // 6
