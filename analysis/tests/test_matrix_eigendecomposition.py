"""
Tests for the matrix helpers in matrix_eigendecomposition.
"""

import numpy as np

from qhat.analysis.matrix_eigendecomposition import compute_unitarity_error


# =================================================================================================
# Test compute_unitarity_error
# =================================================================================================

def random_unitary(dimension, seed):
    """A unitary with no special structure: the Q factor of a random complex matrix."""
    rng = np.random.default_rng(seed)
    matrix = rng.normal(size=(dimension, dimension)) + 1j * rng.normal(size=(dimension, dimension))
    q, _ = np.linalg.qr(matrix)
    return q


def test_unitarity_error_of_unitary_is_zero():
    for dimension, seed in [(2, 1), (4, 2), (8, 3)]:
        assert compute_unitarity_error(random_unitary(dimension, seed)) < 1e-12


def test_unitarity_error_ignores_global_phase():
    unitary = random_unitary(4, 5)
    assert compute_unitarity_error(np.exp(0.7j) * unitary) < 1e-12


def test_unitarity_error_of_non_unitary_matrix():
    # U†U = [[1, 1], [1, 2]], so U†U - I = [[0, 1], [1, 1]] with Frobenius norm sqrt(3)
    matrix = np.array([[1, 1], [0, 1]], dtype=complex)
    np.testing.assert_allclose(compute_unitarity_error(matrix), np.sqrt(3))


def test_unitarity_error_scales_with_deviation():
    unitary = random_unitary(4, 7)
    small = compute_unitarity_error((1 + 1e-6) * unitary)
    large = compute_unitarity_error((1 + 1e-3) * unitary)
    assert 0 < small < large
