"""Unit tests for the Pauli matrix helpers in pauli_utils."""

import numpy as np
import pytest

from qhat.common.pauli_string import PAULI_MATRICES
from qhat.common.pauli_utils import get_pauli_matrix, pauli_string_to_matrix

PAULI_I, PAULI_X, PAULI_Y, PAULI_Z = (PAULI_MATRICES[c] for c in "IXYZ")


# =================================================================================================
# Test get_pauli_matrix
# =================================================================================================

def test_get_pauli_matrix_identity():
    """Test conversion of 'I' to identity matrix."""
    result = get_pauli_matrix('I')
    expected = PAULI_I
    assert np.allclose(result, expected)


def test_get_pauli_matrix_x():
    """Test conversion of 'X' to Pauli-X matrix."""
    result = get_pauli_matrix('X')
    expected = PAULI_X
    assert np.allclose(result, expected)


def test_get_pauli_matrix_y():
    """Test conversion of 'Y' to Pauli-Y matrix."""
    result = get_pauli_matrix('Y')
    expected = PAULI_Y
    assert np.allclose(result, expected)


def test_get_pauli_matrix_z():
    """Test conversion of 'Z' to Pauli-Z matrix."""
    result = get_pauli_matrix('Z')
    expected = PAULI_Z
    assert np.allclose(result, expected)


def test_get_pauli_matrix_invalid():
    """Test that invalid characters raise ValueError."""
    with pytest.raises(ValueError, match="Invalid Pauli character"):
        get_pauli_matrix('A')


# =================================================================================================
# Test pauli_string_to_matrix
# =================================================================================================

def test_pauli_string_to_matrix_single():
    """Test single-qubit Pauli strings."""
    assert np.allclose(pauli_string_to_matrix('I'), PAULI_I)
    assert np.allclose(pauli_string_to_matrix('X'), PAULI_X)
    assert np.allclose(pauli_string_to_matrix('Y'), PAULI_Y)
    assert np.allclose(pauli_string_to_matrix('Z'), PAULI_Z)


def test_pauli_string_to_matrix_two_qubit():
    """Test two-qubit Pauli strings."""
    # X ⊗ X
    result = pauli_string_to_matrix('XX')
    expected = np.kron(PAULI_X, PAULI_X)
    assert np.allclose(result, expected)

    # Z ⊗ Z
    result = pauli_string_to_matrix('ZZ')
    expected = np.kron(PAULI_Z, PAULI_Z)
    assert np.allclose(result, expected)

    # X ⊗ Y
    result = pauli_string_to_matrix('XY')
    expected = np.kron(PAULI_X, PAULI_Y)
    assert np.allclose(result, expected)


def test_pauli_string_to_matrix_shape():
    """Test that output shape is 2^n × 2^n."""
    assert pauli_string_to_matrix('X').shape == (2, 2)
    assert pauli_string_to_matrix('XX').shape == (4, 4)
    assert pauli_string_to_matrix('XXX').shape == (8, 8)
    assert pauli_string_to_matrix('XXXX').shape == (16, 16)


def test_pauli_string_to_matrix_empty():
    """Test empty string returns 1×1 identity."""
    result = pauli_string_to_matrix('')
    assert result.shape == (1, 1)
    assert result[0, 0] == 1.0


def test_pauli_string_to_matrix_hermitian():
    """Test that all Pauli matrices are Hermitian."""
    for pauli_string in ['X', 'Y', 'Z', 'XX', 'YZ', 'ZXY']:
        mat = pauli_string_to_matrix(pauli_string)
        assert np.allclose(mat, mat.conj().T), f"{pauli_string} not Hermitian"
