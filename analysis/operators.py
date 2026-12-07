"""
Unified representation of quantum operators with lazy conversion between forms.

This module provides the OperatorRepresentation class for managing quantum operators
that can be represented as either Hamiltonians or time-evolution operators, in various
computational representations (dense matrices, eigendecompositions).

Hamiltonians are always physical (never shifted).  Converting U = exp(-i H t) back to H only
determines each energy modulo 2 pi / t, so the conversion picks the one inside a window of that
width centered on `energy_center`.  For example, with t = 1 and energy_center = 10, the phase
exp(-i 10.5) converts to 10.5, not 10.5 - 2 pi.

Phase 2 scope: Dense matrices and eigendecompositions only.
Phase 3 scope: Matrix-free operators (LinearOperator).
"""

import numpy as np
import scipy.linalg
import logging
from typing import Dict, Optional, Union, Literal

logger = logging.getLogger(__name__)


# =================================================================================================
# OperatorRepresentation Class
# =================================================================================================

class OperatorRepresentation:
    """
    Unified representation of quantum operators with lazy conversion between forms.

    Represents a quantum operator that can be viewed as:
    - Hamiltonian H or time-evolution operator U = exp(-i*H*t)
    - Dense matrix or eigendecomposition

    Internal storage: Stores original data and caches converted forms.
    Converts lazily on demand and caches results for efficiency.

    Phase 2 scope: Dense matrices and eigendecompositions only.
    Phase 3 scope: Matrix-free operators (LinearOperator).

    Examples
    --------
    >>> # Create from exact Hamiltonian
    >>> H_exact = np.array([[1.0, 0.5], [0.5, 2.0]])
    >>> exact_op = OperatorRepresentation(
    ...     data=H_exact,
    ...     operator_type='hamiltonian',
    ...     representation='dense_matrix',
    ...     tevol_hbar=1.0
    ... )
    >>>
    >>> # Get as time-evolution operator
    >>> U_exact = exact_op.get(
    ...     operator_type='time_evolution',
    ...     representation='dense_matrix'
    ... )
    >>>
    >>> # Get eigendecomposition
    >>> eigendata = exact_op.get(
    ...     operator_type='hamiltonian',
    ...     representation='eigendecomposition'
    ... )
    >>> eigenvalues = eigendata['eigenvalues']
    >>> eigenvectors = eigendata['eigenvectors']
    """

    def __init__(
        self,
        data: Union[np.ndarray, Dict],
        operator_type: Literal['hamiltonian', 'time_evolution'],
        representation: Literal['dense_matrix', 'eigendecomposition'] = 'dense_matrix',
        tevol_hbar: Optional[float] = None,
        energy_center: Optional[float] = None,
    ):
        """
        Initialize from a known representation.

        Parameters
        ----------
        data : np.ndarray or dict
            The operator data:
            - If representation='dense_matrix': 2D numpy array
            - If representation='eigendecomposition': dict with keys 'eigenvalues', 'eigenvectors'
        operator_type : {'hamiltonian', 'time_evolution'}
            Whether this data represents a Hamiltonian H or time-evolution operator U
        representation : {'dense_matrix', 'eigendecomposition'}, optional
            The form of the input data (default: 'dense_matrix')
        tevol_hbar: float, optional
            Time evolution parameter t, required for converting between H and U
        energy_center : float, optional
            Center E_c of the energy window used to unwrap phases when converting U to H
            (default: None).  Normally the midpoint of the QPE energy window.  Required for
            U -> H only; everything else works without it.

        Raises
        ------
        ValueError
            If data format doesn't match the specified representation
        """
        # Store original specification
        self._original_data = data
        self._original_type = operator_type
        self._original_repr = representation

        # Store parameters
        self.tevol_hbar = tevol_hbar
        self.energy_center = energy_center

        # Validate data format
        if representation == 'dense_matrix':
            if not isinstance(data, np.ndarray):
                raise ValueError(
                    f"representation='dense_matrix' requires data to be np.ndarray, "
                    f"got {type(data)}"
                )
            if data.ndim != 2 or data.shape[0] != data.shape[1]:
                raise ValueError(
                    f"Dense matrix must be 2D square array, got shape {data.shape}"
                )
        elif representation == 'eigendecomposition':
            if not isinstance(data, dict):
                raise ValueError(
                    f"representation='eigendecomposition' requires data to be dict, "
                    f"got {type(data)}"
                )
            if 'eigenvalues' not in data or 'eigenvectors' not in data:
                raise ValueError(
                    "Eigendecomposition dict must contain 'eigenvalues' and 'eigenvectors' keys"
                )

        # Initialize cache: maps (operator_type, representation) -> data
        self._cache: Dict[tuple, Union[np.ndarray, Dict]] = {}

        # Store original in cache
        cache_key = (operator_type, representation)
        self._cache[cache_key] = data

        # Get matrix dimension for logging
        if representation == 'dense_matrix':
            dim = data.shape[0]
        else:
            dim = len(data['eigenvalues'])

        logger.debug(
            f"OperatorRepresentation created: type={operator_type}, "
            f"repr={representation}, dim={dim}, "
            f"timestep/hbar={tevol_hbar}, E_center={energy_center}"
        )

    def get(
        self,
        operator_type: Optional[Literal['hamiltonian', 'time_evolution']] = None,
        representation: Optional[Literal['dense_matrix', 'eigendecomposition']] = None
    ) -> Union[np.ndarray, Dict]:
        """
        Get operator in requested form, converting lazily as needed.

        Parameters
        ----------
        operator_type : {'hamiltonian', 'time_evolution'}, optional
            Desired operator type. If None, keeps current type.
        representation : {'dense_matrix', 'eigendecomposition'}, optional
            Desired representation. If None, keeps current representation.

        Returns
        -------
        np.ndarray or dict
            The operator in the requested form:
            - If representation='dense_matrix': 2D numpy array
            - If representation='eigendecomposition': dict with 'eigenvalues', 'eigenvectors'

        Raises
        ------
        ValueError
            If conversion requires tevol_hbar but it was not provided, or U -> H is requested
            without energy_center

        Notes
        -----
        Results are cached, so repeated calls with the same parameters are fast.
        """
        # Use original values if not specified
        if operator_type is None:
            operator_type = self._original_type
        if representation is None:
            representation = self._original_repr

        # Check cache
        cache_key = (operator_type, representation)
        if cache_key in self._cache:
            logger.debug(
                f"OperatorRepresentation.get() cache hit: "
                f"type={operator_type}, repr={representation}"
            )
            return self._cache[cache_key]

        logger.verbose(
            f"OperatorRepresentation.get() cache miss - converting: "
            f"from (type={self._original_type}, repr={self._original_repr}) "
            f"to (type={operator_type}, repr={representation})"
        )

        # Need to convert - strategy: convert through eigendecomposition (universal intermediate)
        # Path: current form -> eigendecomp -> target form

        # Step 1: Get eigendecomposition in the original operator_type
        # Start from original, convert operator_type at eigenvalue level

        # Get eigendecomposition (may need to compute it)
        eigendata = self._get_eigendecomposition(
            self._original_type,
            self._original_repr,
            self._original_data
        )

        eigenvalues = eigendata['eigenvalues'].copy()  # Copy so we don't modify cache
        eigenvectors = eigendata['eigenvectors']

        # Step 2: Convert eigenvalues to desired operator_type
        if self._original_type != operator_type:
            logger.debug(
                f"Converting eigenvalues: "
                f"from type={self._original_type} to type={operator_type}"
            )
        eigenvalues = self._convert_eigenvalues(
            eigenvalues,
            from_type=self._original_type.lower(),
            to_type=operator_type.lower()
        )

        # Step 3: Convert to desired representation
        if representation == 'eigendecomposition':
            result = {
                'eigenvalues': eigenvalues,
                'eigenvectors': eigenvectors
            }
        else:  # dense_matrix
            # Reconstruct matrix: M = V @ diag(λ) @ V^(-1)
            # Note: For Hermitian matrices (from eigh), V is unitary so V† = V^(-1)
            # For general matrices (from eig), V is not necessarily unitary, so we must use V^(-1)
            logger.debug(
                f"Reconstructing dense matrix from eigendecomposition: "
                f"type={operator_type}, dim={len(eigenvalues)}"
            )
            if operator_type == 'hamiltonian':
                # Eigenvectors from eigh are orthonormal, use V† (faster)
                result = eigenvectors @ np.diag(eigenvalues) @ eigenvectors.conj().T
            else:
                # Eigenvectors from eig are not necessarily orthonormal, use V^(-1)
                result = eigenvectors @ np.diag(eigenvalues) @ np.linalg.inv(eigenvectors)

        # Cache and return
        self._cache[cache_key] = result
        logger.verbose(
            f"Conversion complete and cached: "
            f"type={operator_type}, repr={representation}"
        )
        return result

    def _get_eigendecomposition(
        self,
        operator_type: str,
        representation: str,
        data: Union[np.ndarray, Dict]
    ) -> Dict:
        """
        Get eigendecomposition for given operator state.

        Returns dict with 'eigenvalues' and 'eigenvectors' keys.
        """
        cache_key = (operator_type, 'eigendecomposition')
        if cache_key in self._cache:
            logger.debug(
                f"Eigendecomposition cache hit: type={operator_type}"
            )
            return self._cache[cache_key]

        if representation == 'eigendecomposition':
            # Already have it
            logger.debug(
                f"Eigendecomposition already available: type={operator_type}"
            )
            return data

        # Need to compute eigendecomposition from dense matrix
        dim = data.shape[0]
        if operator_type == 'hamiltonian':
            # Hamiltonians are Hermitian, use eigh
            # IMPORTANT: Must use eigh (not eig) for Hermitian matrices to get
            # properly orthonormal eigenvectors. Using eig() causes reconstruction errors.
            logger.verbose(
                f"Computing eigendecomposition (eigh): type={operator_type}, "
                f"dim={dim} [O(N³) operation]"
            )
            eigenvalues, eigenvectors = scipy.linalg.eigh(data)
        else:
            # Time-evolution operators - use general eig
            logger.verbose(
                f"Computing eigendecomposition (eig): type={operator_type}, "
                f"dim={dim} [O(N³) operation]"
            )
            eigenvalues, eigenvectors = scipy.linalg.eig(data)

        result = {
            'eigenvalues': eigenvalues,
            'eigenvectors': eigenvectors
        }

        self._cache[cache_key] = result
        logger.verbose(
            f"Eigendecomposition computed and cached: type={operator_type}"
        )
        return result

    def _convert_eigenvalues(
        self,
        eigenvalues: np.ndarray,
        from_type: str,
        to_type: str
    ) -> np.ndarray:
        """
        Convert eigenvalues between 'hamiltonian' and 'time_evolution'.

        H -> U is lambda = exp(-i E t).  U -> H returns the energy inside the window
        [E_c - pi/t, E_c + pi/t), where E_c is `energy_center` (required for U -> H).  Same-type conversion returns the
        values unchanged.
        """
        result = eigenvalues.copy()
        if from_type == 'hamiltonian' and to_type == 'time_evolution':
            result = self._hamiltonian_to_time_evolution(result)
        elif from_type == 'time_evolution' and to_type == 'hamiltonian':
            result = self._time_evolution_to_hamiltonian(result)
        return result

    def _hamiltonian_to_time_evolution(self, eigenvalues: np.ndarray) -> np.ndarray:
        """
        Convert Hamiltonian eigenvalues to time-evolution eigenvalues.

        U = exp(-i*H*t/ℏ), so λ_U = exp(-i*λ_H*t/ℏ)
        """
        if self.tevol_hbar is None:
            raise ValueError(
                "Conversion from Hamiltonian to time-evolution operator requires tevol_hbar"
            )
        return np.exp(-1j * eigenvalues * self.tevol_hbar)

    def _time_evolution_to_hamiltonian(self, eigenvalues: np.ndarray) -> np.ndarray:
        """
        Convert time-evolution eigenvalues to Hamiltonian eigenvalues, unwrapped around E_c.

        The phase of exp(-i E t) fixes E only modulo 2 pi / t.  We rotate by E_c first, so that
        E = E_c lands at angle 0, and then take the principal angle:

            E = E_c - angle(λ_U * exp(i E_c t)) / t,    in [E_c - pi/t, E_c + pi/t)

        Example: t = 1, E_c = 10, λ_U = exp(-i 10.5) gives angle(exp(-i 0.5)) = -0.5, so E = 10.5.
        The QPE energy window [lo, hi) has width 2 pi / (s t) with s >= 1 and midpoint E_c, so it
        lies inside this interval and every energy in it is recovered exactly.
        """
        if self.tevol_hbar is None:
            raise ValueError(
                "Conversion from time-evolution to Hamiltonian operator requires tevol_hbar"
            )
        if self.energy_center is None:
            raise ValueError(
                "Conversion from time-evolution to Hamiltonian operator requires energy_center "
                "(the energy window) to unwrap phases to energies"
            )
        t = self.tevol_hbar
        angle = np.angle(eigenvalues * np.exp(1j * self.energy_center * t))
        return self.energy_center - angle / t
