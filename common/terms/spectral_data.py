"""The spectral norm, midpoint and half-width of a Hamiltonian term."""

from typing import Optional

import attrs


@attrs.frozen
class SpectralData:
    """Spectral norm, midpoint and half-width of a term, and whether they are exact.

    For a Hermitian operator with extreme eigenvalues `lo` and `hi`:
        norm      = max(|lo|, |hi|)
        midpoint  = (hi + lo) / 2
        half_width = (hi - lo) / 2
    so `norm == |midpoint| + half_width`, `hi == midpoint + half_width`, and `lo == midpoint -
    half_width`.  The extreme eigenvalues themselves are not stored.

    For a non-Hermitian operator the eigenvalues are complex and do not bound the norm, so only the
    norm (the largest singular value) is meaningful; `midpoint` and `half_width` are None.

    `exact` is False if the values are an enclosure of the spectrum (the true extremes lie inside
    the interval `midpoint +/- half_width`, and the norm is an upper bound) rather than the true
    values.  Every term type that exists today is exact.

    Build one with `hermitian` or `non_hermitian`.
    """

    norm: float
    midpoint: Optional[float]
    half_width: Optional[float]
    exact: bool = True

    @classmethod
    def hermitian(cls, midpoint: float, half_width: float, exact: bool = True) -> "SpectralData":
        """Data for a Hermitian term; the norm follows from the midpoint and half-width."""
        midpoint = float(midpoint)
        half_width = float(half_width)
        if half_width < 0.0:
            raise ValueError(f"half-width must be non-negative, got {half_width}.")
        return cls(abs(midpoint) + half_width, midpoint, half_width, exact)

    @classmethod
    def non_hermitian(cls, norm: float, exact: bool = True) -> "SpectralData":
        """Data for a non-Hermitian term: only the norm is defined."""
        norm = float(norm)
        if norm < 0.0:
            raise ValueError(f"norm must be non-negative, got {norm}.")
        return cls(norm, None, None, exact)
