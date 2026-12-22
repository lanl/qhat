"""Two-sided numerical certificate for a small Hermitian matrix problem."""
from fractions import Fraction
from math import factorial
import numpy as np
from mpmath.ctx_iv import MPIntervalContext


def _endpoint(point):
    """An endpoint of an mpmath interval is an exact dyadic rational."""
    sign, mantissa, exponent, bits = point._mpi_[0]
    if bits < 0:
        raise ArithmeticError("nonfinite interval; increase precision or reduce system size")
    return (-1 if sign else 1) * Fraction(int(mantissa)) * Fraction(2)**int(exponent)


class MatrixEnclosure:
    """Enclose the *total* error, so either endpoint can be used for step selection.

    Each input binary matrix entry is an exact datum. First form interval
    matrices for -ihB. Scale by 2^-s until the largest absolute row sum is
    at most 1/2. For a skew-Hermitian generator G, real-time Taylor's
    integral remainder bounds ||exp(G)-P_q(G)||_2 by ||G||_2^(q+1)/(q+1)!.
    The absolute row sum bounds the spectral norm here because iG is Hermitian.
    Add this tail to each entry's real and imaginary intervals, square s
    times, and multiply the interval matrices in the actual circuit order.
    Power by repeated squaring. Enclose the target exponential separately.
    For D=S^r-U, max column 2-norm <= ||D||_2 <= ||D||_F. These inequalities
    and directed interval arithmetic enclose exp, products and the final norm.
    This gives a deterministic upper and lower (inclusive) endpoint, even for
    unverified or rounded weights. Wide intervals can fail to decide a count.
    Cost is cubic in Hilbert-space dimension per matrix multiplication.
    This is an independent direct check, not an efficient many-qubit backend.
    """
    def __init__(self, matrices, factors, time, digits=45, degree=30):
        if digits < 2 or degree < 1:
            raise ValueError("positive degree and at least two digits required")
        self.iv = MPIntervalContext()
        self.iv.dps = digits
        self.degree = degree
        arrays = [np.asarray(a, dtype=complex) for a in matrices]
        if not arrays or any(a.ndim != 2 or a.shape != arrays[0].shape or
                             not np.isfinite(a).all() or not np.array_equal(a, a.conj().T)
                             for a in arrays):
            raise ValueError("expected finite Hermitian matrices of equal dimension")
        self.terms = [self.iv.matrix(a.tolist()) for a in arrays]
        self.dimension = self.terms[0].rows
        self.factors = tuple(factors)
        self.time = self.number(time)
        target = sum(self.terms, self.iv.zeros(self.dimension))
        self.ideal = self.exponential(-self.iv.j * self.time * target)

    def number(self, x):
        x = Fraction(x)
        return self.iv.mpf(x.numerator) / self.iv.mpf(x.denominator)

    def exponential(self, G):
        iv = self.iv
        d = self.dimension
        size = max(sum(abs(G[i, j]).b for j in range(d)).b for i in range(d))
        squares = 0
        while size > 0.5:
            G = G / 2
            size = size / 2
            squares += 1
        poly = term = iv.eye(d)
        for n in range(1, self.degree + 1):
            term = term * G / n
            poly += term
        radius = (size**(self.degree + 1) / factorial(self.degree + 1)).b
        band = iv.mpf([-radius, radius])
        for i in range(d):
            for j in range(d):
                poly[i, j] += iv.mpc(band, band)
        for _ in range(squares):
            poly = poly * poly
        return poly

    def bounds(self, r):
        """Norm lower and upper as exact Fractions, clipped to [0,2]."""
        d = self.dimension
        step = self.iv.eye(d)
        for j, c in self.factors:
            G = (-self.iv.j * self.time * self.number(c) / r) * self.terms[j]
            step = self.exponential(G) * step
        diff = step**r - self.ideal
        columns = [sum(abs(diff[i, j])**2 for i in range(d)) for j in range(d)]
        lower = max(_endpoint(self.iv.sqrt(v).a) for v in columns)
        upper = _endpoint(self.iv.sqrt(sum(columns)).b)
        return max(0, lower), min(2, upper)
