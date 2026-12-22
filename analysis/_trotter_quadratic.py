"""Fixed-particle error of number-conserving quadratic fermionic evolutions."""
from itertools import combinations
from math import comb, pi

import numpy as np
from scipy.linalg import expm

from ._trotter_dense import Simulation
from ._trotter_selection import Curve


QUADRATIC_METHODS = {"quadratic_direct", "quadratic_lift", "quadratic_interval"}


def sector_chord(phases, particles):
    """Maximum |1-exp(i*sum theta)| over all occupied sets with exactly eta orbitals.

    Work modulo 2*pi. At a fixed left occupation count, split a set into
    a left and a right subset. For each left sum, only the two right sums
    bracketing (pi-left_sum) around the circle can maximize the chord.
    This includes wrapped phases. For near-full filling use the total phase
    minus a sum over holes; no assumption det(w)=1 is needed.
    """
    n = len(phases)
    offset = 0.
    if particles > n // 2:
        particles = n - particles
        offset = sum(phases)
        phases = -phases
    left, right = phases[:n // 2], phases[n // 2:]
    period = 2 * pi
    maximum = 0.
    def subset_sums(block, k):
        count = comb(len(block), k)
        if count > 2**20:
            raise ValueError("sector phase enumeration exceeds the work limit; use quadratic_lift")
        return np.fromiter((sum(xs) for xs in combinations(block, k)), float, count=count)

    for k in range(max(0, particles - len(right)), min(particles, len(left)) + 1):
        l = offset + subset_sums(left, k)
        r = np.sort(subset_sums(right, particles - k) % period)
        indices = np.searchsorted(r, (pi - l) % period)
        for neighbors in (r[indices % len(r)], r[indices - 1]):
            maximum = max(maximum, float(np.max(2 * np.abs(np.sin((l + neighbors) / 2)))))
    return maximum


def quadratic_curve(method, matrices, weights, time, particles, fuse, degree, digits, combine):
    """Sector formulas for stages sum_ab G[a,b] a^dagger_a a_b, with common scalars factored out.

    If W = U_exact^dagger U_circuit is the one-particle relative unitary,
    the many-particle relative unitary acts on a Slater determinant by evolving
    each occupied orbital with W. Determinants of its eigenvectors diagonalize
    the result. Their eigenvalues are products of distinct one-particle
    eigenvalues. The maximum chord from 1 is therefore the *exact* sector
    error in real arithmetic (quadratic_direct uses a numerical eigensolve).
    For each such product, telescope its chord by the triangle inequality:
    each occupied orbital contributes at most ||W-I||. This proves the
    upper bound eta*||W-I|| for all traces and weights. This same lift
    also transfers the one-particle fusion allowance to the whole sector.
    quadratic_interval uses the directed one-particle enclosure including its
    interval arithmetic and Taylor remainder. See McArdle, Campbell & Su,
    arXiv:2107.07238, Eqs. (17)-(18) for the related fixed-particle norm.
    The two-body interacting case does not have this exterior-power reduction.
    """
    kind = "approximation" if method == "quadratic_direct" else "upper"
    if particles == 0:
        return Curve(kind, lambda r: 0, True)
    sim = Simulation(matrices, [(w, (-1)**i) for i, w in enumerate(weights)])
    if method == "quadratic_interval":
        from ._trotter_interval import MatrixEnclosure
        enclosure = MatrixEnclosure(matrices, sim.factors, time, digits, degree)
        return Curve(kind, lambda r: min(2, particles * (enclosure.bounds(r)[1] + abs(time) * fuse)))
    t = float(time)
    ideal_adjoint = expm(1j * t * sim.H)
    if method == "quadratic_direct":
        def evaluate(r):
            relative = ideal_adjoint @ sim.implemented_circuit(t, r, combine)
            return sector_chord(np.angle(np.linalg.eigvals(relative)), particles)
    else:
        def evaluate(r):
            relative = ideal_adjoint @ sim.implemented_circuit(t, r, combine)
            return min(2., particles * np.linalg.norm(relative - sim.I, 2))
    return Curve(kind, evaluate)
