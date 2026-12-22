"""High-order Childs bounds using only Pauli masks and scalar arithmetic."""
from collections import defaultdict
from fractions import Fraction
from math import log, sqrt

import numpy as np


def coefficient(terms, ramp_weights, degree, *, samples=None, alpha=0.01, seed=None):
    """Evaluate the positive sum of normed physical commutators without dense matrices.

    For P,Q Pauli strings, their bracket vanishes if they commute. Otherwise
    it is a phase times 2PQ; product masks are obtained by XOR. The sign drops
    out because Childs takes the norm of each word separately. After k brackets
    all words ending at the same mask have identical future survival rules:
    collect their positive weights, then apply one more bracket to the entire
    bucket. This evaluates the weighted Childs majorant (arXiv:1912.08854v3,
    Thm. 10 conjugation expansion) with exact dyadic arithmetic. Using unmerged
    factors, each physical label has total absolute weight v=sum |c|. Return
    sum_word v^(p+1) ||ad...H||/(p+1); low-degree defects and fusion are
    accounted for separately. O(p*m*reachable_masks) work, worst-case
    exponentially many masks. For few masks this can beat dense enumeration.

    Sampling: choose p+1 labels independently proportional to |coefficient|.
    The normalized word norm is precisely the indicator that ALL p brackets
    survive. Hoeffding gives a one-sided upper confidence endpoint on this
    Bernoulli mean (doi:10.1080/01621459.1963.10500830). Draw once, reuse
    for all r. Floating probability calculation; never a strict bound.
    """
    from qhat.common.terms.single_pauli_term import SinglePauliTerm, pauli_bitmasks

    if not all(isinstance(t, SinglePauliTerm) for t in terms):
        raise TypeError("pauli_weighted and pauli_sampled require single Pauli terms")
    axes = [pauli_bitmasks(t.pauli_string) for t in terms]
    v = sum(map(abs, ramp_weights))
    weights = [v * abs(Fraction(float(t.coefficient))) for t in terms]
    total = sum(weights)
    if not total:
        return 0
    def odd(a, b):
        return ((a[0] & b[1]) ^ (a[1] & b[0])).bit_count() % 2

    if samples is not None:
        if not 0 < alpha < 1:
            raise ValueError("failure_probability must lie strictly between zero and one")
        rng = np.random.default_rng(seed)
        probabilities = np.array([float(x / total) for x in weights])
        hits = 0
        for _ in range(samples):
            first, *rest = rng.choice(len(axes), size=degree + 1, p=probabilities)
            mask = axes[first]
            for j in rest:
                other = axes[j]
                if not odd(mask, other):
                    break
                mask = (mask[0] ^ other[0], mask[1] ^ other[1])
            else:
                hits += 1
        upper = min(1., hits / samples + sqrt(log(1 / alpha) / (2 * samples)))
        return upper * float(total ** (degree + 1) * 2 ** degree / (degree + 1))

    bins = defaultdict(Fraction)
    for mask, weight in zip(axes, weights):
        bins[mask] += weight
    for _ in range(degree):
        updated = defaultdict(Fraction)
        for mask, accum in bins.items():
            for other, weight in zip(axes, weights):
                if odd(mask, other):
                    product = (mask[0] ^ other[0], mask[1] ^ other[1])
                    updated[product] += 2 * weight * accum
        bins = updated
    return sum(bins.values(), Fraction()) / (degree + 1)


def lie_strang_constant(terms, weights):
    """Childs et al. Props. 15-16, retaining signed Pauli cancellations in each tail.

    Remove one term A at a time, leaving the sum R of later terms in the
    chronological list. Telescoping the two-block Lie bounds gives a sum of
    ||[R,A]||/2. For symmetric Strang add ||[R,[R,A]]||/12 and
    ||[A,[A,R]]||/24. These coefficients follow by integrating a twice-
    expanded unitary conjugation (arXiv:1912.08854v3, Propositions 15-16).
    To evaluate a bracket of Hermitian Pauli sums store [A,B]/i, which
    is Hermitian with real coefficients. A product has the XOR mask, and
    its phase follows from P(x,z)=i^popcount(x&z) X^x Z^z. Each surviving
    bracket contributes twice its signed coefficient. Combine like masks
    before bounding the spectral norm by the sum of absolute coefficients.
    For m terms this costs O(m^2) pair visits for Lie or O(m^3) for Strang
    in the worst case. There is no dependence on Hilbert-space dimension.
    """
    from qhat.common.terms.single_pauli_term import SinglePauliTerm, pauli_bitmasks

    if not all(isinstance(t, SinglePauliTerm) for t in terms):
        raise TypeError("pauli_childs requires single Pauli terms")
    if weights not in ((1,), (Fraction(1, 2),) * 2):
        raise ValueError("pauli_childs requires one Lie ramp or two opposing Strang half ramps")

    def bracket_over_i(left, right):
        result = defaultdict(Fraction)
        for (x, z), a in left.items():
            for (u, v), b in right.items():
                if not (((z & u) ^ (x & v)).bit_count() % 2):
                    continue
                mask = (x ^ u, z ^ v)
                phase = ((x & z).bit_count() + (u & v).bit_count()
                         - (mask[0] & mask[1]).bit_count() + 2 * (z & u).bit_count()) % 4
                result[mask] += (2 if phase == 1 else -2) * a * b
        return {mask: coeff for mask, coeff in result.items() if coeff}

    tail = defaultdict(Fraction)
    total = Fraction()
    for t in reversed(terms):
        mask = pauli_bitmasks(t.pauli_string)
        c = Fraction(float(t.coefficient))
        a = {mask: c}
        inner = bracket_over_i(tail, a)
        if len(weights) == 1:
            total += sum(map(abs, inner.values()), Fraction()) / 2
        else:
            total += sum(map(abs, bracket_over_i(tail, inner).values()), Fraction()) / 12
            total += sum(map(abs, bracket_over_i(a, inner).values()), Fraction()) / 24
        tail[mask] += c
    return total
