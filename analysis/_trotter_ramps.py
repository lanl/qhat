"""Matrix-free bounds for the actual binary ramp weights returned by QHAT.

All algebra here uses fractions. Norm inputs must themselves enclose the physical
term norms. We keep full ramps in the analysis and bound QHAT's optional binary
coefficient fusion separately. Time is T/hbar if the terms have energy units.
No gate synthesis or application-specific error budget is implicit.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import factorial, prod


@lru_cache(maxsize=32)
def relative_errors(weights, degree):
    """Enclose each low Taylor coefficient using only the ramp list.

    Write the forward ramp as F(x)=1+sum A_j x^j. The reverse ramp is
    F(-x)^(-1). With B=sum ||H_i||, Leibniz gives ||A_j|| <= B^j/j!.
    Keep A_1,A_2,... as *noncommuting* letters. A word (2,1) is A_2 A_1.
    Its degree is 3 and its norm is <= B^3/2!. In the reverse ramp the
    coefficient of a word of degree k and length l is (-1)^(k+l):
    expand (1+Y)^(-1)=1-Y+Y^2-... formally through the requested degree.
    In a forward ramp only single-letter words occur. Multiply the complete
    ramps on the left in chronological order. The target exp(tau x A_1)
    contributes only to the all-ones word, tau=sum(weights). Collect signs
    exactly before taking absolute values. The returned e_n bounds the norm
    discrepancy at degree n after multiplication by B^n. This proof uses no
    independence assumption about the letters and applies to any term count.

    There are 2^(n-1) compositions of n; this computation is independent of
    qubit and term count. It also works for a rounded, custom or mislabelled
    formula. Require a modest analysis degree for this exponential procedure.
    """
    if not 1 <= degree <= 12:
        raise ValueError("matrix-free expansion degree must be between 1 and 12")
    by_degree = [[()]]
    for n in range(1, degree + 1):
        by_degree.append([(j,) + tail for j in range(1, n + 1) for tail in by_degree[n - j]])
    coeff = {(): F(1)}
    for index, c in enumerate(weights):
        powers = [c**n for n in range(degree + 1)]
        updated = {(): F(1)}
        for words in by_degree[1:]:
            for w in words:
                value = coeff.get(w, 0)
                size = 0
                for k, letter in enumerate(w, 1):
                    size += letter
                    sign = (-1)**(size + k) if index % 2 else 1
                    value += sign * powers[size] * coeff.get(w[k:], 0)
                    if index % 2 == 0:
                        break
                updated[w] = value
        coeff = updated
    tau = sum(weights)
    result = [F(0)]
    for n in range(1, degree + 1):
        coeff[(1,) * n] -= tau**n / factorial(n)
        result.append(sum(abs(coeff[w]) / prod(factorial(j) for j in w) for w in by_degree[n]))
    return tuple(result)


def fusion(weights, norms, combine):
    """Global coefficient-fusion allowance divided by |T|, uniform over r.

    Replacing exp(cA)exp(dA) by exp(float(c+d) A) changes the unitary by
    at most |h| ||A|| |float(c+d)-(c+d)| by integration. Charge each within-
    step turn and at most one cross-step turn per step. A singleton term is
    accumulated left to right by QHAT and has no cross-step turn.
    """
    if not combine or not norms:
        return F(0)
    if len(norms) == 1:
        merged = float(weights[0])
        for c in weights[1:]:
            merged = float(merged + float(c))
        return abs(F(merged) - sum(weights)) * norms[0]
    def gap(a, b):
        return abs(F(float(a + b)) - (a + b))
    within = sum(gap(a, b) * norms[-1 if k % 2 == 0 else 0]
                 for k, (a, b) in enumerate(zip(weights, weights[1:])))
    if len(weights) % 2 == 0:
        within += gap(weights[0], weights[-1]) * norms[0]
    return within


def residual(weights, norms, p):
    """Return Taylor and pivot-defect residual bounds and the target time shift.

    Let E=S-U_tau, L=sum ||weighted generators||, M=|tau| sum ||H_j||.
    If ||[h^n]E||<=e_n, the differential residual S'+i tau H S has
    coefficients <= (n+1)e_(n+1)+M e_n. In the Schubert--Mendl pivot
    frame multiply on either side by inverse partial products; their total
    generator length is L. Convolve with exp(Lx), integrate x^a, divide
    by a+1. This bounds the lower degrees discarded in the order-p proof.
    The same argument covers the one-sided suffix frame for Childs and the
    signed defect. The time-shift triangle inequality contributes
    |h| |tau-1| ||H||. See arXiv:2306.10603, Thm 1 and Appendix A,
    and the QHAT report Appendix on stored weights. No claimed exact order
    is required, even if opt4 is used before its coefficient correction.
    """
    B = sum(norms)
    tau = sum(weights)
    e = tuple(x * B**n for n, x in enumerate(relative_errors(weights, p)))
    L = B * sum(map(abs, weights))
    M = abs(tau) * B
    defect = [F(0)]
    for a in range(p):
        defect.append(sum(((n + 1) * e[n + 1] + M * e[n]) * L**(a - n) / factorial(a - n)
                          for n in range(a + 1)) / (a + 1))
    return e, defect, L, M, abs(tau - 1) * B


def pair_constant(weights, norms, p, pair_norm):
    """Schubert--Mendl pair relaxation (report Eqs. 11--14), on raw factors.

    Every path rooted at k has inner bracket [B_k,P_k] with the prefix P_k.
    Bound each outer ad_B by 2||B||. Summing ordered multiplicities by the
    multinomial theorem gives ((M+x)^p-M^p)/x, evaluated as a polynomial
    including x=0. M is the sum of intervening widths toward the pivot,
    x the current width. The integration factor is 1/(p+1)!.

    Each preceding complete ramp contributes the SAME signed prefix weight
    z on every physical term. Already visited terms in this ramp carry z+c.
    Precompute two row sums per physical term for earlier/later neighbors,
    costing O(m^2) callbacks and O(m) storage; thereafter O(Kp) arithmetic.
    For a Pauli pair 2||A||||B|| is exact when anticommuting. A proved
    commuting pair contributes zero. The split at the pivot is zero based.
    """
    m = len(norms)
    before, after = [F(0)] * m, [F(0)] * m
    for i in range(m):
        for j in range(i):
            value = pair_norm(i, j)
            before[i] += value
            after[j] += value
    if not any(before):
        # All pair brackets have zero norm. The whole product is exactly
        # exp(-ih tau H) before coefficient fusion, at every degree.
        return None

    # Width through the pivot, known before streaming the chronological list.
    pivot = (m * len(weights) - 1) // 2
    ramp, position = divmod(pivot, m)
    ordered = norms if ramp % 2 == 0 else norms[::-1]
    split = 2 * (sum(map(abs, weights[:ramp])) * sum(norms)
                 + abs(weights[ramp]) * sum(ordered[:position + 1]))
    start = F(0)
    z = F(0)
    total = F(0)
    for n, c in enumerate(weights):
        indices = range(m) if n % 2 == 0 else reversed(range(m))
        for position, j in enumerate(indices):
            visited, unvisited = (before[j], after[j]) if n % 2 == 0 else (after[j], before[j])
            d = abs(c) * (abs(z + c) * visited + abs(z) * unvisited)
            x = 2 * abs(c) * norms[j]
            if d:
                M = split - start - x if n * m + position <= pivot else start - split
                total += d * sum((M + x)**(p - 1 - a) * M**a for a in range(p))
            start += x
        z += c
    return total / factorial(p + 1)
