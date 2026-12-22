"""Step inversion for total operator-norm or promised-state vector errors.

For a curve U(r) bounding the global error from above, a passing integer
is sufficient. For a global lower curve L(r), the first integer not ruled
out is a LOWER bound on the minimum feasible count. We must check *every*
smaller integer unless monotonicity is proved. In particular one failed
large r does not eliminate smaller counts, since actual errors may oscillate.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from math import factorial, isfinite
from typing import Callable
import numpy as np

from . import _trotter_ramps as algebra
from ._trotter_dense import Simulation, positive


@dataclass(frozen=True)
class Curve:
    kind: str
    evaluate: Callable
    monotone: bool = False

    def endpoint(self, r):
        value = self.evaluate(r)
        if not isinstance(value, (F, int)) and not isfinite(value):
            raise ArithmeticError("non-finite error endpoint")
        return value


@dataclass(frozen=True)
class StepEstimate:
    """Result at one integer count. An absent endpoint means all tested counts failed a lower test.

    arithmetic describes how the method evaluates its endpoint, assuming supplied
    data and norm enclosures are valid. Ordinary dense floating-point estimates
    of mathematical inequalities can lose their direction near a threshold.
    """
    steps: int
    kind: str
    method: str
    total_error_endpoint: object
    ramps: int

    @property
    def arithmetic(self):
        if self.method in {"interval", "interval_lower", "quadratic_interval"}:
            return "outward-interval"
        if self.method in SCALARS or self.method in {"pauli_weighted", "pauli_childs"}:
            return "rational"
        return "floating-point"


class NoPassingCount(ValueError):
    """This method did not certify or estimate a passing integer in its search range."""


def invert(curve, budget, limit):
    """Return (integer, endpoint). An exhausted upper search only describes this method and search range."""
    if curve.monotone:
        lo, hi = 0, 1
        while curve.endpoint(hi) > budget and hi < limit:
            lo, hi = hi, min(2 * hi, limit)
        if curve.endpoint(hi) > budget:
            raise NoPassingCount(f"no passing count through max_steps={limit}")
        while hi - lo > 1:
            mid = (hi + lo) // 2
            if curve.endpoint(mid) <= budget:
                hi = mid
            else:
                lo = mid
        return hi, curve.endpoint(hi)
    for r in range(1, limit + 1):
        value = curve.endpoint(r)
        if value <= budget:
            return r, value
    if curve.kind == "lower":
        # Through limit, *all* lower endpoints exceeded the budget.
        return limit + 1, None
    raise NoPassingCount(f"no passing count through max_steps={limit}")


def poly(coeff, r, T):
    """r * sum_j coeff[j] |T/r|^j, evaluated without negative powers."""
    h = abs(T) / r
    ans = 0
    for v in reversed(coeff[1:]):
        ans = ans * h + v
    return abs(T) * ans


def scalar_curve(method, weights, norms, p, T, pair_norm, fuse):
    e, d, L, M, shift = algebra.residual(weights, norms, p)
    offset = abs(T) * (shift + fuse)
    norm_c = (L**(p + 1) + M**(p + 1)) / factorial(p + 1)
    norm_poly = [*e, norm_c]
    if method == 'norm':
        return Curve('upper', lambda r:min(2, offset + poly(norm_poly, r, T)), True)
    pair_c = algebra.pair_constant(weights, norms, p, pair_norm)
    if pair_c is None:
        return Curve("upper", lambda r: min(2, offset), True)
    pair_poly = [*d, pair_c]
    if method == 'pair':
        return Curve('upper', lambda r:min(2, offset + poly(pair_poly, r, T)), True)
    return Curve('upper', lambda r:min(2, offset + min(poly(norm_poly, r, T), poly(pair_poly, r, T))), True)


LOWERS = {'hahn', 'hahn_state', 'transport_lower', 'reference_lower', 'interval_lower'}
SCALARS = {'auto', 'norm', 'pair'}
DENSE_METHODS = {
    'interval', 'interval_lower', 'signed_taylor', 'transport', 'transport_lower',
    'reference', 'reference_lower', 'defect', 'layden', 'layden_cut', 'hahn', 'hahn_state',
    'burgarth', 'burgarth_two', 'childs', 'childs_weighted', 'childs_coarse', 'nested',
    'grouped_pair', 'signed_defect', 'sampled', 'leading', 'doubling', 'direct', 'taylor_majorant',
}


def dense_curve(method, weights, norms, matrices, p, T, fuse, *, degree, cells, pivot, cut,
                eigenpair, second_eigenpair, samples, failure_probability, rng, interval_digits, combine):
    """Build one curve and precompute its r-independent coefficients once.

    Norm/comparison/defect enclosures compare the actual raw weights. Commutator
    methods refer to sum B=tau H and use the explicit low-order polynomial in
    _trotter_ramps.residual. State endpoint defects additionally multiply by
    exp(i E h) after shifting the reference eigenstate. The true lower-order
    endpoint coefficients are bounded by the convolution of e with that phase.
    In all cases allow for QHAT's coefficient fusion. For a lower endpoint this
    allowance is SUBTRACTED. Floating-point dense evaluations are numerical
    evaluations of the indicated mathematical inequalities. Use interval or
    interval_lower to also enclose numerical arithmetic for matrix inputs.
    """
    directions = tuple((w, (-1)**i) for i, w in enumerate(weights))
    sim = Simulation(matrices, directions, degree=p)
    def total(fn, kind='upper', monotone=False):
        def value(r):
            v = fn(r)
            if not isfinite(v):
                raise ArithmeticError("nonfinite numerical evaluation")
            if kind == 'lower':
                return max(0., v - float(abs(T) * fuse))
            return min(2., v + float(abs(T) * fuse))
        return Curve(kind, value, monotone)
    if method.startswith('interval'):
        from ._trotter_interval import MatrixEnclosure
        # Keep fractional weights until the directed interval conversion.
        evaluator = MatrixEnclosure(matrices, sim.factors, T, interval_digits, degree)
        if method == 'interval_lower':
            return Curve('lower', lambda r:max(0, evaluator.bounds(r)[0] - abs(T) * fuse))
        return Curve('upper', lambda r:min(2, evaluator.bounds(r)[1] + abs(T) * fuse))
    t = float(T)
    if method == 'direct':
        return Curve("approximation", lambda r: sim.direct(t, r, combine=combine))
    if method == 'leading':
        return total(lambda r:r * sim.leading_local_estimate(t / r), 'approximation', True)
    if method == 'doubling':
        # Estimate r-step error using difference from 2r at the same T.
        return Curve("approximation", lambda r: 2**p * sim.doubling_estimate(t, r, combine=combine))
    if method == "taylor_majorant":
        # Taylor with the triangle inequality between different powers, so
        # r times its local polynomial is nonincreasing. Expensive scans of
        # consecutive r are replaced by bisection, at the cost of looseness.
        coefficients = [np.linalg.norm(a, 2) for a in sim.coefficients(degree)]
        n = degree + 1
        coefficients.append((sim.L**n + sim.M**n) / factorial(n))
        return total(lambda r: poly(coefficients, r, t), monotone=True)
    if method == 'signed_taylor':
        return total(lambda r:sim.taylor(t, r, degree))
    if method.startswith('transport'):
        lower = method.endswith('_lower')
        return total(lambda r:sim.taylor(t, r, degree, transport=True)[0 if lower else 1],
                     'lower' if lower else 'upper')
    if method.startswith('reference'):
        lower = method.endswith('_lower')
        return total(lambda r:sim.reference_interval(t, r, degree)[0 if lower else 1],
                     'lower' if lower else 'upper')
    if method == 'defect':
        return total(lambda r:sim.defect(t, r, cells))
    if method == 'layden_cut':
        return total(lambda r:sim.lie_cut(t, r, cut), monotone=True)
    if method in ('layden', 'hahn'):
        lower = method == 'hahn'
        return total(lambda r: sim.lie_bounds(t if lower else abs(t), r)[0 if lower else 1],
                     'lower' if lower else 'upper', not lower)
    if method in ('burgarth', 'burgarth_two', 'hahn_state') and eigenpair is None:
        raise ValueError("supply eigenpair=(vector, energy) for the non-identity Hamiltonian")
    if method == 'hahn_state':
        if second_eigenpair is None:
            raise ValueError("supply second_eigenpair=(vector, distinct_energy)")
        return total(lambda r:sim.hahn_state(t, r, *eigenpair, *second_eigenpair), 'lower')
    if method == 'burgarth_two':
        return total(lambda r:sim.state_special(t, r, *eigenpair), monotone=True)
    if method == 'childs':
        C = sim.childs_special()
        n = 1 if len(weights) == 1 else 2
        return total(lambda r:float(C) * abs(t) * abs(t / r)**n, monotone=True)

    e, d, L, M, shift = algebra.residual(weights, norms, p)
    extra = 0.
    kind = 'upper'
    if method == 'burgarth':
        C = sim.state_constant(*eigenpair)
        # With equal shifts summing to E, the actual shifted endpoint differs
        # from exp(iEh) exp(-i tau Hh) by exp(iEh)(S-U_tau). Its target on
        # phi has residual phase exp(i(1-tau)Eh); charge its endpoint via a
        # truncated polynomial below as required by the stage residual proof.
        _, energy = eigenpair
        phase = abs(F(float(energy)))
        mismatch = abs((1 - sum(weights)) * phase)
        d = [0] + [sum(e[j] * phase**(n - j) / factorial(n - j) for j in range(1, n + 1))
                 + mismatch**n / factorial(n) for n in range(1, p + 1)]
        shift = 0
    elif method == 'nested':
        C = sim.sm_constant(pivot)
    elif method == 'grouped_pair':
        C = sim.pair_constant(pivot)
    elif method in ('childs_weighted', 'childs_coarse'):
        C = sim.childs_constant(coarse=(method == 'childs_coarse'))
    elif method == 'sampled':
        C = sim.sampled_childs(samples, failure_probability, rng)
        kind = 'confidence-upper'
    elif method == 'signed_defect':
        C, extra = sim.signed_defect_constants()
    else:
        raise ValueError(f"unknown dense method {method!r}")
    coeff = [*map(float, d), C, extra]
    return total(lambda r:poly(coeff, r, t) + abs(t) * float(shift), kind, True)
