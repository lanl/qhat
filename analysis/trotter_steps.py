"""Choose the number of repetitions of one fixed, ordered QHAT Trotter formula.

estimate_trotter_steps(H, epsilon, 8, time=T_over_hbar) -> integer step count.
Use analyze_trotter_steps for a classification and the actual total-error
endpoint at the chosen count. Both accept Hamiltonian.terms() in input order,
an already ordered list of QHAT terms, or Hermitian matrices (e.g. on a common
invariant sector). QHAT alternates ramp directions starting forward. The
coefficient lookup is the circuit builder's own, including user-supplied lists.

Recommendations
---------------
* Large systems: auto takes the smaller of norm and pair at each r. It never
  needs more steps than either constituent, but computing pairs costs O(m^2)
  commutation tests. For very many terms try norm first. Pair removes known
  commuting branches. Supply sparse/algebraic pair norms when available.
* Small matrices: signed_taylor keeps cancellations; transport and reference
  give two-sided tests. Direct is a numerical benchmark. Interval is the
  outward-rounded alternative. Degree and interval width matter. No one
  certificate minimizes both classical preprocessing and circuit cost.
* For Lie/Strang try childs. Layden is useful for two Lie blocks at long
  times; it takes the minimum with the ordinary two-block Lie bound. For
  many terms use a contiguous cut and pay the internal approximation costs.
  Nested is at least as tight as its grouped_pair relaxation for the same
  expansion and pivot; grouped_pair is cheaper. Weighted Childs is always
  at least as tight as its coarse sweep bound on their common domain.
* Eigenstate bounds assume the specified normalized exact eigenstate.
  They need not improve on uniform bounds. Lower bounds can eliminate
  insufficient counts, never select a circuit by themselves. Leading and
  doubling are heuristics. Sampled has a classical one-sided failure
  probability, separate from the circuit budget. Compare ramp costs across
  formulas, not just step counts.

All budgets are dimensionless operator distances, except for the same-distance
metric restricted to a promised eigenstate. No synthesis or readout error is
included. See the implementing methods in _trotter_{ramps,dense,interval}.py
for proofs and references. Roundoff in dense NumPy/SciPy routines is not
certified. Interval encloses the matrix entries provided, not uncertainty in
their construction. Matrix-free arithmetic is rational given valid norm bounds.
"""
from fractions import Fraction as F
from math import isfinite
from numbers import Integral, Real
import numpy as np

from . import _trotter_ramps as algebra
from ._trotter_dense import positive
from ._trotter_selection import (Curve, DENSE_METHODS, LOWERS, SCALARS, StepEstimate, poly,
                                dense_curve, invert, scalar_curve)


def _real(value, label):
    if isinstance(value, bool) or not isinstance(value, Real) or not isfinite(value):
        raise ValueError(f"{label} must be finite and real")
    if isinstance(value, Integral):
        return F(int(value))
    if hasattr(value, "as_integer_ratio"):
        a, b = value.as_integer_ratio()
        return F(int(a), int(b))
    return F(value)


def _expansion_degree(formula, weights, degree):
    # This is a truncation depth, not an order promise. Residual terms ensure
    # validity even for a custom ramp list or a defective coefficient table.
    if degree is not None:
        return positive(degree)
    if weights == (1,):
        return 1
    if weights == (F(1, 2),) * 2:
        return 2
    if isinstance(formula, Integral):
        return min(positive(formula), 12)
    name = str(formula).lower()
    if 'sixth' in name or name in ('bm6', 'blanes moan 6'):
        return 6
    if 'eighth' in name or 'morales' in name:
        return 8
    if name in ('ruth 1983', 'third order'):
        return 3
    if 'recursion' in name:
        return min(12, positive(int(name.split()[-1])))
    return 4


def _matrix_norm_bound(a):
    # Hermitian absolute row sum bounds spectral norm. Bound each complex
    # magnitude by |real|+|imag|, exactly on input binary matrix entries.
    return max(sum(abs(F(float(z.real))) + abs(F(float(z.imag))) for z in row) for row in a)


def _inputs(hamiltonian):
    terms = tuple(hamiltonian.terms() if hasattr(hamiltonian, 'terms') else hamiltonian)
    if not terms:
        return (), (), 0, False
    if hasattr(terms[0], 'to_dense_matrix'):
        from qhat.common.terms.identity_term import IdentityTerm
        n = terms[0].num_qubits()
        for term in terms:
            if not term.is_hermitian() or term.num_qubits() != n:
                raise ValueError("expected Hermitian QHAT terms on the same register")
        # QHAT applies these once outside the repeated circuit.
        terms = tuple(t for t in terms if not isinstance(t, IdentityTerm))
        return terms, None, 2**n, True
    matrices = tuple(np.asarray(a, dtype=complex) for a in terms)
    shape = matrices[0].shape
    if len(shape) != 2 or shape[0] != shape[1] or shape[0] == 0 or any(
            a.shape != shape or not np.isfinite(a).all() or not np.array_equal(a, a.conj().T)
            for a in matrices):
        raise ValueError("expected finite Hermitian matrices on a common space")
    return matrices, matrices, shape[0], False


def _prepare_curve(hamiltonian, formula, *, time, method, expansion_degree=None,
                   taylor_degree=22, norm_bounds=None, pair_norm=None, combine_terms=True,
                   pivot=None, cut=1, cells=32, eigenpair=None, second_eigenpair=None,
                   samples=1000, failure_probability=0.01, seed=None,
                   interval_digits=45, max_dimension=256, particles=None):
    """Build the fixed-time global error curve for one formula and one metric."""
    pauli_methods = {'pauli_weighted', 'pauli_sampled', 'pauli_childs'}
    from ._trotter_quadratic import QUADRATIC_METHODS, quadratic_curve
    methods = SCALARS | DENSE_METHODS | pauli_methods | QUADRATIC_METHODS
    if method not in methods:
        raise ValueError(f"unknown method {method!r}; choose from {sorted(methods)}")
    T = _real(time, "time")
    if isinstance(formula, (str, Integral)):
        from qhat.common.trotter_flattened import get_trotterization_coefficients
        if isinstance(formula, Integral):
            if isinstance(formula, bool) or formula not in (1, 2, 3, 4, 6, 8):
                raise ValueError("unknown QHAT integer formula; use a recursion name or ramp list")
            formula = int(formula)
        raw = get_trotterization_coefficients(formula)
    else:
        raw = formula
    weights = tuple(F(float(_real(c, "ramp coefficient"))) for c in raw)
    if not weights:
        raise ValueError("at least one ramp is required")
    p = _expansion_degree(formula, weights, expansion_degree)
    terms, matrices, dim, qhat = _inputs(hamiltonian)
    if method in QUADRATIC_METHODS:
        if qhat or not terms:
            raise ValueError("supply one-particle Hermitian matrices for a quadratic fermionic circuit")
        if isinstance(particles, bool) or not isinstance(particles, Integral) or not 0 <= particles <= dim:
            raise ValueError("particles must specify a valid fixed-occupation sector")
    elif particles is not None:
        raise ValueError("particles applies only to the quadratic sector methods")
    if not terms or not T:
        # This is an exact zero, independent of the requested estimator.
        return Curve('lower' if method in LOWERS else 'upper', lambda r: 0, True), len(weights)
    if norm_bounds is not None:
        norms = [_real(v, "norm bound") for v in norm_bounds]
        if len(norms) != len(terms) or min(norms) < 0:
            raise ValueError("one nonnegative norm upper bound required per nonidentity term")
    elif qhat:
        # On main, SinglePauliTerm's norm equals |binary coefficient| exactly.
        # Future BaseTerm implementations must supply a true norm enclosure.
        norms = [_real(t.spectral_norm(), "spectral norm") for t in terms]
        if any(b < 0 for b in norms):
            raise ValueError("invalid spectral norm")
    else:
        norms = [_matrix_norm_bound(a) for a in matrices]
    fuse = algebra.fusion(weights, norms, combine_terms)
    if method in QUADRATIC_METHODS:
        if dim > positive(max_dimension):
            raise ValueError(f"one-particle dimension {dim} exceeds max_dimension")
        curve = quadratic_curve(method, matrices, weights, T, int(particles), fuse,
                                positive(taylor_degree), positive(interval_digits), combine_terms)
    elif method == "pauli_childs":
        from ._trotter_pauli import lie_strang_constant
        if not qhat:
            raise TypeError("pauli_childs requires ordered QHAT Pauli terms")
        constant = lie_strang_constant(terms, weights)
        def pauli_bound(r):
            return min(2, abs(T) * (fuse + constant * (abs(T) / r)**len(weights)))
        curve = Curve("upper", pauli_bound, True)
    elif method in pauli_methods:
        from ._trotter_pauli import coefficient
        if not qhat:
            raise TypeError("Pauli-mask methods require ordered QHAT single Pauli terms")
        probabilistic = method == "pauli_sampled"
        C = coefficient(terms, weights, p, samples=positive(samples) if probabilistic else None,
                        alpha=failure_probability, seed=seed)
        _, low, _, _, shift = algebra.residual(weights, norms, p)
        values = [*low, C]
        curve = Curve("confidence-upper" if probabilistic else "upper",
                      lambda r: min(2, abs(T) * (shift + fuse) + poly(values, r, T)), True)
    elif method in SCALARS and len(terms) == 1:
        # One generator commutes with itself through every ramp and step.
        offset = abs(T) * (abs(sum(weights) - 1) * norms[0] + fuse)
        curve = Curve("upper", lambda r: min(2, offset), True)
    elif method in SCALARS:
        def pairs(i, j):
            if pair_norm is not None:
                v = _real(pair_norm(i, j), "pair norm")
                if v < 0:
                    raise ValueError("negative pair norm")
                return v
            if qhat:
                from qhat.common.terms.commutation import commutes
                try:
                    if commutes(terms[i], terms[j]):
                        return F(0)
                except TypeError:
                    # No registered decision for this term pair.
                    pass
            return 2 * norms[i] * norms[j]
        curve = scalar_curve(method, weights, norms, p, T, pairs, fuse)
    else:
        if dim > positive(max_dimension):
            raise ValueError(f"{method} requires dense matrices of dimension {dim}; "
                             "use a matrix-free method or increase max_dimension")
        if matrices is None:
            matrices = [t.to_dense_matrix() for t in terms]
        curve = dense_curve(method, weights, norms, matrices, p, T, fuse, degree=positive(taylor_degree),
                            cells=positive(cells), pivot=pivot, cut=cut, eigenpair=eigenpair,
                            second_eigenpair=second_eigenpair, samples=positive(samples),
                            failure_probability=failure_probability, rng=np.random.default_rng(seed),
                            interval_digits=positive(interval_digits), combine=combine_terms)
    return curve, len(weights)


def analyze_trotter_steps(hamiltonian, error_bound, formula, *, time, method="auto",
                         max_steps=None, **options):
    """Find the first sufficient, possible, or estimated count and return a StepEstimate.

    time is total time divided by hbar; error_bound is a dimensionless distance.
    A name or integer selects a QHAT formula. A sequence contains alternating
    ramp weights. Matrices are the requested terms in chronological order.
    For QHAT terms any identity term is applied exactly outside the circuit.

    'upper' and 'lower' denote deterministic inequalities in exact arithmetic.
    Inspect arithmetic for rounding coverage. 'confidence-upper' uses a one-sided
    sampling margin and 'approximation' gives a numerical or asymptotic estimate.
    If lower endpoints rule out all counts through max_steps, steps=max_steps+1
    and total_error_endpoint=None. Upper and approximate searches raise ValueError
    on exhaustion. Nonmonotone searches test every integer (default cap 10000).

    norm_bounds and pair_norm(i,j) are valid upper bounds indexed after identity
    removal. combine_terms should match the circuit. expansion_degree controls
    the low-order correction; taylor_degree defaults to 22 independently.
    max_dimension is checked before expanding QHAT terms into matrices.
    eigenpair=(phi,E) refers to the sum excluding any stripped identity.
    particles is for fixed-occupation quadratic methods with one-particle inputs.
    See trotter_step_methods.md and _prepare_curve for the full option catalogue.
    """
    eps = _real(error_bound, "error_bound")
    if eps <= 0:
        raise ValueError("error_bound must be positive")
    curve, ramps = _prepare_curve(hamiltonian, formula, time=time, method=method, **options)
    if max_steps is None:
        max_steps = 2**63 - 1 if curve.monotone else 10000
    r, value = invert(curve, eps, positive(max_steps))
    return StepEstimate(r, curve.kind, method, value, r * ramps)


def trotter_error_at_steps(hamiltonian, formula, steps, *, time, method="auto", **options):
    """Evaluate the global error endpoint at a specified positive integer.

    This skips step selection. Use the same ordered terms, ramps, time and
    combine_terms setting when comparing a predicted endpoint to method="direct".
    For sampling, use the same seed to reproduce the curve used during selection.
    """
    r = positive(steps)
    curve, _ = _prepare_curve(hamiltonian, formula, time=time, method=method, **options)
    return curve.endpoint(r)


def estimate_trotter_steps(hamiltonian, error_bound, formula, *, time, method='auto', **options):
    """Return an integer for circuit construction. Use analyze for lower bounds."""
    if method in LOWERS:
        raise ValueError("lower bounds can exclude counts; use analyze_trotter_steps")
    return analyze_trotter_steps(hamiltonian, error_bound, formula, time=time,
                                 method=method, **options).steps


def energy_to_operator_budget(energy_error, time):
    """Convert an energy tolerance to a sufficient unitary chord distance.

    At fixed tau=T/hbar the desired wrapped eigenphase tolerance is
    theta=|tau|*Delta E radians. The chord for an arc theta in [0,pi]
    is 2*sin(theta/2). For normal unitaries a distance bound eps puts each
    eigenvalue within eps of the other spectrum, as seen by expanding an
    approximate eigenvector in the exact eigenbasis. Branch identification
    and QPE readout have separate requirements. Use the LOWER endpoint of
    the interval sine so rounding a permissive budget upward cannot change
    a decision. Once theta >= pi the maximal chord is 2.
    """
    from mpmath.ctx_iv import MPIntervalContext
    from ._trotter_interval import _endpoint

    tolerance = _real(energy_error, "energy_error")
    if tolerance <= 0:
        raise ValueError("energy_error must be positive")
    theta = tolerance * abs(_real(time, "time"))
    ctx = MPIntervalContext()
    ctx.dps = 40
    angle = ctx.mpf(theta.numerator) / ctx.mpf(theta.denominator)
    if angle >= ctx.pi:
        return F(2)
    return _endpoint((2 * ctx.sin(angle / 2)).a)
