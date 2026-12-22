"""Dense numerical evaluators for ideal term exponentials. Scalar outputs here use
binary64 with no directed rounding. Compare the interval backend when a
machine certificate is needed. "Upper" and "lower" describe inequalities in
exact arithmetic, not a bound on numerical library errors."""
from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement
from math import factorial, prod, sqrt, log
from numbers import Integral
import numpy as np
from scipy.linalg import expm


def positive(n):
    if isinstance(n, bool) or not isinstance(n, Integral) or n < 1:
        raise ValueError("expected a positive integer")
    return int(n)


def norm(a):
    return np.linalg.norm(a, 2)


def bracket(a, b):
    return a @ b - b @ a


def expand(m, ramps):
    """Each (coefficient, direction) visits all m terms. Return chronological factors."""
    positive(m)
    factors = []
    for c, direction in ramps:
        if direction not in (1, -1) or not np.isfinite(float(c)):
            raise ValueError("expected a finite coefficient and direction +1 or -1")
        indices = range(m) if direction == 1 else reversed(range(m))
        for j in indices:
            if (factors and factors[-1][0] == j and
                    Fraction(float(factors[-1][1] + c)) == Fraction(factors[-1][1]) + Fraction(c)):
                factors[-1] = (j, factors[-1][1] + c)
            else:
                factors.append((j, c))
    if not factors:
        raise ValueError("at least one ramp required")
    return [(j, float(c)) for j, c in factors]


def pair_sum(factors, widths, inner, p, pivot):
    """Eq. (12). inner[k] bounds the commutator of factor k with its prefix."""
    p = positive(p)
    if pivot is None:
        pivot = (len(factors) - 1) // 2
    if not isinstance(pivot, Integral) or not 0 <= pivot < len(factors):
        raise ValueError("pivot must be a zero-based factor index")
    total = 0.
    for indices in (range(pivot, 0, -1), range(pivot + 1, len(factors))):
        width = 0.
        for k in indices:
            x = widths[k]
            poly = sum((width + x)**(p - 1 - a) * width**a for a in range(p))
            total += inner[k] * poly
            width += x
    return total / factorial(p + 1)


class Simulation:
    def __init__(self, terms, ramps, *, degree=1):
        self._series = {}
        self.terms = tuple(np.asarray(a, dtype=complex) for a in terms)
        if not self.terms:
            raise ValueError("empty Hamiltonian")
        shape = self.terms[0].shape
        if len(shape) != 2 or shape[0] != shape[1] or shape[0] == 0:
            raise ValueError("square matrices required")
        for a in self.terms:
            if a.shape != shape or not np.all(np.isfinite(a)) or not np.array_equal(a, a.conj().T):
                raise ValueError("terms must be finite Hermitian matrices of the same size")
        self.ramps = tuple(ramps)
        self.factors = expand(len(self.terms), self.ramps)
        self.B = [c * self.terms[j] for j, c in self.factors]
        self.H = sum(self.terms)
        self.I = np.eye(shape[0], dtype=complex)
        self.L = sum(map(norm, self.B))
        self.M = norm(self.H)
        self.p = positive(degree)

    def step(self, h):
        out = self.I
        for b in self.B:
            out = expm(-1j * h * b) @ out
        return out

    def circuit(self, T, r):
        return np.linalg.matrix_power(self.step(T / positive(r)), r)

    def implemented_circuit(self, T, r, combine):
        """Evaluate the circuit with QHAT's binary64 turn and bridge additions.

        A joined boundary has chronological factors head, core, (bridge, core)
        repeated r-1 times, then tail. The bridge replaces adjacent endpoint
        rotations of the same physical term. A single combined term uses T once.
        """
        if not combine:
            return self.circuit(T, r)
        merged = []
        for c, direction in self.ramps:
            indices = range(len(self.terms))
            for j in (indices if direction == 1 else reversed(indices)):
                if merged and merged[-1][0] == j:
                    merged[-1] = (j, merged[-1][1] + float(c))
                else:
                    merged.append((j, float(c)))
        if len(merged) == 1:
            j, c = merged[0]
            return expm(-1j * T * c * self.terms[j])

        h = T / positive(r)
        def product(factors):
            out = self.I
            for j, c in factors:
                out = expm(-1j * h * c * self.terms[j]) @ out
            return out

        head, tail = merged[0], merged[-1]
        if head[0] != tail[0] or r == 1:
            return np.linalg.matrix_power(product(merged), r)
        core = product(merged[1:-1])
        bridge = product([(head[0], head[1] + tail[1])])
        return product([tail]) @ core @ np.linalg.matrix_power(bridge @ core, r - 1) @ product([head])

    def direct(self, T, r, combine=False):
        """Numerical benchmark: multiply actual ordered exponentials,
        power the step at fixed T and take the largest singular value of
        the difference from exp(-iTH). No global-phase alignment. Floating
        linear algebra makes this an approximation to the exact distance."""
        return norm(self.implemented_circuit(T, r, combine) - expm(-1j * T * self.H))


    def pair_constant(self, pivot=None):
        """Pivot relaxation using spectral width: shift a Hermitian
        generator by its spectral midpoint in [B,V], giving
        ||[B,V]|| <= width(B)||V||. Keep the exact first prefix bracket
        and sum the remaining positive ordered weights; see pair_constant
        in _trotter_ramps for the scalar multinomial formula."""
        prefix = np.zeros_like(self.H)
        inner = []
        widths = []
        for b in self.B:
            eig = np.linalg.eigvalsh(b)
            widths.append(eig[-1] - eig[0])
            inner.append(norm(bracket(b, prefix)))
            prefix += b
        return pair_sum(self.factors, widths, inner, self.p, pivot)

    def sm_constant(self, pivot=None):
        """Schubert & Mendl, arXiv:2306.10603, Thm. 1. For each weighted
        generator B_j bracket the preceding sum P_j with B_j, then apply p-1
        outer brackets whose indices progress toward the pivot. Repeated
        indices divide by multiplicity factorials (Taylor coefficients).
        Unitarity removes the conjugating factors; integrating the degree-p
        defect gives 1/(p+1). Norm each signed prefix/path before summation.
        Any pivot works. Path count is combinatorial. For stored ramp lists
        add the lower-degree defect allowance in _trotter_ramps.residual."""
        p = self.p
        K = len(self.B)
        if pivot is None:
            pivot = (K - 1) // 2
        if not isinstance(pivot, Integral) or not 0 <= pivot < K:
            raise ValueError("invalid pivot")
        prefix = self.B[0].copy()
        total = 0.
        for j in range(1, K):
            indices = range(j, pivot + 1) if j <= pivot else range(j, pivot, -1)
            root = bracket(self.B[j], prefix)
            if np.any(root):
                for extra in combinations_with_replacement(indices, p - 1):
                    op = root
                    for k in extra:
                        op = bracket(self.B[k], op)
                        if not np.any(op):
                            break
                    counts = Counter((j,) + extra)
                    total += norm(op) / prod(factorial(n) for n in counts.values())
            prefix += self.B[j]
        return total / (p + 1)

    def childs_special(self):
        """Childs et al., arXiv:1912.08854v3, Props. 15-16. Peel A off the
        remaining tail R and telescope. Lie pays ||[R,A]||/2; Strang pays
        ||[R,[R,A]]||/12 + ||[A,[A,R]]||/24. The constants come from
        integrating first/second conjugation remainders. The signed tail is
        formed before the norm. Changing the outside Strang term changes C."""
        weights = tuple(float(c) for c, d in self.ramps)
        directions = tuple(d for c, d in self.ramps)
        lie = weights == (1.,)
        if not lie and not (weights == (.5, .5) and directions[0] == -directions[1]):
            raise ValueError("requires one Lie ramp or two opposing Strang half ramps")
        terms = self.terms[::directions[0]]
        tail = np.zeros_like(self.H)
        C = 0.
        for a in reversed(terms):
            q = bracket(tail, a)
            C += norm(q) / 2 if lie else norm(bracket(tail, q)) / 12 + norm(bracket(a, q)) / 24
            tail += a
        return C

    def weighted_terms(self):
        weights = np.zeros(len(self.terms))
        for j, c in self.factors:
            weights[j] += abs(c)
        return [v * a for v, a in zip(weights, self.terms)]

    def childs_constant(self, coarse=False):
        """Childs et al., arXiv:1912.08854v3, Thms. 10-11, Appendix C.
        Sum norms of all nested physical words of length p+1, pruning zeros.
        The coarse version counts assignments to s sweeps and bounds all
        multinomials by p!, giving 2*s^(p+1)/(p+1) for |c|<=1. The weighted
        version expands conjugations at each occurrence and drops ordering and
        factorial restrictions: each letter j contributes its total absolute
        weight v_j. Integration gives 1/(p+1). Complexity O(m^(p+1)).
        Weighted always dominates coarse on their common domain."""
        p = self.p
        ops = self.terms if coarse else self.weighted_terms()
        def words(op, left):
            if not np.any(op):
                return 0.
            if left == 0:
                return norm(op)
            return sum(words(bracket(a, op), left - 1) for a in ops)
        alpha = sum(words(a, p) for a in ops)
        if coarse and any(abs(c) > 1 for c, d in self.ramps):
            raise ValueError("coarse sweep formula requires |c| <= 1")
        return alpha * (2 * len(self.ramps)**(p + 1) if coarse else 1) / (p + 1)

    def sampled_childs(self, N, alpha, rng):
        """Draw letters with probability proportional to v_j ||H_j||.
        Normalizing each nested word by 2^p prod ||H_j|| makes its norm
        in [0,1], with expectation equal to the weighted Childs coefficient
        up to the known prefactor. One-sided Hoeffding supplies the upper
        margin sqrt(log(1/alpha)/(2N)). Draw once per formula, not once per r.
        Allocate alpha across multiple comparisons. A confidence upper,
        never a deterministic certificate. doi:10.1080/01621459.1963.10500830."""
        p = self.p
        N = positive(N)
        if not 0 < alpha < 1:
            raise ValueError("require 0 < alpha < 1")
        ops = self.weighted_terms()
        weights = np.array([norm(a) for a in ops])
        G = sum(weights)
        if G == 0:
            return 0.
        normalized = [a / b if b else a for a, b in zip(ops, weights)]
        total = 0.
        for _ in range(N):
            root, *rest = rng.choice(len(ops), size=p + 1, p=weights / G)
            op = normalized[root]
            for j in rest:
                op = bracket(normalized[j], op) / 2
            total += norm(op)
        return 2**p * G**(p + 1) / (p + 1) * min(1., total / N + sqrt(log(1 / alpha) / (2 * N)))

    def signed_defect_constants(self):
        """Expand suffix conjugations in iS' S* in nondecreasing index order.
        Keep the degree-p coefficient as a signed operator sum until the norm.
        For the next degree take absolute norms of all ordered remainders;
        unitary conjugations have norm one. Integrate the two terms to get
        A|h|^(p+1)+B|h|^(p+2). Repeating a generator n times supplies 1/n!.
        Report Eqs. 20-21, derived from Childs et al., Thm. 10. Classical
        cost grows rapidly with depth; it can beat or lose to the pivot bound."""
        p = self.p
        leading = np.zeros_like(self.H)
        remainder = 0.
        def visit(op, start, degree, previous, multiplicity):
            nonlocal leading, remainder
            if degree == p:
                leading += op
            if degree == p + 1:
                remainder += norm(op)
                return
            for j in range(start, len(self.B)):
                n = multiplicity + 1 if j == previous else 1
                child = bracket(self.B[j], op) / n
                if np.any(child):
                    visit(child, j, degree + 1, j, n)
        for k, b in enumerate(self.B):
            visit(b, k + 1, 0, -1, 0)
        return norm(leading) / (p + 1), remainder / (p + 2)

    def coefficients(self, q):
        """All coefficients of S-U through q, including order defects of rounded ramps."""
        q = positive(q)
        if q in self._series:
            return self._series[q]
        exact = [self.I]
        for k in range(1, q + 1):
            exact.append((-1j * self.H) @ exact[-1] / k)
        coeff = [self.I] + [np.zeros_like(self.H) for _ in range(q)]
        for b in self.B:
            updated = [a.copy() for a in coeff]
            for n in range(q):
                a = coeff[n]
                for k in range(1, q - n + 1):
                    a = (-1j * b) @ a / k
                    updated[n + k] += a
            coeff = updated
        self._series[q] = tuple(a - u for a, u in zip(coeff, exact))
        return self._series[q]

    def taylor_data(self, h, q):
        """Multiply the actual signed Taylor series in chronological order and
        subtract exp(-ihH). The derivative of the product of order n is
        bounded by L^n by Leibniz, the multinomial theorem and unitarity,
        and the exact derivative by M^n. Taylor's integral remainder gives
        the scalar radius below at all real h, including negative ramps.
        All low-order defects of stored weights are retained."""
        poly = np.zeros_like(self.H)
        for a in reversed(self.coefficients(q)):
            poly = h * poly + a
        n = q + 1
        radius = ((abs(h) * self.L)**n + (abs(h) * self.M)**n) / factorial(n)
        return poly, radius

    def taylor(self, T, r, q=12, transport=False):
        """Telescoping gives r times the local upper. In the transported
        version replace S powers in the telescope by U powers; accumulated
        replacement costs at most binom(r,2)b^2, b a local upper. Transport
        P by U^k before summing; the unknown polynomial tail costs rR.
        Triangle and reverse triangle give a two-sided global interval
        (report Eqs. 22-27). A local lower endpoint times r is invalid."""
        h = T / positive(r)
        P, R = self.taylor_data(h, q)
        b = min(2., norm(P) + R)
        if not transport:
            return min(2., r * b)
        U = expm(-1j * h * self.H)
        W = np.zeros_like(self.H)
        for _ in range(r):
            W += P
            P = U.conj().T @ P @ U
        F = r * R + (r * (r - 1) / 2) * b * b
        mid = norm(W)
        return max(0., mid - F), min(2., r * b, mid + F)

    def defect(self, T, r, cells=16):
        """D=iS' S* - H sums signed suffix-transported generators minus H.
        Integrating (U* S)' gives a local upper integral of ||D||.
        The derivative of each transported B is a sum of commutators,
        so Lip(D)<=2 sum_(j<k)||B_j||||B_k||. On a midpoint cell the
        integrated distance to the midpoint is width^2/4. Add that
        allowance, then telescope. Related defect estimators: Auzinger,
        Koch & Thalhammer, doi:10.1007/s11075-014-9935-8. The allowance
        is essential; quadrature alone is only an approximation."""
        h = T / positive(r)
        cells = positive(cells)
        allowance = 0.
        prefix = 0.
        for b in self.B:
            allowance += 2 * prefix * norm(b)
            prefix += norm(b)
        total = 0.
        for i in range(cells):
            x = h * (i + .5) / cells
            suffix = self.I
            D = -self.H.copy()
            for b in reversed(self.B):
                D += suffix @ b @ suffix.conj().T
                suffix = suffix @ expm(-1j * x * b)
            total += norm(D)
        return min(2., r * (abs(h) * total + allowance * h * h / 4) / cells)

    def reference_interval(self, T, r, q=12):
        """Compare two circuits at the same T. Triangle and reverse triangle
        bound the coarse error by the circuit gap plus/minus an upper on
        the finer error. Uses signed Taylor for that upper, no convergence
        assumption. Direct norm calculation limits accessible sizes."""
        positive(r)
        gap = norm(self.circuit(T, r) - self.circuit(T, 2 * r))
        radius = self.taylor(T, 2 * r, q)
        return max(0., gap - radius), min(2., gap + radius)

    def lie_bounds(self, T, r):
        """Layden, arXiv:2107.08032 Eqs. 5-14; Hahn et al., arXiv:2410.03059
        Eq. 4. Lie and Strang are conjugate by a half-step, so interior ends
        cancel. Add the boundary upper to the global Strang upper (Layden).
        For Hahn subtract the Strang upper from a boundary lower. Expanding
        the boundary once gives the positive commutator and a curvature
        allowance; require h||A||<=2 for its prefactor. Zero is always a
        valid lower. Both apply to two exact blocks in the specified order."""
        if len(self.terms) != 2 or len(self.ramps) != 1 or self.ramps[0][0] != 1 or T < 0:
            raise ValueError("requires two terms, one unit Lie ramp and T >= 0")
        h = T / positive(r)
        B, A = self.terms[::self.ramps[0][1]]  # B acts first
        q = bracket(A, B)
        x, y = norm(bracket(A, q)), norm(bracket(B, q))
        c3 = min(x, y) / 12 + max(x, y) / 24
        upper = min(2., T * h * norm(q) / 2, h * min(norm(A), norm(B)) + T * h * h * c3)
        lower = 0.
        if h * norm(A) <= 2:
            lower = max(0., T * h / 2 * (1 - h * norm(A) / 2) * (norm(q) - T * norm(bracket(self.H, q)) / 2)
                        - T * h * h * (x / 24 + y / 12))
        return lower, upper

    def state_constant(self, phi, E):
        """Burgarth et al., arXiv:2312.08044, piecewise evolution argument.
        After sharing the eigenvalue across factors, build the degree-p
        vector polynomial along each stage. The residual is the generator
        times its highest coefficient. Integrate its norm and telescope on
        an exact eigenvector. Cauchy-Schwarz bounds the integral by the RMS;
        Gauss with p+1 nodes integrates its squared degree-2p norm exactly
        in real arithmetic. Requires an exact normalized eigenstate promise.
        Endpoint residuals from stored coefficients are added by the selector."""
        p = self.p
        phi = np.asarray(phi, dtype=complex)
        if phi.shape != (len(self.H),) or not np.isclose(norm(phi), 1) or not np.allclose(self.H @ phi, E * phi):
            raise ValueError("expected normalized eigenpair of H")
        v = [phi] + [np.zeros_like(phi) for _ in range(p)]
        C = 0.
        nodes, weights = np.polynomial.legendre.leggauss(p + 1)
        for b in self.B:
            G = b - (E / len(self.B)) * self.I
            out = [a.copy() for a in v]
            w = []
            for j in range(p + 1):
                a = v[j]
                for k in range(1, p - j + 1):
                    a = G @ a / k
                    out[j + k] += a
                w.append(G @ a)  # x power p-j
            w.reverse()
            # Positive quadrature exact for the squared norm (degree <= 2p).
            integral = 0.
            for z, weight in zip(nodes, weights):
                a = np.zeros_like(phi)
                for vcoef in reversed(w):
                    a = ((1 + z) / 2) * a + vcoef
                integral += weight * norm(a)**2 / 2
            C += sqrt(integral)
            v = out
        return C

    def lie_cut(self, T, r, cut):
        """Apply Layden to a contiguous two-block cut of an ordinary Lie
        ramp. Replacing the exact blocks by the actual internal Lie products
        costs at most r times the two local Childs bounds by telescoping.
        Changing a cut changes only the estimate, never the circuit."""
        if len(self.ramps) != 1 or self.ramps[0][0] != 1 or not 0 < cut < len(self.terms):
            raise ValueError("requires one unit Lie ramp and an interior cut")
        h = abs(T) / positive(r)
        terms = self.terms[::self.ramps[0][1]]
        groups = [terms[:cut], terms[cut:]]
        lie = [(1, 1)]
        blocks = Simulation([sum(group) for group in groups], lie)
        allowance = sum(Simulation(group, lie).childs_special() for group in groups)
        return min(2., blocks.lie_bounds(abs(T), r)[1] + r * h * h * allowance)

    def hahn_state(self, T, r, phi, E, chi, F, g=0.):
        """Hahn et al., arXiv:2410.03059 Eq. 3. Project the endpoint
        commutator on an eigenstate chi at a different energy. The phase
        difference gives 2|sin((E-F)T/2)|. Subtract curvature and Strang
        allowances. This one component lower-bounds the norm on phi and
        also the operator norm. Zero may reflect a vanishing transition."""
        self.lie_bounds(T, r)  # enforce the same circuit and time restrictions
        phi, chi = np.asarray(phi), np.asarray(chi)
        for v, e in ((phi, E), (chi, F)):
            if v.shape != (len(self.H),) or not np.isclose(norm(v), 1) or not np.allclose(self.H @ v, e * v):
                raise ValueError("expected normalized eigenstates of H")
        if E == F:
            raise ValueError("distinct energies required")
        B, A = self.terms[::self.ramps[0][1]]
        q = bracket(A, B)
        D = norm(bracket(A, q)) / 24 + norm(bracket(B, q)) / 12
        h = T / r
        shift = A - g * self.I
        boundary = h * abs(np.vdot(chi, A @ phi)) - h * h * norm(shift @ (shift @ phi)) / 4
        return max(0., abs(np.sin((E - F) * T / 2)) * boundary - T * h * h * D)

    def doubling_estimate(self, T, r, combine=False):
        """Richardson estimate for the finer count 2r. If the leading
        global operator discrepancy is G/r^p, the fine/coarse difference
        is (2^p-1) times the finer error to leading order. Pre-asymptotic
        behavior, cancellation or violated order assumptions can invalidate it."""
        positive(r)
        coarse = self.implemented_circuit(T, r, combine)
        fine = self.implemented_circuit(T, 2 * r, combine)
        return norm(coarse - fine) / (2**self.p - 1)

    def state_special(self, T, r, phi, E, g=0.):
        """Burgarth et al., arXiv:2312.08044, Theorems 1 and 5.
        Shift A and B so the target eigenstate is stationary. In Lie the
        linear terms cancel; bound each second derivative on the vector.
        For Strang integrate the three cubic residuals in circuit order.
        Multiply by r since exact steps change only the phase of phi."""
        if len(self.terms) != 2:
            raise ValueError("requires exactly two terms")
        self.childs_special()  # check the ramp pattern
        phi = np.asarray(phi)
        if phi.shape != (len(self.H),) or not np.isclose(norm(phi), 1) or not np.allclose(self.H @ phi, E * phi):
            raise ValueError("expected a normalized eigenstate of H")
        a, b = self.terms[::self.ramps[0][1]]
        A, B = a - g * self.I, b - (E - g) * self.I
        va, vb = A @ (A @ phi), B @ (B @ phi)
        h = abs(T) / positive(r)
        if len(self.ramps) == 1:
            return min(2., abs(T) * h * (norm(va) + norm(vb)) / 2)
        C = norm(A @ va) / 24 + norm(B @ va) / 8 + norm(B @ vb) / 12
        return min(2., abs(T) * h * h * C)


    def leading_local_estimate(self, h):
        """First nonzero signed Taylor term for an ideal order-p step.
        Multiplying by r predicts a global scale; it discards the remainder
        and any coherent cancellation among repeated steps. Heuristic."""
        n = self.p + 1
        return abs(h)**n * norm(self.coefficients(n)[n])
