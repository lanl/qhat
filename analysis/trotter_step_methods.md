# Choosing a Trotter step count

A ramp visits each Hamiltonian term once with a common coefficient. The first ramp visits the terms in input order and each subsequent ramp reverses direction. One step applies the entire list of ramps at time `time / steps`. Here `time` means total physical evolution time divided by ℏ. The target is the exponential of the sum of the terms. The default error metric is the spectral norm of the difference between the two unitaries, including relative global phase. The budget applies to Trotterization alone.

```python
from qhat.analysis.trotter_steps import analyze_trotter_steps, estimate_trotter_steps

r = estimate_trotter_steps(H, 1e-4, "eighth order", time=4.0)
report = analyze_trotter_steps(H, 1e-4, "eighth order", time=4.0, method="pair")
print(report.steps, report.ramps, report.kind, report.arithmetic)
print(float(report.total_error_endpoint))
```

Pass a QHAT Hamiltonian, an already ordered sequence of QHAT terms, or Hermitian matrices of a common dimension. The Python API preserves this order. If the circuit uses a particular term ordering, pass the result of `reorder_terms`. QHAT's encoding entry point does this internally. QHAT applies a separate identity term once at full time, so the selector factors out its phase. In the matrix API each supplied matrix remains a term. An invariant sector gives an error statement only on that sector.

In a QHAT Python configuration, for example,

```python
unitary.encode_ramped_trotter(
    trotter_order="eighth order", energy_error=0.001,
    ordering_method="magnitude_ascending",
    trotter_estimator="auto", trotter_estimator_options={"max_steps": 10000},
)
```

The standalone API takes a dimensionless error budget. The configuration takes an **energy tolerance**. At total time divided by ℏ equal to τ, a permitted eigenphase displacement of θ = |τ| ΔE radians corresponds to a chord of length 2 sin(min(θ,π)/2). QHAT rounds the budget conversion down. Its energy-window and phase-estimation machinery still handles branch identification and measurement. A manually supplied count takes precedence. The old low-order selection behavior is described in the [analysis README](README.md).

## How to interpret a count

| `kind` | Meaning of `steps` | Meaning of `total_error_endpoint` |
|---|---|---|
| `upper` | Sufficient under the method's hypotheses in exact arithmetic | Upper bound evaluated at the returned integer |
| `lower` | Necessary. Every smaller positive count has been ruled out. The returned count can still fail. | Lower bound at the first count that could pass, or `None` if all counts through `max_steps` were ruled out |
| `confidence-upper` | Sufficient with the stated one-sided sampling confidence in exact arithmetic | Upper confidence endpoint from the chosen sample |
| `approximation` | Estimated first passing count | Predicted or numerically measured error at that count |

A rigorous bound here uses an inclusive inequality. Equality with the budget passes. To determine whether an implementation also encloses **arithmetic error**, inspect `arithmetic`. The rational backends use exact fractions for the stored input numbers and take supplied norm upper bounds as hypotheses. The interval backends round outward, including exponentials and matrix products, for the supplied binary matrices. Other backends evaluate theorems or estimates in ordinary floating point. A floating-point evaluation close to the threshold may misclassify an integer. None of these covers uncertainty in physical input parameters, rotation synthesis, or floating-point angles in a downstream gate compiler.

For a local upper bound b(h), telescoping the difference of the r-fold products gives a global upper bound r b(h) by unitarity. An upper bound C|h|^(p+1) gives C|τ|^(p+1)/r^p. A local lower bound cannot be multiplied by r because errors can cancel between steps. Even the *actual* total error need not decrease at every integer. Bisection is used only for monotone curves. Other methods test successive counts starting at one. A successful result always records the endpoint evaluated at the chosen count, which can be substantially below the requested budget.

## Choosing a method

* For a large Pauli Hamiltonian, start with `auto`. It takes the smaller of `norm` and `pair` at each count. If quadratic work in the number of terms is unaffordable, use `norm` alone. When many terms commute, `pair` can repay its preprocessing cost. For Lie or Strang also try `pauli_childs` if its pair or triple visits are affordable.
* For small matrices try `signed_taylor` or `taylor_majorant`. The former retains signs between powers and is at least as tight at a fixed count in exact arithmetic. The latter supports logarithmic step-count search. Use `reference` to exploit cancellation across steps. Use `interval` and `interval_lower` when the decision must include rounding errors. Agreement of the necessary and sufficient counts proves the minimum.
* `childs_weighted` dominates `childs_coarse` for the same dense decomposition and degree on their shared domain. The coarse bound is included to reproduce the sweep-count relaxation. The Pauli dynamic program evaluates the unmerged weighted sum without matrices; exactly merging adjacent factors can make the dense weighted variant tighter. `nested` dominates `grouped_pair` for the same pivot and factors but can enumerate a prohibitive number of paths.
* Compare `report.ramps` across formulas on the same ordered Hamiltonian and budget. It counts steps times ramps per step before merging. It measures visits to the full term list. Different gate costs per term, turn fusion, controls and synthesis require QHAT's circuit resource analysis.
* A known eigenstate or a fixed occupation sector can admit a smaller count. State and sector methods require their respective data through the Python API. Upper bounds restricted to one state or sector do not establish the operator-norm guarantee used by general QPE. Lower bounds are diagnostics and are rejected by the integer-only construction API.

### Matrix-free methods

| Method | Classification and arithmetic | Calculation and applicable formulas |
|---|---|---|
| `norm` | Strict upper, rational | Taylor through the requested expansion depth, bounding the next derivative by the sum of term norms. All ramps, O(m) physical term work. |
| `pair` | Strict upper, rational | Use a commutator with the signed sum of preceding terms and bound the remaining brackets by norm products. All ramps. O(m²) pair queries and O(Kp) scalar operations after the ramp-only expansion, for K visits per step. |
| `auto` | Strict upper, rational | Minimum of the preceding two, both for the actual stored weights. The candidate formulas compared when none is supplied in a configuration are Lie and Strang. |
| `pauli_childs` | Strict upper, rational | Childs Lie/Strang tail formulas with exact signed Pauli commutators and a coefficient 1-norm upper bound after grouping identical Pauli strings. |
| `pauli_weighted` | Strict upper, rational | All ramps. Group physical nested commutator words by their final Pauli mask. Each additional commutator vanishes or doubles the weight and updates two masks by XOR. Cost depends on reachable masks and can be exponential. |
| `pauli_sampled` | Confidence upper, floating point | Estimate the survival probability of physical Pauli words, then add a one-sided Hoeffding margin. All ramps. |

For QHAT terms, `spectral_norm()` supplies the norm and registered pair commutation tests can prove a zero bracket. On this checkout a single Pauli term's spectral norm is exactly the absolute value of its coefficient. For a new term type whose norm calculation has rounding uncertainty, pass enclosing `norm_bounds`. For dense inputs the scalar backend uses an enclosing row sum. `pair_norm(i,j)` can supply a sharper enclosing commutator norm. Indices follow the retained input order after QHAT identity terms are stripped. The fallback 2‖Hᵢ‖‖Hⱼ‖ follows by bounding the two products in the commutator. An undersized callback result invalidates the certificate.

### Dense methods

Unless explicitly marked interval, each deterministic upper or lower below is a strict mathematical inequality **evaluated numerically**.

| Method(s) | Classification | Calculation and restrictions |
|---|---|---|
| `childs` | Upper | Specialized first- and second-order formulas with signed tail sums before taking spectral norms. Arbitrary number of terms. |
| `childs_weighted`, `childs_coarse` | Upper | Enumerate physical nested words. The former retains absolute factor weights; the latter uses the number of ramps and requires every coefficient magnitude ≤ 1. |
| `nested`, `grouped_pair` | Upper | Schubert–Mendl's pivot expansion, or the cheaper relaxation using eigenvalue widths for the outer brackets. All ramps. `pivot` is a zero-based index in the internally expanded factor list after exactly representable neighboring factors are merged. |
| `signed_defect` | Upper | Sum the signed leading nested brackets before taking the norm, then bound the next-degree integral remainder. All ramps. |
| `signed_taylor`, `taylor_majorant` | Upper | Absolute derivative remainder plus a signed matrix polynomial, or a sum of norms of its coefficients. All ramps. |
| `transport`, `transport_lower` | Upper, lower | Rotate the signed error polynomial by successive exact steps; bound the truncation and the replacement of approximate powers by exact powers. Sum includes cancellations. |
| `reference`, `reference_lower` | Upper, lower | Compare r and 2r steps and add/subtract a Taylor certificate for the 2r circuit. All ramps. |
| `interval`, `interval_lower` | Strict upper, strict lower; outward interval | Enclose the full products and exact target with directed-rounding arithmetic. Bound the spectral norm above by Frobenius norm and below by the largest column norm. |
| `defect` | Upper | Midpoint integration of the signed differential defect plus a proved Lipschitz allowance per cell. All ramps. |
| `layden`, `layden_cut` | Upper | Two-block Lie/Strang conjugacy reduces accumulation to a boundary and a cubic term. The cut variant splits an arbitrary Lie term list at `cut` and charges both groups' internal Lie errors. |
| `hahn`, `hahn_state` | Lower | Global two-term Lie bounds for nonnegative time. The state version needs two exact normalized eigenstates at distinct energies. A zero endpoint rules out nothing. |
| `burgarth_two`, `burgarth` | Upper on one promised eigenstate | Two-term Lie/Strang constants, or a polynomial along the actual factors with integrated residual for any ramps and term count. Pass `eigenpair=(vector, energy)` of the nonidentity sum. Numerical eigenpair checks are a sanity check; the theorem requires the exact promise. |
| `sampled` | Confidence upper | Importance-sample normalized nested physical words; each word norm lies in [0,1]. The one-sided failure probability is separate from the quantum error budget. |
| `leading`, `doubling` | Approximation | Leading local Taylor coefficient times r, or a Richardson estimate comparing r and 2r assuming leading global error proportional to r^(-p). Both can underestimate the error. |
| `direct` | Numerical benchmark | Build the fixed-time circuit including coefficient fusion, subtract the target exponential, and take the largest singular value. |

### Number-conserving quadratic fermionic circuits

Supply one Hermitian **one-particle matrix per term** and `particles=η`. Each implemented generator must be of the form Σ Gᵤᵥ a†ᵤ aᵥ. Passing a qubit Hamiltonian to these methods raises an error. Scalar phases common to the circuit and target can be removed. These methods support arbitrary ramps and term counts.

| Method | Classification | Calculation |
|---|---|---|
| `quadratic_direct` | Numerical benchmark | Exact sector formula evaluated with floating-point one-particle eigenphases. A meet-in-the-middle search maximizes the occupied phase chord including phase wrapping. |
| `quadratic_lift` | Upper, floating point | Multiply the one-particle operator distance by η and cap at 2. |
| `quadratic_interval` | Strict upper, outward interval | Lift a certified one-particle upper endpoint by η. |

## Degree 22 and stored coefficients

`taylor_degree=22` means that the signed Taylor polynomial includes powers zero through 22; it is independent of the order of the chosen formula. Let Dₙ be the coefficient of hⁿ in the one-step product minus the exact exponential, L the sum of the norms of the weighted factors, and M = ‖H‖. Unitarity and the multinomial derivative rule give the one-step bound

```text
||Σ(n=0..22) h^n D_n|| + |h|^23 (L^23 + M^23)/23!.
```

The signed product coefficient calculation multiplies the actual factor series one at a time. Multiplying this bound by r gives `signed_taylor`. The propagated polynomial also supplies `transport` and the finer comparison in `reference`. Vary the degree to balance classical work, remainder size and floating-point conditioning. The interval backend uses the same degree setting for each individual scaled exponential and propagates its remainder separately.

`expansion_degree` sets the depth for the norm and commutator methods and the nominal order in the two asymptotic heuristics. Named methods use the corresponding QHAT order; a custom list defaults to depth 4, except for the recognized Lie and Strang lists. The ramp-only residual calculation supports depths 1–12. A named recursion above 12 defaults to analysis depth 12. Smaller depths remain rigorous for upper bounds because all lower-degree Taylor discrepancies are included; they can give looser bounds. Cost of calculating all noncommuting ramp-series words grows exponentially with depth, independently of the Hamiltonian term count. A formula label alone never justifies dropping a coefficient. In particular the estimators work with either version of the separately patched `opt4` coefficients.

`samples`, `failure_probability` and `seed` control sampling. A single sample is reused for all step counts for a given formula. The configuration selector divides the failure probability between its candidates when automatically comparing Lie and Strang. If choosing the best among several random trials or formulas, allocate the overall failure probability across them (a union bound suffices). `cells` controls midpoint integration. `interval_digits` controls interval precision. `max_dimension` defaults to 256 before constructing dense QHAT matrices. Nested expansion can still be expensive at small matrix dimension. For nonmonotone scans the default `max_steps` is 10,000; monotone searches default to 2^63−1. An exhausted upper search reports failure of the chosen bound within that range. It does not establish that the circuit is infeasible.

## Worked comparison at eighth order

Take H = X + Z on one qubit, in that order, τ = 4, budget 0.0001, standard turn fusion, and QHAT's 34-ramp Morales formula. One step gives error 1.36773. The counts below use identical terms, order, formula and budget. Endpoints are the predictions evaluated at the selected integer.

| Method | Steps | Ramps | Predicted upper endpoint | Directly measured error |
|---|---:|---:|---:|---:|
| `norm` | 44 | 1,496 | 9.45e−5 | ≈ 6e−14 |
| `pair` or `auto` | 33 | 1,122 | 8.82e−5 | ≈ 5e−13 |
| `pauli_weighted` | 233 | 7,922 | 9.86e−5 | ≈ 1e−13 |
| `signed_taylor` | 6 | 204 | 3.48e−5 | 4.77e−7 |
| `reference` | 4 | 136 | 1.61e−5 | 1.58e−5 |
| `interval` | 4 | 136 | 2.23e−5 | 1.58e−5 |

`interval_lower` rules out 1, 2 and 3; together the two interval runs prove that four steps are necessary and sufficient for these data. The direct values near 1e−13 are sensitive to floating-point roundoff and serve only as scale indicators. To reproduce,

```python
from qhat.common.terms.single_pauli_term import SinglePauliTerm
from qhat.analysis.trotter_steps import analyze_trotter_steps, trotter_error_at_steps

terms = [SinglePauliTerm("X", 1), SinglePauliTerm("Z", 1)]
for method in ("norm", "pair", "auto", "pauli_weighted", "signed_taylor",
               "reference", "interval", "interval_lower", "direct"):
    s = analyze_trotter_steps(terms, 1e-4, 8, time=4, method=method)
    measured = trotter_error_at_steps(terms, 8, s.steps, time=4, method="direct")
    print(method, s.steps, s.ramps, float(s.total_error_endpoint), measured)
```

## Derivations and papers

The docstrings in `_trotter_ramps.py` derive the stored-weight correction, pair relaxation and fusion allowance. The docstrings in `_trotter_dense.py` work through the pivot sums, signed defect, Taylor, transport, quadrature, boundary and eigenstate formulas. The Pauli calculation, interval enclosure and fixed-particle spectral reduction have dedicated modules. The original papers and the extensions implemented here are distinguished below.

* Childs, Su, Tran, Wiebe and Zhu. The Lie/Strang bounds use Propositions 15–16. The high-order weighted and coarse relaxations specialize the conjugation expansion with explicit constants. [A Theory of Trotter Error, extended arXiv version](https://arxiv.org/abs/1912.08854v3).
* Schubert and Mendl. The pivot formula follows Theorem 1. The pair relaxation bounds all outer commutators by their widths. [Trotter error with commutator scaling for the Fermi-Hubbard model](https://arxiv.org/abs/2306.10603).
* Layden. The two-block bound uses the global boundary conjugation. Charging internal errors of a contiguous cut is an extension to the ordered Lie list. [First-Order Trotter Error from a Second-Order Perspective](https://arxiv.org/abs/2107.08032).
* Burgarth, Facchi, Hahn, Johnsson and Yuasa. The two-term formulas use their eigenstate bounds. The general implementation uses their piecewise evolution construction, a polynomial residual, and an explicitly bounded integral for the finite matrices. [Strong Error Bounds for Trotter and Strang Splittings](https://arxiv.org/abs/2312.08044).
* Hahn, Hartung, Burgarth, Facchi and Yuasa. The two-term global lower bounds use equations (3)–(4), with the chronological order converted to their written matrix product. [Lower Bounds for the Trotter Error](https://arxiv.org/abs/2410.03059).
* Auzinger and coauthors develop defect estimators. The certified midpoint quadrature here uses its own Lipschitz remainder. [Defect-based local error estimators](https://doi.org/10.1007/s11075-014-9935-8).
* McArdle, Campbell and Su explain fixed-particle norms for quadratic operators. The finite-time sector methods here apply the exterior-power representation of the one-particle unitary. [Exploiting fermion number in factorized decompositions](https://arxiv.org/abs/2107.07238).
* Hoeffding gives the finite-sample tail inequality used to turn sampled word norms into a one-sided confidence bound. [Probability inequalities for sums of bounded random variables](https://doi.org/10.1080/01621459.1963.10500830).
