# QHAT Common Software Modules

Modules available in this directory are used throughout QHAT. They are generally not intended to
be used directly by users.

## Pauli String and Time Evolution

### Representation-Independent Pauli Strings

`pauli_string.py` provides an immutable, hashable `PauliString` value type. Construct a value from
either a dense string or a sparse mapping, then request the representation needed by the caller:

```python
from qhat.common.pauli_string import PauliString

dense = PauliString.from_dense("IIXYIZ")
sparse = PauliString.from_sparse({2: "X", 3: "Y", 5: "Z"}, num_qubits=6)

assert dense == sparse
assert dense.to_dense() == "IIXYIZ"
assert dense.to_sparse() == ((2, "X"), (3, "Y"), (5, "Z"))
assert dense.to_sparse_dict() == {2: "X", 3: "Y", 5: "Z"}
```

Coefficients remain separate so `PauliString` values can be used as Hamiltonian dictionary keys.

### Core Evolution Modules

- **`pauli_string_evolution.py`**: Implements time evolution under a single Pauli string Hamiltonian:
  `U = exp(-i * coefficient * PauliString * t / ℏ)`. Used as a building block for Trotterization.
  - Provides both unitary matrix generation and resource estimation
  - Compatible with pyLIQTR and Qualtran
  - Comprehensively tested

- **`commuting_pauli_string_evolution.py`**: Implements exact time evolution under a sum of
  commuting Pauli string Hamiltonians. Since the terms commute, the evolution can be exactly
  decomposed into a product of individual evolutions:
  `exp(-i * (c₁P₁ + c₂P₂ + ...) * t / ℏ) = exp(-i * c₁P₁ * t / ℏ) * exp(-i * c₂P₂ * t / ℏ) * ...`
  - Validates that all terms pairwise commute
  - Comprehensively tested

- **`dense_pauli_exp.py`**: Lower-level implementation using DensePauliString and
  DensePauliExponential. Provides helper functions for working with Cirq gates and Qualtran bloqs.
  - Used by the original Trotter implementation
  - Contains utility functions for register manipulation
  - ⚠️ **Minimal test coverage** (only example scripts, not proper unit tests)

## Trotterization

### Modern Implementation (Recommended)

- **`trotter_flattened.py`**: Flattened QHAT implementation of Trotterization with ramped coefficients.
  Supports first through eighth-order methods. Features:
  - Flat expansion of all Trotter steps and ramps into a single sequence
  - Optional combining of adjacent identical terms (reduces operation count, benefit varies by Hamiltonian)
  - Evolves each Hamiltonian term with the bloq from its `generate_evolution_operator` (see
    `terms/`), so the terms can be of different types
  - Requires every term to be Hermitian (`is_hermitian()`), so that each term's time evolution is
    unitary; it raises `ValueError` otherwise
  - **Comprehensively tested**
  - **Recommended for all use cases**

### Hamiltonian Terms

- **`terms/`**: The Hamiltonian term types (`BaseTerm` and its subclasses, such as
  `SinglePauliTerm`).  Each term reports `is_hermitian()`.  The methods that build a unitary or use
  real Pauli coefficients (`generate_evolution_operator`, `sign_controlled` and the temporary
  `to_pauli_strings` bridge) require a Hermitian term and raise `ValueError` otherwise.  See the
  `BaseTerm` docstring for how to add a term type.
  Each term also reports its spectral norm, midpoint and half-width (`spectral_norm()`,
  `spectral_midpoint()`, `spectral_half_width()`).  A term stores them when built unless its
  constructor is given `with_spectral_data=False`, in which case they are computed on demand.  The
  midpoint and half-width are undefined for a non-Hermitian term and raise `ValueError`.

### Original Implementation (Deprecated)

- **`trotter_original.py`**: ⚠️ **Deprecated; superseded by `trotter_flattened.py` and will be
  removed in a future release.** Original QHAT implementation with nested bloq structure
  (RampedTrotterizedUnitary → RampedTrotterStep → TrotterRamp). `build_ramped_trotterized_unitary`
  emits a `DeprecationWarning`. To migrate, import `build_ramped_trotterized_unitary` from
  `trotter_flattened` instead (same positional arguments; pass `combine_terms=False` to reproduce
  the original gate counts).

## Randomized Product Formulas (qDRIFT)

- **`qdrift.py`**: qDRIFT (Campbell 2019) randomized product-formula time evolution. Rather than
  applying every Hamiltonian term in a fixed sequence, samples one term at a time with probability
  proportional to its coefficient magnitude, and applies a fixed-angle rotation by that term.
  - `qdrift_lambda_and_probabilities()` / `qdrift_num_samples()`: standalone preprocessing and
    large-N sample-count estimation helpers (`N ≈ ceil(2·λ²·t²/ε)`)
  - `QDrift.from_error_budget()`: builds a sized instance directly from a target error budget,
    analogous to `Trotterization.from_method()`
  - The sampled circuit is fixed once at construction (given a `seed`) and cached, so repeated
    calls to `tensor_contract()` / `t_complexity()` on one instance are self-consistent
  - `_t_complexity_()` reports the cost of the one sampled realization held by the instance, not
    the expected cost averaged over the random distribution of qDRIFT circuits
  - Unlike `Trotterization`, does **not** implement `__pow__`: qDRIFT's error guarantee is about
    the average channel over *fresh* samples, so repeating one fixed realization is not equivalent
    to a fresh qDRIFT circuit for a longer time. Combining this encoding with phase estimation's
    `U^(2^i)` fast-forwarding has not been analyzed and is not supported.
  - Fully tested; see `common/tests/test_qdrift.py`
- **`rte.py`**: randomized Taylor expansion (RTE; Wan, Berta, Campbell 2022, and Gu et al., arXiv:2503.05647 App. A),
  the unbiased counterpart of qDRIFT. Each sub-step is sampled from an exact linear combination of unitaries: usually
  one Pauli rotation (the qDRIFT step, with angle `arctan(tau)`), rarely extra Pauli operators (Clifford) and a rotation
  by `arctan(tau/(n+1))`.
  - `RTE`: a Bloq holding one sampled circuit (fixed by `seed`), same interface style as `QDrift`. A single RTE circuit
    is **not** an approximation of the evolution: the *weighted* circuit `RTE.estimator_weight * U` has expectation
    exactly `exp(-iHt/hbar)`. The weight `B1**num_samples` is exposed but is not part of the (unitary) circuit.
  - `rte_tables()`: even orders, their sampling probabilities and `B1`; `rte_num_samples()`: sub-step count from the
    bound `B1 <= exp(tau^2)` for a target estimator weight; `RTE.from_weight_budget()`
  - `_t_complexity_()` counts the rotations of the held realization only (the extra Paulis are Clifford)
  - Fully tested, including the LCU identity by exhaustive enumeration and unbiasedness by Monte Carlo over seeds; see
    `common/tests/test_rte.py`
- **`rpe.py`**: robust phase estimation with single-ancilla Hadamard tests (Kimmel, Low, Yoder 2015; arXiv:2503.05647
  App. B), numpy only: `rpe` (Algorithm 1), `signal` (exact / qDRIFT / RTE circuit-averaged signals), `hadamard_phase`,
  `shots`, `run_rpe` (K independent runs with cost bookkeeping). Does not use Bloqs: it works on simulated measurement
  outcomes. Fully tested; see `common/tests/test_rpe.py`
- **`partial_randomization.py`**: partial randomization (arXiv:2503.05647, Eqs. 32-39): the L_D largest-|coefficient| terms
  are evolved deterministically (order 1 or 2) and the remaining terms are lumped into one randomized block per cycle,
  sampled with qDRIFT or with RTE. `L_D = 0` is pure qDRIFT / RTE; `L_D = L` (or `s = 0`) drops the tail and is pure
  Trotter. Notation: `r` = cycles (`num_cycles`), `s` = samples per cycle (`num_samples`).
  - `PartiallyRandomized`: a Bloq holding one sampled circuit (fixed by `seed`). With the RTE backend the weighted
    circuit `estimator_weight * U` has the exact expectation (no randomization bias); with qDRIFT the expectation is biased.
  - `pr_mean_unitary()` / `pr_estimator_stats()`: closed-form expectation, bias and variance of the M-shot linear
    (Hadamard-test) estimator, `error^2 = bias^2 + var / M`. Dense matrices: small systems and validation only.
  - `_t_complexity_()` counts the rotations of the held realization (`2 L_D + s` per cycle for order 2)
  - Fully tested, including the circuit against an independent dense construction and the closed-form mean against
    Monte Carlo over seeds; see `common/tests/test_partial_randomization.py`

## Hamiltonian Representations

- **`MixedFermionBosonOperator.py`**: Represents Hamiltonians with both fermionic and bosonic
  degrees of freedom.
  - Stores fermionic terms (one-body and two-body tensors)
  - Stores bosonic terms (number coefficient)
  - Stores fermion-boson interaction tensor
  - Tracks number of fermionic and bosonic states
  - Maps to qubit representations via transformation functions

## Boson Encoding

- **`bosons_binary.py`**: Binary encoding of bosonic creation and annihilation operators.
  - Maps bosons to qubits using binary representation
  - Provides `creation()` and `annihilation()` operators
  - Calculates required qubits per bosonic state based on maximum boson occupancy
  - Includes utility functions for Pauli string to matrix conversion

## Quantum Phase Estimation

- **`QPE_Kitaev.py`**: Implementation of Kitaev's "standard" quantum phase estimation algorithm.
  - Based on Kitaev's original algorithm from arXiv:quant-ph/9511026
  - Builds QPE algorithm using Hadamard gates, controlled unitaries, and inverse QFT
  - ⚠️ **Note:** May be superseded by Qualtran's TextbookQPE and other QPE implementations
  - Currently used for educational/exploratory purposes

## Utilities

- **`pauli_utils.py`**: Shared Pauli string utility functions used by both source and test code:
  - `validate_pauli_string()`: Validates Pauli string format (only I, X, Y, Z characters)
  - `get_pauli_matrix()`: Returns matrix representation of Pauli operators
  - `pauli_string_to_matrix()`: Converts Pauli string to full matrix
  - `analytical_evolution()`: Computes analytical time evolution for validation
  - Used across multiple modules to ensure consistent validation and testing

## Example/Development Files

These files are examples or development test scripts, not production code:

- **`tests/test_dps.py`**: Example/test script for DensePauliString and DensePauliExponential
- **`tests/test_trotter_resources.py`**: Example/test script for the flattened Trotter implementation

⚠️ **Note:** These are not proper unit tests: they run as part of the test suite but make no
assertions, so they only check that the code runs without raising an exception.

## Testing

Modules with comprehensive test coverage have corresponding test files:

```bash
# Run all tests
pytest common/tests/ -v

# Individual test suites
pytest common/tests/test_pauli_string_evolution.py -v
pytest common/tests/test_commuting_pauli_string_evolution.py -v
pytest common/tests/test_trotter_flattened.py -v
pytest common/tests/test_qdrift.py -v                                # 28 tests
pytest common/tests/test_rte.py -v                                   # 37 tests
pytest common/tests/test_rpe.py -v                                   # 33 tests
pytest common/tests/test_partial_randomization.py -v                 # 40 tests
```

## Module Status Summary

| Module | Test Coverage | Status |
|--------|---------------|--------|
| `pauli_string_evolution.py` | ✅ Comprehensive | Recommended |
| `commuting_pauli_string_evolution.py` | ✅ Comprehensive | Recommended |
| `trotter_flattened.py` | ✅ Comprehensive | Recommended |
| `qdrift.py` | ✅ 28 tests | Recommended |
| `rte.py` | ✅ 37 tests | Recommended |
| `rpe.py` | ✅ 33 tests | Recommended |
| `partial_randomization.py` | ✅ 40 tests | Recommended |
| `trotter_original.py` | ⚠️ Minimal | Deprecated |
| `dense_pauli_exp.py` | ⚠️ Minimal | Used by legacy code |
| `MixedFermionBosonOperator.py` | ⚠️ None | Production use |
| `bosons_binary.py` | ⚠️ None | Production use |
| `QPE_Kitaev.py` | ⚠️ None | Exploratory |
| `pauli_utils.py` | N/A | Utility |

## Documentation

For detailed documentation on Trotterization:
- Quick guide: [`../TROTTER_IMPLEMENTATION.md`](../TROTTER_IMPLEMENTATION.md)
- Comprehensive guide: [`TROTTERIZATION.md`](TROTTERIZATION.md)
