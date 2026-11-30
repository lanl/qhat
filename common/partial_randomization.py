"""
Partial randomization (PR): deterministic head, randomized tail (Gu et al., arXiv:2503.05647, Eqs. 32-39).

Sort the Pauli terms of H = sum_j a_j P_j by |a_j| (descending). The L_D largest ("head", H_D) are evolved
deterministically with an order-p product formula; the remaining terms ("tail", H_R) are lumped into one randomized
factor per cycle, sampled either with qDRIFT or with randomized Taylor expansion (RTE, `rte.py`).  One of r cycles
(dt = time / r) is

    p = 1:  prod_{j in H_D} exp(-i a_j P_j dt)   then   randomized block of H_R
    p = 2:  prod_{j in H_D} exp(-i a_j P_j dt/2) then   randomized block of H_R   then   the head half-steps reversed

and the block uses `num_samples` (= s) samples (qDRIFT) or sub-steps (RTE) of size tau = lambda_R dt / (hbar s),
lambda_R = sum_{j in H_R} |a_j|.  Special cases: L_D = 0 is pure qDRIFT / pure RTE; if the tail is empty (L_D = L) or
s = 0 the tail is *dropped* and the head is evolved with the plain order-p formula (p = 2 is then Strang splitting, the
last head term taking the full step), so L_D = L is pure Trotter.  Notation: r = cycles, s = samples per cycle.

* `PartiallyRandomized` is one sampled circuit (a Bloq, fixed by `seed`).  With the qDRIFT backend the circuit's
  expectation is *biased*; with the RTE backend the weighted circuit `estimator_weight * U` has the exact expectation
  S_split (the same product with the tail factor exp(-i dt H_R / hbar) taken exactly), so it has no randomization bias.
* `pr_mean_unitary` and `pr_estimator_stats` give those expectations and the bias / variance of the M-shot linear
  (Hadamard-test) estimator in closed form, using dense matrices: for validation and small systems only.

For the qDRIFT backend E[U] has the tail factor (cos tau I - i sin tau H')^s, H' = H_R / lambda_R, per cycle, from
E[exp(-i tau P~)] = cos tau I - i sin tau H'.  Error of the M-shot estimator (the linear amplitude error a Hadamard test
sees): E || (1/M) sum_k U_k psi - psi_exact ||^2 = bias^2 + var / M.
"""

from collections import Counter
from functools import cached_property
from math import ceil
from typing import Optional, Sequence, Tuple

import attrs
import numpy as np
from scipy.linalg import expm

from qualtran import Bloq, BloqBuilder, Signature, SoquetT
from qualtran.cirq_interop.t_complexity_protocol import TComplexity, t_complexity

from qhat.common.pauli_string_evolution import PauliStringEvolution
from qhat.common.pauli_utils import pauli_string_to_matrix, validate_pauli_string
from qhat.common.rte import add_rte_step, rte_tables, sample_rte_steps

BACKENDS = ("qdrift", "rte")


def split_by_weight(pauli_terms: Sequence[Tuple[str, float]], num_head: int):
    """Sort by |coefficient| descending (stable); head = the `num_head` largest terms, tail = the rest."""
    ordered = sorted(pauli_terms, key=lambda t: -abs(t[1]))
    return tuple(ordered[:num_head]), tuple(ordered[num_head:])


def _check_inputs(pauli_terms, num_head, num_cycles, num_samples, backend, order):
    if len(pauli_terms) == 0:
        raise ValueError("Must provide at least one Pauli term.")
    lengths = [len(ps) for ps, _ in pauli_terms]
    if len(set(lengths)) > 1:
        raise ValueError(f"All Pauli strings must have the same length. Got lengths: {lengths}")
    for pauli_string, _ in pauli_terms:
        validate_pauli_string(pauli_string)
    if not 0 <= num_head <= len(pauli_terms):
        raise ValueError(f"num_head must be in [0, {len(pauli_terms)}], got {num_head}")
    if num_cycles <= 0:
        raise ValueError(f"num_cycles must be positive, got {num_cycles}")
    if num_samples < 0:
        raise ValueError(f"num_samples must be non-negative, got {num_samples}")
    if backend not in BACKENDS:
        raise ValueError(f"backend must be one of {BACKENDS}, got {backend!r}")
    if order not in (1, 2):
        raise ValueError(f"order must be 1 or 2, got {order}")


def _head_schedule(num_head_terms: int, randomized: bool, order: int):
    """(pre, post): lists of (head index, fraction of dt) applied before / after the randomized block, in time order."""
    idx = list(range(num_head_terms))
    if order == 1:
        return [(i, 1.0) for i in idx], []
    if randomized:
        return [(i, 0.5) for i in idx], [(i, 0.5) for i in reversed(idx)]
    if not idx:
        return [], []
    return [(i, 0.5) for i in idx[:-1]] + [(idx[-1], 1.0)], [(i, 0.5) for i in reversed(idx[:-1])]


@attrs.frozen
class PartiallyRandomized(Bloq):
    """One sampled partially randomized circuit (see the module docstring).

    Attributes:
        pauli_terms: Sequence of (pauli_string, a_j) tuples defining the Hamiltonian.
        time: Total target evolution time.
        num_head: L_D, number of largest-|a_j| terms evolved deterministically (0 = pure randomized).
        num_cycles: r, number of outer cycles (dt = time / r).
        num_samples: s, samples (qDRIFT) or sub-steps (RTE) of the randomized block per cycle. 0 drops the tail.
        backend: 'qdrift' or 'rte'.
        order: 1 (Lie-Trotter head) or 2 (symmetric head).
        hbar: Reduced Planck constant (default 1.0).
        seed: Optional seed for the random sampling. `None` draws fresh entropy.

    Example:
        >>> pr = PartiallyRandomized(pauli_terms=(("ZI", 0.7), ("XX", 0.2), ("YY", -0.1)), time=1.0,
        ...                          num_head=1, num_cycles=4, num_samples=2, backend="rte", seed=0)
        >>> U = pr.tensor_contract()        # one sampled circuit; pr.estimator_weight * U is the unbiased estimator
    """

    pauli_terms: Tuple[Tuple[str, float], ...]
    time: float
    num_head: int
    num_cycles: int
    num_samples: int
    backend: str = "qdrift"
    order: int = 2
    hbar: float = 1.0
    seed: Optional[int] = None

    def __attrs_post_init__(self):
        _check_inputs(self.pauli_terms, self.num_head, self.num_cycles, self.num_samples, self.backend, self.order)
        if self.randomized and self.lambda_tail <= 0.0:
            raise ValueError("The tail has zero total weight; use num_samples=0 or a smaller num_head.")

    @cached_property
    def num_qubits(self) -> int:
        return len(self.pauli_terms[0][0])

    @cached_property
    def signature(self) -> Signature:
        from qualtran import Register, QBit, Side
        return Signature([Register('q', QBit(), shape=(self.num_qubits,), side=Side.THRU)])

    @cached_property
    def head(self) -> Tuple[Tuple[str, float], ...]:
        return split_by_weight(self.pauli_terms, self.num_head)[0]

    @cached_property
    def tail(self) -> Tuple[Tuple[str, float], ...]:
        return split_by_weight(self.pauli_terms, self.num_head)[1]

    @cached_property
    def randomized(self) -> bool:
        """False if the tail is dropped (empty tail or s = 0)."""
        return self.num_samples > 0 and len(self.tail) > 0

    @cached_property
    def lambda_tail(self) -> float:
        """lambda_R = sum of |a_j| over the tail."""
        return sum(abs(c) for _, c in self.tail)

    @cached_property
    def tail_probabilities(self) -> Tuple[float, ...]:
        return tuple(abs(c) / self.lambda_tail for _, c in self.tail)

    @cached_property
    def dt(self) -> float:
        return self.time / self.num_cycles

    @cached_property
    def tau(self) -> float:
        """Sample / sub-step size tau = lambda_R dt / (hbar s) of the randomized block."""
        return self.lambda_tail * self.dt / (self.hbar * self.num_samples) if self.randomized else 0.0

    @cached_property
    def _tables(self):
        return rte_tables(self.tau)

    @cached_property
    def estimator_weight(self) -> float:
        """B1**(s r) for the RTE backend (multiply the unit-norm circuit's outcome by this); 1 otherwise."""
        if self.backend == "rte" and self.randomized:
            return self._tables[2] ** (self.num_samples * self.num_cycles)
        return 1.0

    @cached_property
    def sampled_blocks(self) -> tuple:
        """The one random draw: per cycle, qDRIFT: the s tail indices; RTE: the s steps (n, l, extras)."""
        if not self.randomized:
            return tuple(() for _ in range(self.num_cycles))
        rng = np.random.default_rng(self.seed)
        probs = self.tail_probabilities
        if self.backend == "qdrift":
            return tuple(tuple(int(i) for i in rng.choice(len(self.tail), size=self.num_samples, p=probs))
                         for _ in range(self.num_cycles))
        ns, bn, _ = self._tables
        return tuple(sample_rte_steps(rng, ns, bn, probs, self.num_samples) for _ in range(self.num_cycles))

    @cached_property
    def _schedule(self):
        return _head_schedule(len(self.head), self.randomized, self.order)

    def _add_head(self, bb, register, schedule):
        for i, frac in schedule:
            pauli_string, coefficient = self.head[i]
            register = bb.add(PauliStringEvolution(pauli_string=pauli_string, coefficient=coefficient,
                                                   time=frac * self.dt, hbar=self.hbar), q=register)
        return register

    def build_composite_bloq(self, bb: BloqBuilder, **soqs: SoquetT) -> dict[str, SoquetT]:
        assert len(soqs) == 1, f"Expected 1 register, got {len(soqs)}"
        reg_name, register = list(soqs.items())[0]
        pre, post = self._schedule
        for block in self.sampled_blocks:
            register = self._add_head(bb, register, pre)
            if self.backend == "qdrift":
                for i in block:
                    pauli_string, coefficient = self.tail[i]
                    register = bb.add(PauliStringEvolution(
                        pauli_string=pauli_string, coefficient=1.0 if coefficient >= 0.0 else -1.0,
                        time=self.hbar * self.tau, hbar=self.hbar), q=register)
            else:
                for n, l, extras in block:
                    register = add_rte_step(bb, register, self.tail, self.tau, self.hbar, n, l, extras)
            register = self._add_head(bb, register, post)
        return {reg_name: register}

    def _t_complexity_(self) -> TComplexity:
        """Cost of this sampled realization: one rotation per head step and per block sample (RTE's extra Paulis
        are Clifford and are not counted)."""
        pre, post = self._schedule
        rotated = Counter()
        for i, _ in pre + post:
            rotated[self.head[i][0]] += self.num_cycles
        for block in self.sampled_blocks:
            for item in block:
                rotated[self.tail[item if self.backend == "qdrift" else item[1]][0]] += 1
        total = TComplexity()
        for pauli_string, count in rotated.items():
            total += count * t_complexity(PauliStringEvolution(pauli_string=pauli_string, coefficient=1.0,
                                                               time=1.0, hbar=1.0))
        return total

    def __str__(self) -> str:
        return (f"PartiallyRandomized({len(self.pauli_terms)} terms, L_D={self.num_head}, r={self.num_cycles}, "
                f"s={self.num_samples}, {self.backend}, p={self.order}, t={self.time}, seed={self.seed})")


# ----------------------------------------------------------------------------------------------------------------
# Closed-form expectations (dense; small systems and validation)
# ----------------------------------------------------------------------------------------------------------------

def _rotation(coefficient: float, angle: float, pauli: np.ndarray) -> np.ndarray:
    """exp(-i coefficient * angle * P) for a Pauli matrix P (P^2 = I)."""
    a = coefficient * angle
    return np.cos(a) * np.eye(pauli.shape[0]) - 1j * np.sin(a) * pauli


def pr_mean_unitary(pauli_terms: Sequence[Tuple[str, float]], time: float, num_head: int, num_cycles: int,
                    num_samples: int, backend: str = "qdrift", order: int = 2, hbar: float = 1.0) -> np.ndarray:
    """E[U_hat]: the expectation of one partially randomized circuit (qDRIFT) or of the weighted estimator
    B1^(s r) * U (RTE), as a dense matrix.

    qDRIFT: the tail factor per cycle is (cos tau I - i sin tau H')^s  (biased).
    RTE:    the tail factor per cycle is exp(-i dt H_R / hbar)         (exact: no randomization bias).
    """
    _check_inputs(pauli_terms, num_head, num_cycles, num_samples, backend, order)
    head, tail = split_by_weight(pauli_terms, num_head)
    dt = time / num_cycles
    d = 2 ** len(pauli_terms[0][0])
    randomized = num_samples > 0 and len(tail) > 0
    pre, post = _head_schedule(len(head), randomized, order)
    mats = {i: pauli_string_to_matrix(head[i][0]) for i in range(len(head))}

    def apply(schedule, U):
        for i, frac in schedule:
            U = _rotation(head[i][1], frac * dt / hbar, mats[i]) @ U
        return U

    middle = np.eye(d, dtype=complex)
    if randomized:
        lam = sum(abs(c) for _, c in tail)
        Hp = sum((np.sign(c) if c != 0 else 0.0) * (abs(c) / lam) * pauli_string_to_matrix(ps) for ps, c in tail)
        if backend == "rte":
            middle = expm(-1j * lam * dt / hbar * Hp)
        else:
            tau = lam * dt / (hbar * num_samples)
            middle = np.linalg.matrix_power(np.cos(tau) * np.eye(d) - 1j * np.sin(tau) * Hp, num_samples)
    cycle = apply(post, middle @ apply(pre, np.eye(d, dtype=complex)))
    return np.linalg.matrix_power(cycle, num_cycles)


def pr_estimator_stats(pauli_terms: Sequence[Tuple[str, float]], time: float, num_head: int, num_cycles: int,
                       num_samples: int, psi: np.ndarray, backend: str = "qdrift", order: int = 2,
                       hbar: float = 1.0, psi_exact: Optional[np.ndarray] = None) -> dict:
    """Bias and variance of the M-shot linear estimator (1/M) sum_k U_hat_k psi for the state psi.

    Returns dict(bias, var, weight, mean_state): bias = ||E[U_hat] psi - psi_exact||, weight = B1^(s r) (RTE) or 1,
    var = weight^2 - ||E[U_hat] psi||^2 (every sampled circuit has ||U_hat psi|| = weight), so the expected squared
    error of the M-shot average is bias^2 + var / M.  psi_exact defaults to exp(-i H time / hbar) psi.
    """
    psi = np.asarray(psi, complex)
    mean_state = pr_mean_unitary(pauli_terms, time, num_head, num_cycles, num_samples, backend, order, hbar) @ psi
    if psi_exact is None:
        H = sum(c * pauli_string_to_matrix(ps) for ps, c in pauli_terms)
        psi_exact = expm(-1j * time / hbar * H) @ psi
    tail = split_by_weight(pauli_terms, num_head)[1]
    weight = 1.0
    if backend == "rte" and num_samples > 0 and len(tail) > 0:
        lam = sum(abs(c) for _, c in tail)
        weight = rte_tables(lam * time / (num_cycles * hbar * num_samples))[2] ** (num_samples * num_cycles)
    return dict(bias=float(np.linalg.norm(mean_state - psi_exact)),
                var=max(0.0, weight ** 2 - float(np.linalg.norm(mean_state)) ** 2),
                weight=weight, mean_state=mean_state)
