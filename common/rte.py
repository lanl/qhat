"""
Randomized Taylor expansion (RTE): unbiased randomized time evolution (Wan, Berta, Campbell 2022;
Gu, Wan, Su, Cirstoiu, Cho, Cheng, Hao 2025, arXiv:2503.05647, App. A).

For H = sum_j a_j P_j with lambda = sum_j |a_j| and p_j = |a_j| / lambda, write H' = H / lambda = sum_j p_j P~_j
with signed Paulis P~_j = sign(a_j) P_j.  For one sub-step of size tau = lambda * time / (hbar * num_samples), pairing
the even Taylor order n with the odd order n + 1 of exp(-i tau H') gives an exact linear combination of unitaries,

    exp(-i tau H') = sum_{n even} (-i tau)^n / n! * H'^n * (I - i tau/(n+1) H')
                   = sum_m c_m U_m,                       c_m >= 0,
    U_m = (-1)^(n/2) exp(-i phi_n P~_l) P~_{l_n} ... P~_{l_1},   phi_n = arctan(tau / (n + 1)),
    c_m = tau^n / n! * sqrt(1 + (tau/(n+1))^2) * p_l p_{l_1} ... p_{l_n}.

Sampling m with probability c_m / B1, B1 = sum_m c_m, gives a unitary U_m whose weighted version B1 * U_m has
expectation exp(-i tau H'): a *weighted* average of circuits is exact (no randomization bias), unlike qDRIFT.
The estimator over `num_samples` sub-steps is B1**num_samples * W, where W is the sampled (unit-norm) circuit; this
weight is exposed as `RTE.estimator_weight` and is *not* part of the circuit (a Bloq is unitary).  A bound
B1 <= exp(tau^2) gives estimator_weight <= exp((lambda * time)^2 / num_samples).

Each sub-step uses one Pauli rotation plus n (even, usually 0) Pauli operators, which are Clifford.  In this module
the Paulis are emitted as PauliStringEvolution bloqs with angle pi/2, since exp(-i (pi/2) P) = -iP and
(-i)^n = (-1)^(n/2) for even n: that factor *is* the sign (-1)^(n/2) of U_m, so no extra phase bookkeeping is needed.

As with `qdrift.py`, an RTE instance holds one sampled circuit (fixed by `seed`) and its T-complexity counts the
rotations of that realization only (the Pauli operators are Clifford and are not counted).
"""

from collections import Counter
from functools import cached_property
from math import atan, ceil, factorial, log, pi, sqrt
from typing import Optional, Sequence, Tuple

import attrs
import numpy as np

from qualtran import Bloq, BloqBuilder, Signature, SoquetT
from qualtran.cirq_interop.t_complexity_protocol import TComplexity, t_complexity

from qhat.common.pauli_string_evolution import PauliStringEvolution
from qhat.common.pauli_utils import validate_pauli_string
from qhat.common.qdrift import qdrift_lambda_and_probabilities


def rte_tables(tau: float, n_cap: int = 400):
    """Even orders n, their sampling probabilities b_n = w_n / B1, and B1 = sum_n w_n for one sub-step of size tau.

    w_n = tau^n / n! * sqrt(1 + (tau/(n+1))^2).  The sum is truncated once the tail is below 1e-18 * B1.

    Returns:
        (orders, probabilities, B1) with orders an int array 0, 2, 4, ...

    Raises:
        ValueError: If tau < 0, or if tau is so large that more than `n_cap` orders are needed.
    """
    if tau < 0.0:
        raise ValueError(f"tau must be non-negative, got {tau}")
    ns, ws = [], []
    n = 0
    while True:
        try:
            w = tau ** n / factorial(n) * sqrt(1.0 + (tau / (n + 1)) ** 2)
        except OverflowError:
            raise ValueError(f"tau={tau} too large for the RTE expansion") from None
        ns.append(n)
        ws.append(w)
        if n >= 2 and w < 1e-18 * sum(ws) and n > 2 * tau:
            break
        n += 2
        if n > n_cap:
            raise ValueError(f"tau={tau} too large for the RTE expansion (order cap {n_cap})")
    ws = np.array(ws)
    return np.array(ns), ws / ws.sum(), float(ws.sum())


def rte_num_samples(lam: float, time: float, max_weight: float = 2.0) -> int:
    """Smallest number of sub-steps s with the proven weight bound exp((lam*time)^2 / s) <= max_weight.

    This uses B1 <= exp(tau^2), so the actual weight B1**s is usually a little smaller than `max_weight`.

    Raises:
        ValueError: If max_weight <= 1.
    """
    if max_weight <= 1.0:
        raise ValueError(f"max_weight must exceed 1, got {max_weight}")
    return max(1, ceil((lam * time) ** 2 / log(max_weight)))


def sample_rte_steps(rng, ns, bn, probs, n_steps: int):
    """Sample `n_steps` independent RTE sub-steps: per step (order n, rotation term l, extra Pauli terms (l_1..l_n)).

    Args:
        rng: numpy Generator.
        ns, bn: orders and their probabilities from `rte_tables`.
        probs: term probabilities p_j.
    """
    orders = ns[rng.choice(len(ns), size=n_steps, p=bn)]
    rotations = rng.choice(len(probs), size=n_steps, p=probs)
    steps = []
    for n, l in zip(orders, rotations):
        extras = tuple(int(i) for i in rng.choice(len(probs), size=int(n), p=probs)) if n > 0 else ()
        steps.append((int(n), int(l), extras))
    return tuple(steps)


def add_rte_step(bb: BloqBuilder, register, pauli_terms, tau: float, hbar: float, n: int, l: int, extras):
    """Append one RTE sub-step to `register`: P~_{l_1}, ..., P~_{l_n} (angle-pi/2 evolutions), then exp(-i phi_n P~_l).

    exp(-i sign (pi/2) P) = -i sign P and n is even, so the (-i)^n supplies the sign (-1)^(n/2) of U_m.
    """
    sign = lambda idx: 1.0 if pauli_terms[idx][1] >= 0.0 else -1.0
    for i in extras:
        register = bb.add(PauliStringEvolution(pauli_string=pauli_terms[i][0], coefficient=sign(i),
                                               time=hbar * pi / 2, hbar=hbar), q=register)
    return bb.add(PauliStringEvolution(pauli_string=pauli_terms[l][0], coefficient=sign(l),
                                       time=hbar * atan(tau / (n + 1)), hbar=hbar), q=register)


@attrs.frozen
class RTE(Bloq):
    """One sampled circuit of randomized Taylor expansion time evolution.

    The weighted circuit `estimator_weight * RTE` has expectation exp(-i H time / hbar) exactly (see module
    docstring); a single RTE circuit on its own is *not* an approximation of the evolution.

    Attributes:
        pauli_terms: Sequence of (pauli_string, a_j) tuples defining the Hamiltonian.
        time: Total target evolution time.
        num_samples: Number of RTE sub-steps; tau = lambda * time / (hbar * num_samples) per sub-step.
        hbar: Reduced Planck constant (default 1.0).
        seed: Optional seed for the random sampling. `None` draws fresh entropy.

    Example:
        >>> rte = RTE(pauli_terms=(("ZI", 0.7), ("XX", 0.2), ("YY", -0.1)), time=1.0, num_samples=8, seed=0)
        >>> U = rte.tensor_contract()           # one sampled circuit; rte.estimator_weight * U is unbiased
    """

    pauli_terms: Tuple[Tuple[str, float], ...]
    time: float
    num_samples: int
    hbar: float = 1.0
    seed: Optional[int] = None

    def __attrs_post_init__(self):
        if len(self.pauli_terms) == 0:
            raise ValueError("Must provide at least one Pauli term.")
        if self.num_samples <= 0:
            raise ValueError(f"num_samples must be positive, got {self.num_samples}")
        lengths = [len(ps) for ps, _ in self.pauli_terms]
        if len(set(lengths)) > 1:
            raise ValueError(f"All Pauli strings must have the same length. Got lengths: {lengths}")
        for pauli_string, _ in self.pauli_terms:
            validate_pauli_string(pauli_string)
        qdrift_lambda_and_probabilities(self.pauli_terms)      # fail fast if lambda <= 0

    @classmethod
    def from_weight_budget(cls, pauli_terms: Sequence[Tuple[str, float]], time: float, max_weight: float = 2.0,
                           hbar: float = 1.0, seed: Optional[int] = None):
        """Create an RTE instance with num_samples from `rte_num_samples` (estimator weight <= max_weight)."""
        pauli_terms = tuple(pauli_terms)
        lam, _ = qdrift_lambda_and_probabilities(pauli_terms)
        return cls(pauli_terms=pauli_terms, time=time, num_samples=rte_num_samples(lam, time, max_weight),
                   hbar=hbar, seed=seed)

    @cached_property
    def num_qubits(self) -> int:
        return len(self.pauli_terms[0][0])

    @cached_property
    def signature(self) -> Signature:
        from qualtran import Register, QBit, Side
        return Signature([Register('q', QBit(), shape=(self.num_qubits,), side=Side.THRU)])

    @cached_property
    def lambda_(self) -> float:
        """lambda = sum_j |a_j|."""
        return qdrift_lambda_and_probabilities(self.pauli_terms)[0]

    @cached_property
    def probabilities(self) -> Tuple[float, ...]:
        """p_j = |a_j| / lambda, aligned with pauli_terms."""
        return qdrift_lambda_and_probabilities(self.pauli_terms)[1]

    @cached_property
    def tau(self) -> float:
        """Sub-step size tau = lambda * time / (hbar * num_samples)."""
        return self.lambda_ * self.time / (self.hbar * self.num_samples)

    @cached_property
    def _tables(self):
        return rte_tables(self.tau)

    @cached_property
    def step_weight(self) -> float:
        """B1 of one sub-step."""
        return self._tables[2]

    @cached_property
    def estimator_weight(self) -> float:
        """B1**num_samples: multiply the (unit-norm) sampled circuit's outcome by this to get an unbiased estimate."""
        return self.step_weight ** self.num_samples

    @cached_property
    def sampled_steps(self) -> Tuple[Tuple[int, int, Tuple[int, ...]], ...]:
        """The one random draw for this instance: per sub-step (order n, rotation term l, (l_1..l_n))."""
        ns, bn, _ = self._tables
        return sample_rte_steps(np.random.default_rng(self.seed), ns, bn, self.probabilities, self.num_samples)

    def build_composite_bloq(self, bb: BloqBuilder, **soqs: SoquetT) -> dict[str, SoquetT]:
        """Per sub-step: P~_{l_1}, ..., P~_{l_n} (as angle-pi/2 evolutions), then exp(-i phi_n P~_l)."""
        assert len(soqs) == 1, f"Expected 1 register, got {len(soqs)}"
        reg_name, register = list(soqs.items())[0]
        for n, l, extras in self.sampled_steps:
            register = add_rte_step(bb, register, self.pauli_terms, self.tau, self.hbar, n, l, extras)
        return {reg_name: register}

    def _t_complexity_(self) -> TComplexity:
        """Cost of this sampled realization: one rotation per sub-step (the n extra Paulis are Clifford, not counted)."""
        total = TComplexity()
        for l, count in Counter(l for _, l, _ in self.sampled_steps).items():
            total += count * t_complexity(PauliStringEvolution(pauli_string=self.pauli_terms[l][0], coefficient=1.0,
                                                               time=1.0, hbar=1.0))
        return total

    @property
    def num_terms(self) -> int:
        return len(self.pauli_terms)

    def __str__(self) -> str:
        return f"RTE({self.num_terms} terms, {self.num_samples} sub-steps, t={self.time}, seed={self.seed})"
