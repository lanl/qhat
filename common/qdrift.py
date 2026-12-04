"""
qDRIFT: randomized product-formula time evolution (Campbell 2019).

This module implements qDRIFT, a randomized Trotterization for
time evolution under a Hamiltonian H = sum_j a_j P_j of (possibly non-commuting)
Pauli strings. Instead of applying every term in a fixed sequence, qDRIFT builds
a circuit of `num_samples` steps by repeatedly sampling one term at a time with
probability proportional to its coefficient magnitude, and applying a fixed-angle
rotation by that term:

    h_j = |a_j|,  lambda = sum_j h_j,  p_j = h_j / lambda
    tau = lambda * time / num_samples
    for k in 1..num_samples: sample J ~ p_j; apply exp(-i * tau * sign(a_J) * P_J)

For a large-N target error `epsilon` (in the diamond-distance sense), the standard
qDRIFT estimate for the number of samples needed is
`num_samples ~= ceil(2 * lambda**2 * time**2 / epsilon)` (Campbell, PRL 123, 070503
(2019); see the companion document qdrift.tex for the full derivation).

Because a QDrift instance corresponds to a single randomly sampled circuit, its
`_t_complexity_()` reports the resource cost of that one realization, not the
expected cost averaged over the random distribution of circuits qDRIFT describes.

Unlike `common/trotter_flattened.py`'s `Trotterization`, this module does not
implement `__pow__`: qDRIFT's error guarantee applies to the average channel over
fresh i.i.d. samples, so repeating one fixed sampled circuit k times is not
equivalent to a fresh qDRIFT circuit for time k*t. Combining this encoding with
phase estimation's U^(2^i) fast-forwarding has not been analyzed and is not
supported.
"""

from collections import Counter
from functools import cached_property
from math import ceil
from typing import List, Optional, Sequence, Tuple

import attrs
import numpy as np

from qualtran import Bloq, BloqBuilder, Signature, SoquetT
from qualtran.cirq_interop.t_complexity_protocol import TComplexity, t_complexity

from qhat.common.pauli_string_evolution import PauliStringEvolution
from qhat.common.pauli_utils import validate_pauli_string


def qdrift_lambda_and_probabilities(
        pauli_terms: Sequence[Tuple[str, float]]) -> Tuple[float, Tuple[float, ...]]:
    """Compute lambda = sum_j |a_j| and the sampling probabilities p_j = |a_j| / lambda.

    Args:
        pauli_terms: Sequence of (pauli_string, coefficient) tuples.

    Returns:
        (lambda, probabilities) where probabilities[j] corresponds to pauli_terms[j].

    Raises:
        ValueError: If lambda (the sum of coefficient magnitudes) is not positive.

    Example:
        >>> qdrift_lambda_and_probabilities([("ZI", 0.7), ("XX", 0.2), ("YY", -0.1)])
        (1.0, (0.7, 0.2, 0.1))
    """
    magnitudes = tuple(abs(coefficient) for _, coefficient in pauli_terms)
    lam = sum(magnitudes)
    if lam <= 0.0:
        raise ValueError(
            f"Sum of |coefficients| (lambda) must be positive, got {lam}."
        )
    probabilities = tuple(m / lam for m in magnitudes)
    return lam, probabilities


def qdrift_num_samples(lam: float, time: float, epsilon: float) -> int:
    """Standard qDRIFT large-N sample-count estimate (Campbell 2019).

        num_samples ~= ceil(2 * lambda**2 * time**2 / epsilon)

    Args:
        lam: lambda = sum_j |a_j|.
        time: Total target evolution time.
        epsilon: Target diamond-distance error budget.

    Returns:
        Number of qDRIFT samples, at least 1.

    Raises:
        ValueError: If epsilon is not positive.
    """
    if epsilon <= 0.0:
        raise ValueError(f"epsilon must be positive, got {epsilon}")
    return max(1, ceil(2.0 * lam ** 2 * time ** 2 / epsilon))


@attrs.frozen
class QDrift(Bloq):
    """Randomized product-formula time evolution (qDRIFT).

    Implements an approximation to U = exp(-i H time / hbar) for a Hamiltonian
    H = sum_j a_j P_j of Pauli strings that may not commute, by sampling
    `num_samples` terms i.i.d. with probability p_j = |a_j| / lambda
    (lambda = sum_j |a_j|), and applying exp(-i * tau * sign(a_j) * P_j) for each
    sampled term in sequence, where tau = lambda * time / num_samples.

    The sampled sequence is drawn once, using `numpy.random.default_rng(seed)`, and
    cached for the lifetime of the (frozen) instance: two QDrift instances built with
    the same `seed` (and the same other fields) produce the same circuit, and repeated
    calls to `tensor_contract()` / `t_complexity()` on one instance are consistent with
    each other.

    Attributes:
        pauli_terms: Sequence of (pauli_string, a_j) tuples defining the Hamiltonian.
        time: Total target evolution time.
        num_samples: Number of qDRIFT samples (circuit length).
        hbar: Reduced Planck constant (default 1.0).
        seed: Optional seed for the random term sampling. `None` draws fresh entropy.

    Example:
        >>> qdrift = QDrift.from_error_budget(
        ...     pauli_terms=[("ZI", 0.7), ("XX", 0.2), ("YY", -0.1)],
        ...     time=1.0,
        ...     epsilon=1e-2,
        ...     seed=0,
        ... )
        >>> U = qdrift.tensor_contract()
    """

    pauli_terms: Tuple[Tuple[str, float], ...]
    time: float
    num_samples: int
    hbar: float = 1.0
    seed: Optional[int] = None

    def __attrs_post_init__(self):
        """Validate inputs."""
        if len(self.pauli_terms) == 0:
            raise ValueError("Must provide at least one Pauli term.")
        if self.num_samples <= 0:
            raise ValueError(f"num_samples must be positive, got {self.num_samples}")

        pauli_strings = [term[0] for term in self.pauli_terms]
        lengths = [len(ps) for ps in pauli_strings]
        if len(set(lengths)) > 1:
            raise ValueError(
                f"All Pauli strings must have the same length. Got lengths: {lengths}"
            )

        for pauli_string, coefficient in self.pauli_terms:
            validate_pauli_string(pauli_string)

        # Validate lambda is positive up front, so construction fails fast rather than
        # failing lazily the first time `sampled_sequence` is accessed.
        qdrift_lambda_and_probabilities(self.pauli_terms)

    @classmethod
    def from_error_budget(
        cls,
        pauli_terms: Sequence[Tuple[str, float]],
        time: float,
        epsilon: float,
        hbar: float = 1.0,
        seed: Optional[int] = None,
    ):
        """Create a QDrift instance sized from a target error budget.

        Args:
            pauli_terms: Sequence of (pauli_string, coefficient) tuples.
            time: Total target evolution time.
            epsilon: Target diamond-distance error budget.
            hbar: Reduced Planck constant (default 1.0).
            seed: Optional seed for the random term sampling.

        Returns:
            QDrift instance with num_samples computed via qdrift_num_samples.
        """
        pauli_terms = tuple(pauli_terms)
        lam, _ = qdrift_lambda_and_probabilities(pauli_terms)
        num_samples = qdrift_num_samples(lam, time, epsilon)
        return cls(
            pauli_terms=pauli_terms,
            time=time,
            num_samples=num_samples,
            hbar=hbar,
            seed=seed,
        )

    @cached_property
    def num_qubits(self) -> int:
        """Number of qubits the operator acts on."""
        return len(self.pauli_terms[0][0])

    @cached_property
    def signature(self) -> Signature:
        """Return the signature with a register of qubits."""
        from qualtran import Register, QBit, Side
        return Signature([Register('q', QBit(), shape=(self.num_qubits,), side=Side.THRU)])

    @cached_property
    def lambda_(self) -> float:
        """lambda = sum_j |a_j|."""
        lam, _ = qdrift_lambda_and_probabilities(self.pauli_terms)
        return lam

    @cached_property
    def probabilities(self) -> Tuple[float, ...]:
        """Sampling probabilities p_j = |a_j| / lambda, aligned with pauli_terms."""
        _, probabilities = qdrift_lambda_and_probabilities(self.pauli_terms)
        return probabilities

    @cached_property
    def tau(self) -> float:
        """Per-step rotation "time": tau = lambda * time / num_samples."""
        return self.lambda_ * self.time / self.num_samples

    @cached_property
    def sampled_sequence(self) -> Tuple[int, ...]:
        """The one random draw of term indices for this instance (cached, so fixed)."""
        rng = np.random.default_rng(self.seed)
        indices = rng.choice(
            len(self.pauli_terms), size=self.num_samples, p=self.probabilities
        )
        return tuple(int(i) for i in indices)

    def build_composite_bloq(self, bb: BloqBuilder, **soqs: SoquetT) -> dict[str, SoquetT]:
        """Decompose into the sampled sequence of PauliStringEvolution bloqs."""
        assert len(soqs) == 1, f"Expected 1 register, got {len(soqs)}"
        reg_name, register = list(soqs.items())[0]

        for term_idx in self.sampled_sequence:
            pauli_string, coefficient = self.pauli_terms[term_idx]
            sign = 1.0 if coefficient >= 0.0 else -1.0
            # exp(-i * sign * P * tau / hbar) == exp(-i * tau * sign(a_j) * P_j / hbar)
            pse = PauliStringEvolution(
                pauli_string=pauli_string,
                coefficient=sign,
                time=self.tau,
                hbar=self.hbar,
            )
            register = bb.add(pse, q=register)

        return {reg_name: register}

    def _t_complexity_(self) -> TComplexity:
        """Return the T-complexity of this sampled realization.

        This is the cost of the specific circuit this instance holds (fixed by
        `seed`), not the expected cost over the random distribution of qDRIFT
        circuits.
        """
        term_counts = Counter(self.sampled_sequence)
        total_complexity = TComplexity()

        for term_idx, count in term_counts.items():
            pauli_string, _coefficient = self.pauli_terms[term_idx]
            # Coefficient sign and tau don't affect T-complexity in this resource model.
            pse = PauliStringEvolution(
                pauli_string=pauli_string, coefficient=1.0, time=1.0, hbar=1.0
            )
            total_complexity += count * t_complexity(pse)

        return total_complexity

    @property
    def num_terms(self) -> int:
        """Number of Pauli string terms in the Hamiltonian."""
        return len(self.pauli_terms)

    def __str__(self) -> str:
        return (f"QDrift({self.num_terms} terms, {self.num_samples} samples, "
                f"t={self.time}, seed={self.seed})")

    def __repr__(self) -> str:
        return (f"QDrift(pauli_terms={self.pauli_terms}, time={self.time}, "
                f"num_samples={self.num_samples}, hbar={self.hbar}, seed={self.seed})")
