"""
Robust phase estimation (RPE) with single-ancilla Hadamard tests (Kimmel, Low, Yoder 2015; Gu et al., arXiv:2503.05647,
App. B).

Round m = 0..M uses evolution time t_m = 2^m.  Averaged over any circuit randomness, one Hadamard test returns +-1 with
mean Re g(t_m) (X quadrature) or Im g(t_m) (Y quadrature), where g(t) = <psi| U(t) |psi>.  With N_m shots per
quadrature, Z_m = Xbar + i Ybar gives phi_m = -arg Z_m ~ 2^m E_0 (mod 2 pi).  `rpe` then refines the estimate round by
round: theta_m = 2^-m (2 pi k + phi_m) with the integer k chosen so that theta_m is the candidate nearest to the
previous estimate, so the error roughly halves per round and the last round sets the accuracy ~ 2^-M.

Functions are vectorized over K independent trials (last axis) and need only numpy:

    wrap, dist          angle in (-pi, pi] and the wrapped distance between two angles
    rpe(phis)           Algorithm 1 on a (M+1, K) array of round phases
    signal(kind, ...)   g(t) for kind 'exact' (e^{-iEt}), 'qdrift' ((1 - i tau E)/sqrt(1+tau^2))^r), or 'rte'
                        (e^{-iEt} / B1(tau)^r, the circuit-averaged signal of the weighted estimator)
    hadamard_phase      simulate N-shot X/Y outcomes from g (Binomial) and return phi
    shots(M)            N_m = ceil(factor (N_M + D (M - m)))
    run_rpe             K independent RPE runs end to end, with cost bookkeeping

For 'qdrift' the phase accrued per round is arctan(tau E) / tau, not E, so `run_rpe` inverts it with tan; this is the
bias of qDRIFT seen by phase estimation.  Cost bookkeeping: t_tot = sum_m 2 N_m t_m, r_tot = sum_m 2 N_m r_m (total
rotations for the randomized kinds), t_max = 2^M, r_max = r_M.
"""

import math
from typing import Callable, Optional, Sequence

import numpy as np

from qhat.common.rte import rte_tables

# N_m = ceil(N_M + D (M - m)): the values reported for exact-eigenstate numerics in arXiv:2503.05647 App. B.2
DEFAULT_N_M = 11.0
DEFAULT_D = 4.11


def wrap(x):
    """Angle in (-pi, pi]."""
    return np.pi - np.mod(np.pi - x, 2 * np.pi)


def dist(a, b):
    """Wrapped distance |wrap(a - b)|."""
    return np.abs(wrap(a - b))


def rpe(phis):
    """Robust phase estimation, Algorithm 1.

    Args:
        phis: array (M+1, K) of round phases phi_m ~ 2^m E_0 (mod 2 pi).

    Returns:
        (theta_M, history): the final estimates, shape (K,), and the list of theta_m for m = 0..M.
    """
    phis = np.asarray(phis, float)
    theta = np.zeros(phis.shape[1])
    history = []
    for m in range(phis.shape[0]):
        k = np.round((2.0 ** m * theta - phis[m]) / (2 * np.pi))        # candidate nearest to theta_{m-1}
        theta = wrap(2.0 ** (-m) * (2 * np.pi * k + phis[m]))
        history.append(theta)
    return theta, history


def signal(kind: str, E, c, t: float, r: Optional[int] = None):
    """Circuit-averaged signal g(t) = sum_k c_k f_k for eigenvalues E_k and weights c_k = |<k|psi>|^2.

    Args:
        kind: 'exact', 'qdrift' or 'rte'.
        E, c: arrays (n_eig,) or (n_eig, K).
        t: evolution time of the round.
        r: number of Pauli rotations of the randomized circuit (kinds 'qdrift', 'rte'); tau = t / r.

    Returns:
        Complex g, summed over the eigenvalue axis (shape () or (K,)).

    Notes:
        E is in units of lambda (H = sum_l p_l P_l, lambda = 1).  'qdrift': f = ((1 - i tau E) / sqrt(1 + tau^2))^r
        (damped, with a phase shifted from -E t to -r arctan(tau E)); 'rte': f = exp(-i E t) / B1(tau)^r (the exact
        phase, damped by the weight that the weighted estimator removes in expectation).
    """
    E = np.asarray(E, float)
    c = np.asarray(c, float)
    if kind == 'exact':
        f = np.exp(-1j * E * t)
    elif kind == 'qdrift':
        tau = t / r
        f = np.exp(r * (np.log(1 - 1j * tau * E) - 0.5 * math.log(1 + tau ** 2)))
    elif kind == 'rte':
        tau = t / r
        f = np.exp(-1j * E * t - r * math.log(rte_tables(tau)[2]))
    else:
        raise ValueError(f"unknown kind {kind!r}")
    return (c * f).sum(axis=0)


def hadamard_phase(g, N: int, rng):
    """Simulate N shots of the X and of the Y Hadamard test for true signal g (complex, shape (K,)); return phi.

    The shots are Binomial(N, (1 +- mean)/2) with mean Re g (X) or Im g (Y); no circuit is simulated.
    """
    px = np.clip((1 + g.real) / 2, 0, 1)
    py = np.clip((1 + g.imag) / 2, 0, 1)
    X = 2.0 * rng.binomial(N, px) / N - 1
    Y = 2.0 * rng.binomial(N, py) / N - 1
    return -np.angle(X + 1j * Y)


def shots(M: int, factor: float = 1.0, N_M: float = DEFAULT_N_M, D: float = DEFAULT_D):
    """Shots per quadrature N_m = ceil(factor * (N_M + D * (M - m))) for m = 0..M (more shots in the early rounds)."""
    return [int(math.ceil(factor * (N_M + D * (M - m)))) for m in range(M + 1)]


def run_rpe(kind: str, E, c, E0: float, M: int, K: int, rng,
            r_rule: Optional[Callable[[int, int], int]] = None, Nm: Optional[Sequence[int]] = None):
    """K independent RPE runs on the signal of `kind`.

    Args:
        kind: 'exact', 'qdrift' or 'rte'.
        E, c: spectrum / weights, shape (n_eig,) or (n_eig, K) (the spectrum may differ per trial).
        E0: the true eigenvalue the error is measured against (in the same units as E).
        M: last round (t_max = 2^M).
        K: number of independent runs (ignored when E has a trial axis).
        rng: numpy Generator.
        r_rule: r_rule(m, M) -> rotations r_m in round m, required for 'qdrift' and 'rte'.
        Nm: shots per quadrature per round; default `shots(M)`.

    Returns:
        dict(err (K,), t_tot, r_tot, t_max, r_max).  err = |Ehat - E0| for 'qdrift' (after the tan inversion),
        wrapped distance otherwise.
    """
    E = np.asarray(E, float)
    if kind != 'exact' and r_rule is None:
        raise ValueError(f"kind {kind!r} needs r_rule")
    Nm = list(Nm) if Nm is not None else shots(M)
    n_trials = E.shape[-1] if E.ndim == 2 else K
    phis = np.empty((M + 1, n_trials))
    t_tot = 0.0
    r_tot = 0.0
    for m in range(M + 1):
        t = 2.0 ** m
        r = r_rule(m, M) if r_rule else None
        g = np.broadcast_to(signal(kind, E, c, t, r), (n_trials,))
        phis[m] = hadamard_phase(g, Nm[m], rng)
        t_tot += 2 * Nm[m] * t
        r_tot += 2 * Nm[m] * (r or 0)
    theta, _ = rpe(phis)
    if kind == 'qdrift':
        tau = 2.0 ** M / r_rule(M, M)
        err = np.abs(np.tan(tau * theta) / tau - E0)               # invert F = arctan(tau E) / tau
    else:
        err = dist(theta, E0)
    return dict(err=err, t_tot=t_tot, r_tot=r_tot, t_max=2.0 ** M, r_max=(r_rule(M, M) if r_rule else 0))
