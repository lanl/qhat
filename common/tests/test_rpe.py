"""
Test suite for robust phase estimation (RPE).

Tests angle helpers, Algorithm 1 on noiseless and noisy round phases, the signal models, the Hadamard-test simulation,
the shot rule, and end-to-end runs (accuracy, cost bookkeeping, input validation).
"""

import math

import numpy as np
import pytest

from qhat.common.rpe import (
    DEFAULT_D, DEFAULT_N_M, dist, hadamard_phase, rpe, run_rpe, shots, signal, wrap,
)
from qhat.common.rte import rte_tables


# ==================================================================================
# Test: angle helpers
# ==================================================================================

class TestAngles:

    @pytest.mark.parametrize("x, expected", [(0.0, 0.0), (np.pi, np.pi), (-np.pi, np.pi), (3 * np.pi / 2, -np.pi / 2),
                                             (7.0, 7.0 - 2 * np.pi)])
    def test_wrap(self, x, expected):
        assert wrap(x) == pytest.approx(expected)

    def test_dist_is_wrapped_and_symmetric(self):
        assert dist(3.0, -3.0) == pytest.approx(2 * np.pi - 6.0)
        assert dist(0.2, 0.5) == dist(0.5, 0.2) == pytest.approx(0.3)

    def test_wrap_is_vectorized(self):
        assert wrap(np.array([0.0, 4.0, -4.0])).shape == (3,)


# ==================================================================================
# Test: Algorithm 1
# ==================================================================================

class TestRPEAlgorithm:

    @pytest.mark.parametrize("E", [0.0, 0.3137, -1.2, 3.0, -3.0])
    def test_noiseless_phases_recover_eigenvalue(self, E):
        M = 8
        phis = np.array([[wrap(2.0 ** m * E)] for m in range(M + 1)])
        theta, hist = rpe(phis)
        assert dist(theta[0], E) < 1e-12 and len(hist) == M + 1

    def test_vectorized_over_trials(self):
        E = np.array([0.1, -0.7, 2.2])
        phis = np.array([wrap(2.0 ** m * E) for m in range(7)])
        theta, _ = rpe(phis)
        assert np.all(dist(theta, E) < 1e-12)

    def test_bounded_noise_each_round_gives_halved_error(self):
        """Each round's phase wrong by <= 0.3 rad (< pi/3): the final error is <= 0.3 / 2^M."""
        rng = np.random.default_rng(0)
        M, K, E = 8, 200, 0.4321
        phis = wrap(np.array([2.0 ** m * E for m in range(M + 1)])[:, None] + rng.uniform(-0.3, 0.3, (M + 1, K)))
        theta, _ = rpe(phis)
        assert np.all(dist(theta, E) <= 0.3 / 2 ** M + 1e-12)

    def test_error_halves_per_round_when_phases_are_noisy(self):
        rng = np.random.default_rng(1)
        M, K, E = 7, 500, -0.8
        phis = wrap(np.array([2.0 ** m * E for m in range(M + 1)])[:, None] + rng.uniform(-0.3, 0.3, (M + 1, K)))
        _, hist = rpe(phis)
        errs = [dist(h, E).max() for h in hist]
        assert all(errs[m] <= 0.3 / 2 ** m + 1e-12 for m in range(M + 1))


# ==================================================================================
# Test: signal models
# ==================================================================================

class TestSignal:

    def test_exact_single_eigenvalue(self):
        assert signal('exact', [0.4], [1.0], 3.0) == pytest.approx(np.exp(-1.2j))

    def test_exact_weighted_sum(self):
        g = signal('exact', [0.1, 0.5], [0.25, 0.75], 2.0)
        assert g == pytest.approx(0.25 * np.exp(-0.2j) + 0.75 * np.exp(-1.0j))

    def test_qdrift_modulus_and_phase(self):
        E, t, r = 0.6, 4.0, 16
        tau = t / r
        g = signal('qdrift', [E], [1.0], t, r)
        assert abs(g) == pytest.approx(((1 + tau ** 2 * E ** 2) / (1 + tau ** 2)) ** (r / 2))
        assert np.angle(g) == pytest.approx(-r * math.atan(tau * E))

    def test_qdrift_approaches_exact_for_many_rotations(self):
        assert signal('qdrift', [0.6], [1.0], 4.0, 10 ** 6) == pytest.approx(np.exp(-2.4j), abs=1e-4)

    def test_rte_has_exact_phase_and_b1_damping(self):
        E, t, r = 0.6, 4.0, 16
        g = signal('rte', [E], [1.0], t, r)
        assert np.angle(g) == pytest.approx(-E * t)
        assert abs(g) == pytest.approx(rte_tables(t / r)[2] ** (-r))

    def test_trial_axis(self):
        g = signal('exact', np.array([[0.1, 0.2], [0.3, 0.4]]), np.array([[0.5, 0.5], [0.5, 0.5]]), 1.0)
        assert g.shape == (2,)

    def test_unknown_kind_raises(self):
        with pytest.raises(ValueError):
            signal('bogus', [0.1], [1.0], 1.0)


# ==================================================================================
# Test: Hadamard-test simulation and shot rule
# ==================================================================================

class TestHadamardAndShots:

    def test_phase_recovered_for_many_shots(self):
        rng = np.random.default_rng(0)
        g = np.array([np.exp(-0.9j)])                    # phi = -arg g = 0.9
        assert hadamard_phase(g, 10 ** 6, rng)[0] == pytest.approx(0.9, abs=5e-3)

    def test_shots_known_values(self):
        s = shots(6)
        assert len(s) == 7 and s[-1] == 11
        assert s[0] == math.ceil(DEFAULT_N_M + DEFAULT_D * 6)
        assert all(a > b for a, b in zip(s, s[1:]))

    def test_shots_factor_scales(self):
        assert shots(3, factor=2.0) == [math.ceil(2.0 * (11.0 + 4.11 * (3 - m))) for m in range(4)]


# ==================================================================================
# Test: end-to-end runs
# ==================================================================================

class TestRunRPE:

    E0 = 0.3137

    def test_exact_kind_accuracy(self):
        out = run_rpe('exact', [self.E0], [1.0], self.E0, 6, 2000, np.random.default_rng(0))
        assert np.quantile(out['err'], 0.99) < 0.02            # accuracy ~ pi / 2^M = 0.049, well inside

    @pytest.mark.parametrize("kind, rule", [('qdrift', lambda m, M: 4 ** m), ('rte', lambda m, M: 2 * 4 ** m)])
    def test_randomized_kinds_median_accuracy(self, kind, rule):
        out = run_rpe(kind, [self.E0], [1.0], self.E0, 6, 2000, np.random.default_rng(0), r_rule=rule)
        assert np.median(out['err']) < 0.01

    def test_cost_bookkeeping(self):
        M = 4
        rule = lambda m, MM: 4 ** m
        out = run_rpe('qdrift', [0.2], [1.0], 0.2, M, 5, np.random.default_rng(0), r_rule=rule)
        Nm = shots(M)
        assert out['t_tot'] == sum(2 * Nm[m] * 2 ** m for m in range(M + 1))
        assert out['r_tot'] == sum(2 * Nm[m] * 4 ** m for m in range(M + 1))
        assert out['t_max'] == 2 ** M and out['r_max'] == 4 ** M

    def test_exact_kind_has_no_rotation_cost(self):
        out = run_rpe('exact', [0.2], [1.0], 0.2, 3, 4, np.random.default_rng(0))
        assert out['r_tot'] == 0 and out['r_max'] == 0

    def test_custom_shot_schedule(self):
        out = run_rpe('exact', [0.2], [1.0], 0.2, 2, 4, np.random.default_rng(0), Nm=[5, 5, 5])
        assert out['t_tot'] == 2 * 5 * (1 + 2 + 4)

    def test_randomized_kind_without_rule_raises(self):
        with pytest.raises(ValueError):
            run_rpe('rte', [0.2], [1.0], 0.2, 3, 4, np.random.default_rng(0))

    def test_per_trial_spectrum(self):
        E = np.array([[0.2, 0.25, 0.3]])                    # (n_eig, K): eigenvalue differs per trial
        out = run_rpe('exact', E, np.ones_like(E), 0.0, 5, 3, np.random.default_rng(0))
        assert out['err'].shape == (3,)
