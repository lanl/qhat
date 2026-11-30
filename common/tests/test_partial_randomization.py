"""
Test suite for partial randomization (deterministic head, qDRIFT / RTE tail).

Tests the weight split, the Bloq's circuit against an independent dense construction (both backends, both orders,
degenerate cases), the closed-form expectations (against exact evolution, Trotter, and Monte Carlo over seeds),
bias / variance, resource estimation, determinism and input validation.
"""

import numpy as np
import pytest
from scipy.linalg import expm

from qualtran.cirq_interop.t_complexity_protocol import t_complexity

from qhat.common.partial_randomization import (
    PartiallyRandomized, pr_estimator_stats, pr_mean_unitary, split_by_weight,
)
from qhat.common.pauli_string_evolution import PauliStringEvolution
from qhat.common.pauli_utils import pauli_string_to_matrix as pmat

TERMS = (("ZI", 0.5), ("XX", 0.25), ("YY", -0.15), ("IZ", 0.1))
TIME = 2.0


def _H(terms):
    return sum(c * pmat(p) for p, c in terms)


def _rot(coefficient, angle, P):
    return np.cos(coefficient * angle) * np.eye(P.shape[0]) - 1j * np.sin(coefficient * angle) * P


def _dense_circuit(pr):
    """Independent dense construction of the sampled circuit from its stated structure and `sampled_blocks`."""
    terms = sorted(pr.pauli_terms, key=lambda t: -abs(t[1]))
    head, tail = terms[:pr.num_head], terms[pr.num_head:]
    d = 2 ** pr.num_qubits
    dt = pr.time / pr.num_cycles
    U = np.eye(d, dtype=complex)

    def head_step(i, frac):
        return _rot(head[i][1], frac * dt, pmat(head[i][0]))

    for block in pr.sampled_blocks:
        idx = range(len(head))
        if pr.order == 1:
            for i in idx: U = head_step(i, 1.0) @ U
        elif pr.randomized:
            for i in idx: U = head_step(i, 0.5) @ U
        else:                                              # Strang: last term takes the full step
            for i in idx: U = head_step(i, 1.0 if i == len(head) - 1 else 0.5) @ U
        if pr.randomized and pr.backend == "qdrift":
            for j in block:
                U = _rot(np.sign(tail[j][1]), pr.tau, pmat(tail[j][0])) @ U
        elif pr.randomized:
            for n, l, extras in block:
                for i in extras:
                    U = np.sign(tail[i][1]) * pmat(tail[i][0]) @ U
                U = _rot(np.sign(tail[l][1]), np.arctan(pr.tau / (n + 1)), pmat(tail[l][0])) @ U
                U = (-1) ** (n // 2) * U
        if pr.order == 2 and (pr.randomized or len(head) > 1):
            for i in reversed(range(len(head) if pr.randomized else len(head) - 1)):
                U = head_step(i, 0.5) @ U
    return U


# ==================================================================================
# Test: split
# ==================================================================================

class TestSplit:

    def test_sorted_by_magnitude(self):
        head, tail = split_by_weight(TERMS, 2)
        assert [p for p, _ in head] == ["ZI", "XX"] and [p for p, _ in tail] == ["YY", "IZ"]

    def test_extremes(self):
        assert split_by_weight(TERMS, 0)[0] == () and split_by_weight(TERMS, 4)[1] == ()


# ==================================================================================
# Test: the circuit
# ==================================================================================

class TestCircuit:

    @pytest.mark.parametrize("backend", ["qdrift", "rte"])
    @pytest.mark.parametrize("order", [1, 2])
    def test_unitary_and_matches_independent_construction(self, backend, order):
        pr = PartiallyRandomized(pauli_terms=TERMS, time=TIME, num_head=2, num_cycles=3, num_samples=2,
                                 backend=backend, order=order, seed=11)
        U = pr.tensor_contract()
        assert np.allclose(U.conj().T @ U, np.eye(4), atol=1e-12)
        assert np.allclose(U, _dense_circuit(pr), atol=1e-12)

    def test_rte_circuit_includes_extra_paulis(self):
        """Large sub-step so that orders n >= 2 occur; the circuit must still match the dense construction."""
        for seed in range(100):
            pr = PartiallyRandomized(pauli_terms=TERMS, time=12.0, num_head=1, num_cycles=2, num_samples=2,
                                     backend="rte", order=2, seed=seed)
            if any(n >= 2 for block in pr.sampled_blocks for n, _, _ in block):
                break
        assert any(n >= 2 for block in pr.sampled_blocks for n, _, _ in block)
        assert np.allclose(pr.tensor_contract(), _dense_circuit(pr), atol=1e-12)

    @pytest.mark.parametrize("order", [1, 2])
    def test_head_only_is_trotter(self, order):
        """num_head = L (tail empty): pure order-p Trotter; matches the dense product formula."""
        pr = PartiallyRandomized(pauli_terms=TERMS, time=TIME, num_head=4, num_cycles=5, num_samples=3,
                                 order=order, seed=0)
        assert not pr.randomized
        assert np.allclose(pr.tensor_contract(), _dense_circuit(pr), atol=1e-12)

    def test_zero_samples_drops_the_tail(self):
        a = PartiallyRandomized(pauli_terms=TERMS, time=TIME, num_head=2, num_cycles=3, num_samples=0)
        b = PartiallyRandomized(pauli_terms=TERMS[:2], time=TIME, num_head=2, num_cycles=3, num_samples=0)
        assert np.allclose(a.tensor_contract(), b.tensor_contract(), atol=1e-12)

    def test_pure_randomized_has_no_head(self):
        pr = PartiallyRandomized(pauli_terms=TERMS, time=TIME, num_head=0, num_cycles=2, num_samples=4, seed=1)
        assert pr.head == () and np.allclose(pr.tensor_contract(), _dense_circuit(pr), atol=1e-12)

    def test_head_only_converges_to_exact_with_cycles(self):
        errs = [np.linalg.norm(PartiallyRandomized(pauli_terms=TERMS, time=TIME, num_head=4, num_cycles=r,
                                                   num_samples=0, order=2).tensor_contract()
                               - expm(-1j * TIME * _H(TERMS)), 2) for r in (2, 4, 8)]
        assert errs[0] > errs[1] > errs[2] and errs[0] / errs[2] > 10          # ~ 1/r^2


# ==================================================================================
# Test: closed-form expectations
# ==================================================================================

class TestMeanUnitary:

    def test_rte_pure_randomized_is_exact(self):
        """L_D = 0 with RTE: E[weighted U] = exp(-i H t) exactly, for any r, s and order."""
        for order in (1, 2):
            M = pr_mean_unitary(TERMS, TIME, 0, 3, 2, "rte", order)
            assert np.allclose(M, expm(-1j * TIME * _H(TERMS)), atol=1e-12)

    def test_qdrift_pure_randomized_is_biased(self):
        M = pr_mean_unitary(TERMS, TIME, 0, 1, 4, "qdrift", 2)
        assert np.linalg.norm(M - expm(-1j * TIME * _H(TERMS)), 2) > 1e-3

    def test_head_only_is_dense_trotter(self):
        for order in (1, 2):
            M = pr_mean_unitary(TERMS, TIME, 4, 4, 2, "qdrift", order)
            pr = PartiallyRandomized(pauli_terms=TERMS, time=TIME, num_head=4, num_cycles=4, num_samples=0, order=order)
            assert np.allclose(M, pr.tensor_contract(), atol=1e-12)

    @pytest.mark.parametrize("backend", ["qdrift", "rte"])
    def test_monte_carlo_mean_matches_closed_form(self, backend):
        K = 1500
        draws = []
        for s in range(K):
            pr = PartiallyRandomized(pauli_terms=TERMS, time=TIME, num_head=2, num_cycles=3, num_samples=2,
                                     backend=backend, order=2, seed=s)
            draws.append(pr.estimator_weight * pr.tensor_contract())
        draws = np.array(draws)
        mean, se = draws.mean(axis=0), draws.std(axis=0) / np.sqrt(K)
        assert np.all(np.abs(mean - pr_mean_unitary(TERMS, TIME, 2, 3, 2, backend, 2)) < 5 * se + 1e-9)

    def test_rte_error_has_no_randomization_bias_vs_qdrift(self):
        """With the same head and tail, the RTE mean is closer to the exact evolution than the qDRIFT mean."""
        Uex = expm(-1j * TIME * _H(TERMS))
        e_rte = np.linalg.norm(pr_mean_unitary(TERMS, TIME, 2, 3, 2, "rte", 2) - Uex, 2)
        e_q = np.linalg.norm(pr_mean_unitary(TERMS, TIME, 2, 3, 2, "qdrift", 2) - Uex, 2)
        assert e_rte < e_q


class TestEstimatorStats:

    PSI = np.array([0.6, 0.0, 0.0, 0.8], dtype=complex)

    def test_qdrift_weight_is_one_and_variance_from_norm(self):
        st = pr_estimator_stats(TERMS, TIME, 2, 3, 2, self.PSI, "qdrift")
        assert st["weight"] == 1.0
        assert st["var"] == pytest.approx(1.0 - np.linalg.norm(st["mean_state"]) ** 2)

    def test_rte_weighted_circuit_has_constant_norm_equal_to_weight(self):
        pr = PartiallyRandomized(pauli_terms=TERMS, time=TIME, num_head=2, num_cycles=3, num_samples=2,
                                 backend="rte", seed=5)
        st = pr_estimator_stats(TERMS, TIME, 2, 3, 2, self.PSI, "rte")
        assert st["weight"] == pytest.approx(pr.estimator_weight)
        assert np.linalg.norm(pr.estimator_weight * pr.tensor_contract() @ self.PSI) == pytest.approx(st["weight"])

    def test_variance_nonnegative_and_zero_without_randomness(self):
        st = pr_estimator_stats(TERMS, TIME, 4, 3, 2, self.PSI, "rte")
        assert st["var"] == pytest.approx(0.0, abs=1e-12) and st["weight"] == 1.0

    def test_empirical_second_moment_matches_formula(self):
        """E||(1/M) sum_k U_k psi - psi_ex||^2 = bias^2 + var/M, checked by Monte Carlo for M = 1."""
        st = pr_estimator_stats(TERMS, TIME, 2, 3, 2, self.PSI, "rte")
        psi_ex = expm(-1j * TIME * _H(TERMS)) @ self.PSI
        errs = []
        for s in range(1500):
            pr = PartiallyRandomized(pauli_terms=TERMS, time=TIME, num_head=2, num_cycles=3, num_samples=2,
                                     backend="rte", seed=s)
            errs.append(np.linalg.norm(pr.estimator_weight * pr.tensor_contract() @ self.PSI - psi_ex) ** 2)
        errs = np.array(errs)
        assert abs(errs.mean() - (st["bias"] ** 2 + st["var"])) < 5 * errs.std() / np.sqrt(len(errs))

    def test_explicit_exact_state_is_used(self):
        st = pr_estimator_stats(TERMS, TIME, 2, 3, 2, self.PSI, "qdrift", psi_exact=self.PSI)
        assert st["bias"] == pytest.approx(np.linalg.norm(st["mean_state"] - self.PSI))


# ==================================================================================
# Test: resources, determinism, validation
# ==================================================================================

class TestResources:

    def _rot_count(self, pr):
        ref = t_complexity(PauliStringEvolution(pauli_string="ZI", coefficient=1.0, time=1.0, hbar=1.0))
        return t_complexity(pr).rotations, ref.rotations

    @pytest.mark.parametrize("backend", ["qdrift", "rte"])
    def test_order2_rotation_count_per_cycle(self, backend):
        """2 L_D head rotations + s block rotations per cycle (RTE's extra Paulis are not counted)."""
        pr = PartiallyRandomized(pauli_terms=(("Z", 0.6), ("X", 0.3), ("Y", 0.1)), time=1.0, num_head=1, num_cycles=4,
                                 num_samples=3, backend=backend, order=2, seed=0)
        total, per = self._rot_count(pr)
        assert total == 4 * (2 * 1 + 3) * per

    def test_order1_rotation_count_per_cycle(self):
        pr = PartiallyRandomized(pauli_terms=(("Z", 0.6), ("X", 0.3), ("Y", 0.1)), time=1.0, num_head=2, num_cycles=2,
                                 num_samples=5, order=1, seed=0)
        total, per = self._rot_count(pr)
        assert total == 2 * (2 + 5) * per

    def test_dropped_tail_order2_is_strang_count(self):
        pr = PartiallyRandomized(pauli_terms=(("Z", 0.6), ("X", 0.3), ("Y", 0.1)), time=1.0, num_head=3, num_cycles=2,
                                 num_samples=5, order=2)
        total, per = self._rot_count(pr)
        assert total == 2 * (2 * 3 - 1) * per


class TestDeterminism:

    @pytest.mark.parametrize("backend", ["qdrift", "rte"])
    def test_same_seed_same_blocks(self, backend):
        kw = dict(pauli_terms=TERMS, time=TIME, num_head=1, num_cycles=3, num_samples=4, backend=backend)
        assert PartiallyRandomized(seed=3, **kw).sampled_blocks == PartiallyRandomized(seed=3, **kw).sampled_blocks
        assert PartiallyRandomized(seed=3, **kw).sampled_blocks != PartiallyRandomized(seed=4, **kw).sampled_blocks


class TestValidation:

    KW = dict(pauli_terms=TERMS, time=TIME, num_head=1, num_cycles=2, num_samples=2)

    @pytest.mark.parametrize("change", [dict(pauli_terms=()), dict(num_head=-1), dict(num_head=5), dict(num_cycles=0),
                                        dict(num_samples=-1), dict(backend="bogus"), dict(order=3),
                                        dict(pauli_terms=(("Z", 1.0), ("XX", 1.0)), num_head=1)])
    def test_invalid_inputs_raise(self, change):
        with pytest.raises(ValueError):
            PartiallyRandomized(**{**self.KW, **change})

    def test_zero_weight_tail_raises(self):
        with pytest.raises(ValueError):
            PartiallyRandomized(pauli_terms=(("Z", 1.0), ("X", 0.0)), time=1.0, num_head=1, num_cycles=1, num_samples=1)

    def test_mean_unitary_validates(self):
        with pytest.raises(ValueError):
            pr_mean_unitary(TERMS, TIME, 1, 2, 2, backend="bogus")

    def test_str(self):
        assert "L_D=1, r=2, s=2" in str(PartiallyRandomized(**self.KW))
