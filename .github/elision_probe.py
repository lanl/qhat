"""Temporary CI diagnostic (branch bkk_ci_numpy_elision_probe; delete after use).

Question: on CI's Python 3.14 + numpy 1.26.4 (built from source), does numpy's temporary elision
reuse arrays that are still in use?  That would explain the BK, two-sign-qubit failures of
`test_sign_controlled_acts_on_the_orbitals_only`: only those unitaries reach the 256 KiB
elision threshold (128 x 128 complex128).
"""

import sys
import tracemalloc

import numpy as np

THRESHOLD = 256 * 1024   # numpy's NPY_MIN_ELIDE_BYTES


def report(label, ok):
    print(f"{'ok      ' if ok else 'MISFIRE '} {label}")
    return ok


def elision_is_active():
    """True if (a + 1) + 1 reuses the first temporary (peak of one extra array, not two)."""
    a = np.ones(2 ** 20)
    tracemalloc.start()
    b = ((a + 1) + 1) + 1
    peak = tracemalloc.get_traced_memory()[1] / a.nbytes
    tracemalloc.stop()
    del b
    return peak < 1.5, peak


def local_survives(n, dtype):
    a = np.ones(n, dtype=dtype)
    b = a + 1
    return bool(a[0] == 1 and b[0] == 2)


def add_one(x):
    return x + 1


def argument_survives(n, dtype):
    a = np.ones(n, dtype=dtype)
    add_one(a)
    return bool(a[0] == 1)


def multiply_survives(n, dtype):
    a = np.full(n, 2, dtype=dtype)
    b = a * a
    c = b * (1 + 0j)
    return bool(a[0] == 2 and b[0] == 4 and c[0] == 4)


class Holder:
    def __init__(self, n, dtype):
        self.array = np.ones(n, dtype=dtype)


def attribute_survives(n, dtype):
    h = Holder(n, dtype)
    b = h.array + 1
    return bool(h.array[0] == 1 and b[0] == 2)


def contraction_errors():
    """The failing test's two contractions for k = 1 and 2 sign qubits."""
    from scipy.linalg import expm
    from qhat.common.terms.hermitian_monomial_term import HermitianMonomialTerm
    results = {}
    for k in (1, 2):
        signed = HermitianMonomialTerm(5, (0, 3), -0.73, encoding="BK").sign_controlled()
        for _ in range(k - 1):
            signed = signed.sign_controlled()
        bloq = signed.generate_evolution_operator(0.41, 1.3)
        expected = expm(-1j * 0.41 / 1.3 * signed.to_dense_matrix())
        results[k] = (np.max(np.abs(bloq.tensor_contract() - expected)),
                      np.max(np.abs(bloq.decompose_bloq().tensor_contract() - expected)),
                      expected.nbytes)
    return results


def main():
    print(f"Python {sys.version}")
    print(f"numpy {np.__version__} from {np.__file__}")
    active, peak = elision_is_active()
    print(f"temporary elision: {'ACTIVE' if active else 'inactive'} (peak {peak:.1f} arrays)")
    all_ok = True
    for dtype in (float, complex):
        for n_bytes in (THRESHOLD // 4, THRESHOLD, 4 * THRESHOLD):
            n = n_bytes // np.dtype(dtype).itemsize
            size = f"{np.dtype(dtype).name} {n_bytes // 1024} KiB"
            all_ok &= report(f"local      {size}", local_survives(n, dtype))
            all_ok &= report(f"argument   {size}", argument_survives(n, dtype))
            all_ok &= report(f"multiply   {size}", multiply_survives(n, dtype))
            all_ok &= report(f"attribute  {size}", attribute_survives(n, dtype))
    for k, (direct, decomposed, nbytes) in contraction_errors().items():
        print(f"BK monomial, {k} sign qubit(s), unitary {nbytes // 1024} KiB: "
              f"tensor_contract error {direct:.2e}, decompose_bloq().tensor_contract error "
              f"{decomposed:.2e}")
    print("RESULT:", "no misfire seen" if all_ok else "elision MISFIRE seen")


if __name__ == "__main__":
    main()
