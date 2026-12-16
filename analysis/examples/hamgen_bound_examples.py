"""
Write the small tensor files used by the `bounds_*.config` examples.

Each file holds a pure-fermion Hamiltonian in the default "openfermion" convention, where
H = sum_pq h1[p,q] a+_p a_q + sum_pqrs h2[p,q,r,s] a+_p a+_q a_r a_s.  The three files show
how the two spectrum bounds that `compute_spectrum_bounds()` intersects can trade places:

  bounds_native_tighter.npz  g n_0 n_1                      native [0, g], Pauli [-g/2, g]
  bounds_pauli_tighter.npz   n_0 + n_1 - 2 n_0 n_1          native [-2, 2], Pauli [0, 1]
  bounds_split.npz           g n_0 n_1 + n_2 + n_3 - 2 n_2 n_3
                             native [-2, g + 2], Pauli [-g/2, g + 1]: for g > 4 the lower
                             bound comes from the native terms, the upper bound from the Pauli
                             strings

Run from the analysis directory:  python3.11 examples/hamgen_bound_examples.py
"""

from pathlib import Path

import numpy as np

COUPLING = 5.3      # must exceed 4 for the split example: its Pauli lower bound is -g/2 < -2


def number_product(h2, p, q, coefficient):
    """Add coefficient * n_p n_q to the two-body tensor.  The operator a+_p a+_q a_q a_p equals
    a+_q a+_p a_p a_q, so each of the two tensor entries holds half the coefficient."""
    h2[p, q, q, p] += coefficient / 2
    h2[q, p, p, q] += coefficient / 2


def write(path, num_orbitals, number_terms, products):
    h1 = np.zeros((num_orbitals,) * 2)
    h2 = np.zeros((num_orbitals,) * 4)
    for p, coefficient in number_terms:
        h1[p, p] += coefficient
    for p, q, coefficient in products:
        number_product(h2, p, q, coefficient)
    np.savez(path, one_body=h1, two_body=h2)


if __name__ == "__main__":
    here = Path(__file__).parent
    write(here / "bounds_native_tighter.npz", 2, [], [(0, 1, COUPLING)])
    write(here / "bounds_pauli_tighter.npz", 2, [(0, 1.0), (1, 1.0)], [(0, 1, -2.0)])
    write(here / "bounds_split.npz", 4, [(2, 1.0), (3, 1.0)],
          [(0, 1, COUPLING), (2, 3, -2.0)])
