"""
How the occupation numbers of a fermionic register are stored in qubits.

The native fermionic terms are written on occupation numbers.  Jordan-Wigner (JW) stores orbital p
in qubit p.  Bravyi-Kitaev (BK) stores qubit p as the parity of a set of occupations, a linear map
over GF(2): the encoded state is |M n> for the occupations n.  Any other mapping can label a term
but has no matrix or circuit implementation here.
"""

from typing import Callable, List, Optional, Tuple

import attrs
import numpy as np
from openfermion import bravyi_kitaev, jordan_wigner
from openfermion.transforms import bravyi_kitaev_code


@attrs.frozen
class FermionEncoding:
    """The encoding of a register: "JW", "BK", or a custom mapping that is only a label.

    E.g. on 4 orbitals BK maps occupations (n_0, n_1, n_2, n_3) to qubits
    (n_0, n_0 + n_1, n_2, n_0 + n_1 + n_2 + n_3) mod 2.  `mapping` is the callable of a custom
    encoding (an `InteractionOperator` to `QubitOperator` function, as in
    `Hamiltonian.from_fermionic_second_quantization`); it is kept only so that two different
    custom mappings are different encodings.
    """

    name: str
    mapping: Optional[Callable] = None

    @property
    def has_implementation(self) -> bool:
        """True for JW and BK: they have matrices and circuits here."""
        return self.mapping is None

    def binary_matrix(self, num_qubits: int, operation: str) -> np.ndarray:
        """The 0/1 matrix M with encoded qubit p = sum_j M[p, j] n_j mod 2, as an int array.

        `operation` (e.g. "a circuit") names what was requested, for the error that a custom
        mapping raises (NotImplementedError).  JW gives the identity.
        """
        if not self.has_implementation:
            raise NotImplementedError(
                f"The custom fermion encoding {self.name!r} has no implementation of "
                f"{operation}; only \"JW\" and \"BK\" do.")
        if self.name == "JW":
            return np.eye(num_qubits, dtype=int)
        return np.asarray(bravyi_kitaev_code(num_qubits).encoder.toarray(), dtype=int) % 2

    def basis_permutation(self, num_qubits: int, operation: str) -> np.ndarray:
        """`image[i]`: the index of the encoded basis state of occupation state i.

        Indices put qubit 0 first (most significant).  E.g. BK on 2 orbitals maps occupations
        (0, 1) to qubits (0, 1) and (1, 0) to (1, 1), so `image` is [0, 1, 3, 2].
        """
        matrix = self.binary_matrix(num_qubits, operation)
        weights = 1 << np.arange(num_qubits - 1, -1, -1)
        image = np.zeros(2 ** num_qubits, dtype=int)
        for index in range(2 ** num_qubits):
            occupations = (index // weights) % 2
            image[index] = int(((matrix @ occupations) % 2) @ weights)
        return image

    def decoding_cnots(self, num_qubits: int, operation: str) -> List[Tuple[int, int]]:
        """(control, target) CNOTs, in order, that turn the encoded state back into occupations.

        Gaussian elimination of M over GF(2): each row operation "row t += row c" is a CNOT from
        qubit c onto qubit t.  The encoding is these gates in reverse order (each is its own
        inverse).  JW needs none.
        """
        matrix = self.binary_matrix(num_qubits, operation).copy()
        gates = []
        for column in range(num_qubits):
            if not matrix[column, column]:
                source = next(r for r in range(column + 1, num_qubits) if matrix[r, column])
                matrix[column] ^= matrix[source]
                gates.append((source, column))
            for row in range(num_qubits):
                if row != column and matrix[row, column]:
                    matrix[row] ^= matrix[column]
                    gates.append((column, row))
        return gates

    def __str__(self) -> str:
        return self.name


JW = FermionEncoding("JW")
BK = FermionEncoding("BK")


def as_encoding(encoding) -> FermionEncoding:
    """A `FermionEncoding` from one, from "JW" or "BK", or from a custom mapping callable.

    Raises ValueError for any other string and TypeError for other objects.  OpenFermion's
    `jordan_wigner` and `bravyi_kitaev` functions are JW and BK.  Any other callable is a custom
    encoding named after the callable.
    """
    if isinstance(encoding, FermionEncoding):
        return encoding
    if isinstance(encoding, str):
        if encoding == "JW":
            return JW
        if encoding == "BK":
            return BK
        raise ValueError(f"Unknown fermion encoding {encoding!r}; expected \"JW\" or \"BK\" "
                         f"(or a mapping function).")
    if encoding is jordan_wigner:
        return JW
    if encoding is bravyi_kitaev:
        return BK
    if callable(encoding):
        return FermionEncoding(getattr(encoding, "__name__", "custom"), encoding)
    raise TypeError(f"A fermion encoding must be \"JW\", \"BK\", a FermionEncoding or a mapping "
                    f"function, not {encoding!r}.")
