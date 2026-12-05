from typing import Optional

from qhat.common.pauli_string import as_pauli_string
from qhat.common.terms.identity_term import IdentityTerm
from qhat.common.terms.single_pauli_term import SinglePauliTerm

def pauli_term(pauli_string, coefficient, num_qubits: Optional[int] = None,
               with_spectral_data: bool = True):
    """Build an `IdentityTerm` if the Pauli string is the identity, else a `SinglePauliTerm`.

    `pauli_string` is a PauliString, a dense string, or sparse operators (which need `num_qubits`).
    This is a separate module from the term classes because `IdentityTerm` imports
    `SinglePauliTerm`.
    """
    pauli_string = as_pauli_string(pauli_string, num_qubits)
    if pauli_string.is_identity():
        return IdentityTerm(
            pauli_string.num_qubits, coefficient, with_spectral_data=with_spectral_data)
    return SinglePauliTerm(pauli_string, coefficient, with_spectral_data=with_spectral_data)
