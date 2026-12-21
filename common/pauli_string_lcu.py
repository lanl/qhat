import cirq
import numpy as np
from typing import Dict

from qualtran import (
    Bloq,
    BloqBuilder,
    SoquetT,
)
from qualtran._infra.registers import Signature
from qualtran.bloqs.block_encoding import LCUBlockEncoding
from qualtran.bloqs.multiplexers.select_pauli_lcu import SelectPauliLCU
from qualtran.bloqs.state_preparation import StatePreparationAliasSampling

from pyLIQTR.BlockEncodings import VALID_ENCODINGS
from pyLIQTR.BlockEncodings.PauliStringLCU import PauliStringLCU as PyLIQTRPauliStringLCU_orig

# -------------------------------------------------------------------------------------------------

def _require_energy_error(energy_error):
    if energy_error is None:
        raise ValueError(
            "The Pauli LCU block encoding needs energy_error (set unitary.energy_error in the "
            "configuration), because it sets the precision of the alias sampling.")

class PauliStringLCU(LCUBlockEncoding):

    def __init__(self, hamiltonian, prepare_type=None, energy_error=None, **kwargs):

        _require_energy_error(energy_error)

        from qhat.common.terms.identity_term import IdentityTerm
        from qhat.common.terms.single_pauli_term import SinglePauliTerm
        for term in hamiltonian.terms():
            if not isinstance(term, (SinglePauliTerm, IdentityTerm)):
                raise ValueError("When using the PauliStringLCU block encoding, the Hamiltonian "
                                 "needs to be decomposed into single Pauli string terms (or the "
                                 f"identity).  Got a term of type {type(term)}: {term}.")
        # TODO: The identity adds |c| to the LCU normalization (alpha); remove it as an energy
        #       shift instead.
        pauli_terms = [cirq.DensePauliString(pstr.to_dense(), coefficient=coeff)
                       for term in hamiltonian.terms()
                       for pstr, coeff in term.to_pauli_strings().items()]

        ##  n_terms   :   Number of problem terms
        ##  n_pad     :   Number of padding terms
        ##  n_tot     :   Total number of terms
        ##
        n_terms  =  len(pauli_terms)
        n_tot    =  2**(int(np.ceil(np.log2(n_terms))))
        n_pad    =  n_tot - n_terms

        weights = [np.abs(t.coefficient) for t in pauli_terms]
        alpha = np.sum(weights)

        selection_bitsize = int(np.ceil(np.log2(n_tot)))

        eps = energy_error / (2 * np.sqrt(2) * alpha * n_terms)

        select = SelectPauliLCU(
                     selection_bitsize=selection_bitsize,
                     target_bitsize=hamiltonian.num_qubits(),
                     select_unitaries=pauli_terms,
                 )

        if prepare_type is None:
            # The following ought to work, but doesn't -
            # see https://github.com/quantumlib/Qualtran/issues/1045
            #prepare = StatePreparationViaRotations(
            #              phase_bitsize = 4,
            #              state_coefficients = weights,
            #          )
            raise NotImplementedError("PauliStringLCU")

        elif prepare_type=='AS':
            prepare = StatePreparationAliasSampling.from_lcu_probs(
                          lcu_probabilities=weights,
                          probability_epsilon=eps,
                      )

        else:
            raise ValueError(
                f"Unsupported prepare_type {prepare_type!r} for PauliStringLCU; only 'AS' is "
                "implemented.")

        super().__init__(
            alpha=alpha, epsilon=eps,
            select=select, prepare=prepare
        )

    # Add aliases for 'select' and 'prepare' to match PyLIQTR
    @property
    def _select_gate(self):
        return self.select

    @property
    def _prepare_gate(self):
        return self.prepare

    # Backport corrected LCUBlockEncoding method from v0.5.0
    def build_composite_bloq(self, bb: 'BloqBuilder', **soqs: SoquetT) -> Dict[str, 'SoquetT']:
        def _extract_soqs(bloq: Bloq) -> Dict[str, 'SoquetT']:
            return {reg.name: soqs.pop(reg.name) for reg in bloq.signature.lefts()}

        soqs |= bb.add_d(self.prepare, **_extract_soqs(self.prepare))
        soqs |= bb.add_d(self.select, **_extract_soqs(self.select))
        soqs |= bb.add_d(self.prepare.adjoint(), **_extract_soqs(self.prepare.adjoint()))
        return soqs

# -------------------------------------------------------------------------------------------------

# wrapper to add bugfixes to PyLIQTR's class
class PyLIQTRPauliStringLCU(PyLIQTRPauliStringLCU_orig):
    # use energy_error to determine probability_eps
    def __init__(self,ProblemInstance, prepare_type=None, energy_error=None, **kwargs):
        _require_energy_error(energy_error)
        alpha = ProblemInstance.get_alpha()
        n_terms = ProblemInstance.n_terms(VALID_ENCODINGS.PauliLCU)
        eps = energy_error / (2 * np.sqrt(2) * alpha * n_terms)
        super().__init__(ProblemInstance, prepare_type, probability_eps=eps, **kwargs)

    # correct ordering of Signature registers
    @property
    def signature(self):
        return Signature(
            [*self.control_registers, *self.selection_registers,
             *self.junk_registers, *self.target_registers] )
