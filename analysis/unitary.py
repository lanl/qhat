import logging
import math
from typing import Dict
import cirq
import numpy as np
from openfermion import InteractionOperator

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
from pyLIQTR.BlockEncodings.DoubleFactorized import DoubleFactorized
from pyLIQTR.BlockEncodings.LinearT import Fermionic_LinearT
from pyLIQTR.BlockEncodings.PauliStringLCU import PauliStringLCU as PyLIQTRPauliStringLCU_orig
from pyLIQTR.ProblemInstances.ChemicalHamiltonian import ChemicalHamiltonian

from qhat.analysis.config_types import UnitaryConfiguration
from qhat.analysis.ordering import fresh_ordering_seed, reorder_terms
from qhat.analysis.utils import value
from qhat.common.controls import DEFAULT_CONTROLLED_ROTATION_METHOD, DEFAULT_MULTI_CONTROL_METHOD
from qhat.common.terms.base_term import shared_term_families
from qhat.common.terms.identity_term import IdentityTerm
from qhat.common.hermiticity import DEFAULT_RTOL, max_relative_imaginary, require_real_scalar

logger = logging.getLogger(__name__)

# -------------------------------------------------------------------------------------------------

class PauliStringLCU(LCUBlockEncoding):

    def __init__(self, hamiltonian, prepare_type=None, energy_error=None, **kwargs):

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

# -------------------------------------------------------------------------------------------------

def encode_linear_t(
        config_unitary: UnitaryConfiguration,
        hamiltonian):

    logger.verbose("Encoding with fermionic linear-T block encoding from pyLIQTR.")

    raise NotImplementedError()

    # TODO: Needs to be ElectronicStructure instead of ChemicalHamiltonian.  Unfortunately,
    #       ElectronicStructure is hard-coded to work with data files generated by PEST instead of
    #       a Hamiltonian object constructed with pySCF.
    problem_instance = ChemicalHamiltonian(mol_ham=hamiltonian, mol_name="molecular hamiltonian")
    # TODO: Do we want to exercise any of the other options to Fermionic_LinearT?
    return Fermionic_LinearT(
            ProblemInstance=problem_instance,
            energy_error=config_unitary.energy_error
            )

# -------------------------------------------------------------------------------------------------

def encode_pauli_lcu(
        config_unitary: UnitaryConfiguration,
        hamiltonian):

    if config_unitary.use_library.lower() == "pyliqtr":
        return encode_pauli_lcu_pyliqtr(config_unitary, hamiltonian)
    elif config_unitary.use_library.lower() == "qualtran":
        return encode_pauli_lcu_qualtran(config_unitary, hamiltonian)
    else:
        raise ValueError(f"Invalid unitary library \"{config_unitary.use_library}\".")

# -------------------------------------------------------------------------------------------------

def encode_pauli_lcu_pyliqtr(
        config_unitary: UnitaryConfiguration,
        hamiltonian):

    logger.verbose(
            "Encoding with Pauli linear-combination-of-unitaries block encoding from pyLIQTR.")

    # TODO: If every encoding method wraps the hamiltonian in the ChemicalHamiltonian class, then I
    #       should move that wrapping step to the part of the code that generates the hamiltonian.
    #       Then I can do things like have the hamiltonian part of the code return a simplified
    #       test object.  But note that Fermionic_LinearT requires an ElectronicStruture instead of
    #       a ChemicalHamiltonian (see details in encode_linear_t for current problems there).  Can
    #       the ElectronicStructure be wrapped in a ChemicalHamiltonian?  Can methods other than
    #       Linear T use an ElectronicStructure?
    problem_instance = ChemicalHamiltonian(
            mol_ham=hamiltonian.core_operator(),
            mol_name="molecular hamiltonian")
    # TODO: Do we want to exercise any of the other options to PauliStringLCU?
    return PyLIQTRPauliStringLCU(
            ProblemInstance=problem_instance,
            # TODO: Setting `prepare_type='AS'` might give the alias sampling Obenland mentioned?
            prepare_type='AS',
            energy_error=config_unitary.energy_error
            )

# -------------------------------------------------------------------------------------------------

def encode_pauli_lcu_qualtran(
        config_unitary: UnitaryConfiguration,
        hamiltonian):

    logger.verbose(
            "Encoding with Pauli linear-combination-of-unitaries block encoding from Qualtran.")

    return PauliStringLCU(
            hamiltonian=hamiltonian,
            prepare_type='AS',
            energy_error=config_unitary.energy_error
            )

# -------------------------------------------------------------------------------------------------

def encode_double_factorization(
        config_unitary: UnitaryConfiguration,
        hamiltonian) -> DoubleFactorized:

    logger.verbose("Encoding with double-factorized block encoding from pyLIQTR.")

    # pyLIQTR's double factorization keeps only the real part of the integrals (see issue #115).
    core = hamiltonian.core_operator()
    if isinstance(core, InteractionOperator):
        for label, tensor in (("one-body", core.one_body_tensor), ("two-body", core.two_body_tensor)):
            ratio = max_relative_imaginary(tensor)
            if ratio > DEFAULT_RTOL:
                raise NotImplementedError(
                    f"Double factorization does not support complex integrals: the {label} "
                    f"tensor has max |imag| / max |element| = {ratio:.3g}.  Use another unitary "
                    "encoding, such as ramped Trotter.")

    # TODO: We need to process the Hamiltonian into a ChemicalHamiltonian.  Under what conditions
    #       can that happen?  Purely-fermionic only?
    problem_instance = ChemicalHamiltonian(
            mol_ham=core,
            mol_name="molecular hamiltonian")
    # TODO: Do we want to exercise any of the other options to DoubleFactorized?
    return DoubleFactorized(
            ProblemInstance=problem_instance,
            energy_error=config_unitary.energy_error
            )

# -------------------------------------------------------------------------------------------------

def encode_ramped_trotter(
        config_unitary: UnitaryConfiguration,
        hamiltonian,
        tevol_hbar):

    if getattr(config_unitary, "trotter_implementation", None) is not None:
        logger.warning("unitary.trotter_implementation is obsolete (\"flattened\" is the only "
                       "implementation) and can be removed.")

    if getattr(config_unitary, "error_scale", None) is not None:
        logger.warning("unitary.error_scale is obsolete (the error coefficients are not scaled) "
                       "and can be removed.")

    logger.verbose("Encoding with ramped-trotterization method from `common`.")

    tevol_hbar = require_real_scalar("evolution time t/hbar", tevol_hbar)
    if tevol_hbar <= 0.0:
        raise ValueError(f"Evolution time t/hbar must be positive, got {tevol_hbar}.")
    logger.info(f"-- using timestep = {tevol_hbar}")

    # The term order is a choice of the Trotter encoding (the Hamiltonian itself is not modified).
    # It is computed here, before the error bounds, because the second-order coefficient C2 sums
    # over i > k and j > k and so depends on the order: the bounds must see the same order that the
    # circuit uses.  Doing it first also makes an unsupported ordering_method fail before the
    # expensive bounds run, as does a seed given with a method that does not use one.
    ordering_method = config_unitary.ordering_method
    ordering_seed = getattr(config_unitary, "ordering_seed", None)
    seed_chosen_by_qhat = ordering_method == "random" and ordering_seed is None
    if seed_chosen_by_qhat:
        ordering_seed = fresh_ordering_seed()  # logged below; the user's settings are not changed
    ordered_terms = reorder_terms(hamiltonian.terms(), ordering_method, seed=ordering_seed)
    if seed_chosen_by_qhat:
        logger.info(f"-- term ordering: random, seed {ordering_seed} chosen by QHAT "
                    f"(set unitary.ordering_seed = {ordering_seed} to reproduce this ordering)")
    elif ordering_method == "random":
        logger.info(f"-- term ordering: random, seed {ordering_seed}")
    else:
        logger.info("-- term ordering: "
                    + ("input order" if ordering_method is None else str(ordering_method)))

    # Check if user provided manual step count
    user_provided_steps = (hasattr(config_unitary, 'trotter_steps') and
                          config_unitary.trotter_steps is not None)

    # Get the requested Trotter order/method
    requested_order = config_unitary.trotter_order

    if user_provided_steps:
        # User provided step count manually - allow any method from the implementation
        Nsteps = config_unitary.trotter_steps
        logger.info(f"-- User provided number of Trotter steps: {Nsteps}")

        if requested_order is None:
            raise ValueError(
                "When providing trotter_steps manually, you must also specify trotter_order."
            )

        # When steps are provided, we use the requested method directly
        method = requested_order.lower()
        logger.info(f"-- Using user-specified Trotter method: {method}")

    else:
        # Auto-calculate optimal step count - only certain methods support this
        # Compute the number of Trotter steps based on the Trotter error from arXiv:1912.08854v3
        # Using fast implementation for better performance (100-150x more samples per second)
        from qhat.analysis.trotter_coefficients_fast import trotter_error_estimator_fast

        # The native fermionic family is bounded from the terms themselves; everything else goes
        # through Pauli strings.  `shared_term_families` also rejects a mixture of families.
        families = shared_term_families(ordered_terms)
        native_terms = families is not None and "fermionic" in families
        # Only first order needs no C2 (the double brackets are the expensive part).
        first_order_only = requested_order is not None and requested_order.lower() == "first order"

        if native_terms:
            # TODO: Monte Carlo sampling for native terms, and unifying this dispatch with the
            #       Pauli estimator path (shared error-budget and step handling), are a future
            #       task.  Until then the native evaluator is exact and ignores the
            #       error_coeff_* options.
            from qhat.analysis.fermionic_trotter_coefficients import (
                fermionic_trotter_error_coefficients)
            logger.info("-- Error coefficient computation: exact evaluation on the native "
                        "fermionic terms")
            logger.info("-- error_coeff_mode, error_coeff_auto_exact and error_coeff_time_limit "
                        "do not apply to native fermionic terms and were not used")
            c1, c2 = fermionic_trotter_error_coefficients(
                [term for term in ordered_terms if not isinstance(term, IdentityTerm)],
                second_order=not first_order_only)
        else:
            # Read error coefficient computation mode from config (with defaults for unset options)
            error_coeff_mode = getattr(config_unitary, 'error_coeff_mode', 'monte_carlo')
            error_coeff_auto_exact = getattr(config_unitary, 'error_coeff_auto_exact', False)
            error_coeff_time_limit = getattr(config_unitary, 'error_coeff_time_limit', 60)

            # Validate user configuration
            if error_coeff_mode not in ['monte_carlo', 'exact']:
                logger.warning(f"Invalid error_coeff_mode='{error_coeff_mode}', using 'monte_carlo'")
                error_coeff_mode = 'monte_carlo'

            logger.info(f"-- Error coefficient computation mode: {error_coeff_mode}")
            if error_coeff_mode == 'monte_carlo' and error_coeff_auto_exact:
                logger.info(f"-- Auto-switch to exact coefficient computation: enabled")
            logger.info(f"-- Error coefficient time limit: {error_coeff_time_limit}s")

            # Compute error coefficients with user-specified mode
            # TODO: We need to think about if we should compute the commutators based on the actual
            #       terms used, and how to make that performant.  There's the "every term is the same
            #       kind" case (e.g., all second-quantization operators, although some are one-body and
            #       some are two-body; or all energy operators, although on is diagonal and the other
            #       is circulant) and there's also the general case (any and all types of operators may
            #       show up in the same Hamiltonian).
            #       -- Computing the error bound based on the terms actually used in the Hamiltonian is
            #          probably the most correct thing to do.
            #       -- If we stick with computing error bounds based on Pauli strings, is that
            #          over-estimating the error, under-estimating the error, or unclear?
            #       For now, we're collapsing down to Pauli strings to compute the coefficients.  This
            #       is sufficient for the current state where the only type of term is single Pauli
            #       strings.  Going forward, this will likely need to be improved.
            # The identity commutes with everything, so it adds exactly 0 to the commutator sums but
            # would still inflate N (the number of terms, hence pairs, triples and sampling).
            # Trotterization applies it once outside the sequence, so leave it out here.
            # TODO: Terms that are not Pauli strings but contain an identity component (a nonzero
            #       spectral midpoint) are not factored out yet; they are still counted in full.
            from openfermion import QubitOperator
            # Same conversion as `Hamiltonian.to_pauli_strings` (equal strings from different terms
            # are summed, at the position of their first appearance), but over the ordered terms.
            ordered_pauli_strings = {}
            for term in ordered_terms:
                for pstr, coeff in term.to_pauli_strings().items():
                    ordered_pauli_strings[pstr] = ordered_pauli_strings.get(pstr, 0) + coeff
            c1, c2 = trotter_error_estimator_fast(
                list(QubitOperator(pstr.to_sparse(), coeff)
                     for pstr, coeff in ordered_pauli_strings.items()
                     if not pstr.is_identity()),
                error_coeff_time_limit,
                mode=error_coeff_mode,
                auto_exact=error_coeff_auto_exact
            )
        c1 = require_real_scalar("Trotter error coefficient C1", c1)
        if c2 is not None:     # None: native first order, where C2 was not computed
            c2 = require_real_scalar("Trotter error coefficient C2", c2)
        logger.info(f"-- Trotter error coefficients: C1 = {c1}, C2 = {c2}")
        if config_unitary.energy_error is None:
            raise ValueError("Automatic Trotter step selection needs unitary.energy_error.")
        energy_error = require_real_scalar("unitary.energy_error", config_unitary.energy_error)
        logger.info(f"-- allowable energy error = {energy_error} Hartrees")
        logger.info(f"-- effective energy range = {2 * math.pi / tevol_hbar} Hartrees")
        eps_trotter = energy_error * tevol_hbar / (2 * math.pi)
        logger.info(f"-- allowable fractional Trotter error = {eps_trotter}")
        # use energy_error here instead of eps_trotter, because these equations are derived in
        # terms of the absolute energy error rather than the fractional energy error
        s1 = tevol_hbar * c1 / energy_error
        s2 = None if c2 is None else tevol_hbar * math.sqrt(c2 / energy_error)
        logger.info(f"-- Trotter step count: s1 = {s1}, s2 = {s2}")

        # Cost factors: r1=1 (single ramp), r2=2 (forward+backward)
        r1 = 1
        r2 = 2

        if requested_order is not None:
            # User explicitly requested a specific order for auto-calculation
            if requested_order.lower() == "first order":
                method = "first order"
                Nsteps0 = s1
                ramps_per_step = 1
            elif requested_order.lower() == "second order":
                method = "second order"
                Nsteps0 = s2
                ramps_per_step = 2
            elif requested_order.lower() == "fourth order":
                # Fourth-order step count using C2-based heuristic
                # NOTE: This is an approximation provided by Claude (not human verified) since we don't
                #       compute the exact C4 coefficient
                x = c2 / energy_error
                s4 = tevol_hbar * x ** (1.0/3.0)
                logger.warning(
                    "Fourth-order step count (s4) uses an APPROXIMATION based on C2, not an exact C4 "
                    "coefficient. Unlike first-order (C1) and second-order (C2), this is a heuristic "
                    "estimate and may be less accurate."
                )
                logger.info(f"-- Fourth-order step count: s4 = {s4}")
                method = "fourth order"
                Nsteps0 = s4
                ramps_per_step = 10
            else:
                raise ValueError(
                    f"Invalid trotter_order '{requested_order}' for automatic step calculation. "
                    f"Only 'first order', 'second order', and 'fourth order' have step auto-calculation. "
                    f"To use other methods (third, eighth order, etc.), provide trotter_steps manually."
                )
            logger.info(f"-- User requested {method}")
        else:
            # Auto-select between first and second order based on cost
            # -- Fourth order is excluded because the step estimate is not as reliable.  It should be
            #    added here once we have a better calculation of C4 and therefore s4.
            method = "second order"
            Nsteps0 = s2
            ramps_per_step = 2
            if r1 * s1 < r2 * s2:
                method = "first order"
                Nsteps0 = s1
                ramps_per_step = 1
            logger.verbose("-- auto selecting order based on unoptimized ramp count")

        Nsteps = max(1, math.ceil(Nsteps0))
        logger.info(f"-- Trotter recommendation: use {method} formula with {Nsteps} steps ({Nsteps0})")
        logger.verbose(f"-- unoptimized ramp count = {Nsteps * ramps_per_step}")

    from qhat.common.trotter_flattened import build_ramped_trotterized_unitary
    tensor_contraction_method = getattr(config_unitary, 'tensor_contraction_method', None)
    multi_control_method = getattr(config_unitary, 'multi_control_method', None)
    controlled_rotation_method = getattr(config_unitary, 'controlled_rotation_method', None)
    return build_ramped_trotterized_unitary(
            ordered_terms,
            method,
            tevol_hbar,
            Nsteps,
            combine_terms=config_unitary.trotter_combine_terms,
            tensor_contraction_method=tensor_contraction_method,
            multi_control_method=multi_control_method or DEFAULT_MULTI_CONTROL_METHOD,
            controlled_rotation_method=(controlled_rotation_method
                                        or DEFAULT_CONTROLLED_ROTATION_METHOD))

# -------------------------------------------------------------------------------------------------

def encode_qdrift(
        config_unitary: UnitaryConfiguration,
        hamiltonian,
        tevol_hbar):

    from qhat.common.qdrift import QDrift

    logger.verbose("Encoding with qDRIFT (randomized product formula) from `common`.")

    # Unlike ramped Trotterization, qDRIFT has no user-facing timestep override: the block
    # time is always the preliminary evolution time computed by the driver.
    timestep = tevol_hbar
    assert timestep >= 0.0
    logger.info(f"-- timestep = {timestep}")

    # TODO: qDRIFT samples Pauli strings, so for now collapse the terms down to Pauli strings
    #       via the bridge method; this should sample from the terms directly instead.
    # TODO: The identity is sampled like any other term, so it adds |c| to lambda and increases
    #       the sample count; apply it once as a phase or energy shift instead.
    pauli_strings = {pstr.to_dense(): coeff
                     for pstr, coeff in hamiltonian.to_pauli_strings().items()}
    # Note: unlike ramped Trotterization, no reordering is applied here. qDRIFT samples terms
    # with replacement, so the order of the input list has no effect on the resulting circuit
    # distribution.

    assert config_unitary.energy_error is not None
    logger.info(f"-- allowable energy error = {config_unitary.energy_error} Hartrees")
    logger.info(f"-- effective energy range = {2 * math.pi / timestep} Hartrees")
    # Same energy-error-to-fractional-error conversion used by encode_ramped_trotter, so that
    # `energy_error` means the same thing across unitary encoding methods.
    eps_qdrift = config_unitary.energy_error * timestep / (2 * math.pi)
    logger.info(f"-- allowable fractional qDRIFT error = {eps_qdrift}")

    qdrift = QDrift.from_error_budget(
            pauli_terms=tuple(pauli_strings.items()),
            time=timestep,
            epsilon=eps_qdrift,
            seed=config_unitary.seed)
    logger.info(f"-- qDRIFT: lambda = {qdrift.lambda_}, num_samples = {qdrift.num_samples}")

    return qdrift

# -------------------------------------------------------------------------------------------------

def encode_as_unitary(
        config_unitary: UnitaryConfiguration,
        hamiltonian,
        tevol_hbar):

    logger.info("Beginning to encode the Hamiltonian as a unitary.")

    if config_unitary.method.lower() in ("double factorization", "double-factorization"):
        return encode_double_factorization(config_unitary, hamiltonian)
    elif config_unitary.method.lower() in ("pauli lcu", "pauli-lcu", "paulilcu",):
        return encode_pauli_lcu(config_unitary, hamiltonian)
    elif config_unitary.method.lower() in ("linear t", "linear-t", "lineart",):
        return encode_linear_t(config_unitary, hamiltonian)
    elif config_unitary.method.lower() in ("first quantization",):
        # TODO: This will be important for Marian's team.  Something is available in pyLIQTR, but
        #       I've not yet looked to see how it works.
        #       -- I'm not sure if it's correct to break first quantization out as a separate
        #          encoding method.  I now suspect that it will probably be part of defining the
        #          Hamiltonian, and then any Hamiltonian will be eligible for encoding to
        #          unitaries.  But I've not confirmed this.
        raise NotImplementedError()
    elif config_unitary.method.lower() in ("ramped trotter"):
        return encode_ramped_trotter(config_unitary, hamiltonian, tevol_hbar)
    elif config_unitary.method.lower() in ("qdrift",):
        return encode_qdrift(config_unitary, hamiltonian, tevol_hbar)
    else:
        raise ValueError(f"Invalid unitary encoding method \"{config_unitary.method}\".")
