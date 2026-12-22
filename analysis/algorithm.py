# pyLIQTR provides the following phase estimation tools
# -- PhaseEstimation.pe.PhaseEstimation: Only works for Trotterization, has not been a priority for
#    the pyLIQTR team to develop this to run efficiently
# -- qubitization.phase_estimation.QubitizedPhaseEstimation: Our double-factorization script uses
#    this.  Currently it's unclear to me if this is restricted to "qubitized" methods, and what
#    pyLIQTR consideres a "qubitized" method or not (because I need to understand "qubitization"
#    better).
#    -- QubitizedWalkOperator
#    -- n = 1...precision
#       -- QubitizedReflection
#       -- QubitizedWalkOperator (2^n times)
#       -- QubitizedReflection
# I once traced PhaseEstimation and it does not follow the "usual" phase estimation algorithm
# design.  The QubitizedPhaseEstimation involves quantum walk operators (add that to my list of
# things to learn about), and it's not clear if it follows the usual phase estimation algorithm or
# not.
# 
# This Qualtran issue provides nice links to the "standard" version and the "walk" version
# (although at a quick glance it looks as though both use multiple ancilla qubits, while both
# pyLIQTR versions use a single ancilla qubit): https://github.com/quantumlib/Qualtran/issues/819.
# This brings us to a total of four versions of QPE, and it's not clear to me how much overlap
# there is between the methods.
# 
# I can probably implement the "standard" QPE algorithm in a useful framework, but I will have to
# read more to understand all the variations and figure out how to implement them.
# 
# Addendum: Qualtran provides QPE algorithms, including TextbookQPE.  It may not be the most
# efficient (?) but it may be a reliable starting point.

import logging
import math

import attrs

from qualtran import CtrlSpec
from qualtran.bloqs.phase_estimation import TextbookQPE, QubitizationQPE
from qualtran.resource_counting import get_cost_value, QubitCount
from qualtran.bloqs.qubitization.qubitization_walk_operator import QubitizationWalkOperator

from pyLIQTR.qubitization.phase_estimation import QubitizedPhaseEstimation

from qhat.analysis.config_types import AlgorithmConfiguration
from qhat.common import controls
from qhat.common.flexible_qpe import CONTROLLED_POWER_METHODS, FlexibleQPE
from qhat.common.hermiticity import require_real_scalar
from qhat.common.qpe_window_state import precision_bits, RectangularWindowState

logger = logging.getLogger(__name__)

# -------------------------------------------------------------------------------------------------

# Qualtran 0.4.0's QubitizationQPE has a buggy call graph; this subclass overrides it
class PatchedQubitizationQPE(QubitizationQPE):
    def build_call_graph(self, ssa: 'SympySymbolAllocator'):
        # Assumes self.unitary is not fast forwardable.
        M = 2**self.m_bits
        return {
            (self.ctrl_state_prep, 1),
            #(self.walk.controlled(control_values=[1]), 1),
            #(self.walk.reflect.controlled(control_values=[0]), 2 * (self.m_bits - 1)),
            # === bugfix, backported from 0.5.0 ===
            (self.walk.controlled(), 1),
            (self.walk.reflect.controlled(ctrl_spec=CtrlSpec(cvs=0)), 2 * (self.m_bits - 1)),
            # === end bugfix ===
            (self.walk, M - 2),
            (self.qft_inv, 1),
        }

# Qualtran's QubitCount can't handle TextbookQPE: it decomposes it through Cirq, which builds every
# controlled power of the unitary gate by gate (hours for a large Trotter circuit), then raises
# an error.  This subclass gives QubitCount a static answer, as FlexibleQPE does.
@attrs.frozen
class PatchedTextbookQPE(TextbookQPE):
    def my_static_costs(self, cost_key):
        """`QubitCount` as the widest step, each with the qubits idle during it: the phase-register
        preparation, one controlled unitary, and the inverse QFT.

        E.g. 4 phase qubits and a 3-qubit unitary: 4 + 3 = 7 (if controlling it adds no ancilla).
        """
        if not isinstance(cost_key, QubitCount):
            return NotImplemented
        phase = self.m_bits
        target = sum(register.total_bits() for register in self.target_registers)
        return max(
            get_cost_value(self.ctrl_state_prep, cost_key) + target,
            get_cost_value(self.unitary.controlled(), cost_key) + phase - 1,
            get_cost_value(self.qft_inv, cost_key) + target)

# -------------------------------------------------------------------------------------------------

def qpe_phase_error(config_algorithm: AlgorithmConfiguration, unitary):
    """Phase error (in turns) corresponding to algorithm.energy_error for this unitary."""
    if config_algorithm.energy_error is None:
        return None
    if not hasattr(unitary, "phase_error_from_energy_error"):
        raise ValueError(
            f"Cannot size QPE from algorithm.energy_error: the unitary ({type(unitary).__name__}) "
            "does not provide phase_error_from_energy_error().  Set algorithm.num_phase_qubits.")
    return unitary.phase_error_from_energy_error(config_algorithm.energy_error)

# -------------------------------------------------------------------------------------------------

def qpe_requirements(config_algorithm: AlgorithmConfiguration, unitary):
    """Check and return `(phase_error, probability_of_failure)` for sizing a non-qubitized QPE.

    Used only when `algorithm.num_phase_qubits` is not set. `phase_error` is in turns (see
    `qpe_phase_error`).
    """
    phase_error = qpe_phase_error(config_algorithm, unitary)
    if phase_error is None:
        raise ValueError(
            "QPE needs either algorithm.num_phase_qubits or algorithm.energy_error.")
    phase_error = require_real_scalar("QPE phase error", phase_error)
    probability_of_failure = config_algorithm.probability_of_failure
    if probability_of_failure is None:
        raise ValueError(
            "QPE sized from algorithm.energy_error also needs algorithm.probability_of_failure.")
    if not 0 < probability_of_failure < 1:
        raise ValueError(
            f"algorithm.probability_of_failure must be in (0, 1), got {probability_of_failure}.")
    logger.verbose(f"-- target phase error = {phase_error} turns, "
                   f"probability of failure = {probability_of_failure}")
    return phase_error, probability_of_failure

# -------------------------------------------------------------------------------------------------

def build_qpe_qualtran_textbook(
        config_algorithm: AlgorithmConfiguration,
        unitary):

    logger.verbose("Build a QPE algorithm with Qualtran's \"textbook\" method.")

    # TODO: There is a note in the documentation (see link below) that a fast-forwardable unitary
    #       can lower the cost from (2^m - 1) * cost(C-U) to m * cost(C-U).  If we have a
    #       continuous time-evolution Hamiltonian, we might be able to implement this.  I think it
    #       essentially means, for example, something like if U = e^{i H dt} then instead of using
    #       U^{2^n) you use e^{i H 2^n dt}, and that may be implementable with the same cost (in
    #       terms of gates) as U itself.  If we can demonstrate that a unitary is
    #       "fast-forwardable", then we could get _significant_ improvements in T counts (reduce
    #       from O(2^m) to O(m^2) or even O(m log m) with a faster approximate iQFT).  We'll need
    #       to look into whether or not TextbookQPE already accounts for this, whether or not we're
    #       getting this improvement, and how we could ensure that we do get this improvement.
    # Qualtran docs, bloqs/phase_estimation/text_book_qpe.html, "Cost of TextbookQPE" section
    #       -- U^{2^i} is implemented through cirq.pow:
    #          Qualtran repo, qualtran/bloqs/phase_estimation/text_book_qpe.py (main), line 180
    #       -- cirq.pow will look for U.__pow__ and use that if available; otherwise it will use
    #          some default (I didn't yet read that far):
    #          Cirq repo, cirq-core/cirq/protocols/pow_protocol.py (v1.5.0), line 79
    #       -- So long as we implement `unitary` so that it has a `__pow__` method, then we get the
    #          fast-forwarding improvement.
    #       -- Does pyLIQTR's implementation(s) of QPE get the same enhancement?
    #          -- It looks like pyLIQTR eventually gets down to OpenFermion, which builds on a base
    #             class that does implement __pow__: OpenFermion repo (master),
    #             src/openfermion/ops/operators/symbolic_operator.py, line 577
    #          -- pyLIQTR _may_ be getting the fast-forward behavior when using Trotterization and
    #             generating the algorithm: same OpenFermion file, line 577
    #          -- When using an arbitrary unitary, pyLIQTR appears to just add the unitary 2^i
    #             times, so it probably is not getting the fast-forward behavior.
    #          -- It doesn't appear that PhaseEstimation is using the _t_complexity_ protocol, so
    #             it's probably just counting the gates manually
    #          -- But QubitizedPhaseEstimation is completely different and does use the
    #             _t_complexity_ protocol, which explicitly includes the (2*i - 1) factor (actually
    #             in an indirect way as a summation, so that it's not as efficient as it could be
    #             even there), so you don't get T-gate estimates with the fast-forward behavior.
    #       -- The best way to confirm the behavior of a given QPE method would be to test it with
    #          the same unitary and all QPE settings the same except for varying the number of
    #          phase qubits, then checking how that scales.
    #       -- Trotterization probably can't get the fast-forward behavior: U^k would basically be
    #          implemented by multiplying the number of steps by k

    # TODO: This uses the default QFT (QFTTextBook(self.m_bits).adjoint()), but we could make it a
    #       user-configurable setting to switch to other iQFT implementations.  See also
    #       Qualtran docs, bloqs/phase_estimation/text_book_qpe.html, "Cost of TextbookQPE" section
    # TODO: This uses the "textbook" state initialization for the phase qubits.  There are other
    #       options, including KaiserWindowState and LPResourceState.  The KaiserWindowState was
    #       added after the version of Qualtran that I'm currently using (0.4.0), but later
    #       versions of Qualtran add a Jupyter notebook to go with the KaiserWindowState that
    #       compares the QPE performance with different window state objects.
    #       -- The RectangularWindowState isn't added until a later version of qualtran than the
    #          one I'm using.  The interface changes in later versions.
    P = config_algorithm.num_phase_qubits
    if P is not None:
        logger.verbose(f"-- using user-specified number of phase qubits ({P})")
        qpe = PatchedTextbookQPE(unitary, P)
    else:
        phase_error, probability_of_failure = qpe_requirements(config_algorithm, unitary)
        m_bits = TextbookQPE.from_precision_and_delta(
            unitary, precision_bits(phase_error), probability_of_failure).m_bits
        qpe = PatchedTextbookQPE(unitary, m_bits)
    logger.verbose(f"-- number of phase qubits = {qpe.m_bits}")
    return qpe

# -------------------------------------------------------------------------------------------------

# Config names for FlexibleQPE components.  A qft_inv entry maps the phase-register size to a bloq;
# None selects FlexibleQPE's default (the textbook inverse QFT).
ANCILLA_PREPS = {"rectangular": RectangularWindowState}
INVERSE_QFTS = {"textbook": None}

def build_qpe_qhat_flexible(
        config_algorithm: AlgorithmConfiguration,
        unitary):

    logger.verbose("Build a QPE algorithm with QHAT's FlexibleQPE.")

    ancilla_prep_name = (config_algorithm.ancilla_prep or "rectangular").lower()
    if ancilla_prep_name not in ANCILLA_PREPS:
        raise ValueError(f"Invalid QPE ancilla_prep \"{config_algorithm.ancilla_prep}\".")
    qft_inv_name = (config_algorithm.qft_inv or "textbook").lower()
    if qft_inv_name not in INVERSE_QFTS:
        raise ValueError(f"Invalid QPE qft_inv \"{config_algorithm.qft_inv}\".")

    components = dict(ancilla_prep=ANCILLA_PREPS[ancilla_prep_name],
                      qft_inv=INVERSE_QFTS[qft_inv_name])
    P = config_algorithm.num_phase_qubits
    if P is not None:
        logger.verbose(f"-- using user-specified number of phase qubits ({P})")
        qpe = FlexibleQPE.from_num_phase_qubits(unitary, P, **components)
    else:
        phase_error, probability_of_failure = qpe_requirements(config_algorithm, unitary)
        qpe = FlexibleQPE.from_requirements(
                unitary, phase_error, probability_of_failure, **components)
    qpe = attrs.evolve(qpe, controlled_power_method=controlled_power_method(config_algorithm))
    logger.verbose(f"-- number of phase qubits = {qpe.num_ancilla_qubits}")
    return qpe

# -------------------------------------------------------------------------------------------------

def qubitized_phase_qubits(config_algorithm: AlgorithmConfiguration, unitary):
    """Phase qubits for a qubitized QPE: `algorithm.num_phase_qubits`, or else sized from
    `algorithm.energy_error` and the unitary's `alpha`."""
    P = config_algorithm.num_phase_qubits
    if P is not None:
        return P
    dE = config_algorithm.energy_error
    if dE is None:
        raise ValueError(
            "Qubitized QPE needs either algorithm.num_phase_qubits or algorithm.energy_error.")
    return int(math.ceil(math.log2(math.pi * unitary.alpha / (2 * dE))))

def build_qpe_qualtran_qubitized(
        config_algorithm: AlgorithmConfiguration,
        unitary):

    logger.verbose(
            "Build a QPE algorithm with Qualtran's \"QubitizationQPE\" method.")

    P = qubitized_phase_qubits(config_algorithm, unitary)
    return PatchedQubitizationQPE(QubitizationWalkOperator(unitary._select_gate,
                                                       unitary._prepare_gate),
                              P)

# -------------------------------------------------------------------------------------------------

def build_qpe_pyliqtr_qubitized(
        config_algorithm: AlgorithmConfiguration,
        unitary):

    logger.verbose(
            "Build a QPE algorithm with pyLIQTR's \"QubitizedPhaseEstimation\" method.")

    P = qubitized_phase_qubits(config_algorithm, unitary)

    # pyLIQTR's QubitizedPhaseEstimation takes a pyLIQTR block encoding: it reads that object's
    # alpha, PI and _encoding_type, so it does not accept an arbitrary unitary.
    return QubitizedPhaseEstimation(block_encoding=unitary, prec=P)

# -------------------------------------------------------------------------------------------------

def build_time_evolution(
        config_algorithm: AlgorithmConfiguration,
        unitary):

    logger.verbose("Build a time evolution algorithm.")

    return unitary

# -------------------------------------------------------------------------------------------------

def control_values(config_algorithm: AlgorithmConfiguration) -> tuple:
    """The control values to use: `algorithm.control_values`, or `(1,)` if it isn't set."""
    if config_algorithm.control_values is None:
        return (1,)
    return controls.validate_ctrl_values("algorithm.control_values",
                                         config_algorithm.control_values)

def build_controlled_time_evolution(
        config_algorithm: AlgorithmConfiguration,
        unitary):

    values = control_values(config_algorithm)
    logger.verbose(f"Build a time evolution controlled on {len(values)} qubit(s), "
                   f"control values {list(values)}.")

    # Each `.controlled()` prepends its control, so add them last to first
    algorithm = unitary
    for value in reversed(values):
        algorithm = algorithm.controlled(CtrlSpec(cvs=value))
    return algorithm

# -------------------------------------------------------------------------------------------------

def is_controlled_algorithm(config_algorithm: AlgorithmConfiguration) -> bool:
    """True if the algorithm controls the unitary: any QPE method, or controlled time evolution."""
    method = config_algorithm.method.lower()
    return method.startswith("qpe:") or method == "controlled time evolution"

def controlled_power_method(config_algorithm: AlgorithmConfiguration) -> str:
    """`algorithm.controlled_power_method`, lower case, or "controlled" if it isn't set."""
    method = (config_algorithm.controlled_power_method or "controlled").lower()
    if method not in CONTROLLED_POWER_METHODS:
        raise ValueError(
            f"algorithm.controlled_power_method must be one of {list(CONTROLLED_POWER_METHODS)}, "
            f"got \"{config_algorithm.controlled_power_method}\".")
    return method

def check_controlled_power_method(config_algorithm: AlgorithmConfiguration, unitary=None):
    """Raise if `algorithm.controlled_power_method` is set where it can't be honoured.

    It applies only to "QPE: QHAT flexible". "sign" needs a flattened Trotterization (FlexibleQPE
    checks that it is symmetric with an even step count). It controls no rotation, so it
    conflicts with `unitary.controlled_rotation_method = "ancilla"`.
    """
    if config_algorithm.controlled_power_method is None:
        return
    method = controlled_power_method(config_algorithm)    # validates the value
    if config_algorithm.method.lower() != "qpe: qhat flexible":
        raise ValueError(
            "algorithm.controlled_power_method is only used by \"QPE: QHAT flexible\", not "
            f"\"{config_algorithm.method}\".")
    if method == "sign" and unitary is not None:
        if not hasattr(unitary, "sign_controlled"):
            raise ValueError(
                "algorithm.controlled_power_method = \"sign\" needs the flattened "
                f"Trotterization, not {type(unitary).__name__}. "
                "Use unitary.encode_ramped_trotter.")
        if getattr(unitary, "controlled_rotation_method", None) == "ancilla":
            raise ValueError(
                "algorithm.controlled_power_method = \"sign\" controls no rotation, so it "
                "conflicts with unitary.controlled_rotation_method = \"ancilla\". Set only one.")

def check_algorithm_settings(config_algorithm: AlgorithmConfiguration, unitary=None):
    """Raise if `algorithm.control_values` or `algorithm.controlled_power_method` is set where it
    can't be honoured.

    `control_values` applies only to "controlled time evolution", and more than one control
    needs a unitary with a `multi_control_method` (the flattened Trotterization). Without this
    check QPE, which wraps the unitary in Qualtran's `Controlled`, would silently ignore it.

    `unitary.controlled_rotation_method = "ancilla"` can't be used with "QPE: qualtran textbook":
    `TextbookQPE` wraps the unitary in Qualtran's `Controlled`, which controls each term on its
    own, so the terms' phases on the control aren't merged and it costs more than "textbook".
    """
    check_controlled_power_method(config_algorithm, unitary)
    algorithm_method = config_algorithm.method.lower()
    if (algorithm_method == "qpe: qualtran textbook"
            and getattr(unitary, "controlled_rotation_method", None) == "ancilla"):
        raise ValueError(
            "unitary.controlled_rotation_method = \"ancilla\" doesn't work with \"QPE: qualtran "
            "textbook\": Qualtran's Controlled wrapper controls each term separately, which costs "
            "more than \"textbook\". Use \"QPE: QHAT flexible\", or controlled_rotation_method "
            "\"textbook\".")
    if config_algorithm.control_values is None:
        return
    values = control_values(config_algorithm)    # validates the entries
    if algorithm_method != "controlled time evolution":
        raise ValueError(
            f"algorithm.control_values is only used by \"controlled time evolution\", not "
            f"\"{config_algorithm.method}\".")
    if len(values) == 0:
        raise ValueError(
            "algorithm.control_values is empty; use the \"time evolution\" method for no "
            "controls.")
    if len(values) > 1 and unitary is not None and not hasattr(unitary, "multi_control_method"):
        raise ValueError(
            f"algorithm.control_values asks for {len(values)} controls, which "
            f"{type(unitary).__name__} doesn't support. Use the flattened Trotterization "
            "(unitary.encode_ramped_trotter).")

# -------------------------------------------------------------------------------------------------

def log_multi_control_method(unitary, num_controls: int):
    """Log the multi-control method a controlled unitary uses, and the ancillas it adds.

    With 0 or 1 controls the method isn't used, and the log says so. Unitaries without a
    `multi_control_method` field log nothing.
    """
    method = getattr(unitary, "multi_control_method", None)
    if method is None:
        return
    if num_controls <= 1:
        logger.info(f"-- multi-control method: not used ({num_controls} control per unitary; "
                    f"\"{method}\" is ignored), 0 ancillas added")
        return
    ancillas = controls.num_ancillas((1,) * num_controls, method)
    logger.info(f"-- multi-control method: \"{method}\" ({num_controls} controls), "
                f"{ancillas} ancillas added")

def log_controlled_rotation_method(unitary):
    """Log how a controlled unitary controls its rotations, and the ancilla that adds.

    Unitaries without a `controlled_rotation_method` field log nothing.
    """
    method = getattr(unitary, "controlled_rotation_method", None)
    if method is None:
        return
    if method == "ancilla":
        logger.info("-- controlled-rotation method: \"ancilla\" (AND ancilla per rotation, 1 "
                    "rotation + 4 T each), 1 ancilla added")
    else:
        logger.info(f"-- controlled-rotation method: \"{method}\" (2 rotations each), "
                    "0 ancillas added")

def uses_sign_controlled_powers(config_algorithm: AlgorithmConfiguration) -> bool:
    """True for "QPE: QHAT flexible" with `algorithm.controlled_power_method = "sign"`."""
    return (config_algorithm.method.lower() == "qpe: qhat flexible"
            and controlled_power_method(config_algorithm) == "sign")

def log_controlled_power_method(method: str):
    """Log how FlexibleQPE controls each U^(2^j)."""
    if method == "sign":
        logger.info("-- controlled-power method: \"sign\" (V^dagger on |0>, V on |1>, V^2 = "
                    "U^(2^j); 1 rotation per term of V, no T), 0 ancillas added")
    else:
        logger.info(f"-- controlled-power method: \"{method}\" (controlled U^(2^j))")

def build_algorithm(
        config_algorithm: AlgorithmConfiguration,
        unitary):

    logger.info("Beginning to construct quantum algorithm.")

    check_algorithm_settings(config_algorithm, unitary)
    method = config_algorithm.method.lower()

    # Every controlled algorithm but "controlled time evolution" controls the unitary on one qubit
    if is_controlled_algorithm(config_algorithm):
        log_multi_control_method(unitary, len(control_values(config_algorithm)))
        if method == "qpe: qhat flexible":
            log_controlled_power_method(controlled_power_method(config_algorithm))
        if uses_sign_controlled_powers(config_algorithm):
            logger.info("-- controlled-rotation method: not used (sign-controlled powers control "
                        "no rotation), 0 ancillas added")
        else:
            log_controlled_rotation_method(unitary)

    if method == "qpe: qualtran textbook":
        return build_qpe_qualtran_textbook(config_algorithm, unitary)
    elif method == "qpe: qhat flexible":
        return build_qpe_qhat_flexible(config_algorithm, unitary)
    elif method == "qpe: qualtran qubitization":
        # TODO: This may be more specialized (for LCU only?), but I'm not yet sure of the details.
        return build_qpe_qualtran_qubitized(config_algorithm, unitary)
    elif method == "qpe: pyliqtr qubitized":
        return build_qpe_pyliqtr_qubitized(config_algorithm, unitary)
    elif method == "time evolution":
        return build_time_evolution(config_algorithm, unitary)
    elif method == "controlled time evolution":
        return build_controlled_time_evolution(config_algorithm, unitary)
    else:
        raise ValueError(f"Invalid algorithm method \"{config_algorithm.method}\".")

# -------------------------------------------------------------------------------------------------

def qpe_energy_margin(config_unitary, config_algorithm):
    """Energy to add on each side of the spectrum bounds so the QPE window still contains
    every energy it must decode: unitary.energy_error + algorithm.energy_error (0 if unset).

    The first covers the shift of the implemented unitary's eigenvalues by the Trotter error; the
    second covers the QPE estimate, which can land that far from the true energy (and would wrap
    to the other end of the window).  For example, errors 0.05 and 0.1 give a margin of 0.15.
    """
    margin = 0.0
    for name, value in (("unitary.energy_error", getattr(config_unitary, "energy_error", None)),
                        ("algorithm.energy_error", config_algorithm.energy_error)):
        if value is not None:
            margin += require_real_scalar(name, value)
    return margin

def qpe_energy_window(config_algorithm: AlgorithmConfiguration, Elo, Ehi, margin=0.0):
    """Energy window [lo, hi) to map onto one full phase turn (t = 2 pi / (hi - lo)).

    The bounds are first widened by `margin` on each side (see `qpe_energy_margin`).  With
    algorithm.energy_error set, the width is then rounded up to 2**P0 * energy_error, so each bin
    of a P0-bit phase register is exactly energy_error wide; the extra width is split evenly above
    and below.  Otherwise the window is [Elo - margin, Ehi + margin).  For example, [-1.4, 1.4)
    with margin 0.05 and energy_error 0.1 has width 3.0, so P0 = 5 and the window is [-1.6, 1.6).
    """
    logger.info("Computing the QPE energy window.")

    Elo = require_real_scalar("lower energy bound", Elo)
    Ehi = require_real_scalar("upper energy bound", Ehi)
    margin = require_real_scalar("energy window margin", margin)
    if margin < 0:
        raise ValueError(f"The energy window margin must be non-negative, got {margin}.")
    Elo, Ehi = Elo - margin, Ehi + margin
    dE = config_algorithm.energy_error
    if dE is None:
        return (Elo, Ehi)
    dE = require_real_scalar("algorithm.energy_error", dE)

    P0 = math.ceil(math.log2((Ehi - Elo) / dE))
    width = 2**P0 * dE
    middle = (Elo + Ehi) / 2
    lo, hi = middle - width / 2, middle + width / 2
    logger.verbose(f"-- P0 = {P0} bits of {dE} each, window = [{lo}, {hi})")
    return (lo, hi)

def compute_trotter_parameters(config_hamiltonian, config_unitary, config_algorithm,
                               physical_hamiltonian):
    """Evolution time t/hbar and QPE energy window for ramped Trotterization, or (None, None).

    The window is the spectrum bounds widened by the error margin (see `qpe_energy_window`), and
    t = 2 pi / (hi - lo) maps one full phase turn onto it.  A user timestep overrides t.  For
    example, bounds [-1, 1] with margin 0.1 and no energy_error give the window [-1.1, 1.1) and
    t = 2 pi / 2.2.
    """
    if config_unitary.method != "ramped trotter":
        return None, None

    # first-pass computation of energy bounds
    Elo1, Ehi1 = physical_hamiltonian.compute_initial_energy_bounds(config_hamiltonian)

    margin = qpe_energy_margin(config_unitary, config_algorithm)
    Elo, Ehi = qpe_energy_window(config_algorithm, Elo1, Ehi1, margin)
    tevol_hbar = 2 * math.pi / (Ehi - Elo)
    energy_window = (Elo, Ehi)
    logger.verbose(f"-- QPE energy window = [{Elo}, {Ehi}), midpoint = {(Elo + Ehi) / 2}")
    logger.verbose(f"-- energy window margin = {margin} on each side")
    logger.verbose(f"-- recommended evolution time = {tevol_hbar} * hbar")

    # check for user-defined timestep
    if config_unitary.timestep is not None:
        tevol_hbar = config_unitary.timestep
        logger.verbose(f"-- user timestep override = {tevol_hbar} * hbar")

    tevol_hbar = require_real_scalar("evolution time t/hbar", tevol_hbar)
    if tevol_hbar <= 0:
        raise ValueError(f"Evolution time t/hbar must be positive, got {tevol_hbar}.")
    logger.verbose(f"-- evolution time used = {tevol_hbar} * hbar")
    if tevol_hbar * (Ehi - Elo) > 2 * math.pi * (1 + 1e-12):
        logger.warning(
            f"Evolution time t/hbar = {tevol_hbar} maps the energy window [{Elo}, {Ehi}) onto "
            f"more than one phase turn: energies more than pi/t = {math.pi / tevol_hbar} from "
            f"its midpoint alias.")

    return tevol_hbar, energy_window
