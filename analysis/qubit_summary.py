"""Qubit summary: where the qubits of the algorithm go, logged once near the results.

The total is Qualtran's `QubitCount`, the peak number of qubits in use at any point, including
temporary ancillas. The components are worked out from the settings; if they don't add up to the
total, a warning says so.

Example (QPE with 9 phase qubits on a 12-qubit system):
    Qubit summary:
      system qubits:          12
      phase qubits:            9
      multi-control ancillas:  0  (single control; method not used)
      rotation ancillas:       0  (controlled-rotation method "textbook")
      total:                  21  (Qualtran QubitCount)
"""

import logging
import math

from qualtran.bloqs.phase_estimation import TextbookQPE
from qualtran.resource_counting import get_cost_value, QubitCount

from qhat.analysis.config_types import AlgorithmConfiguration
from qhat.common import controls

logger = logging.getLogger(__name__)

# -------------------------------------------------------------------------------------------------

def num_phase_qubits(algorithm) -> int:
    """Size of the QPE phase register, or 0 if the algorithm has none."""
    for name in ("num_ancilla_qubits", "m_bits"):    # FlexibleQPE, Qualtran's TextbookQPE
        if hasattr(algorithm, name):
            return int(getattr(algorithm, name))
    return 0

def num_system_qubits(unitary) -> int:
    """Qubits the unitary acts on, not counting controls."""
    if hasattr(unitary, "num_qubits"):
        return int(unitary.num_qubits)
    return int(unitary.signature.n_qubits())

# -------------------------------------------------------------------------------------------------

def qubit_summary_components(config_algorithm: AlgorithmConfiguration, unitary, algorithm) -> dict:
    """Qubit counts by role: system, phase, control, ancilla and the method line.

    Returns `{}` for algorithms whose layout isn't broken down (the qubitized QPE variants).
    """
    method = config_algorithm.method.lower()
    if method not in ("time evolution", "controlled time evolution",
                      "qpe: qualtran textbook", "qpe: qhat flexible"):
        return {}
    components = {"system": num_system_qubits(unitary),
                  "phase": num_phase_qubits(algorithm),
                  "control": 0,
                  "ancilla": 0,
                  "ancilla_note": "no controls",
                  "rotation_ancilla": 0,
                  "rotation_note": None}
    if method == "controlled time evolution":
        ctrl_values = tuple(algorithm.ctrl_values) if hasattr(algorithm, "ctrl_values") else (1,)
        multi_method = getattr(algorithm, "multi_control_method", None)
        components["control"] = len(ctrl_values)
        if len(ctrl_values) <= 1:
            components["ancilla_note"] = "single control; method not used"
        elif multi_method is not None:
            components["ancilla"] = controls.num_ancillas(ctrl_values, multi_method)
            components["ancilla_note"] = (
                f"{len(ctrl_values)} controls; method \"{multi_method}\"")
    elif method.startswith("qpe:"):
        # The phase qubits are the controls, one per controlled U^(2^j)
        components["ancilla_note"] = "single control per unitary; method not used"
    rotation_method = getattr(unitary, "controlled_rotation_method", None)
    if (method == "qpe: qhat flexible"
            and getattr(algorithm, "controlled_power_method", None) == "sign"):
        # Sign-controlled powers control no rotation; the phase qubit is part of each term
        components["rotation_note"] = "sign-controlled powers; controlled-rotation method not used"
    elif method != "time evolution" and rotation_method is not None:
        # One ancilla, reused by every controlled rotation (none if the unitary has no rotation)
        components["rotation_ancilla"] = controls.num_rotation_ancillas((1,), rotation_method)
        components["rotation_note"] = f"controlled-rotation method \"{rotation_method}\""
    return components

def log_qpe_energy_bin(config_algorithm: AlgorithmConfiguration, unitary, algorithm,
                       tevol_hbar):
    """Log (verbose) the QPE energy bin width 2 pi hbar / (t 2^P), next to algorithm.energy_error.

    Only for textbook and flexible QPE built on a ramped Trotter unitary (`tevol_hbar` not None);
    qubitized QPE maps phase to energy through alpha, and time evolution has no phase register.
    Returns the bin width, or None if nothing was logged.

    Example: `-- QPE energy bin = 2 pi hbar / (t 2^P) = 0.0101 (t = 1.4036 hbar, P = 9 phase qubits;
    algorithm.energy_error = 0.01)`
    """
    if tevol_hbar is None or config_algorithm.method.lower() not in (
            "qpe: qualtran textbook", "qpe: qhat flexible"):
        return None
    num_phase = qubit_summary_components(config_algorithm, unitary, algorithm).get("phase")
    if not num_phase:
        return None
    width = 2 * math.pi / (tevol_hbar * 2 ** num_phase)
    energy_error = config_algorithm.energy_error
    requested = ("algorithm.energy_error not set" if energy_error is None
                 else f"algorithm.energy_error = {energy_error}")
    logger.verbose(f"-- QPE energy bin = 2 pi hbar / (t 2^P) = {width:.4g} "
                   f"(t = {tevol_hbar:.5g} hbar, P = {num_phase} phase qubits; {requested})")
    return width

def qubit_count(algorithm) -> int:
    """
    Peak number of qubits in use (Qualtran's `QubitCount`), without expanding `TextbookQPE`.

    Qualtran's `QubitCount` decomposes `TextbookQPE` through Cirq, which builds every controlled
    power of the unitary gate by gate; for a large Trotter circuit that takes hours, and for
    small ones it raises an error. Here the width is the widest of its three steps, each plus the
    qubits idle during it: the phase-register preparation, one controlled unitary (the unitary's
    width plus 1 control, plus the other phase qubits), and the inverse QFT.
    E.g. 4 phase qubits and a 3-qubit unitary: 4 + 3 = 7.
    """
    if not isinstance(algorithm, TextbookQPE):
        return int(get_cost_value(algorithm, QubitCount()))
    phase = algorithm.m_bits
    target = sum(register.total_bits() for register in algorithm.target_registers)
    return int(max(
        phase + target,
        get_cost_value(algorithm.ctrl_state_prep, QubitCount()) + target,
        get_cost_value(algorithm.unitary, QubitCount()) + 1 + phase - 1,
        get_cost_value(algorithm.qft_inv, QubitCount()) + target))

def log_qubit_summary(config_algorithm: AlgorithmConfiguration, unitary, algorithm):
    """Log the qubit summary block (INFO), with a warning if the parts don't add up."""
    try:
        total = qubit_count(algorithm)
        source = "Qualtran QubitCount"
    except Exception as error:    # e.g. Qualtran's QubitCount fails on TextbookQPE
        logger.warning(f"Qubit summary: Qualtran QubitCount failed ({type(error).__name__}); "
                       "the total is unavailable.")
        total = None
        source = None

    parts = qubit_summary_components(config_algorithm, unitary, algorithm)
    lines = ["Qubit summary:"]
    if parts:
        lines.append(f"  system qubits:          {parts['system']:>4}")
        if parts["phase"]:
            lines.append(f"  phase qubits:           {parts['phase']:>4}")
        if parts["control"]:
            lines.append(f"  control qubits:         {parts['control']:>4}")
        lines.append(f"  multi-control ancillas: {parts['ancilla']:>4}  ({parts['ancilla_note']})")
        if parts["rotation_note"]:
            lines.append(f"  rotation ancillas:      {parts['rotation_ancilla']:>4}  "
                         f"({parts['rotation_note']})")
    if total is not None:
        lines.append(f"  total:                  {total:>4}  ({source})")
    logger.info("\n".join(lines))

    if parts and total is not None:
        added = (parts["system"] + parts["phase"] + parts["control"] + parts["ancilla"]
                 + parts["rotation_ancilla"])
        if added != total:
            logger.warning(
                f"Qubit summary: the components add up to {added}, but {source} says {total}.")
