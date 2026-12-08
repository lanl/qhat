# Disable qsharp's telemetry.  qsharp checks the environment variable
# QSHARP_PYTHON_TELEMETRY on import, so this needs to appear before
# that import occurs.
import os

os.environ["QSHARP_PYTHON_TELEMETRY"] = "none"

import logging
import math

from qhat.common.hermiticity import require_real_scalar
from qhat.common.logging_utils import configure_logging
from qhat.analysis.algorithm import (
    build_algorithm, check_unitary_supports_algorithm, qpe_energy_window)
from qhat.analysis.analysis import analyze_algorithm
from qhat.analysis.configuration import load_configuration
from qhat.analysis.hamiltonian import get_physical_hamiltonian
from qhat.analysis.qubit_summary import log_qpe_energy_bin, log_qubit_summary
from qhat.analysis.unitary import encode_as_unitary

logger = logging.getLogger("qhat.analysis.driver")

# =================================================================================================

def run():

    # Configuration _______________________________________________________________________________

    state, config_file_message, params_message = load_configuration()

    # Configure logging based on user settings
    logfile_path = state.config_general.get_output_path(state.config_general.logfile)
    configure_logging(level=state.config_general.loglevel, logfile=logfile_path)

    logger.info("=" * 99)
    logger.info("ANALYSIS DRIVER START")
    logger.info("=" * 99)
    logger.info(f"Logfile: {logfile_path}")
    logger.info(f"Git hash: {state.config_general.git_hash}")
    logger.info(config_file_message)
    if params_message:
        logger.info(params_message)

    # Reject unitary and algorithm settings that can't be combined, before any expensive work
    check_unitary_supports_algorithm(state.config_unitary, state.config_algorithm)

    # Hamiltonian _________________________________________________________________________________

    physical_hamiltonian = get_physical_hamiltonian(state.config_hamiltonian)

    # Compute Trotterization parameters ___________________________________________________________

    tevol_hbar = None
    energy_window = None

    if state.config_unitary.method == "ramped trotter":

        # first-pass computation of energy bounds
        Elo1, Ehi1 = physical_hamiltonian.compute_initial_energy_bounds(state.config_hamiltonian)

        # The QPE energy window [Elo, Ehi) is the range of energies that one full turn of the phase
        # register covers.  It is rounded out from [Elo1, Ehi1] to a whole number of phase qubits
        # (see qpe_energy_window) and keeps the same midpoint.  The Hamiltonian is the physical
        # operator, and the circuit applies its physical identity coefficient.  Phases are only
        # defined modulo 2 pi, so the analysis unwraps each one relative to the window midpoint
        # E_c, which maps it to [E_c - pi/t, E_c + pi/t).  Choosing t = 2 pi / (s (Ehi - Elo))
        # with phase scale factor s >= 1 makes that interval contain [Elo, Ehi): at s = 1 it
        # equals the window, and for s > 1 it has room to spare.  Either way every energy in the
        # window unwraps to itself.
        Elo, Ehi = qpe_energy_window(state.config_algorithm, Elo1, Ehi1)
        phase_scale = getattr(state.config_unitary, 'phase_scale_factor', 1.0)
        tevol_hbar = 2 * math.pi / (phase_scale * (Ehi - Elo))
        energy_window = (Elo, Ehi)
        logger.verbose(f"-- QPE energy window = [{Elo}, {Ehi}), midpoint = {(Elo + Ehi) / 2}")
        logger.verbose(f"-- phase scale factor = {phase_scale}")
        logger.verbose(f"-- recommended evolution time = {tevol_hbar} * hbar")

        # check for user-defined timestep
        if getattr(state.config_unitary, 'timestep', None) is not None:
            tevol_hbar = state.config_unitary.timestep
            logger.verbose(f"-- user timestep override = {tevol_hbar} * hbar")

        tevol_hbar = require_real_scalar("evolution time t/hbar", tevol_hbar)
        if tevol_hbar <= 0:
            raise ValueError(f"Evolution time t/hbar must be positive, got {tevol_hbar}.")
        logger.verbose(f"-- evolution time used = {tevol_hbar} * hbar")
        if tevol_hbar * (Ehi - Elo) > 2 * math.pi:
            logger.warning(
                f"Evolution time t/hbar = {tevol_hbar} maps the energy window [{Elo}, {Ehi}) onto "
                f"more than one phase turn: energies more than pi/t = {math.pi / tevol_hbar} from "
                f"its midpoint alias.")

    # Unitary _____________________________________________________________________________________

    unitary_hamiltonian = encode_as_unitary(
            state.config_unitary,
            physical_hamiltonian,
            tevol_hbar)

    # Algorithm ___________________________________________________________________________________

    algorithm = build_algorithm(
            state.config_algorithm,
            unitary_hamiltonian)
    log_qpe_energy_bin(state.config_algorithm, unitary_hamiltonian, algorithm, tevol_hbar)

    # Analysis ____________________________________________________________________________________

    state.store_results(analyze_algorithm(
        state.config_analysis,
        algorithm,
        state.config_unitary.method,
        approximate_time_evolution=unitary_hamiltonian,
        exact_hamiltonian=physical_hamiltonian,
        timestep=tevol_hbar,
        energy_window=energy_window,
        config_general=state.config_general
    ))

    # Save Results ________________________________________________________________________________

    log_qubit_summary(state.config_algorithm, unitary_hamiltonian, algorithm)
    state.show_results()
    state.save_summary()

    logger.results("Analysis complete.")

# =================================================================================================

if __name__ == "__main__":
    run()
