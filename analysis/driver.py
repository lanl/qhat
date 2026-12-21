# Disable qsharp's telemetry.  qsharp checks the environment variable
# QSHARP_PYTHON_TELEMETRY on import, so this needs to appear before
# that import occurs.
import os

os.environ["QSHARP_PYTHON_TELEMETRY"] = "none"

import logging

from qhat.common.logging_utils import configure_logging
from qhat.analysis.algorithm import build_algorithm, compute_trotter_parameters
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

    # Hamiltonian _________________________________________________________________________________

    physical_hamiltonian = get_physical_hamiltonian(state.config_hamiltonian)

    # Compute Trotterization parameters ___________________________________________________________

    tevol_hbar, energy_window = compute_trotter_parameters(
            state.config_hamiltonian,
            state.config_unitary,
            state.config_algorithm,
            physical_hamiltonian)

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
