import logging

from qhat.analysis.config_types import AnalysisConfiguration
from qhat.analysis.error_analysis import error_analysis
from qhat.analysis.matrix_eigendecomposition import (
    compute_unitary_matrix,
    output_unitary_matrix,
    save_requested_operator_outputs
)
from qhat.analysis.numerical_simulation import numerical_simulation
from qhat.analysis.operators import OperatorRepresentation
from qhat.analysis.resource_estimation import estimate_resources

logger = logging.getLogger(__name__)

# -------------------------------------------------------------------------------------------------

def analyze_algorithm(
        config_analysis: AnalysisConfiguration,
        algorithm,
        unitary_encoding,
        approximate_time_evolution=None,
        exact_hamiltonian=None,
        timestep=None,
        energy_window=None,
        config_general=None) -> dict:
    """
    Analyze a quantum algorithm.

    Parameters:
        config_analysis: Analysis configuration
        algorithm: Algorithm bloq to analyze
        unitary_encoding: Method used to encode the Hamiltonian into a unitary operator
        exact_hamiltonian: Hamiltonian object (required for exact matrix/simulation)
        timestep: Time evolution parameter (required for approximate eigendecomposition)
                 If not provided, approximate eigendecomposition will fail.
        energy_window: QPE energy window (lo, hi); phases are unwrapped to energies around its
                 midpoint.  Needed only to convert a time-evolution operator's eigenvalues to
                 energies; may be None for encodings without a window.
        config_general: General configuration (for output directory handling)

    Returns:
        Dictionary with analysis results
    """

    logger.info("Beginning algorithm analysis.")

    # Note: Configuration validation happens in driver.py before Hamiltonian is loaded

    # Aggregate options to help summarize options _________________________________________________

    # Is the unitary encoding message Trotter?  Some analyses only apply to Trotter.
    is_trotter = unitary_encoding in ["ramped trotter"]

    # Are any error analyses turned on?
    error_analysis_requested = (
        config_analysis.enable_eigenvalue_errors or
        config_analysis.error_matrix_norms is not None or
        config_analysis.error_state_inputs is not None
    )

    # Consistency check: currently cannot do error analysis on non-Trotter methods
    if error_analysis_requested and not is_trotter:
        logger.warning("Error analysis was requested, but currently not available for non-Trotter "
                       "unitary encodings.  Turning off error analyses.")
        error_analysis_requested = False

    # Are exact and/or approximate OperatorRepresentation needed?
    exact_op_requests = [d for d in config_analysis._operator_output_requests
                         if d["source"] == "exact"]
    approx_op_requests = [d for d in config_analysis._operator_output_requests
                          if d["source"] == "approximate"]
    exact_op_needed = error_analysis_requested or len(exact_op_requests) > 0
    approximate_op_needed = error_analysis_requested or len(approx_op_requests) > 0

    # Consistency check: approximate operator cannot be constructed for non-Trotter methods
    # - We've already rules out error_analysis_requested, so that means that the user has asked
    #     for a Hamiltonian or time-evolution operator to be written to a file
    if approximate_op_needed and not is_trotter:
        logger.warning("Saving the approximate operator is currently unavailable for non-Trotter "
                       "unitary encodings.  Turning off these requests.")
        approx_op_requests = []

    # Is full algorithm matrix needed?
    algorithm_matrix_needed = (
        config_analysis.algorithm_matrix_output_file is not None or
        config_analysis.numerical_simulation_inputs is not None
    )

    # Validate at least one analysis requested
    if (not algorithm_matrix_needed and
        not error_analysis_requested and
        not exact_op_needed and
        not approximate_op_needed and 
        config_analysis.resource_estimator is None):
        raise ValueError("No analyses requested. Turn on at least one analysis.\n")

    logger.debug("\n".join(["Analysis summary flags:",
        f"   error analysis requested:                  {error_analysis_requested}",
        f"   exact OperatorRepresentation needed:       {exact_op_needed}",
        f"   approximate OperatorRepresentation needed: {approximate_op_needed}",
        f"   full algorithm unitary matrix needed:      {algorithm_matrix_needed}",
        f"   number of exact operator output requests:  {len(exact_op_requests)}",
        f"   number of approx operator output requests: {len(approx_op_requests)}",
    ]))

    # Preliminary calculations ____________________________________________________________________

    # Construct the unitary matrix equivalent to the full algorithm
    algorithm_mat = None
    if algorithm_matrix_needed:
        logger.info("Constructing the unitary matrix equivalent to the full algorithm.")
        algorithm_mat = compute_unitary_matrix(algorithm)
        logger.verbose("Created full algorithm matrix")

    # Midpoint of the energy window, used to unwrap phases when converting U to H
    energy_center = None if energy_window is None else (energy_window[0] + energy_window[1]) / 2

    # Construct the "exact" (from the true Hamiltonian) OperatorRepresentation if necessary
    exact_op = None
    if exact_op_needed:
        logger.info("Constructing the exact Hamiltonian matrix")
        exact_matrix = exact_hamiltonian.to_dense_matrix()
        logger.verbose("Created exact matrix")
        logger.info(f"Constructing the exact operator (t = {timestep}, E_c = {energy_center})")
        exact_op = OperatorRepresentation(
            data=exact_matrix,
            operator_type='hamiltonian',
            representation='dense_matrix',
            tevol_hbar=timestep,
            energy_center=energy_center
        )
        logger.verbose("Created exact operator representation")

    # Construct the "approximate" (from the unitary Hamiltonian encoding) OperatorRepresentation if
    # necessary
    approx_op = None
    if approximate_op_needed:
        logger.info("Constructing the approximate time-evolution matrix")
        approx_matrix = compute_unitary_matrix(approximate_time_evolution)
        logger.verbose("Created approximate matrix")
        logger.info(
            f"Constructing the approximate operator (t = {timestep}, E_c = {energy_center})")
        approx_op = OperatorRepresentation(
            data=approx_matrix,
            operator_type='time_evolution',
            representation='dense_matrix',
            tevol_hbar=timestep,
            energy_center=energy_center
        )
        logger.verbose("Created approximate operator representation")

    # Storage in which to aggregate the results ___________________________________________________

    results = {}

    # Perform analyses ____________________________________________________________________________

    # Analysis Category : resource estimation _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _
    # TODO: Add gate parallelism / gate depth analysis
    # TODO: Would it be useful to analyze in terms of a different basis (e.g., Toffoli gates)?
    if config_analysis.resource_estimator is not None:
        logger.info(f"Performing resource estimation using {config_analysis.resource_estimator}.")
        results["resource_estimates"] = estimate_resources(
            config_analysis.resource_estimator, algorithm,
            rotation_gate_precision=config_analysis.rotation_gate_precision,
            algorithm_precision=config_analysis.algorithm_precision)
        logger.verbose("Resource estimation complete")

    # Analysis Category : error analysis  _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _
    if error_analysis_requested:
        logger.info("Performing error analysis.")
        results["error_analysis"] = error_analysis(
            config_analysis, exact_hamiltonian, algorithm,
            exact_op=exact_op,
            approx_op=approx_op,
            timestep=timestep,
            config_general=config_general
        )
        logger.verbose("Error analysis complete.")

    # Analysis Category : matrices and eigendecompositions  _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _
    if len(config_analysis._operator_output_requests) > 0:
        logger.info("Generating matrix and/or eigendecomposition outputs and saving to file(s).")
        me_results = dict()
        me_results.update(save_requested_operator_outputs(
            exact_op_requests, exact_op, "exact", config_general))
        me_results.update(save_requested_operator_outputs(
            approx_op_requests, approx_op, "approx", config_general))
        results["matrices_and_eigendecompositions"] = me_results
        logger.verbose("Matrix/eigendecomposition outputs complete.")
    if config_analysis.algorithm_matrix_output_file is not None:
        output_file = config_analysis.algorithm_matrix_output_file
        if config_general:
            output_file = config_general.get_output_path(output_file)
        logger.info(f"Generating algorithm matrix output and saving to file {output_file}.")
        results["matrix_output"] = output_unitary_matrix(output_file, algorithm_mat)
        logger.verbose(f"Algorithm matrix saved.")

    # Analysis Category : numerical simulation  _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _
    if config_analysis.numerical_simulation_inputs is not None:
        logger.info("Performing numerical simulation of the full algorithm.")
        results["numerical_simulation"] = numerical_simulation(
                config_analysis.numerical_simulation_inputs,
                algorithm,
                algorithm_mat,
                config_general)
        logger.verbose("Numerical simulation complete.")

    # Epiloque ____________________________________________________________________________________

    logger.info("Algorithm analysis complete.")

    return results
