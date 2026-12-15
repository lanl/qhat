"""Minimal QHAT resource-estimation example.

Estimate the logical resources for a second-order Trotter approximation to

    U(t) = exp(-i H t),
    H = -J Z0 Z1 - h (X0 + X1),

using hbar = 1.  Run from an environment in which this repository has been
installed (for example, with ``pip install -e .``), then execute from the repository root:
``uv run python demos/demo.py``.
"""

from pprint import pprint

from qhat.analysis.algorithm import build_algorithm
from qhat.analysis.analysis import analyze_algorithm
from qhat.analysis.config_types import AlgorithmConfiguration, AnalysisConfiguration
from qhat.analysis.hamiltonian import Hamiltonian
from qhat.common.logging_utils import configure_logging
from qhat.common.trotter_flattened import Trotterization


configure_logging(level="warning")

# A two-site transverse-field Ising Hamiltonian.  Dense Pauli strings are
# ordered by qubit: "XI" means X on qubit 0 and identity on qubit 1.
J = 1.0
h = 0.5
hamiltonian = Hamiltonian.from_pauli_strings(
    {
        "ZZ": -J,
        "XI": -h,
        "IX": -h,
    },
    num_qubits=2,
)

# Approximate exp(-i H t) with a fixed number of second-order Trotter steps.
# In a real study, increase num_steps until it meets the desired error budget,
# or use QHAT's configuration workflow to select the step count automatically.
time = 1.0
time_evolution = Trotterization.from_method(
    hamiltonian_terms=hamiltonian.terms(),
    method="second order",
    time=time,
    num_steps=4,
)

# The algorithm can be bare time evolution, controlled time evolution, or QPE.
algorithm_config = AlgorithmConfiguration()
algorithm_config.method = "time evolution"
algorithm = build_algorithm(algorithm_config, time_evolution)

# This reports logical qubits and logical gate counts.  Arbitrary rotations are
# synthesized into T and Clifford gates at the requested per-rotation precision.
analysis_config = AnalysisConfiguration()
analysis_config.resource_estimator = "pyLIQTR"
analysis_config.rotation_gate_precision = 1e-10

results = analyze_algorithm(
    analysis_config,
    algorithm,
    unitary_encoding="ramped trotter",
)

print("Hamiltonian spectrum bounds:", hamiltonian.compute_spectrum_bounds())
print(f"Evolution time: {time}; second-order Trotter steps: {time_evolution.num_steps}")
print("Logical resource estimate:")
pprint(results["resource_estimates"]["pyliqtr"], sort_dicts=False)
