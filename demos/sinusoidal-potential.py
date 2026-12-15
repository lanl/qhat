#!/usr/bin/env python3
"""Estimate logical resources for QPE on particles in a sinusoidal potential.

The first-quantized Hamiltonian is

    H = sum_i [T_i + A sum_d sin(2 pi x_{i,d} / L_d)],

where T is the positive periodic discrete Laplacian with hopping strengths t_d.  Time evolution is
approximated by a second-order product formula and QPE uses ordinary controlled powers (not the
currently unsupported sign-controlled construction).

Run, for example:

    uv run python demos/sinusoidal-potential.py --particles 2 --side-lengths 4 4

Side lengths must currently be powers of two because kinetic evolution uses a binary QFT on each
spatial axis.  Resource construction scales exponentially with the qubits per particle in this
initial implementation, so begin with small lattices.
"""

import argparse
from pprint import pprint

from qhat.analysis.algorithm import build_algorithm
from qhat.analysis.analysis import analyze_algorithm
from qhat.analysis.config_types import AlgorithmConfiguration, AnalysisConfiguration
from qhat.common.logging_utils import configure_logging
from qhat.common.terms.first_quantized_terms import (
    DiscreteLaplacianKineticTerm,
    FirstQuantizedGeometry,
    OneBodySinePotential,
)
from qhat.common.trotter_flattened import Trotterization


def _axis_values(values, dimensions, name):
    if len(values) == 1:
        return tuple(values) * dimensions
    if len(values) != dimensions:
        raise ValueError(f"{name} needs one value or one value per spatial axis.")
    return tuple(values)


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--particles", type=int, default=2, help="Number of particles (default: 2).")
    parser.add_argument(
        "--side-lengths", type=int, nargs="+", default=(4,), metavar="L",
        help="Periodic lattice side lengths; currently powers of two (default: 4).")
    parser.add_argument(
        "--hopping", type=float, nargs="+", default=(1.0,), metavar="T",
        help="One hopping strength or one per spatial axis (default: 1).")
    parser.add_argument(
        "--amplitude", type=float, default=1.0,
        help="Sinusoidal-potential amplitude A (default: 1).")
    parser.add_argument("--time", type=float, default=1.0, help="Evolution time (default: 1).")
    parser.add_argument(
        "--trotter-steps", type=int, default=4,
        help="Number of second-order product-formula steps (default: 4).")
    parser.add_argument(
        "--phase-qubits", type=int, default=6,
        help="Number of textbook-QPE phase qubits (default: 6).")
    parser.add_argument(
        "--estimator", choices=("qualtran", "pyLIQTR"), default="qualtran",
        help="Logical resource estimator (default: qualtran).")
    parser.add_argument(
        "--rotation-precision", type=float, default=1e-10,
        help="Per-rotation synthesis precision (default: 1e-10).")
    return parser.parse_args()


def main():
    args = parse_args()
    configure_logging(level="warning")
    if args.particles < 1:
        raise ValueError("--particles must be positive.")
    if args.trotter_steps < 1:
        raise ValueError("--trotter-steps must be positive.")
    if args.phase_qubits < 1:
        raise ValueError("--phase-qubits must be positive.")
    if any(length < 1 or length & (length - 1) for length in args.side_lengths):
        raise ValueError("Every --side-lengths value must currently be a positive power of two.")

    geometry = FirstQuantizedGeometry(tuple(args.side_lengths))
    hopping = _axis_values(args.hopping, len(args.side_lengths), "--hopping")
    state_qubits = args.particles * geometry.qubits_per_particle
    target_qubits = tuple(range(state_qubits))

    kinetic = DiscreteLaplacianKineticTerm(
        hopping, geometry, args.particles, state_qubits, target_qubits)
    potential = OneBodySinePotential(
        args.amplitude, geometry, args.particles, state_qubits, target_qubits)

    evolution = Trotterization.from_method(
        hamiltonian_terms=(kinetic, potential),
        method="second order",
        time=args.time,
        num_steps=args.trotter_steps,
    )

    algorithm_config = AlgorithmConfiguration()
    algorithm_config.method = "QPE: QHAT flexible"
    algorithm_config.num_phase_qubits = args.phase_qubits
    algorithm_config.controlled_power_method = "controlled"
    algorithm = build_algorithm(algorithm_config, evolution)

    analysis_config = AnalysisConfiguration()
    analysis_config.resource_estimator = args.estimator
    analysis_config.rotation_gate_precision = args.rotation_precision
    results = analyze_algorithm(
        analysis_config,
        algorithm,
        unitary_encoding="ramped trotter",
    )

    lower = kinetic.spectral_midpoint() - kinetic.spectral_half_width()
    lower += potential.spectral_midpoint() - potential.spectral_half_width()
    upper = kinetic.spectral_midpoint() + kinetic.spectral_half_width()
    upper += potential.spectral_midpoint() + potential.spectral_half_width()

    print(f"Particles: {args.particles}")
    print(f"Lattice side lengths: {geometry.side_lengths}")
    print(f"State qubits: {state_qubits}; QPE phase qubits: {args.phase_qubits}")
    print(f"Hamiltonian spectrum enclosure: ({lower}, {upper})")
    print(f"Evolution time: {args.time}; second-order Trotter steps: {args.trotter_steps}")
    print("Logical resource estimate:")
    pprint(results["resource_estimates"][args.estimator.lower()], sort_dicts=False)


if __name__ == "__main__":
    main()
