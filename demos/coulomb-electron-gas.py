#!/usr/bin/env python3
"""Estimate logical resources for first-quantized electron-gas time evolution.

The spin-independent Hamiltonian is

    H = sum_i T_i + sum_{i<j} g / |x_j - x_i|,

where T is the positive periodic discrete Laplacian and distances use the periodic minimum-image
convention in lattice units.  Each electron has a two-dimensional spin degree of freedom.  The
Hamiltonian preserves an antisymmetric input state, but this demo does not prepare that state or
include state-preparation resources.

At coincident spatial positions the Coulomb value is finite.  It defaults to g, the interaction at
nearest-neighbor separation, and can be changed with --on-site.

Run from the repository root, for example:

    uv run python demos/coulomb-electron-gas.py

The Coulomb circuit uses reversible displacement, sum-of-squares and inverse-square-root
arithmetic.  It applies the fixed-point phase once per electron pair, then uncomputes the work
registers.  Its gate count is polynomial in the coordinate width and quadratic in electron count.
"""

import argparse
from pprint import pprint

from qhat.analysis.algorithm import build_algorithm
from qhat.analysis.analysis import analyze_algorithm
from qhat.analysis.config_types import AlgorithmConfiguration, AnalysisConfiguration
from qhat.common.logging_utils import configure_logging
from qhat.common.terms.first_quantized_terms import (
    CoulombTerm,
    DiscreteLaplacianKineticTerm,
    FirstQuantizedGeometry,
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
    parser.add_argument(
        "--electrons", type=int, default=2,
        help="Number of electrons (default: 2).")
    parser.add_argument(
        "--side-lengths", type=int, nargs="+", default=(2, 2, 2), metavar="L",
        help="Periodic lattice side lengths; currently powers of two (default: 2 2 2).")
    parser.add_argument(
        "--hopping", type=float, nargs="+", default=(1.0,), metavar="T",
        help="One stencil hopping strength or one per spatial axis (default: 1).")
    parser.add_argument(
        "--coupling", type=float, default=1.0,
        help="Coulomb coupling g in lattice units (default: 1).")
    parser.add_argument(
        "--on-site", type=float,
        help="Finite coincident-site interaction (default: coupling g).")
    parser.add_argument(
        "--time", type=float, default=1.0,
        help="Evolution time in units with hbar=1 (default: 1).")
    parser.add_argument(
        "--trotter-steps", type=int, default=2,
        help="Number of second-order product-formula steps (default: 2).")
    parser.add_argument(
        "--estimator", choices=("qualtran", "pyLIQTR"), default="qualtran",
        help="Logical resource estimator (default: qualtran).")
    parser.add_argument(
        "--rotation-precision", type=float, default=1e-10,
        help="Per-rotation synthesis precision (default: 1e-10).")
    parser.add_argument(
        "--fixed-point-bits", type=int, default=24,
        help="Fixed-point bits in the arithmetic Coulomb value (default: 24).")
    return parser.parse_args()


def main():
    args = parse_args()
    configure_logging(level="warning")

    if args.electrons < 2:
        raise ValueError("--electrons must be at least 2 for a Coulomb gas.")
    if args.trotter_steps < 1:
        raise ValueError("--trotter-steps must be positive.")
    if not 0 < args.rotation_precision < 1:
        raise ValueError("--rotation-precision must be between zero and one.")
    if args.fixed_point_bits < 1:
        raise ValueError("--fixed-point-bits must be positive.")
    if any(length < 1 or length & (length - 1) for length in args.side_lengths):
        raise ValueError("Every --side-lengths value must currently be a positive power of two.")

    geometry = FirstQuantizedGeometry(
        side_lengths=tuple(args.side_lengths),
        internal_degrees=(("spin", 2),),
    )
    hopping = _axis_values(args.hopping, len(args.side_lengths), "--hopping")
    state_qubits = args.electrons * geometry.qubits_per_particle
    target_qubits = tuple(range(state_qubits))

    kinetic = DiscreteLaplacianKineticTerm(
        hopping, geometry, args.electrons, state_qubits, target_qubits)
    coulomb = CoulombTerm(
        args.coupling,
        geometry,
        args.electrons,
        state_qubits,
        target_qubits,
        on_site=args.on_site,
        precision_bits=args.fixed_point_bits,
    )
    evolution = Trotterization.from_method(
        hamiltonian_terms=(kinetic, coulomb),
        method="second order",
        time=args.time,
        num_steps=args.trotter_steps,
    )

    algorithm_config = AlgorithmConfiguration()
    algorithm_config.method = "time evolution"
    algorithm = build_algorithm(algorithm_config, evolution)

    analysis_config = AnalysisConfiguration()
    analysis_config.resource_estimator = args.estimator
    analysis_config.rotation_gate_precision = args.rotation_precision
    results = analyze_algorithm(
        analysis_config,
        algorithm,
        unitary_encoding="ramped trotter",
    )

    lower = sum(
        term.spectral_midpoint() - term.spectral_half_width()
        for term in (kinetic, coulomb)
    )
    upper = sum(
        term.spectral_midpoint() + term.spectral_half_width()
        for term in (kinetic, coulomb)
    )

    print(f"Electrons: {args.electrons} (spin dimension: 2)")
    print(f"Periodic lattice side lengths: {geometry.side_lengths}")
    print(
        f"Qubits per electron: {geometry.qubits_per_particle} "
        f"({sum(geometry.spatial_qubits)} spatial + 1 spin)")
    print(f"State qubits: {state_qubits}")
    print(f"Coulomb coupling: {coulomb.coupling}; on-site value: {coulomb.on_site}")
    print(f"Hamiltonian spectrum enclosure: ({lower}, {upper})")
    print(f"Evolution time: {args.time}; second-order Trotter steps: {args.trotter_steps}")
    print("State preparation and antisymmetrization are not included.")
    print("Logical resource estimate:")
    pprint(results["resource_estimates"][args.estimator.lower()], sort_dicts=False)


if __name__ == "__main__":
    main()
