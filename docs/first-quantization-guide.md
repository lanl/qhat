# First quantization in QHAT

First-quantized support in QHAT is currently experimental. It is sufficient to build small lattice
models, form product-formula time evolutions, and obtain logical QPE resource estimates for the
implemented terms. It is not yet a general first-quantized simulation framework.

The implementation is primarily in
[`common/terms/first_quantized_terms.py`](../common/terms/first_quantized_terms.py). The
[`demos/sinusoidal-potential.py`](../demos/sinusoidal-potential.py) script is the current end-to-end
example.

## Register and geometry model

`FirstQuantizedGeometry` describes one particle. It contains:

- an ordered tuple of spatial side lengths; and
- optional ordered, named internal degrees of freedom, such as spin or isospin.

Each dimension has a separate binary register of width `ceil(log2(dimension))`. For example, a
`5 x 5 x 5` lattice uses `3 + 3 + 3 = 9` spatial qubits per particle, rather than packing all 125
sites into seven qubits.

```python
from qhat.common.terms.first_quantized_terms import FirstQuantizedGeometry

geometry = FirstQuantizedGeometry(
    side_lengths=(4, 4, 4),
    internal_degrees=(("spin", 2),),
)
```

Particle count is not part of the geometry. Every term separately receives the geometry, particle
count, width of the complete flat qubit register, and an ordered tuple of global target-qubit
indices. Target qubits are ordered by particle, then spatial axis, then internal degree. This lets a
first-quantized system occupy selected qubits inside a larger register.

Dimensions need not be powers of two, so a binary register can contain basis states that do not
represent physical coordinates. Operator behavior on these padded states is unspecified; physical
states remain in the physical subspace. Small dense matrices retain zero there for convenience.
Kinetic and arithmetic Coulomb evolution currently require power-of-two spatial side lengths.

## Available term interfaces

The abstract hierarchy currently includes:

- `PotentialTerm`
  - `OneBodyPotentialTerm`
  - `TwoBodyPotentialTerm`
  - `ThreeBodyPotentialTerm`
- `KineticTerm`

A potential object represents the complete contribution at its body order. For example, one
`OneBodyPotentialTerm` contains the sum over all particles, rather than describing only one
particle.

`PotentialTerm` provides site validation. `OneBodyPotentialTerm` provides classical summation, and
subclasses implement
`potential_at_site(site)`, where a site is the flat tuple

```text
(spatial coordinates..., internal coordinates...)
```

`TwoBodyPotentialTerm` and `ThreeBodyPotentialTerm` are relative-coordinate potentials. They sum
over unordered pairs or triples using periodic minimum-image spatial displacements; internal
degrees of freedom are spectators. Two-body subclasses implement
`potential_at_displacement(displacement)`. Three-body subclasses implement
`potential_at_displacements(displacement_12, displacement_13)`; the two vectors determine all
three relative positions.

`KineticTerm` similarly validates momentum indices and sums a subclass's
`dispersion_at_momentum(momentum)` over particles.

## Implemented models

### Sinusoidal one-body potential

`OneBodySinePotential` represents

\[
V = A \sum_i \sum_d \sin(2\pi x_{i,d}/L_d).
\]

It is independent of internal degrees of freedom. The class supports classical evaluation, dense
matrices for small systems, a diagonal Pauli decomposition, controlled and uncontrolled evolution,
spectral bounds, equality, and combination of like terms.

### Discrete-Laplacian kinetic energy

`DiscreteLaplacianKineticTerm` represents the periodic nearest-neighbor operator

\[
T = \sum_i \sum_d t_d(2I-S_{i,d}-S_{i,d}^{\dagger}),
\]

with momentum-space dispersion

\[
\epsilon(\mathbf{k}) = 2\sum_d t_d
\left[1-\cos(2\pi k_d/L_d)\right].
\]

One hopping strength can be used for every axis, or a separate strength can be supplied for each
axis. Internal degrees of freedom are spectators. The class supports classical dispersion
evaluation, dense matrices and Pauli decomposition for small systems, spectral bounds, equality,
and combination of like terms.

For power-of-two side lengths, its evolution applies a QFT to each spatial-axis register, evolves
under a separate diagonal Pauli expansion for each axis, and applies the inverse QFT. The number of
dispersion coefficients therefore scales as the sum of each axis-register dimension, rather than
the dimension of a complete particle register; internal degrees are never expanded.

### Coulomb interaction

`CoulombTerm` represents a two-body minimum-image interaction in lattice units,

\[
V_C = \sum_{i<j} \frac{g}{|\mathbf{x}_j-\mathbf{x}_i|}.
\]

At coincident spatial sites it uses a finite `on_site` value, which defaults to `g`, the
nearest-neighbor value. It is independent of internal degrees of freedom. It supports classical
evaluation, dense matrices and a diagonal Pauli decomposition for small systems, controlled and
uncontrolled evolution, spectral enclosures, equality, and combination of like terms.

For power-of-two side lengths, evolution computes the minimum-image displacement and squared
distance reversibly, approximates the inverse square root using fixed-point arithmetic, applies
the value-register phase once per particle pair, and uncomputes the workspace. `precision_bits`
sets the fixed-point output width (24 by default). No table indexed by the squared distance is
used.

## QPE resource-estimation example

The current driver estimates logical resources for noninteracting particles in the sinusoidal
potential using second-order Trotter evolution and ordinary controlled QPE powers:

```bash
uv run python demos/sinusoidal-potential.py \
  --particles 2 \
  --side-lengths 4 4 \
  --hopping 1.0 \
  --amplitude 1.0 \
  --trotter-steps 4 \
  --phase-qubits 6
```

Run `uv run python demos/sinusoidal-potential.py --help` for all options. The script can select
either the Qualtran or pyLIQTR logical resource estimator and reports a spectral enclosure
alongside the resource estimate.

## Important limitations

- The implemented sine, Coulomb, and discrete-Laplacian terms support sign-controlled evolution.
  The example currently selects ordinary controlled powers in QPE.
- Kinetic and arithmetic Coulomb evolution currently require every spatial side length to be a
  power of two.
- Exact dense matrices and Pauli representations grow exponentially with register width and are
  limited to small-system analysis. Scalable Coulomb resource construction uses arithmetic
  directly and does not build that representation.
- No concrete three-body interaction is available.
- Particle exchange symmetry, antisymmetrization, and state preparation are not yet modeled by
  this term infrastructure.
- Dense matrices and Pauli decompositions are analysis aids for small systems, not scalable
  simulation methods.

These constraints should be treated as implementation status rather than promises about the final
first-quantized API.
