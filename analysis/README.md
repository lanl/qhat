# QHAT Analysis

[[_TOC_]]

This directory contains the modules for performing analysis.  This is run
by
```
python driver.py
```
By default, this will load the setup from `config.py`, but this can be changed by passing the name
of a configuration file as a command line argument
```
python driver.py my_configuration_file.py
```

### Command-line Parameters

Configuration files can access command-line parameters via the `params` dictionary, allowing runtime
customization without modifying the config file itself. Parameters are passed using the `-p` or
`--param` flag with `KEY=VALUE` format:

```bash
python driver.py config.py -p output_directory=my_run -p timestep=0.1
```

**Parameter evaluation**:
- Values are evaluated as Python literals when possible (numbers, lists, etc.)
- If evaluation fails, the value is treated as a string
- Parameters are accessed in config files via `params.get(key, default)`

**Example configuration usage**:
```python
# In your config.py file
general.output_directory = params.get("output_directory", "default_output")
timestep = params.get("timestep", 0.01)  # Will be converted to float
run_name = params.get("run_name", "unnamed")  # String parameter
```

**Multiple parameters**:
```bash
python driver.py -p dir=results/run1 -p error=1e-4 -p phases=[0,1,2,3]
```

This feature is particularly useful for:
- Running parameter sweeps without editing config files
- Organizing outputs into different directories per run
- Automating analyses with scripts or job schedulers
- Quick testing of different parameter values

## Configuration Options

Configuration files are themselves Python scripts, allowing users to use control logic to build up
complex configuration files.

Configuration is broken down by several parts of the processing script.

### Utility Functions

Configuration files have access to several utility functions:

- **`meV_to_Hartree(meV)`**: Converts energy from milli-electronvolts (meV) to Hartree atomic units.
  Useful for specifying energy errors in more intuitive units.
  ```python
  energy_error = meV_to_Hartree(1e4)  # 0.01 keV
  ```

- **`string_to_seed(s)`**: Converts a string to a deterministic integer seed for random number
  generation. Uses SHA-256 hashing to ensure the same string always produces the same seed. This is
  particularly useful in large test suites where reproducible random behavior is needed.
  ```python
  import random
  seed = string_to_seed("my_experiment_name")
  random.seed(seed)
  ```

### General

"General" configuration governs the behavior of the resource analysis script itself, including
logging and output file organization.

#### Output Directory

You can organize all output files in a dedicated directory by setting **`general.output_directory`**.
If set, all generated files (logfile, matrices, eigendecompositions, error analysis, numerical
simulation outputs) will be written to this directory. The directory is created automatically if
it doesn't exist.

**Examples**:
```python
# All outputs go to Be-H/ subdirectory
general.output_directory = "Be-H/"

# All outputs go to nested results/run1/ subdirectory
general.output_directory = "results/run1/"

# No output directory (default) - files written to current directory
general.output_directory = ""
```

**Path behavior**:
- Relative paths in filenames are joined with `output_directory`: 
  - `general.logfile = "logs/debug.log"` → `Be-H/logs/debug.log`
- Absolute paths override `output_directory`:
  - `general.logfile = "/tmp/debug.log"` → `/tmp/debug.log`
- Parent directories are created automatically

#### Logfile

You can configure the log file that the script will write to by setting **`general.logfile`** to
the name of the logfile you want to use.  The default is `analysis.log`. If `output_directory` is
set, the logfile will be written to that directory.

The logfile automatically records the configuration file contents and any command-line parameters
that were passed via `-p`, making it easy to reproduce analyses.

#### Log Level

The log level is set by calling one of the following functions. If you call multiple of these
functions, whichever is called last takes precedence.

- **`general.print_verbose()`** -- Calling this function increases the printouts to be more
  verbose, providing additional information as the resource analysis progresses.  This information
  may be of interest to users, depending on how much detail they want regarding the resource
  analysis.
- **`general.print_debug()`** -- Calling this function increases the printouts beyond even
  "verbose".  The additional information provided by "debug" printing is typically relevant to
  developers more than users.
- **`general.print_default()`** -- Calling this function resets the printout level back to the
  standard verbosity, removing "verbose" and "debug" printouts.

### Loading a Hamiltonian

This script can use Hamiltonians from a variety of sources.  Since each format is slightly
different, your own format may not currently be readable without help from the developers to add an
appropriate reader.  Trying to load more than one Hamiltonian will generate an error.  The
Hamiltonian as a whole is assumed to be Hermitian; the readers check their inputs, and the
Hamiltonian class does not re-check.  A Hamiltonian is stored as a sum of terms, and Trotterization
and the Pauli-string analyses currently require each individual term to be Hermitian.  We currently
support the following inputs source:

- **Second-quantization Hamiltonians**: Second-quantized Hamiltonians can be loaded from HDF5, NumPy, or
  FCIDUMP files by calling **`hamiltonian.load_second_quantization(filename)`**. The file format is
  automatically detected based on the file extension:
  - `.h5` or `.hdf5`: HDF5 format (currently supports one-body term "1e" and two-body term "2e";
    constant terms and bosons not yet supported)
  - `.npy` or `.npz`: NumPy format with the following fields:
    - "constant" (optional): constant energy term
    - "one_body" (required): one-body tensor
    - "two_body" (required): two-body tensor
    - "bosonic\_scalar" (optional): scalar for bosonic terms
    - "fb\_interaction" (optional): fermion-boson interaction tensor
  - `.fci`: FCIDUMP format

  If "bosonic\_scalar" and "fb\_interaction" are not present, this is a standard fermionic
  second-quantization Hamiltonian. The scripts in the `hamiltonian_generator` directory create
  Hamiltonians in this format, providing only the one-body and two-body tensors.

  For NumPy and HDF5 files, the configuration field `integral_convention` can be used to
  specify which convention is used by the one-body and two-body tensors.
  Allowed values are:
  - "openfermion" (the default):  physicist indexing, spin orbitals
  - "chemist_spin":  chemist indexing, spin orbitals
  - "chemist_spatial":  chemist indexing, spatial orbitals

  For FCIDUMP files, this field is ignored, since FCIDUMP files by definition
  use the "chemist_spatial" convention.

  This function accepts optional parameters for specifying fermion-to-qubit and boson-to-qubit
  transformations:
  - `fermion_to_qubit_transform`: Transformation method (default: "JW" for Jordan-Wigner)
  - `term_family`: Family of terms that represents a pure-fermion Hamiltonian.  "pauli" (the
    default) maps the tensors to Pauli strings with `fermion_to_qubit_transform`.  "fermionic"
    keeps native fermionic terms; their matrices and circuits use the encoding named by
    `fermion_to_qubit_transform` ("JW" or "BK"), and it is an error with fermion-boson input.  The
    TOML output records this option only when you set it; the log records the family that was used.
  - `boson_to_qubit_transform`: Boson transformation method (default: "binary")
  - `max_bosons_per_state`: Maximum bosons per state (required for bosonic systems, default: None)

After loading a Hamiltonian, the user may have knowledge regarding the bounds on the eigenvalues of
the Hamiltonian, which can be used to optimize certain parts of the resource analysis.  In order to
specify these, use the functions **`hamiltonian.set_energy_lower_bound()`** and
**`hamiltonian.set_energy_upper_bound()`**.  These functions both take an argument specifying the
value of the energy (eigenvalue) bound.  There is an optional second argument specifying whether to
use this value exactly (`exact=True`) or only use it if the automatic bound estimate is a looser
constraint than the bound provided here (`exact=False`).  The last call to each function takes
precedence over prior calls to the same function.

The automatic estimate comes from `Hamiltonian.compute_spectrum_bounds()`.  It combines like terms,
separates the identity coefficient `c`, and uses each term's spectral midpoint and half-width to
bound every eigenvalue by `[c + M - W, c + M + W]`, where M and W are the sums of the midpoints and
half-widths.  This is never wider than the interval `[c - K, c + K]` from the sum K of the terms'
spectral norms, which is only written to the verbose log; the two are equal for a Hamiltonian of
Pauli strings.  Every term must be Hermitian, or a `ValueError` is raised.

Hamiltonians loaded in second-quantization format can use different fermion-to-qubit and/or
boson-to-qubit transformations. These transformations must be specified as optional parameters
when calling `load_second_quantization()`. The available parameters are:

- **`fermion_to_qubit_transform`**: Specify "JW" for Jordan-Wigner or "BK" for Bravyi-Kitaev.
  The default is "JW" (Jordan-Wigner).
- **`boson_to_qubit_transform`**: Currently the only available option is "binary" (the default),
  so this setting currently has no effect.
- **`max_bosons_per_state`**: Specifies the maximum number of bosons that can exist in a single
  bosonic state.  Formally an infinite number of bosons is permitted in each bosonic state, but
  this must be truncated to a finite value for computation.  For encodings such as "binary" that
  cannot provide an arbitrary upper limit on the number of bosons, this will be rounded up if
  necessary.  That is, the algorithm will be able to represent _at least_ this many bosons per
  bosonic state.  **This parameter is required for systems containing bosons** and has no default
  value -- the script will raise an error if bosons are present and this is not specified.

**Example usage**:
```python
# Load a NumPy file with custom transformation
hamiltonian.load_second_quantization("file.npz",
                                     fermion_to_qubit_transform="BK",
                                     boson_to_qubit_transform="binary",
                                     max_bosons_per_state=10)

# Load an HDF5 file with default Jordan-Wigner transformation
hamiltonian.load_second_quantization("data.h5")
```

#### Native fermionic terms

With `term_family="fermionic"`, a pure-fermion Hamiltonian is kept as native fermionic terms
instead of Pauli strings.  The Trotter error coefficients are then computed exactly from the terms'
commutators, without a Pauli conversion.  See `term_family` above for the option itself.

- **Identity**: A nonzero constant in the tensor file (`"constant"` or `"ecore"`) becomes one
  identity term, placed first.  It is not part of the fermionic family, so it can accompany the
  native terms, and it shifts the energy interval by the constant.
- **Energy interval**: `compute_spectrum_bounds()` first builds an interval from each native term's
  spectral data.  It also maps the combined native Hamiltonian to Pauli strings in the selected
  encoding, combines like Pauli strings, and builds a second interval.  It logs both and uses their
  intersection, which is no wider than either.  The exact spectrum is independent of the encoding,
  but this Pauli-string bound (and therefore the intersection) can differ between encodings.  The
  interval sets the energy window and so the evolution time, which the Trotter step count depends
  on.
- **Error coefficients**: Native terms ignore `error_coeff_mode`, `error_coeff_auto_exact` and
  `error_coeff_time_limit`, and the log says so.  The second-order step count depends on the term
  order, which `ordering_method` sets in `encode_ramped_trotter`.
- **Matrices and circuits**: `fermion_to_qubit_transform` selects the encoding, "JW" or "BK".  Both
  give the same spectrum with different matrices.  The matrix output and the Trotter circuit use
  that encoding.  The Be-H example uses 6 qubits.  A custom callable mapping works for the algebra,
  bounds and step selection, but it has no matrix or circuit: building either raises
  `NotImplementedError` naming the mapping.
- **qDRIFT**: `encode_qdrift()` needs Pauli strings and raises `NotImplementedError` for native
  terms.

### Encoding as a Unitary

Currently all of our applications involve encoding the Hamiltonian ($\hat{H}$) as a time-evolution
unitary
$$ \hat{U} = e^{i \hat{H} t / \hbar} $$
There are a variety of ways to encode a Hamiltonian into a unitary matrix.  Currently this script
supports

- Trotterization: The function **`unitary.encode_ramped_trotter()`** uses a Trotter formula to
  encode the Hamiltonian into a time-evolution unitary.  It takes the following arguments:
  - `timestep`: If not provided, QHAT will attempt to pick the timestep that provides the most
    efficient algorithm while still preventing aliasing of phases.  Providing a timestep will
    override this with a user-selected value; QHAT warns if that value is too large for the
    energy window (phases would wrap inside the window).
  - `energy_error`: The maximum error allowed from the Trotterization process.  If not provided,
    the script will generate an error.
  - `error_scale`: (Obsolete) It scaled the Trotter error coefficients, based on a misreading of
    the paper.  `1.0` is still accepted but logs a warning; any other value raises an error.
  - The evolution time is not scaled by any factor: `t = 2 pi / (Ehi - Elo)` maps the QPE energy
    window onto exactly one phase turn.  The window is the spectrum bounds widened on each side by
    `unitary.energy_error + algorithm.energy_error` (the Trotter-induced eigenvalue shift plus the
    QPE estimate error; unset values count as 0), then rounded up to `2^P0 * algorithm.energy_error`
    when that is set.
  - `trotter_implementation`: (Obsolete) The only implementation is the flattened Trotterization,
    which evolves each Hamiltonian term with the bloq from its `generate_evolution_operator`, so
    the terms can be of different types.  `"flattened"` is still accepted but logs a warning;
    any other value (including the removed `"original"`) raises an error.
  - `trotter_combine_terms`: (Optional)
    - `True` (default): Combine adjacent identical Pauli string terms for efficiency. The reduction
      in operation count varies depending on the Hamiltonian structure.
    - `False`: Keep all terms separate.  Gives the same gate counts as the removed original
      implementation.
  - `ordering_method`: (Optional) The order of the Hamiltonian terms in the Trotter sequence:
    - `None` (default): Keep the input order (works for any term type).
    - `"magnitude"` / `"magnitude_descending"`: Largest terms first.
    - `"magnitude_ascending"`: Smallest terms first.
    - `"lexicographical"`: Sort by the terms' operator keys.
    - `"group_evolve_greedy"`: Group mutually commuting terms (greedy graph coloring).
    - `"group_evolve_xyz"`: Group terms by their X, then Y, then Z letter; only for single Pauli
      strings whose non-identity letters are all the same kind (such as `XIX`).
    - `"random"`: A uniformly random order, drawn from a seeded generator.  The same seed and input
      order give the same ordering.

    The identity term is always last (Trotterization applies it once, outside the sequence).  The
    ordering is applied before the automatic step-count bounds, which depend on the order (the
    second-order coefficient C2 does), so the bounds describe the circuit that is built.  A method
    that does not support a term type (or an unknown method) raises an error; ties keep input order.

    `ordering_seed`: (Optional) The non-negative integer seed for `ordering_method="random"`.  It is
    only valid with `"random"`; giving it with another method raises an error.  If `"random"` is
    used without a seed, QHAT chooses one and logs it, so the same ordering can be reproduced by
    setting `ordering_seed` to the logged value.  The chosen seed is not written to the TOML file,
    which records only the settings the user set.  Because the automatic step count depends on the
    term order, different seeds can give different Trotter step counts.
  - `trotter_order`: (Optional) Explicitly specify which Trotter order to use:
    - `None` (default): Automatically select between first-order and second-order based on
      cost-effectiveness
    - `"first order"`: Force use of first-order Trotter
    - `"second order"`: Force use of second-order Trotter
    - `"fourth order"`: Force use of fourth-order Trotter using five-term Suzuki recursion (step
      count is estimates from second-order method, hence being excluded from automatic selection).
- Double-Factorization: The function **`unitary.encode_double_factorization()`** uses a
  double-factorized block-encoding of the Hamiltonian.  This model is preliminary: it has not been
  verified and is known to fail unexpectedly for some Hamiltonians.  It takes the following
  arguments:
  - `energy_error`: The maximum error allowed from the double-factorization process.  If not
    provided, the script will generate an error.
- qDRIFT: The function **`unitary.encode_qdrift()`** uses the qDRIFT randomized product formula
  (Campbell 2019) to encode the Hamiltonian into a time-evolution unitary.  Instead of a fixed
  sequence of every term (as in Trotterization), it samples one term at a time with probability
  proportional to its coefficient magnitude, using the standard large-N sample-count estimate
  `N ≈ ceil(2·λ²·t²/ε)`, `λ = Σ|h_i|`.  It takes the following arguments:
  - `energy_error`: The maximum error allowed from the qDRIFT process.  Required; used the same
    way (and converted to a fractional error the same way) as for `encode_ramped_trotter`.
  - `seed`: (Optional) Seed for the random term sampling. Providing a seed makes the resulting
    circuit reproducible; omitting it (or passing `None`) draws fresh entropy each run.
  - Unlike Trotterization, there is no `timestep` override and no term reordering: qDRIFT samples
    with replacement, so neither the block time selection nor the input term order affects the
    resulting circuit's error properties.
  - **Caution**: qDRIFT does not implement the fast-forwarding `U^(2^i)` behavior Trotterization
    provides, so combining it with `algorithm.method` values that rely on repeated powers of the
    unitary (the QPE variants) has not been analyzed. Use `algorithm.method = "time evolution"`.

Calling more than one of these functions will generate an error.

### Generating an Algorithm

A variety of algorithms can be generated and analyzed based on the time-evolution unitary operator.
However, this section is still under development and currently has very limited options:

- Textbook Phase Estimation: Setting `algorithm.method` to "QPE: qualtran textbook" will embed the
  unitary encoding of the Hamiltonian into a phase estimation algorithm that uses the classic
  "textbook" method (see, for example, Nielson and Chuang's "Quantum Computation and Quantum
  Information").
- Flexible Phase Estimation: Setting `algorithm.method` to "QPE: QHAT flexible" builds the QPE
  algorithm with QHAT's `FlexibleQPE` (`common/flexible_qpe.py`), which can implement multiple QPE
  variations by customizing its components:
  - `algorithm.ancilla_prep`: initial state of the phase register; defaults to "rectangular" (a
    Hadamard on each phase qubit, yielding "textbook" phase estimation);
  - `algorithm.qft_inv`: inverse quantum Fourier transform; defaults to "textbook".
  - `algorithm.controlled_power_method`: how each U^(2^j) is controlled by its phase qubit.
    "controlled" (default) applies controlled U^(2^j). "sign" applies V^† when the phase qubit is
    |0> and V when it is |1>, with V^2 = U^(2^j). The phase register reads out the same
    distribution, at about a quarter of the rotations, with no T gates or ancillas. "sign" needs
    the flattened Trotterization with a symmetric `trotter_order` (e.g. "second order" or "fourth
    order", not "first order" or "third order") and an even number of Trotter steps; otherwise
    it raises an error. It can't be combined with `controlled_rotation_method = "ancilla"`.
- Qubitized Phase Estimation: Setting `algorithm.method` to "QPE: pyliqtr qubitized" will embed the
  unitary encoding of the Hamiltonian into a phase estimation algorithm that uses pyLIQTR's
  qubitized phase estimation.  This uses only a single ancilla qubit for the phase, with multiple
  measurements to extract the necessary number of bits of information.  This method only works with
  qubitized encodings such as double-factorization.  The integration of this method into the larger
  workflow has not yet been verified, so use this method with caution.
- Qualtran Qubitization Phase Estimation: Setting `algorithm.method` to "QPE: qualtran
  qubitization" will embed the unitary encoding of the Hamiltonian into Qualtran's
  `QubitizationQPE`, which applies phase estimation to the qubitization walk operator built from
  the block encoding's select and prepare oracles.  Like the pyLIQTR method, this only works with
  qubitized encodings, and its integration into the larger workflow has not yet been verified.
- Time Evolution: Setting `algorithm.method` to "time evolution" will return the time evolution
  unitary operator.  This is useful for analyzing the resource requirements of the unitary itself
  or for building custom algorithms.
- Controlled Time Evolution: Setting `algorithm.method` to "controlled time evolution" will return
  a singly-controlled version of the time evolution unitary.  This adds one control qubit to the
  algorithm and is useful for building custom quantum algorithms that require controlled time
  evolution operators (for example, when building phase estimation or iterative phase estimation
  algorithms manually).

When performing phase estimation, it is necessary to set the number of phase qubits (which, in
pyLIQTR's qubitized method, translates to the number of measurements of the single phase qubit).
This can be controlled directly by the user by setting `algorithm.num_phase_qubits`, which is then
used exactly as given.  But this can also be computed by the script by setting

- `algorithm.energy_error`: The maximum energy error permitted from phase estimation.
- `algorithm.probability_of_failure`: The maximum probability of measuring the wrong phase at the
  end of the algorithm (textbook and flexible phase estimation only).

For textbook and flexible phase estimation, the unitary converts `algorithm.energy_error` into an
error in the eigenphase (measured in turns, i.e. as a fraction of 2π), and each QPE method builds
itself to meet that phase error with at most `algorithm.probability_of_failure` chance of failure.
For flexible phase estimation the register size is determined by the `algorithm.ancilla_prep`
choice.  The qubitized methods size their registers from `algorithm.energy_error` and the
block-encoding's normalization instead.

### Analyzing an Algorithm

There are many details of the algorithm that may be worth analyzing. The available analyses are
discussed below.

#### Resource Estimation

- **pyLIQTR Resource Estimation**: Setting `analysis.resource_estimator` to "pyLIQTR" will use the
  resource estimation capability from pyLIQTR, which is in turn based on the resource estimation
  capability from Qualtran.
- **Rotations**: Both estimators count every rotation as one rotation, total them, and convert the
  total to T and Clifford gates once at the end, using pyLIQTR's fit (about 3.02 log2(1/precision)
  T gates per rotation). The results hold `rotation_count`, the unconverted `T_count_unconverted`
  and `Clifford_count_unconverted`, and the converted `T_count` and `Clifford_count`. Set
  `analysis.rotation_gate_precision` (per rotation; default 1e-10) or
  `analysis.algorithm_precision` (total, divided by the number of rotations), not both.

#### Matrix and Eigendecomposition Output

**Full-Algorithm Unitary Matrix Output**: Setting `analysis.algorithm_matrix_output_file` to a
filename will compute and save the unitary matrix representation of the full algorithm. Supported
formats:
- `.npz`: NumPy compressed format
- `.h5` or `.hdf5`: HDF5 format with compression
- `.txt`, `.dat`, or `.csv`: Human-readable sparse text format

The matrix file includes metadata such as git hash, timestamp, unitarity error, and matrix norm.

**Example**:
```python
analysis.algorithm_matrix_output_file = "unitary_matrix.npz"
```

**Flexible Operator Output**: Use `analysis.save_operator_to_file()` to save exact or approximate
operators in either matrix or eigendecomposition form.

This is useful for:
- Validating approximate algorithms by comparing exact vs approximate eigenvalues
- Computing exact ground state energies for small systems
- Testing and debugging algorithm implementations
- Analyzing the full spectrum of eigenenergies

**Parameters**:
- `filename`: the name of the file to create, extension defines the file format
- `source`: `'exact'` (computed from the Hamiltonian) or `'approximate'` (computed from the
  approximate unitary encoding of the Hamiltonian)
- `operator_type`: `'hamiltonian'` for H or `'time_evolution'` for U = exp(-iHt/ℏ)
- `representation`: `'matrix'` or `'eigendecomposition'`

Outputs are always the physical operator, with eigenenergies on the physical energy scale.

**Example (matrix output)**:
```python
analysis.save_operator_to_file(
    filename='H_approx.npz',
    source='approximate',
    operator_type='hamiltonian',
    representation='matrix'
)
```

**Example (eigendecomposition output)**:
```python
analysis.save_operator_to_file(
    filename='H_exact_eig.npz',
    source='exact',
    operator_type='hamiltonian',
    representation='eigendecomposition'
)
```

**Key features of eigendecomposition**:
- **Always computes full spectrum** (all eigenstates)
- **Only feasible for small systems**
- Output contains eigenvalues and eigenvectors

**Note**: The exact matrix is always a dense 2^Q x 2^Q complex matrix (built by
`Hamiltonian.to_dense_matrix`), which needs 16 * 4^Q bytes of memory (about 16 GB for 15 qubits).
Nothing checks the size first, so a system too large for memory fails when the matrix is
allocated.  A matrix-free alternative for larger systems is future work.

#### Error Analysis

- **Error Analysis**: Enables three types of error metrics comparing exact and approximate
  representations. Each error type is independently enabled by setting its corresponding
  configuration parameter.

  **Configuration parameters**:
  
  - **`enable_eigenvalue_errors`**: Enable eigenenergy comparison (default: False, disabled)
    - **Note**: Parameter name uses "eigenvalue" but specifically compares **eigenenergies**
      (physical H eigenvalues, not U eigenvalues)
    - Set to `True` to compute errors for ALL eigenstates (full spectrum)
    - Compares eigenenergies element-wise after both are sorted by energy
    - Ground state (exact) compared with ground state (approximate), etc.
    - Does not compare eigenvectors
    - **Best for**: Validating eigenenergy accuracy across the full spectrum

  - **`error_matrix_norms`**: Which matrix norms to compute (default: None, disabled)
    - Single string: `"frobenius"` or `"spectral"`
    - List: `["frobenius", "spectral"]` for both
    - **Frobenius norm**: Element-wise difference, fast to compute
      - ||H_exact - H_approx||_F = sqrt(sum of squares of all elements)
      - Good for quick comparisons
    - **Spectral norm**: Worst-case effect on any quantum state, physically meaningful
      - ||H_exact - H_approx||_2 = largest singular value
      - More expensive to compute, especially for large systems
    - **Dense matrices**: Both norms are computed from the dense matrices, so this is only
      feasible for small systems
    - **Best for**: Physical bounds on algorithm error

  - **`error_state_inputs`**: State files for state-dependent errors (default: None, disabled)
    - Single filename (string): `"ground_state.npy"`
    - Multiple filenames (list): `["state1.npy", "state2.npy"]`
    - Compares: ||H_exact|ψ⟩ - H_approx|ψ⟩||
    - Cheaper than the matrix norms (applies the operators to states instead of forming
      differences of matrices), but it still starts from the dense matrices, so it is only
      feasible for small systems
    - **Best for**: Error on specific physically relevant states

  **Output file**: `error_analysis.npz` containing all computed error metrics

  **Examples**:
  ```python
  # Eigenvalue error comparison (compares all eigenvalues from eigendecomposition)
  analysis.enable_eigenvalue_errors = True

  # Matrix norm errors (physical bounds)
  analysis.error_matrix_norms = "frobenius"  # Fast
  # or
  analysis.error_matrix_norms = ["frobenius", "spectral"]  # Both

  # State-dependent errors (best scaling)
  analysis.error_state_inputs = "ground_state.npy"
  # or multiple states
  analysis.error_state_inputs = ["ground.npy", "excited.npy"]

  # All three error types together (comprehensive validation)
  analysis.enable_eigenvalue_errors = True
  analysis.error_matrix_norms = "frobenius"
  analysis.error_state_inputs = ["ground.npy", "excited.npy"]
  ```

  **Note**: Error analysis is currently only available for Trotter-based unitary encodings.
  If you request error analysis with other encoding methods (e.g., pauli-lcu, double-factorization),
  the analysis will be automatically disabled with a warning message.

  **When to use each error type**:
  - **Eigenvalue errors**: Use when you want to validate eigenvalues computed in the
    eigendecomposition
  - **Matrix norm errors**: Use for physical bounds, but expensive for large systems
  - **State errors**: Use for specific physically relevant states, cheaper than the matrix norms

#### Numerical Simulation (Approximate)

- **Numerical Simulation**: Setting `analysis.numerical_simulation_inputs` to one or more state
  vector files will apply the algorithm to the input state(s) via numerical simulation, producing
  output state(s).
  
  **Input format**: NumPy `.npy` format (compatible with `hamgen.py` output). Input can be:
  - Single filename (string): `"initial_state.npy"`
  - Multiple filenames (list): `["state1.npy", "state2.npy", "state3.npy"]`
  
  **Output naming**: Automatic suffix `_final` is added to input filename:
  - `initial_state.npy` → `initial_state_final.npy`
  
  **Example**:
  ```python
  # Single state simulation
  analysis.numerical_simulation_inputs = "initial_state.npy"
  
  # Multiple states
  analysis.numerical_simulation_inputs = [
      "ground_state.npy",
      "excited_state.npy",
      "superposition.npy"
  ]
  ```
  
  **Creating input states**: State vectors must be 1D complex NumPy arrays with dimension 2^Q
  (where Q is the number of qubits):
  ```python
  import numpy as np
  
  # Create 4-qubit state |0000⟩
  n_qubits = 4
  psi = np.zeros(2**n_qubits, dtype=complex)
  psi[0] = 1.0
  np.save("initial_state.npy", psi)
  ```

## Generated Files

The script will print a log both to the screen and to a logfile. It also generates output files
depending on the analyses requested. If `general.output_directory` is set, all output files are
written to that directory.

- **Log file**: Default `analysis.log`, configurable via `general.logfile`
- **TOML summary**: Hash-based filename (e.g., `12345678901234567890.toml`) containing inputs and
  results. Shows final results but not intermediate values.
- **Matrix file** (if `algorithm_matrix_output_file` specified): Unitary matrix in specified format
  (`.npz`, `.h5`, or `.txt`)
- **Matrix files** (if `save_operator_to_file` with `representation='matrix'` used): Exact and/or
  approximate Hamiltonian and/or time-evolution operator as a matrix
- **Eigendecomposition files** (if `save_operator_to_file` with `representation='eigendecomposition'`
  used): Eigendecomposition of corresponding matrices
- **Error analysis file** (if any error analysis enabled): `error_analysis.npz`
- **Final state files** (if `numerical_simulation_inputs` specified): Evolved quantum states with
  `_final` suffix (e.g., `initial_state.npy` → `initial_state_final.npy`)

**Note**: All file paths respect `general.output_directory` if set. This keeps outputs organized
when running multiple analyses.

The logfile is typically most useful for understanding the analysis process and intermediate
values.

## Examples

The `analysis/examples/` directory contains configuration files demonstrating various analysis
capabilities:

### Basic Example: `config.py`

The basic `config.py` file presents a simple configuration for generating resource estimates. It
loads data from the tensors file in the `examples` directory and demonstrates switching between
Trotterization-based and double-factorization-based analysis (showing that configuration files are
Python scripts, not just key-value lists).

### Native Fermionic Example: `fermionic_native.config`

A short configuration that loads the Be-H tensors with `term_family="fermionic"`, encodes the
evolution with native terms, and saves the exact Hamiltonian matrix.  It is the native counterpart
of a Pauli run on the same tensors.  Run it from the `analysis` directory:

```
python3.11 -m qhat.analysis.driver examples/fermionic_native.config
```

### Spectrum Bound Examples: `bounds_*.config`

Three small native-fermionic runs that show how `compute_spectrum_bounds()` picks its interval from
the native-term bound and the Pauli-string bound.  `examples/hamgen_bound_examples.py` writes their
tensor files (with g = 5.3); each configuration's docstring gives the closed-form intervals.  The
log's three "eigenenergy bounds" lines show both intervals and the intersection:

- `bounds_native_tighter.config`: H = g n_0 n_1.  Native [0, g] (exact); Pauli [-g/2, g].
- `bounds_pauli_tighter.config`: H = n_0 + n_1 - 2 n_0 n_1.  Native [-2, 2]; Pauli [0, 1] (exact).
- `bounds_split.config`: the two above on separate orbitals.  Native [-2, g + 2]; Pauli
  [-g/2, g + 1].  For g > 4 the lower bound is native and the upper bound is Pauli.

Run from the analysis directory, for example:

```
python3.11 -m qhat.analysis.driver examples/bounds_split.config
```

Note that `.gitignore` excludes `*.npz`, so the three `examples/bounds_*.npz` files need
`git add -f` (as the Be-H tensor file does), or can be regenerated with the script.

### Complete Options Reference: `all_analyses.config`

**This is the definitive reference for ALL available options in the QHAT analysis tool.**

The `all_analyses.config` file demonstrates every available feature and configuration parameter:

1. **Resource Estimation**: Quantum gate counts, qubit requirements, circuit depth
2. **Flexible Operator Output**: Save any combination of operator forms (8 different combinations)
   - Matrix or eigendecomposition representation
   - Exact or approximate operators
   - Hamiltonian or time-evolution form
3. **Full Algorithm Circuit**: Complete algorithm matrix (U_approx for time evolution, QPE circuit
   for QPE)
4. **Numerical Simulation**: Apply operators to quantum states
5. **Error Analysis**: Eigenvalue errors, matrix norm errors, state-dependent errors
6. **All Configuration Options**: Hamiltonian loading, encoding methods, algorithm selection

**NOTE**: This file produces ~18 output files and is computationally expensive. It is intended as a
comprehensive reference for developers and users learning the tool, not for production use.

For practical workflows, see `config.py` (basic) or `error_analysis_tutorial.config` (error
analysis tutorial).

### Error Analysis Tutorial: `error_analysis_tutorial.config`

**A pedagogical tutorial teaching error analysis from first principles.**

This tutorial configuration teaches you how to use QHAT's error analysis features to quantify
the accuracy of approximate quantum algorithms. It provides:

- **Clear learning objectives** and step-by-step progression
- **Three types of error analysis** with detailed explanations:
  - Eigenvalue errors (energy accuracy)
  - Matrix norm errors (global operator accuracy)
  - State-dependent errors (specific state accuracy)
- **Interpretation guidance** for understanding results
- **Experimentation suggestions** to learn the accuracy vs. cost trade-off

Recommended for: New users learning error analysis, anyone needing to validate algorithm accuracy
- Process multiple input states
- Structure configuration files with clear documentation
- Set up for future features (exact matrices, eigendecomposition, error analysis)

To run either example:
```bash
python3.11 -m qhat.analysis.driver config.py
# or
python3.11 -m qhat.analysis.driver examples/config_full_analysis.py
```
