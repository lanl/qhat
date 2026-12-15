# QHAT demos

- `demo.py`: minimal second-quantized transverse-field Ising resource estimate.
- `sinusoidal-potential.py`: experimental first-quantized lattice QPE resource estimate using a
  sinusoidal one-body potential and discrete-Laplacian kinetic energy.
- `coulomb-electron-gas.py`: first-quantized time evolution for spin-1/2 electrons interacting
  through minimum-image lattice Coulomb repulsion.

Run the demos from the repository root, for example:

```bash
uv run python demos/demo.py
uv run python demos/sinusoidal-potential.py --help
uv run python demos/coulomb-electron-gas.py --help
```
