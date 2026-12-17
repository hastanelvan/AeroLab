# Changelog

## v0.1.0 · Proposed first release

- Generate closed NACA four-digit profiles and solve steady 2D incompressible
  potential flow using a Hess–Smith source and vortex panel method.
- Inspect pressure, signed tangential velocity, two lift estimates, quarter-chord
  moment and numerical diagnostics. Run bounded sweeps, section comparisons
  and mesh refinement through Python or the optional local dashboard.
- Visualize computed exterior streamlines and export CSVs and PNG figures.
- Inspect [analytical, experimental and cross-solver evidence](docs/data/README.md),
  including the unresolved cusp pressures and small symmetric moment sign.

The wheel and Python source distribution provide the NumPy-based library.
The dashboard, studies and evidence require the full source tree. This version
does not predict viscous drag, efficiency, separation or stall.
