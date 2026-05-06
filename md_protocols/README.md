# AMBER Molecular Dynamics Protocols

This directory contains the AMBER input files for both binary (`binary/`) and ternary (`ternary/`) complex simulations.

## Execution Sequence

Run the five stages sequentially for each system:

1. `min.in` — Energy minimization
2. `heat.in` — Heating to 300 K
3. `density.in` — Density equilibration
4. `equil.in` — NPT equilibration
5. `prod.in` — Production MD (1 µs total: `nstlim=500000000`, `dt=0.002` ps, 300 K Langevin thermostat, 10 Å cutoff)
