# usysfit
MATLAB tool for obtaining an LTI system with parametric uncertainty from state-space data given on a parameter grid.

The parameter grid is assumed to be uniform and normalized to [-1, 1] in every grid
dimension. Parameter names are taken from `usysfitOptions` `Unames`, then from the field
names of `sys.SamplingGrid`, then `del_k` defaults are used. Basis functions must be
rational in the parameters.

## Requirements
- MATLAB — this branch is developed and tested on **R2022b**
- Control System Toolbox and Robust Control Toolbox
- [GSS library](https://w3.onera.fr/smac/gss) v2.1 (SMAC toolbox, ONERA) on the MATLAB
  path — used for the reduced uncertain representation (`ReduceUnc`, on by default;
  with `ReduceUnc=false` the GSS library is not needed). Free for personal or academic
  use. The previously used LFR Toolbox (unmaintained since 2014) is no longer required.

## Tests
- `test_units.m` — unit tests (< ~4 min, no parallel pool)
