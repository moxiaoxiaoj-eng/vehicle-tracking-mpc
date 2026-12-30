# Vehicle trajectory tracking with MPC

Fixed and adaptive MPC weights for double lane changes in MATLAB/Simulink and CarSim.

- `controller/src/` contains the MATLAB controller and C++ predictor.
- `controller/settings/` holds the MPC and weight scheduling parameters.
- `controller/cases.json` defines 12 combinations of speed and road friction.
- `make_case.py` prepares a simulation case.
- `build_mex.py` compiles the predictor as a MATLAB MEX file.
- `score_case.py` reports tracking errors and controller diagnostics.
