## How to Run
Open MATLAB, set the current folder to `matlab/`, and run any script
below by typing its name (e.g. `test_reproduce`) or pressing Run.
Files starting with `build`, `make`, or `run` are functions; they are
called by the scripts and are not run directly.

## Core functions
| File | Purpose |
|---|---|
| `buildM.m` | Assembles the transfer matrix M, recruitment vector b, and rates at a given state and time |
| `makeParams.m` | Parameter values and annual time-varying inputs |
| `makeInitialState.m` | 2016 initial state |
| `runWithTrackers.m` | Runs the scheme and records cumulative infections, deaths, doses, and cures |

## Scripts (paper Section 4)
| Script | What it checks |
|---|---|
| `test_switchoff.m` | Disabling each mechanism gives the required behavior |
| `test_dfe.m` | Convergence to the analytic disease-free equilibrium |
| `test_threshold.m` | Reproduction number and threshold behavior |
| `test_endemic.m` | Endemic equilibrium above threshold |
| `test_convergence.m` | First-order convergence against ode45 (saves `convergence.png`) |
| `test_stress.m` | Positivity at large step sizes vs. forward Euler (saves `stress_test.png`) |
| `test_trackers.m` | Cumulative trackers match population bookkeeping |
| `test_reproduce.m` | Reproduces the 2024–2033 scenario totals |
