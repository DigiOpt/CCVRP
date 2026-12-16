# Solutions better than the reference value of the catalogue

| Problem | Value | Reference | Found by |
|---|---|---|---|
| p08, original fleet (MDCCVRP, 249 customers, 2 depots, 25 vehicles) | 17031.2550 | 17060.64, Zou et al. 2024, Table A.XI (TIEA-5000) | `sisr-cpp`, seed 3, 10 s, experiment `ccvrp_cpp5` (branch `ci-results`) |

Checked with `src/ccvrp/io.py`: the solution is feasible (25 routes, 13 and 12 per depot, no load above 500) and the published
solution of the reference evaluates to 17060.6368 with the same function, so the conventions agree. Whether a later publication
reports a better value has not been checked.
