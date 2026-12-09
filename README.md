# CCVRP

Research repository on the **Cumulative Capacitated Vehicle Routing Problem**
(CCVRP) and its multi-depot variant (MDCCVRP): minimise the sum of the arrival
times at the customers with a fixed fleet of capacitated vehicles. The return
leg to the depot does not count.

## Contents

| Path | What |
|---|---|
| `data/` | Benchmark instances (CMT, GWKC, L, A/B/E/F/M/P, lr, p, pr, X), published solutions, and `instances.csv` with fleet sizes and best-known values. See [data/README.md](data/README.md). |
| `src/ccvrp/` | Python code: `io.py`, instance and solution readers, CCVRP objective, feasibility check. It is the independent checker of the solutions the engine writes. |
| `engine/` | Search engine: `vrp.js` and `methods.js` are the solver of [VRP-Learn](https://github.com/MicheleCedolin/VRP-Learn) (commit `bd624d3`, MIT) extended to the cumulative objective and a fixed total fleet (flags `I.cum`, `I.K`; without them the files behave as in VRP-Learn). `ccvrp.js` reads the catalogue and the instance files and runs a method with a time budget. 31 methods, 19 of them the study set of VRP-Learn. |
| `tests/` | `engine_ccvrp.cjs`: objective, insertion and removal costs, local-search bookkeeping, limited split, fleet, all 31 methods on a single-depot and a multi-depot instance, and the 232 published solutions re-evaluated in the engine. |
| `scripts/` | `build_instances_csv.py` (rebuilds the catalogue), `validate_data.py` (parses every instance and re-evaluates every published solution), `run_benchmark.cjs` (methods x problems in parallel, one CSV line per run) and `check_results.py` (re-checks the best solutions with `src/ccvrp/io.py` and writes the summaries). |
| `results/` | Output of benchmark runs: `runs.csv`, `summary_methods.csv`, `summary_problems.csv`, `best/` (solutions in the format of `data/solutions`). |

## Quick start

Python 3.9+ and no third-party packages.

```
python scripts/validate_data.py            # summary; add --verbose for one line per solution
```

```python
import sys; sys.path.insert(0, "src")
from ccvrp.io import read_instance, read_solution, ccvrp_objective, check_solution

inst = read_instance("data/ccvrp/CMT/CMT1.vrp")
routes = read_solution("data/solutions/zou2024/ccvrp_short_run/Christofides_1_50.txt")
print(check_solution(inst, routes, max_vehicles=5))   # [] when feasible
print(ccvrp_objective(inst, routes))                  # 2230.35
```

## Heuristics (Node 18+)

```
node tests/engine_ccvrp.cjs                                              # about 20 s
node scripts/run_benchmark.cjs --instances CMT1,lr13 --methods sisr,alns-f --seconds 5 --out results/try
node scripts/run_benchmark.cjs --plan first --jobs 5 --out results/first_run   # 19 methods x 55 problems, about 30 min
python scripts/check_results.py results/first_run
```

What changes for the cumulative problem, compared with the CVRP engine of VRP-Learn: the cost of a route is the sum of
its arrival times and the route is open; the fleet is a total K over all depots; the giant-tour split is limited to K
routes (an unlimited split would give every customer its own vehicle); a free vehicle counts as an insertion position
in ruin-and-recreate and in the repair operators; SWAP* evaluates its candidate positions exactly, because an insertion
cost now depends on the position in the route; a route is reversed when that is cheaper. Route-duration limits and
service times are ignored, as in the CCVRP literature. The local search evaluates a move in constant time by
concatenating sub-sequences (duration, sum of arrival times, number of customers; Silva, Subramanian, Vidal and Ochi
2012), the technique of the LLRP solver in
[Latency-Location-Routing-Problem](https://github.com/MicheleCedolin/Latency-Location-Routing-Problem), here with
per-route prefix tables instead of O(L²) tables. It examines 7 to 17 times as many moves per second as rebuilding the
routes (`I.slowEval = true` switches back, for comparison). The random single moves of the annealing-type methods
(SA, TA, RTR) are still evaluated by rebuilding the routes.

## Licence

The code and documentation written for this repository are under the MIT
licence ([LICENSE](LICENSE)). The benchmark instances and published solutions
under `data/` belong to their original authors and are not covered by it; see
[THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) and
[data/README.md](data/README.md) for sources and licence status.

Copyrighted papers (`Literature/`, all PDFs) and the unpublished manuscript
and literature review are deliberately excluded from version control (`.gitignore`).
