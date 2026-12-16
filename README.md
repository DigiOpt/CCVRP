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
node scripts/run_benchmark.cjs --plan full --jobs 5 --out results/full_run     # 19 methods x 205 problems with a reference value, about 2 h
```

`results/full_run` is that run (3,895 runs, one seed, budgets of 3 to 30 s by set, on a 6-core Intel i5-8400).

### Experiments on GitHub Actions

A push that changes `experiments/current.json` starts the workflow `.github/workflows/experiments.yml`: the task list is split into
`shards` parts, one job each on a GitHub-hosted runner (4 workers per job), the parts are joined by `scripts/merge_runs.py`, the best
solutions are re-checked by `scripts/check_results.py`, and the result is committed to the branch `ci-results` under `results/<name>/`.
The runners are shared machines, so time budgets are not comparable with a local run; `"iters_from": "results/full_run/runs.csv"`
gives every run the number of iterations planned in that local run instead, which makes the values reproducible on any machine.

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

## C++

The five methods of the study exist in C++: `cpp/sisr.cpp` (`sisr`), `cpp/alns.cpp` (`alns-f`) and `cpp/ccvrp.cpp` with `cpp/core.hpp`
(`vns-f`, `brkga-f`, `de-f`; local search with O(1) move evaluation, SWAP*, split, random-key decoder). They are ports of the
engine's methods with the same random generator, order of draws and parameters. They read the engine's own view of a problem, written by `engine/cpp.js`, so they cover
CCVRP, MDCCVRP and the mixed fleet without file parsers. With the same seed and number of iterations each returns the same
solution value as the JavaScript engine (`node tests/cpp_methods.cjs`: 54 of 54 trials for the three methods of `ccvrp`; 16 of 16
for `sisr` and for `alns-f`; classic, multi-depot and mixed-fleet problems), 3 to 5 times faster per iteration.

```
mkdir -p cpp/build
g++ -O2 -std=c++17 -o cpp/build/sisr cpp/sisr.cpp          # sisr.exe on Windows
g++ -O2 -std=c++17 -o cpp/build/alns cpp/alns.cpp
g++ -O2 -std=c++17 -o cpp/build/ccvrp cpp/ccvrp.cpp        # ccvrp --list shows its methods
g++ -O2 -std=c++17 -shared -static -o cpp/build/pricer.dll cpp/pricer.cpp     # Linux: -shared -fPIC -o cpp/build/libpricer.so
node engine/cpp.js CMT1 --seconds 5 --program alns
node scripts/run_benchmark.cjs --instances GWKC --methods sisr-cpp,alns-cpp,vns-f-cpp,brkga-f-cpp,de-f-cpp --seconds 20 --jobs 5 --out results/x
```

`results/cpp_sisr` and `results/cpp_alns`: the C++ and the JavaScript program with the same time budgets on the same machine, one
seed. Mean gap to the reference, C++ against JavaScript: SISR 0.17 % against 0.41 % on GWKC and 1.48 % against 1.87 % on L;
ALNS 0.08 % against 0.12 % on CMT and 0.66 % against 1.01 % on GWKC.

## Mixed fleet (vehicle types with their own capacity and speed)

A variant under study: the fleet consists of several vehicle types; type k has capacity Q_k, speed s_k and m_k vehicles, a vehicle
of type k needs the distance divided by s_k to traverse an arc, and the objective is still the sum of the arrival times. The CCVRP is
the case of one type.

| Path | What |
|---|---|
| `data/mixed/instances_mixed.csv` | Mixed-fleet versions of the single-depot instances with coordinates: benchmark file plus a fleet text `name:capacity:speed:count;...`. Rule AB1: half of the K vehicles (rounded down) are vans with 5/8 of the capacity and speed 2, the others trucks with 3/2 of the capacity and speed 1. Built by `scripts/build_mixed_instances.py`. |
| `engine/` | A vehicle type is handled as a depot at the place of the real depot, with its own capacity and number of vehicles; the cost of its routes is multiplied by 1 / speed (`I.w`), also in the O(1) move evaluation. `ccvrp.js`: `loadMixed`, `parseFleet`. |
| `src/ccvrp/mixed.py` | Independent checker of mixed-fleet solutions (one route per line: `<type> 0 c1 c2 ...`). |
| `scripts/solve_mixed_exact.py` | Reference values by branch-and-price, started from the best heuristic solution (upper bound and columns). It uses the branch-and-price prototype `src/ccvrp_mixed_fleet_bp.py` (by Alperen, unchanged); its pricing step, where 95 to 99 % of the time goes, runs in C++ when `cpp/pricer.cpp` has been built (`src/ccvrp/fast_pricer.py`; equal results on every pricing call of `tests/pricer_cpp.py`). It needs NumPy and SciPy. |

```
python scripts/build_mixed_instances.py
node scripts/run_benchmark.cjs --objective mixed --plan small --jobs 5 --out results/mixed_small
python scripts/check_results.py results/mixed_small --mixed
```

The fleet rule is provisional. A value in the column `reference` is marked `optimal` only when the branch-and-price finished.

## Licence

The code and documentation written for this repository are under the MIT
licence ([LICENSE](LICENSE)). The benchmark instances and published solutions
under `data/` belong to their original authors and are not covered by it; see
[THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) and
[data/README.md](data/README.md) for sources and licence status.

Copyrighted papers (`Literature/`, all PDFs) and the unpublished manuscript
and literature review are deliberately excluded from version control (`.gitignore`).
