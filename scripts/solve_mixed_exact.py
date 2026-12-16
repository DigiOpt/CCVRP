"""Exact reference values for the mixed-fleet instances, with the branch-and-price of src/ccvrp_mixed_fleet_bp.py.

    .venv/Scripts/python scripts/solve_mixed_exact.py --max-n 25 --time-limit 120 --jobs 4 --warm results/mixed_small

Needs NumPy and SciPy (the project virtual environment .venv has them). For every instance of data/mixed/instances_mixed.csv
with at most --max-n customers the branch-and-price is run; with --warm the best heuristic solution of that benchmark run
(<run>/best/<instance>__<rule>.txt) is given to it as the first upper bound and as columns, so that the search tree is pruned
from the start. The result is written to the columns reference, reference_status (optimal | best_known), lower_bound and
reference_source of the catalogue, and one line per run to results/mixed_exact/exact_runs.csv.
A value is "optimal" only when the branch-and-price finished within the time limit.
The pricing step, where nearly all the time goes, runs in C++ when cpp/pricer.cpp has been built (same results, see
tests/pricer_cpp.py); --pricer python uses the Python pricer of the prototype.  With the C++ pricer the exact pricing is done over
ng-routes with neighbourhoods of --ng customers (default 8; 0 = elementary routes as in the prototype): the branch-and-price stays
exact (tests/pricer_ng.py) and needs far fewer labels.
"""
import argparse, csv, importlib.util, os, sys, time
from concurrent.futures import ProcessPoolExecutor

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))
CAT = os.path.join(ROOT, "data", "mixed", "instances_mixed.csv")


def bp_module():
    spec = importlib.util.spec_from_file_location("ccvrp_mixed_fleet_bp", os.path.join(ROOT, "src", "ccvrp_mixed_fleet_bp.py"))
    mod = importlib.util.module_from_spec(spec); sys.modules[spec.name] = mod; spec.loader.exec_module(mod)
    return mod


def solve(task):
    row, time_limit, warm_dir, fast, ng = task
    bp = bp_module()
    from ccvrp.mixed import read_mixed_solution
    types = bp.parse_fleet(row["fleet"])
    inst = bp.read_vrplib(os.path.join(ROOT, row["file"]), types, row["distances"] == "euclidean_rounded")
    solver = bp.BranchAndPrice(inst, time_limit=time_limit, log=lambda *_: None)
    if fast:
        from ccvrp.fast_pricer import FastPricer
        solver.pricer = FastPricer(inst, ng=ng)
    warm = None
    if warm_dir:
        f = os.path.join(warm_dir, "best", row["instance"] + "__" + row["rule"] + ".txt")
        if os.path.exists(f):
            index = {t.name: k for k, t in enumerate(types)}
            cols = [(index[name], tuple(route[1:])) for name, route in read_mixed_solution(f) if len(route) > 1]
            if not bp.check_solution(inst, cols):
                for col in cols:
                    solver.pool[col] = inst.route_cost(*col)
                warm = sum(solver.pool[col] for col in cols)
                solver.ub, solver.best = warm, cols
    t0 = time.time()
    try:
        out = solver.solve()
    except Exception as e:  # noqa: BLE001
        return dict(row=row, error=str(e)[:200], warm=warm, seconds=time.time() - t0)
    errors = bp.check_solution(inst, out["solution"]) if out["solution"] else ["no solution"]
    return dict(row=row, status=out["status"], ub=out["ub"], lb=out["lb"], root_lb=out["root_lb"], nodes=out["nodes"], columns=out["columns"],
                seconds=out["time"], warm=warm, feasible=not errors)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--max-n", type=int, default=25)
    ap.add_argument("--min-n", type=int, default=0)
    ap.add_argument("--time-limit", type=float, default=120.0)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--warm", help="benchmark run directory with heuristic solutions")
    ap.add_argument("--pricer", choices=["cpp", "python"], help="default: cpp if the library has been built")
    ap.add_argument("--ng", type=int, default=8, help="size of the ng-route neighbourhoods of the C++ pricer (0: elementary pricing)")
    ap.add_argument("--open", action="store_true", help="only instances whose reference is not proved optimal")
    ap.add_argument("--instances", help="comma-separated instance names (default: all up to --max-n)")
    a = ap.parse_args()
    rows = list(csv.DictReader(open(CAT, encoding="utf-8")))
    cols = list(rows[0].keys())
    names = set(a.instances.split(",")) if a.instances else None
    todo = [r for r in rows if (names is None and a.min_n <= int(r["n_customers"]) <= a.max_n) or (names and r["instance"] in names)]
    if a.open:
        todo = [r for r in todo if r["reference_status"] != "optimal"]
    warm = os.path.abspath(a.warm) if a.warm else None
    from ccvrp.fast_pricer import available
    if a.pricer == "cpp" and not available():
        sys.exit("build cpp/pricer.cpp first (see its head)")
    fast = a.pricer != "python" and available()
    out_dir = os.path.join(ROOT, "results", "mixed_exact"); os.makedirs(out_dir, exist_ok=True)
    log = os.path.join(out_dir, "exact_runs.csv"); new = not os.path.exists(log)
    print(f"{len(todo)} instances, time limit {a.time_limit:g} s, {a.jobs} processes, {'C++' if fast else 'Python'} pricer{f' (ng {a.ng})' if fast and a.ng else ''}" + (f", warm start from {warm}" if warm else ""))
    with open(log, "a", newline="", encoding="utf-8") as fh, ProcessPoolExecutor(a.jobs) as pool:
        w = csv.writer(fh)
        if new:
            w.writerow(["instance", "rule", "n", "fleet", "time_limit_s", "warm_start", "pricer", "status", "upper_bound", "lower_bound", "root_bound", "nodes", "columns", "seconds"])
        for res in pool.map(solve, [(r, a.time_limit, warm, fast, a.ng) for r in todo]):
            r = next(x for x in rows if x["instance"] == res["row"]["instance"] and x["rule"] == res["row"]["rule"])   # the row of this process
            fmt = lambda v: "" if v is None or v != v or abs(v) == float("inf") else f"{v:.4f}"
            if "error" in res:
                print(f"  {r['instance']:<14} ERROR {res['error']}")
                w.writerow([r["instance"], r["rule"], r["n_customers"], r["fleet"], a.time_limit, fmt(res["warm"]), ("cpp-ng%d" % a.ng if a.ng else "cpp") if fast else "python", "error", "", "", "", "", "", f"{res['seconds']:.1f}"])
                continue
            w.writerow([r["instance"], r["rule"], r["n_customers"], r["fleet"], a.time_limit, fmt(res["warm"]), ("cpp-ng%d" % a.ng if a.ng else "cpp") if fast else "python", res["status"], fmt(res["ub"]), fmt(res["lb"]),
                        fmt(res["root_lb"]), res["nodes"], res["columns"], f"{res['seconds']:.1f}"]); fh.flush()
            print(f"  {r['instance']:<14} n={r['n_customers']:>3}  {res['status']:<10} UB {fmt(res['ub']):>12}  LB {fmt(res['lb']):>12}  warm {fmt(res['warm']):>12}  "
                  f"nodes {res['nodes']:>4}  {res['seconds']:.1f} s")
            if not res["feasible"] or res["ub"] == float("inf"):
                continue
            better = r["reference"] == "" or res["ub"] < float(r["reference"]) - 1e-6 or (res["status"] == "optimal" and r["reference_status"] != "optimal")
            if better:
                r["reference"] = fmt(res["ub"]); r["reference_status"] = "optimal" if res["status"] == "optimal" else "best_known"
                r["reference_source"] = "branch-and-price (src/ccvrp_mixed_fleet_bp.py" + (", C++ pricer" + (", ng-routes" if a.ng else "") if fast else "") + ")" + (", warm start from the heuristics" if res["warm"] is not None else "")
            if res["lb"] is not None and abs(res["lb"]) != float("inf") and (r["lower_bound"] == "" or res["lb"] > float(r["lower_bound"])):
                r["lower_bound"] = fmt(res["lb"])
    with open(CAT, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols); w.writeheader(); w.writerows(rows)
    print("catalogue updated:", CAT)


if __name__ == "__main__":
    main()
