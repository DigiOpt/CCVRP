"""Independent check and summary of a benchmark run of scripts/run_benchmark.cjs.

    python scripts/check_results.py results/first_run

1. Every solution in <run>/best/ is read with src/ccvrp/io.py (not with the search engine), checked for feasibility with
   the fleet size of the catalogue, and its objective is recomputed and compared with the value in runs.csv.
2. Writes <run>/summary_methods.csv and <run>/summary_problems.csv and prints both.
"""
import csv, os, sys
from collections import defaultdict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))
from ccvrp.io import read_instance, read_solution, ccvrp_objective, check_solution  # noqa: E402
from ccvrp.mixed import parse_fleet, read_mixed_solution, mixed_objective, check_mixed_solution  # noqa: E402


def main(run_dir, objective="ccvrp"):
    cvrp = objective == "cvrp"   # classic CVRP: closed routes, total distance, free fleet size
    mixed = objective == "mixed"  # vehicle types with capacity and speed (data/mixed/instances_mixed.csv)
    cat = {}
    if mixed:
        for r in csv.DictReader(open(os.path.join(ROOT, "data", "mixed", "instances_mixed.csv"), encoding="utf-8")):
            cat[r["instance"] + "@" + r["rule"]] = dict(r, depots="1")
    else:
        for r in csv.DictReader(open(os.path.join(ROOT, "data", "instances.csv"), encoding="utf-8")):
            key = r["instance"] + ("@" + r["variant"] if r["variant"] and r["variant"] != "short_run" else "")
            cat.setdefault(key, r)
    runs = list(csv.DictReader(open(os.path.join(run_dir, "runs.csv"), encoding="utf-8")))
    ok = [r for r in runs if r["feasible"] == "1"]
    bad = [r for r in runs if r["feasible"] != "1"]

    # 1. independent verification of the stored best solutions
    best = defaultdict(lambda: float("inf"))
    for r in ok:
        best[r["problem"]] = min(best[r["problem"]], float(r["cost"]))
    checked = wrong = 0
    for key, value in sorted(best.items()):
        row = cat[key]
        inst = read_instance(os.path.join(ROOT, row["file"]))
        sol_file = os.path.join(run_dir, "best", key.replace("@", "__") + ".txt")
        rounded = row["distances"] == "euclidean_rounded"
        if mixed:
            types, routes = parse_fleet(row["fleet"]), read_mixed_solution(sol_file)
            errors, obj = check_mixed_solution(inst, types, routes), mixed_objective(inst, types, routes, rounded)
        else:
            routes = read_solution(sol_file)
            errors = check_solution(inst, routes, max_vehicles=None if cvrp else int(row["vehicles_K"]))
        if mixed:
            pass
        elif cvrp:
            obj = sum(inst.dist(a, b, rounded) for r in routes for a, b in zip(r, list(r[1:]) + [r[0]]))
        else:
            obj = ccvrp_objective(inst, routes, rounded=rounded)
        checked += 1
        if errors or abs(obj - value) > 1e-3:
            wrong += 1
            print("MISMATCH", key, errors[:2], obj, value)
    # problems without a reference value: the gap is measured to the best value of this run
    no_ref = sorted({r["problem"] for r in ok if r["gap_pct"] == ""})
    for r in ok:
        if r["gap_pct"] == "":
            r["target"] = f"{best[r['problem']]:.4f}"
            r["gap_pct"] = f"{(float(r['cost']) / best[r['problem']] - 1) * 100:.4f}"
    if no_ref:
        print(f"{len(no_ref)} problems have no reference value: their gaps are to the best value found in this run")
    print(f"verified with src/ccvrp/io.py: {checked - wrong} of {checked} best solutions feasible and equal to runs.csv")
    print(f"runs: {len(runs)}, feasible: {len(ok)}, infeasible or failed: {len(bad)}")
    for r in bad:
        print("  not feasible:", r["problem"], r["method"], r["note"][:90])

    # 2. summaries (gap to the target = min(published BKS, recomputed published solution))
    sets = sorted({r["set"] for r in runs}, key=lambda s: ["A", "B", "E", "F", "M", "P", "CMT", "GWKC", "L", "lr", "p", "pr"].index(s))
    groups = [("small", ["A", "B", "E", "F", "M", "P"]), ("CMT", ["CMT"]), ("GWKC", ["GWKC"]), ("L", ["L"]), ("lr", ["lr"]), ("p_pr", ["p", "pr"])]
    groups = [(g, [s for s in ss if s in sets]) for g, ss in groups if any(s in sets for s in ss)]
    methods = sorted({r["method"] for r in runs})
    rows = []
    for m in methods:
        mine = [r for r in ok if r["method"] == m and r["gap_pct"] != ""]
        line = {"method": m, "runs": len(mine), "mean_gap_pct": sum(float(r["gap_pct"]) for r in mine) / max(1, len(mine)),
                "max_gap_pct": max((float(r["gap_pct"]) for r in mine), default=float("nan")),
                "at_target": sum(1 for r in mine if float(r["gap_pct"]) <= 0.005),
                "below_target": sum(1 for r in mine if float(r["gap_pct"]) < -0.005),
                "infeasible": sum(1 for r in bad if r["method"] == m)}
        for g, ss in groups:
            sub = [float(r["gap_pct"]) for r in mine if r["set"] in ss]
            line["gap_" + g] = sum(sub) / len(sub) if sub else float("nan")
        rows.append(line)
    rows.sort(key=lambda x: x["mean_gap_pct"])
    cols = ["method", "runs", "mean_gap_pct", "max_gap_pct", "at_target", "below_target", "infeasible"] + ["gap_" + g for g, _ in groups]
    fmt = lambda v: f"{v:.2f}" if isinstance(v, float) else str(v)
    with open(os.path.join(run_dir, "summary_methods.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh); w.writerow(cols); [w.writerow([fmt(x[c]) for c in cols]) for x in rows]
    print("\n" + "  ".join(c.rjust(12) for c in cols))
    for x in rows:
        print("  ".join(fmt(x[c]).rjust(12) for c in cols))

    prow = []
    for key in sorted(best, key=lambda k: (sets.index(cat[k]["set"]), int(cat[k]["n_customers"]), k)):
        mine = [r for r in ok if r["problem"] == key and r["gap_pct"] != ""]
        gaps = sorted(float(r["gap_pct"]) for r in mine)
        top = min(mine, key=lambda r: float(r["cost"]))
        prow.append([cat[key]["set"], key, cat[key]["n_customers"], cat[key]["depots"], top["K"], top["target"], top["optimal_proved"],
                     top["cost"], f"{gaps[0]:.2f}", top["method"], f"{gaps[len(gaps) // 2]:.2f}", f"{gaps[-1]:.2f}", sum(1 for g in gaps if g <= 0.005), top["budget_s"]])
    pc = ["set", "problem", "n", "depots", "K", "target", "optimal_proved", "best_cost", "best_gap_pct", "best_method", "median_gap_pct", "worst_gap_pct", "methods_at_target", "budget_s"]
    with open(os.path.join(run_dir, "summary_problems.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh); w.writerow(pc); w.writerows(prow)
    print("\n" + "  ".join(c.rjust(10) for c in pc))
    for x in prow:
        print("  ".join(str(v).rjust(10) for v in x))


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    main(args[0] if args else os.path.join(ROOT, "results", "first_run"), "cvrp" if "--cvrp" in sys.argv else "mixed" if "--mixed" in sys.argv else "ccvrp")
