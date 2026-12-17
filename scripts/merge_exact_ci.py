"""Writes the results of exact runs done on GitHub Actions (workflow exact) into the catalogue data/mixed/instances_mixed.csv.

    git fetch origin ci-results
    python scripts/merge_exact_ci.py mixed_exact_long100          # reads results/<name>/exact_runs.csv of the branch ci-results

A run that finished gives the reference value the status "optimal"; a run that stopped at the time limit can only raise the lower
bound. A proved optimum that is worse than a value already in the catalogue is reported as an error and nothing is written.
"""
import csv, io, os, subprocess, sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CAT = os.path.join(ROOT, "data", "mixed", "instances_mixed.csv")


def main(names):
    rows = list(csv.DictReader(open(CAT, encoding="utf-8"))); cols = list(rows[0].keys())
    by = {(r["instance"], r["rule"]): r for r in rows}; new = 0
    for name in names:
        text = subprocess.run(["git", "show", f"origin/ci-results:results/{name}/exact_runs.csv"], cwd=ROOT, capture_output=True, text=True, check=True).stdout
        for x in csv.DictReader(io.StringIO(text)):
            r = by[(x["instance"], x["rule"])]
            print(f"{x['instance']:11s} n={x['n']:>4s} {x['status']:10s} UB {x['upper_bound']:>11s} LB {x['lower_bound']:>11s} nodes {x['nodes']:>6s} {float(x['seconds']):7.0f} s")
            if x["status"] == "optimal":
                if r["reference"] and float(x["upper_bound"]) > float(r["reference"]) + 1e-3:
                    sys.exit(f"{x['instance']}: proved optimum {x['upper_bound']} is worse than the catalogue value {r['reference']}")
                new += r["reference_status"] != "optimal"
                r["reference"], r["reference_status"], r["lower_bound"] = x["upper_bound"], "optimal", x["lower_bound"]
                r["reference_source"] = "branch-and-price (src/ccvrp_mixed_fleet_bp.py, C++ pricer, ng-routes), warm start from the heuristics"
            elif r["reference_status"] != "optimal":
                if x["upper_bound"] and (not r["reference"] or float(x["upper_bound"]) < float(r["reference"]) - 1e-6):
                    r["reference"], r["reference_status"] = x["upper_bound"], "best_known"
                if x["lower_bound"] and (not r["lower_bound"] or float(x["lower_bound"]) > float(r["lower_bound"])):
                    r["lower_bound"] = x["lower_bound"]
    with open(CAT, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols); w.writeheader(); w.writerows(rows)
    print(f"{new} instances newly proved optimal; {sum(r['reference_status'] == 'optimal' for r in rows)} of {len(rows)} in the catalogue")


if __name__ == "__main__":
    main(sys.argv[1:])
