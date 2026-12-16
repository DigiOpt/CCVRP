"""Builds data/mixed/instances_mixed.csv: the mixed-fleet versions of the single-depot benchmark instances.

    python scripts/build_mixed_instances.py            # rule AB1 on every single-depot instance with coordinates

An instance of the mixed-fleet CCVRP is a benchmark file of data/ (coordinates, demands) plus a fleet text
"name:capacity:speed:count;..." in the format of src/ccvrp_mixed_fleet_bp.py. The fleet is derived from the capacity Q and
the fleet size K of the CCVRP catalogue (data/instances.csv) by a rule of src/ccvrp/mixed.py. Reference values that are
already in the file (column reference...) are kept; they are written by scripts/solve_mixed_exact.py.
"""
import csv, os, sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))
from ccvrp.io import read_instance  # noqa: E402
from ccvrp.mixed import FLEET_RULES, parse_fleet  # noqa: E402

OUT = os.path.join(ROOT, "data", "mixed", "instances_mixed.csv")
COLS = ["set", "instance", "rule", "file", "n_customers", "distances", "base_K", "base_Q", "fleet", "total_demand", "total_capacity",
        "reference", "reference_status", "lower_bound", "reference_source"]
SETS = ["A", "B", "E", "F", "M", "P", "CMT", "GWKC", "L"]


def main(rules):
    old = {}
    if os.path.exists(OUT):
        for r in csv.DictReader(open(OUT, encoding="utf-8")):
            old[(r["instance"], r["rule"])] = r
    rows, seen = [], set()
    for r in csv.DictReader(open(os.path.join(ROOT, "data", "instances.csv"), encoding="utf-8")):
        if r["set"] not in SETS or r["depots"] != "1" or r["instance"] in seen or not r["distances"].startswith("euclidean"):
            continue
        seen.add(r["instance"])
        if "EDGE_WEIGHT_SECTION" in open(os.path.join(ROOT, r["file"]), encoding="latin-1").read():
            print("skipped (distance matrix, no coordinates):", r["instance"])
            continue
        inst = read_instance(os.path.join(ROOT, r["file"]))
        demand = sum(inst.demand[c] for c in inst.customers)
        biggest = max(inst.demand[c] for c in inst.customers)
        for rule in rules:
            fleet = FLEET_RULES[rule](float(r["capacity_Q"]), int(r["vehicles_K"]))
            types = parse_fleet(fleet)
            if biggest > max(t.capacity for t in types):
                print("skipped (a customer fits no type):", r["instance"], rule)
                continue
            prev = old.get((r["instance"], rule), {})
            keep = prev.get("fleet") == fleet
            rows.append({"set": r["set"], "instance": r["instance"], "rule": rule, "file": r["file"], "n_customers": r["n_customers"],
                         "distances": r["distances"], "base_K": r["vehicles_K"], "base_Q": r["capacity_Q"], "fleet": fleet,
                         "total_demand": f"{demand:g}", "total_capacity": f"{sum(t.capacity * t.count for t in types):g}",
                         "reference": prev.get("reference", "") if keep else "", "reference_status": prev.get("reference_status", "") if keep else "",
                         "lower_bound": prev.get("lower_bound", "") if keep else "", "reference_source": prev.get("reference_source", "") if keep else ""})
    rows.sort(key=lambda x: (SETS.index(x["set"]), int(x["n_customers"]), x["instance"], x["rule"]))
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS); w.writeheader(); w.writerows(rows)
    print(f"{len(rows)} mixed-fleet instances written to {OUT}")
    for s in SETS:
        k = sum(1 for x in rows if x["set"] == s)
        if k:
            print(f"  {s}: {k}")


if __name__ == "__main__":
    main(sys.argv[1:] or ["AB1"])
