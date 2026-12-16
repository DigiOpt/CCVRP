"""Joins the outputs of several runs of scripts/run_benchmark.cjs (for example the shards of one experiment) into one run directory.

    python scripts/merge_runs.py results/merged results/shard-1 results/shard-2 ...

runs.csv files are concatenated; for every problem the best feasible solution file over all parts is kept in <out>/best/.
"""
import csv, os, shutil, sys


def main(out, parts):
    os.makedirs(os.path.join(out, "best"), exist_ok=True)
    rows, header, best = [], None, {}
    for part in parts:
        f = os.path.join(part, "runs.csv")
        if not os.path.exists(f):
            print("no runs.csv in", part); continue
        rd = csv.DictReader(open(f, encoding="utf-8")); header = header or rd.fieldnames
        mine = list(rd); rows += mine
        local = {}
        for r in mine:
            if r["feasible"] == "1" and (r["problem"] not in local or float(r["cost"]) < local[r["problem"]]):
                local[r["problem"]] = float(r["cost"])
        for key, cost in local.items():
            src = os.path.join(part, "best", key.replace("@", "__") + ".txt")
            if os.path.exists(src) and (key not in best or cost < best[key][0]):
                best[key] = (cost, src)
    order = {}
    for r in rows:
        order.setdefault(r["problem"], len(order))
    rows.sort(key=lambda r: (order[r["problem"]], r["method"], int(r["seed"])))
    with open(os.path.join(out, "runs.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=header); w.writeheader(); w.writerows(rows)
    for key, (_, src) in best.items():
        shutil.copyfile(src, os.path.join(out, "best", key.replace("@", "__") + ".txt"))
    print(f"{len(rows)} runs from {len(parts)} parts, {len(best)} best solutions -> {out}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2:])
