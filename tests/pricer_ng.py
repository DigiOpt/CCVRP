"""ng-route pricing (cpp/pricer.cpp, FastPricer(inst, ng=...)) keeps the branch-and-price exact.

    .venv/Scripts/python tests/pricer_ng.py

1. Random instances: the optimum with ng-route pricing equals the optimum by brute force and by elementary pricing.
2. Catalogue instances with a proved optimum: the same value, with the bound and time of both.
"""
import csv, importlib.util, os, random, sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))
spec = importlib.util.spec_from_file_location("ccvrp_mixed_fleet_bp", os.path.join(ROOT, "src", "ccvrp_mixed_fleet_bp.py"))
bp = importlib.util.module_from_spec(spec); sys.modules[spec.name] = bp; spec.loader.exec_module(bp)
from ccvrp.fast_pricer import FastPricer  # noqa: E402


def run(inst, ng, limit=300, **kw):
    s = bp.BranchAndPrice(inst, time_limit=limit, log=lambda *_: None, **kw); s.pricer = FastPricer(inst, ng=ng)
    o = s.solve(); assert not o["solution"] or not bp.check_solution(inst, o["solution"]), "infeasible solution"
    return o


def main():
    rng, bad = random.Random(11), 0
    for trial in range(150):
        inst = bp.random_instance(rng, rng.randint(5, 9)); ng = rng.choice([1, 2, 3, 5])
        ref = bp.brute_force(inst)[0] if inst.n <= 8 else run(inst, 0)["ub"]
        o = run(inst, ng, types_first=trial % 2 == 1)
        if o["status"] != "optimal" or abs(o["ub"] - ref) > 1e-6:
            bad += 1; print(f"  trial {trial}: n={inst.n} ng={ng}: {o['status']} {o['ub']} against {ref}")
    print(f"1. 150 random instances, ng in 1, 2, 3, 5: {150 - bad} equal to the reference optimum")
    rows = {r["instance"]: r for r in csv.DictReader(open(os.path.join(ROOT, "data", "mixed", "instances_mixed.csv"), encoding="utf-8"))}
    for name in (sys.argv[1].split(",") if len(sys.argv) > 1 else ["P-n16-k8", "P-n22-k8", "P-n23-k8", "E-n22-k4", "P-n19-k2", "E-n23-k3", "A-n33-k6", "B-n38-k6"]):
        r = rows[name]; inst = bp.read_vrplib(os.path.join(ROOT, r["file"]), bp.parse_fleet(r["fleet"]), r["distances"] == "euclidean_rounded")
        line = f"2. {name:10s} catalogue {r['reference']:>10s} {r['reference_status']:10s}"
        for ng in (0, 8):
            o = run(inst, ng, limit=120)
            line += f" | ng={ng}: {o['status']:10s} {o['ub']:.4f} root {o['root_lb'] if o['root_lb'] is None else round(o['root_lb'], 3)} nodes {o['nodes']} {o['time']:.1f} s"
            if o["status"] == "optimal" and r["reference_status"] == "optimal" and abs(o["ub"] - float(r["reference"])) > 1e-4:
                bad += 1; line += " DIFFERENT"
        print(line)
    print("passed" if not bad else f"FAILED: {bad}"); return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
