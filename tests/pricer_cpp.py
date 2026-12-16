"""The C++ pricer (cpp/pricer.cpp) against the Python pricer of src/ccvrp_mixed_fleet_bp.py.

    .venv/Scripts/python tests/pricer_cpp.py

1. Every pricing call of complete branch-and-price runs on random instances is answered by both; routes, reduced costs and the
   smallest reduced cost must be equal.
2. The two give the same final result (status, bounds, nodes, columns) on catalogue instances.
"""
import csv, importlib.util, os, random, sys, time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))
spec = importlib.util.spec_from_file_location("ccvrp_mixed_fleet_bp", os.path.join(ROOT, "src", "ccvrp_mixed_fleet_bp.py"))
bp = importlib.util.module_from_spec(spec); sys.modules[spec.name] = bp; spec.loader.exec_module(bp)
from ccvrp.fast_pricer import FastPricer, available  # noqa: E402


class Both:
    def __init__(self, inst):
        self.py, self.cpp, self.calls, self.t_py, self.t_cpp = bp.Pricer(inst), FastPricer(inst), 0, 0.0, 0.0

    def price(self, k, pi, sigma_k, forbidden, banned_mask, exact, max_cols=40, deadline=None):
        t = time.time(); a = self.py.price(k, pi, sigma_k, forbidden, banned_mask, exact, max_cols); self.t_py += time.time() - t
        t = time.time(); b = self.cpp.price(k, pi, sigma_k, forbidden, banned_mask, exact, max_cols); self.t_cpp += time.time() - t
        self.calls += 1
        assert a == b, f"pricing call {self.calls} differs (type {k}, exact {exact}):\n python {a}\n c++    {b}"
        return b


def main():
    if not available():
        print("build cpp/pricer.cpp first"); return 1
    rng, calls, t_py, t_cpp = random.Random(7), 0, 0.0, 0.0
    for trial in range(60):
        inst = bp.random_instance(rng, rng.randint(5, 12))
        s = bp.BranchAndPrice(inst, time_limit=120, log=lambda *_: None, types_first=trial % 2 == 1); s.pricer = Both(inst)
        out = s.solve(); assert out["status"] == "optimal", out["status"]
        calls += s.pricer.calls; t_py += s.pricer.t_py; t_cpp += s.pricer.t_cpp
    print(f"1. {calls} pricing calls of 60 random instances: equal  (python {t_py:.2f} s, c++ {t_cpp:.2f} s)")
    rows = {r["instance"]: r for r in csv.DictReader(open(os.path.join(ROOT, "data", "mixed", "instances_mixed.csv"), encoding="utf-8"))}
    for name in ["P-n16-k8", "P-n22-k8", "P-n23-k8", "E-n22-k4"]:
        r = rows[name]; res = []
        for fast in (False, True):
            inst = bp.read_vrplib(os.path.join(ROOT, r["file"]), bp.parse_fleet(r["fleet"]), r["distances"] == "euclidean_rounded")
            s = bp.BranchAndPrice(inst, time_limit=600, log=lambda *_: None)
            if fast:
                s.pricer = FastPricer(inst)
            o = s.solve(); res.append((o["status"], round(o["ub"], 6), round(o["lb"], 6), o["nodes"], o["columns"], o["lp"], round(o["time"], 2)))
        assert res[0][:6] == res[1][:6], (name, res)
        print(f"2. {name:10s} {res[1][0]}, value {res[1][1]}, nodes {res[1][3]}, columns {res[1][4]}: equal  (python {res[0][6]} s, c++ {res[1][6]} s)")
    print("passed"); return 0


if __name__ == "__main__":
    sys.exit(main())
