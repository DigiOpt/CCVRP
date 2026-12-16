#!/usr/bin/env python3
"""Branch-and-price for the mixed-fleet Cumulative Capacitated VRP.

Each vehicle type k has a capacity Q_k, a speed s_k and m_k vehicles.
Travel time of type k on arc (i, j) is  d_ij / s_k.

Model (set partitioning, one column per pair "type k, feasible route r"):

    min  sum_k sum_r c_r^k * lambda_r^k
    s.t. sum_k sum_r a_ir * lambda_r^k  = 1    for every customer i   (dual pi_i)
         sum_r lambda_r^k              <= m_k  for every type k       (dual sigma_k <= 0)
         lambda_r^k in {0, 1}

    c_r^k = sum of the arrival times at the customers of route r when it is
    driven by a vehicle of type k. Vehicles leave the depot at time 0 and the
    return leg is not counted.

Method
    * Column generation on the linear relaxation (HiGHS through SciPy).
    * One pricing problem per vehicle type: elementary shortest path with
      resource constraints, forward labeling. A label keeps (node, visited
      set, load, arrival time T, reduced cost); extending to customer j adds
      T + d_ij / s_k - pi_j. Label 1 dominates label 2 at the same node if
          U_1 subset of U_2,  T_1 <= T_2,  rc_1 <= rc_2,
      where U = visited customers plus customers that can no longer be added.
    * Heuristic pricing first (dominance on T and rc only), exact pricing
      only when the heuristic finds nothing for every type.
    * Branching: first on arcs x_ij (summed over types); when all arc flows
      are integer, on the customer-to-type assignment y_ik. The order can be
      reversed with types_first=True (used by --selftest to exercise both).
    * No cutting planes (branch-and-price, not branch-cut-and-price).

A homogeneous fleet is the special case with a single type.

Scope: a readable prototype for small instances (about 10 to 25 customers).
Requires Python 3.9+, NumPy and SciPy.

Examples
    python ccvrp_mixed_fleet_bp.py --demo --verify
    python ccvrp_mixed_fleet_bp.py P-n23-k8.vrp --rounded --fleet "std:40:1:8"
    python ccvrp_mixed_fleet_bp.py P-n23-k8.vrp --rounded --fleet "van:25:2:4;truck:60:1:4"
    python ccvrp_mixed_fleet_bp.py --selftest 20
"""

from __future__ import annotations

import argparse
import heapq
import itertools
import math
import random
import sys
import time
from dataclasses import dataclass
from typing import Dict, FrozenSet, List, Optional, Sequence, Tuple

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import csr_matrix

EPS = 1e-6
Route = Tuple[int, ...]            # customers in visiting order (depot 0 implicit)
Column = Tuple[int, Route]         # (vehicle type index, route)
Arc = Tuple[int, int]


# --------------------------------------------------------------------------
# Instance
# --------------------------------------------------------------------------
@dataclass(frozen=True)
class VehicleType:
    name: str
    capacity: float
    speed: float
    count: int


class Instance:
    """Single depot (node 0), customers 1..n, several vehicle types."""

    def __init__(self, name: str, coords: Sequence[Tuple[float, float]],
                 demand: Sequence[float], types: Sequence[VehicleType],
                 rounded: bool = False):
        self.name = name
        self.n = len(coords) - 1
        self.q = list(demand)
        self.types = list(types)
        self.K = len(self.types)
        size = self.n + 1
        self.d = [[0.0] * size for _ in range(size)]          # distances
        for i in range(size):
            for j in range(size):
                dist = math.hypot(coords[i][0] - coords[j][0],
                                  coords[i][1] - coords[j][1])
                self.d[i][j] = float(int(dist + 0.5)) if rounded else dist
        # travel-time matrix of each type
        self.c = [[[self.d[i][j] / t.speed for j in range(size)]
                   for i in range(size)] for t in self.types]

    def route_cost(self, k: int, route: Sequence[int]) -> float:
        """Sum of arrival times of `route` driven by a vehicle of type k."""
        c = self.c[k]
        t, total, prev = 0.0, 0.0, 0
        for v in route:
            t += c[prev][v]
            total += t
            prev = v
        return total


def parse_fleet(text: str) -> List[VehicleType]:
    """'name:capacity:speed:count;name:capacity:speed:count;...'"""
    types = []
    for part in text.split(";"):
        name, cap, speed, count = part.strip().split(":")
        types.append(VehicleType(name, float(cap), float(speed), int(count)))
    return types


def read_vrplib(path: str, types: Sequence[VehicleType], rounded: bool) -> Instance:
    """Reader for CVRPLIB / TSPLIB95 files with EUC_2D coordinates."""
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        lines = [ln.strip() for ln in fh.read().replace("\r", "").split("\n")]
    header: Dict[str, str] = {}
    coords: Dict[int, Tuple[float, float]] = {}
    demand: Dict[int, float] = {}
    section = None
    for ln in lines:
        if not ln or ln == "EOF":
            continue
        if ln.endswith("_SECTION"):
            section = ln
            continue
        if section is None:
            key, _, val = ln.partition(":")
            header[key.strip()] = val.strip()
        elif section == "NODE_COORD_SECTION":
            a, x, y = ln.split()[:3]
            coords[int(a)] = (float(x), float(y))
        elif section == "DEMAND_SECTION":
            a, dem = ln.split()[:2]
            demand[int(a)] = float(dem)
    if header.get("EDGE_WEIGHT_TYPE") != "EUC_2D":
        raise ValueError("only EUC_2D instances are supported by this reader")
    dim = int(header["DIMENSION"])
    return Instance(header.get("NAME", path),
                    [coords[i] for i in range(1, dim + 1)],
                    [demand[i] for i in range(1, dim + 1)], types, rounded)


def demo_instance() -> Instance:
    """A small made-up instance: 12 customers, 2 fast vans and 2 slow trucks."""
    coords = [(50, 50),                                   # depot
              (20, 80), (35, 90), (60, 85), (80, 75), (90, 50), (75, 25),
              (55, 15), (30, 20), (10, 45), (40, 60), (65, 55), (45, 35)]
    demand = [0, 8, 12, 10, 9, 14, 7, 11, 13, 6, 10, 9, 12]     # total 121
    types = [VehicleType("van", capacity=30, speed=2.0, count=2),
             VehicleType("truck", capacity=45, speed=1.0, count=2)]
    return Instance("demo-12", coords, demand, types)


# --------------------------------------------------------------------------
# Pricing: forward labeling, one call per vehicle type
# --------------------------------------------------------------------------
class Pricer:
    def __init__(self, inst: Instance):
        self.inst = inst
        self._unreach: Dict[Tuple[int, float], int] = {}

    def _unreachable(self, k: int, load: float) -> int:
        """Customers that do not fit in a type-k vehicle carrying `load`."""
        m = self._unreach.get((k, load))
        if m is None:
            inst, m = self.inst, 0
            cap = inst.types[k].capacity
            for v in range(1, inst.n + 1):
                if load + inst.q[v] > cap + 1e-9:
                    m |= 1 << v
            self._unreach[(k, load)] = m
        return m

    def price(self, k: int, pi: Sequence[float], sigma_k: float,
              forbidden: FrozenSet[Arc], banned_mask: int, exact: bool,
              max_cols: int = 40, deadline: Optional[float] = None
              ) -> Tuple[List[Tuple[float, Route]], float]:
        """Negative reduced-cost routes for type k and the smallest value found.

        banned_mask: customers that type k may not serve (branching).
        With exact=True the smallest reduced cost is the true minimum.
        """
        inst = self.inst
        n, c, q = inst.n, inst.c[k], inst.q
        succ = [[j for j in range(1, n + 1)
                 if j != i and (i, j) not in forbidden and not (banned_mask >> j) & 1]
                for i in range(n + 1)]
        # label = (rc, T, U, node, load, parent)
        kept: List[List[tuple]] = [[] for _ in range(n + 1)]     # earlier levels
        level: List[tuple] = []
        for j in succ[0]:
            U = (1 << j) | banned_mask | self._unreachable(k, q[j])
            if not (self._unreachable(k, 0.0) >> j) & 1:
                level.append((c[0][j] - pi[j], c[0][j], U, j, q[j], None))
        found: List[tuple] = []
        best_rc = 0.0
        while level:
            for lab in level:
                rc = lab[0] - sigma_k
                if rc < -EPS:
                    found.append(lab)
                    best_rc = min(best_rc, rc)
                kept[lab[3]].append(lab)
            cand: Dict[int, List[tuple]] = {}
            for pos, lab in enumerate(level):
                if deadline is not None and pos % 500 == 0 and time.time() > deadline:
                    raise TimeoutError
                rc, T, U, i, load, _ = lab
                ci = c[i]
                for j in succ[i]:
                    bit = 1 << j
                    if U & bit:
                        continue                  # visited, banned or does not fit
                    T2 = T + ci[j]
                    rc2 = rc + T2 - pi[j]
                    load2 = load + q[j]
                    U2 = U | bit | self._unreachable(k, load2)
                    dom = False
                    for o in kept[j]:             # labels of earlier levels
                        if o[0] <= rc2 + 1e-9 and o[1] <= T2 + 1e-9 \
                                and ((not exact) or (o[2] & U2) == o[2]):
                            dom = True
                            break
                    if dom:
                        continue
                    bucket = cand.setdefault(j, [])   # labels of the new level
                    keep: List[tuple] = []
                    for o in bucket:
                        if o[0] <= rc2 + 1e-9 and o[1] <= T2 + 1e-9 \
                                and ((not exact) or (o[2] & U2) == o[2]):
                            dom = True
                            break
                        if not (rc2 <= o[0] + 1e-9 and T2 <= o[1] + 1e-9
                                and ((not exact) or (U2 & o[2]) == U2)):
                            keep.append(o)
                    if dom:
                        continue
                    keep.append((rc2, T2, U2, j, load2, lab))
                    cand[j] = keep
            level = [lab for bucket in cand.values() for lab in bucket]

        found.sort(key=lambda lab: lab[0])
        out: List[Tuple[float, Route]] = []
        for lab in found[:max_cols]:
            route: List[int] = []
            cur = lab
            while cur is not None:
                route.append(cur[3])
                cur = cur[5]
            out.append((lab[0] - sigma_k, tuple(reversed(route))))
        return out, best_rc


# --------------------------------------------------------------------------
# Branch-and-price
# --------------------------------------------------------------------------
class BranchAndPrice:
    def __init__(self, inst: Instance, time_limit: float = 600.0, log=print,
                 types_first: bool = False):
        self.inst = inst
        self.types_first = types_first    # branch on vehicle type before arcs
        self.pricer = Pricer(inst)
        self.pool: Dict[Column, float] = {}
        self.ub = math.inf
        self.best: List[Column] = []
        self.time_limit = time_limit
        self.t0 = time.time()
        self.log = log
        slowest = min(range(inst.K), key=lambda k: inst.types[k].speed)
        self.big_m = inst.n * sum(max(row) for row in inst.c[slowest])
        self.stats = {"nodes": 0, "lp": 0, "pricing_heur": 0, "pricing_exact": 0,
                      "branch_arc": 0, "branch_type": 0}

    # ---- helpers ---------------------------------------------------------
    def _compatible(self, col: Column, forbidden: FrozenSet[Arc],
                    banned: FrozenSet[Tuple[int, int]]) -> bool:
        k, route = col
        prev = 0
        for v in route:
            if (prev, v) in forbidden or (v, k) in banned:
                return False
            prev = v
        return True

    def _solve_lp(self, cols: List[Column], big_m: float):
        inst = self.inst
        n, m = inst.n, len(cols)
        rows, cidx = [], []
        for idx, (_, r) in enumerate(cols):
            for v in r:
                rows.append(v - 1)
                cidx.append(idx)
        rows += list(range(n))
        cidx += list(range(m, m + n))                    # artificial columns
        a_eq = csr_matrix((np.ones(len(rows)), (rows, cidx)), shape=(n, m + n))
        a_ub = csr_matrix((np.ones(m), ([k for k, _ in cols], np.arange(m))),
                          shape=(inst.K, m + n))
        cost = np.array([self.pool[col] for col in cols] + [big_m] * n)
        res = linprog(cost, A_ub=a_ub, b_ub=[t.count for t in inst.types],
                      A_eq=a_eq, b_eq=np.ones(n), bounds=(0, None), method="highs")
        if res.status != 0:
            raise RuntimeError("LP solver failed: " + res.message)
        self.stats["lp"] += 1
        pi = [0.0] + list(res.eqlin.marginals)
        sigma = [float(s) for s in res.ineqlin.marginals]
        return res.fun, res.x[:m], res.x[m:], pi, sigma

    def _prunable(self, lb: float) -> bool:
        return lb >= self.ub - 1e-6

    def _timed_out(self) -> bool:
        return time.time() - self.t0 > self.time_limit

    # ---- column generation at one node ----------------------------------
    def _column_generation(self, forbidden, banned):
        inst = self.inst
        cols = [col for col in self.pool if self._compatible(col, forbidden, banned)]
        in_cols = set(cols)
        banned_mask = [0] * inst.K
        for (v, k) in banned:
            banned_mask[k] |= 1 << v
        big_m = self.big_m
        deadline = self.t0 + self.time_limit
        while True:
            if self._timed_out():
                return "timeout", None, cols, None
            z, lam, art, pi, sigma = self._solve_lp(cols, big_m)
            new: List[Column] = []
            try:
                self.stats["pricing_heur"] += 1
                for k in range(inst.K):
                    found, _ = self.pricer.price(k, pi, sigma[k], forbidden,
                                                 banned_mask[k], False,
                                                 deadline=deadline)
                    new += [(k, r) for _, r in found]
                if not new:
                    self.stats["pricing_exact"] += 1
                    lagr = z
                    for k in range(inst.K):
                        found, min_rc = self.pricer.price(k, pi, sigma[k], forbidden,
                                                          banned_mask[k], True,
                                                          deadline=deadline)
                        new += [(k, r) for _, r in found]
                        lagr += inst.types[k].count * min_rc   # Lagrangian bound
                    if art.sum() < 1e-7 and self._prunable(lagr):
                        return "pruned", lagr, cols, lam
            except TimeoutError:
                return "timeout", None, cols, None
            added = 0
            for col in new:
                if col not in self.pool:
                    self.pool[col] = inst.route_cost(*col)
                if col not in in_cols:
                    in_cols.add(col)
                    cols.append(col)
                    added += 1
            if added == 0:
                if art.sum() > 1e-7:
                    if big_m > self.big_m * 1e3:
                        return "infeasible", math.inf, cols, lam
                    big_m *= 10.0        # make sure it is not a big-M artifact
                    continue
                return "optimal", z, cols, lam

    # ---- primal heuristic: integer program over the current columns -------
    def _restricted_master_ip(self, cols: List[Column], seconds: float = 30.0):
        value, chosen = solve_route_ip(self.inst, cols,
                                       [self.pool[col] for col in cols], seconds)
        if chosen is not None and value < self.ub - 1e-6:
            self.ub, self.best = value, chosen
            self.log(f"  heuristic (integer program over {len(cols)} columns): "
                     f"UB = {self.ub:.4f}")

    # ---- main loop -------------------------------------------------------
    def solve(self):
        inst = self.inst
        counter = 0
        heap = [(-math.inf, 0, frozenset(), frozenset())]
        root_lb = None
        status = "optimal"
        while heap:
            parent_lb, _, forbidden, banned = heapq.heappop(heap)
            if parent_lb > -math.inf and self._prunable(parent_lb):
                continue
            self.stats["nodes"] += 1
            st, lb, cols, lam = self._column_generation(forbidden, banned)
            if st == "timeout":
                status = "time limit"
                heapq.heappush(heap, (parent_lb, counter, forbidden, banned))
                break
            if root_lb is None:
                root_lb = lb
                self.log(f"  root: LP bound = {lb:.4f}, columns = {len(cols)}, "
                         f"time = {time.time() - self.t0:.1f}s")
                self._restricted_master_ip(cols)
            if st in ("infeasible", "pruned") or self._prunable(lb):
                continue
            # arc flows x_ij (all types together) and assignments y_ik
            x: Dict[Arc, float] = {}
            y: Dict[Tuple[int, int], float] = {}
            for (k, r), val in zip(cols, lam):
                if val > 1e-9:
                    prev = 0
                    for v in r:
                        x[(prev, v)] = x.get((prev, v), 0.0) + val
                        y[(v, k)] = y.get((v, k), 0.0) + val
                        prev = v
            frac_x = [(abs(val - 0.5), a) for a, val in x.items()
                      if 1e-6 < val < 1 - 1e-6]
            frac_y = [(abs(val - 0.5), a) for a, val in y.items()
                      if 1e-6 < val < 1 - 1e-6]
            use_type = bool(frac_y) and (self.types_first or not frac_x)
            if frac_x and not use_type:
                _, (i, j) = min(frac_x)
                self.stats["branch_arc"] += 1
                # x_ij = 0
                counter += 1
                heapq.heappush(heap, (lb, counter, forbidden | {(i, j)}, banned))
                # x_ij = 1: i is the only predecessor of j (and j the only successor of i)
                ban = {(h, j) for h in range(inst.n + 1) if h != i and h != j}
                if i != 0:
                    ban |= {(i, h) for h in range(1, inst.n + 1) if h != j and h != i}
                counter += 1
                heapq.heappush(heap, (lb, counter, forbidden | ban, banned))
            elif use_type:
                _, (v, k) = min(frac_y)
                self.stats["branch_type"] += 1
                # y_vk = 0: type k may not serve customer v
                counter += 1
                heapq.heappush(heap, (lb, counter, forbidden, banned | {(v, k)}))
                # y_vk = 1: no other type may serve customer v
                others = {(v, h) for h in range(inst.K) if h != k}
                counter += 1
                heapq.heappush(heap, (lb, counter, forbidden, banned | others))
            else:                                           # integer solution
                if lb < self.ub - 1e-6:
                    self.ub = lb
                    self.best = [col for col, val in zip(cols, lam) if val > 0.5]
                    self.log(f"  node {self.stats['nodes']}: integer LP solution, "
                             f"UB = {self.ub:.4f}")

        if status == "optimal":
            final_lb = self.ub
        else:
            open_lbs = [e[0] for e in heap if e[0] > -math.inf]
            final_lb = min(open_lbs) if open_lbs else (root_lb or -math.inf)
        return {"status": status, "ub": self.ub, "lb": final_lb, "root_lb": root_lb,
                "solution": self.best, "time": time.time() - self.t0,
                "columns": len(self.pool), **self.stats}


def solve_route_ip(inst: Instance, cols: Sequence[Column], costs: Sequence[float],
                   seconds: float = 60.0):
    """Integer program that picks columns: cover every customer once, respect
    the number of vehicles of every type. Returns (value, chosen columns)."""
    n, m = inst.n, len(cols)
    if m == 0:
        return math.inf, None
    rows, cidx = [], []
    for idx, (_, r) in enumerate(cols):
        for v in r:
            rows.append(v - 1)
            cidx.append(idx)
    a_eq = csr_matrix((np.ones(len(rows)), (rows, cidx)), shape=(n, m))
    a_ub = csr_matrix((np.ones(m), ([k for k, _ in cols], np.arange(m))),
                      shape=(inst.K, m))
    cons = [LinearConstraint(a_eq, np.ones(n), np.ones(n)),
            LinearConstraint(a_ub, -np.inf, [t.count for t in inst.types])]
    res = milp(np.array(costs), constraints=cons, integrality=np.ones(m),
               bounds=Bounds(0, 1), options={"time_limit": seconds})
    if res.x is None:
        return math.inf, None
    return float(res.fun), [cols[idx] for idx in range(m) if res.x[idx] > 0.5]


# --------------------------------------------------------------------------
# Independent checks
# --------------------------------------------------------------------------
def check_solution(inst: Instance, solution: Sequence[Column]) -> List[str]:
    errors: List[str] = []
    seen = sorted(v for _, r in solution for v in r)
    if seen != list(range(1, inst.n + 1)):
        errors.append("customers are not visited exactly once")
    for k, t in enumerate(inst.types):
        used = sum(1 for kk, _ in solution if kk == k)
        if used > t.count:
            errors.append(f"{used} routes of type {t.name} but only {t.count} vehicles")
    for k, r in solution:
        load = sum(inst.q[v] for v in r)
        if load > inst.types[k].capacity + 1e-9:
            errors.append(f"a {inst.types[k].name} route exceeds capacity ({load:g})")
    return errors


def brute_force(inst: Instance, seconds: float = 120.0):
    """Exact optimum by complete enumeration (small instances only).

    Enumerates every customer subset that fits in the largest vehicle, finds
    its best visiting order by trying all permutations, creates one column per
    (type, subset) that respects the type's capacity, and solves the complete
    integer program. Shares no code with the labeling or the branching.
    """
    if inst.n > 13:
        raise ValueError("brute force is meant for at most 13 customers")
    max_cap = max(t.capacity for t in inst.types)
    cols: List[Column] = []
    costs: List[float] = []
    customers = range(1, inst.n + 1)
    for size in range(1, inst.n + 1):
        any_feasible = False
        for subset in itertools.combinations(customers, size):
            load = sum(inst.q[v] for v in subset)
            if load > max_cap + 1e-9:
                continue
            any_feasible = True
            best_len, best_perm = math.inf, None
            for perm in itertools.permutations(subset):
                t = total = 0.0
                prev = 0
                for v in perm:
                    t += inst.d[prev][v]
                    total += t
                    prev = v
                if total < best_len:
                    best_len, best_perm = total, perm
            for k, vt in enumerate(inst.types):
                if load <= vt.capacity + 1e-9:
                    cols.append((k, best_perm))
                    costs.append(best_len / vt.speed)
        if not any_feasible:
            break
    value, chosen = solve_route_ip(inst, cols, costs, seconds)
    return value, chosen, len(cols)


def random_instance(rng: random.Random, n: int) -> Instance:
    coords = [(50.0, 50.0)] + [(rng.uniform(0, 100), rng.uniform(0, 100))
                               for _ in range(n)]
    demand = [0] + [rng.randint(3, 15) for _ in range(n)]
    total = sum(demand)
    while True:
        types = [VehicleType("fast", rng.randint(16, 30), rng.choice([1.5, 2.0, 3.0]),
                             rng.randint(1, 3)),
                 VehicleType("slow", rng.randint(30, 50), 1.0, rng.randint(1, 3))]
        if sum(t.capacity * t.count for t in types) >= 1.2 * total:
            return Instance(f"random-{n}", coords, demand, types)


# --------------------------------------------------------------------------
# Command line
# --------------------------------------------------------------------------
def report(inst: Instance, out: dict) -> float:
    print(f"Status        : {out['status']}")
    if out["root_lb"] is None:
        print("Root LP bound : not reached (time limit hit during root pricing)")
    else:
        print(f"Root LP bound : {out['root_lb']:.4f}")
    print(f"Lower bound   : {out['lb']:.4f}")
    print(f"Best solution : {out['ub']:.4f}")
    print(f"Nodes / LPs   : {out['nodes']} / {out['lp']}")
    print(f"Branchings    : {out['branch_arc']} on arcs, {out['branch_type']} on vehicle type")
    print(f"Pricing calls : {out['pricing_heur']} heuristic, {out['pricing_exact']} exact")
    print(f"Columns       : {out['columns']}")
    print(f"Time          : {out['time']:.1f} s")
    sol = sorted(out["solution"])
    for k, r in sol:
        t = inst.types[k]
        load = sum(inst.q[v] for v in r)
        print(f"  {t.name:<6} 0 -> " + " -> ".join(map(str, r))
              + f"   (load {load:g}/{t.capacity:g}, latency {inst.route_cost(k, r):.2f})")
    recomputed = sum(inst.route_cost(k, r) for k, r in sol)
    if sol:
        errors = check_solution(inst, sol)
        print(f"Check         : {'feasible' if not errors else '; '.join(errors)}, "
              f"recomputed objective = {recomputed:.4f}")
    return recomputed


def selftest(count: int, seed: int) -> int:
    rng = random.Random(seed)
    failures = 0
    for t in range(1, count + 1):
        inst = random_instance(rng, rng.randint(7, 10))
        quiet = lambda *_: None
        out = BranchAndPrice(inst, time_limit=120, log=quiet).solve()
        # second run with the other branching order, to exercise type branching
        alt = BranchAndPrice(inst, time_limit=120, log=quiet, types_first=True).solve()
        ref, _, ncols = brute_force(inst)
        ok = all(o["status"] == "optimal" and (
            abs(o["ub"] - ref) < 1e-4 or (math.isinf(ref) and math.isinf(o["ub"])))
            for o in (out, alt))
        failures += not ok
        fleet = ", ".join(f"{v.count} {v.name} (Q={v.capacity:g}, s={v.speed:g})"
                          for v in inst.types)
        print(f"test {t:>2}: n={inst.n:>2}  {fleet:<48} "
              f"B&P = {out['ub']:>10.4f}  brute force = {ref:>10.4f}  "
              f"nodes = {out['nodes']:>3} | types first: {alt['ub']:>10.4f}, "
              f"{alt['branch_type']} type branchings  "
              f"{'OK' if ok else 'MISMATCH'}")
    print(f"{count - failures} of {count} tests agree with brute force")
    return 1 if failures else 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("instance", nargs="?", help="CVRPLIB .vrp file (EUC_2D)")
    ap.add_argument("--fleet", help='"name:capacity:speed:count;..." (needed with a file)')
    ap.add_argument("--rounded", action="store_true",
                    help="round distances to the nearest integer")
    ap.add_argument("--demo", action="store_true", help="built-in 12-customer example")
    ap.add_argument("--verify", action="store_true",
                    help="also solve by complete enumeration (at most 13 customers)")
    ap.add_argument("--selftest", type=int, metavar="N",
                    help="N random small instances against brute force")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--time-limit", type=float, default=600.0)
    args = ap.parse_args(argv)

    if args.selftest:
        return selftest(args.selftest, args.seed)
    if args.demo or not args.instance:
        inst = demo_instance()
    else:
        if not args.fleet:
            ap.error("--fleet is required with an instance file")
        inst = read_vrplib(args.instance, parse_fleet(args.fleet), args.rounded)

    print(f"Instance {inst.name}: {inst.n} customers, total demand {sum(inst.q):g}")
    for t in inst.types:
        print(f"  type {t.name:<6}: {t.count} vehicles, capacity {t.capacity:g}, "
              f"speed {t.speed:g}")
    out = BranchAndPrice(inst, time_limit=args.time_limit).solve()
    value = report(inst, out)
    if args.verify:
        ref, chosen, ncols = brute_force(inst)
        print(f"Brute force   : optimum {ref:.4f} over {ncols} enumerated columns")
        print("Comparison    : " + ("branch-and-price matches brute force"
                                    if abs(ref - value) < 1e-4
                                    else f"MISMATCH (difference {value - ref:+.4f})"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
