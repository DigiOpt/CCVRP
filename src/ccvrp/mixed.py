"""Mixed-fleet CCVRP: vehicle types that differ in capacity and speed.

The problem of ``src/ccvrp_mixed_fleet_bp.py``: a fixed fleet of several vehicle
types, type k with capacity Q_k, speed s_k and m_k vehicles; the travel time of
type k on an arc is the distance divided by s_k; the objective is the sum of
the arrival times at the customers (vehicles leave at time 0, no return leg).

This module is the independent checker of the solutions the search engine
writes (it shares no code with ``engine/``) and holds the fleet rule of the
study. No third-party packages.

Fleet text:      ``name:capacity:speed:count;name:capacity:speed:count``
Solution file:   one route per line, ``<type name> 0 c1 c2 ...``
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import List, Sequence, Tuple

from .io import Instance


@dataclass(frozen=True)
class VehicleType:
    name: str
    capacity: float
    speed: float
    count: int


def parse_fleet(text: str) -> List[VehicleType]:
    types = []
    for part in text.split(";"):
        name, cap, speed, count = part.strip().split(":")
        types.append(VehicleType(name, float(cap), float(speed), int(count)))
    return types


def js_round(x: float) -> int:
    """Round half up, as Math.round does in engine/ccvrp.js."""
    return int(x + 0.5)


def fleet_rule_ab1(capacity: float, vehicles: int) -> str:
    """Rule AB1: half of the K vehicles (rounded down) are fast vans with 5/8 of
    the capacity and speed 2, the others slow trucks with 3/2 of the capacity
    and speed 1. These are the proportions of the P-n23-k8 example in the note
    of 16 December 2026 (van:25:2:4;truck:60:1:4 for Q = 40, K = 8)."""
    vans = vehicles // 2
    text = f"van:{js_round(0.625 * capacity)}:2:{vans};" if vans else ""
    return text + f"truck:{js_round(1.5 * capacity)}:1:{vehicles - vans}"


FLEET_RULES = {"AB1": fleet_rule_ab1}

MixedRoute = Tuple[str, List[int]]          # (type name, [0, c1, c2, ...])


def read_mixed_solution(path: str) -> List[MixedRoute]:
    routes = []
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            tok = line.split()
            if tok:
                routes.append((tok[0], [int(t) for t in tok[1:]]))
    return routes


def mixed_objective(inst: Instance, types: Sequence[VehicleType],
                    routes: Sequence[MixedRoute], rounded: bool = False) -> float:
    speed = {t.name: t.speed for t in types}
    total = 0.0
    for name, route in routes:
        t = s = 0.0
        for a, b in zip(route, route[1:]):
            t += inst.dist(a, b, rounded)
            s += t
        total += s / speed[name]
    return total


def check_mixed_solution(inst: Instance, types: Sequence[VehicleType],
                         routes: Sequence[MixedRoute]) -> List[str]:
    errors: List[str] = []
    by_name = {t.name: t for t in types}
    depots, customers = set(inst.depots), set(inst.customers)
    seen: dict = {}
    used = {t.name: 0 for t in types}
    for r, (name, route) in enumerate(routes, start=1):
        if name not in by_name:
            errors.append(f"route {r}: unknown vehicle type {name}")
            continue
        if not route or route[0] not in depots:
            errors.append(f"route {r}: does not start at the depot")
            continue
        if len(route) > 1:
            used[name] += 1
        load = 0.0
        for c in route[1:]:
            if c not in customers:
                errors.append(f"route {r}: node {c} is not a customer")
                continue
            seen[c] = seen.get(c, 0) + 1
            load += inst.demand[c]
        if load > by_name[name].capacity + 1e-9:
            errors.append(f"route {r}: load {load:g} exceeds the capacity {by_name[name].capacity:g} of type {name}")
    missing = sorted(customers - set(seen))
    repeated = sorted(c for c, k in seen.items() if k > 1)
    if missing:
        errors.append(f"{len(missing)} customers not visited (e.g. {missing[:5]})")
    if repeated:
        errors.append(f"{len(repeated)} customers visited more than once (e.g. {repeated[:5]})")
    for t in types:
        if used[t.name] > t.count:
            errors.append(f"{used[t.name]} routes of type {t.name} but only {t.count} vehicles")
    return errors
