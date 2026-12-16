"""The pricing step of the branch-and-price (src/ccvrp_mixed_fleet_bp.py, class Pricer) in C++ (cpp/pricer.cpp), loaded with ctypes.

    solver = bp.BranchAndPrice(inst)
    solver.pricer = FastPricer(inst)          # same method price(...) and same results as bp.Pricer

    solver.pricer = FastPricer(inst, ng=8)    # exact pricing over ng-routes instead of elementary routes: a relaxation that
                                              # keeps the branch-and-price exact (weaker bounds, far fewer labels); see pricer.cpp

Build the library first (see the head of cpp/pricer.cpp); available() tells whether it is there.
"""
import ctypes, os, sys, time

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
LIB = os.path.join(ROOT, "cpp", "build", "pricer.dll" if sys.platform == "win32" else "libpricer.so")
_lib = None


def available():
    return os.path.exists(LIB)


def _load():
    global _lib
    if _lib is None:
        _lib = ctypes.CDLL(LIB)
        d, i, p = ctypes.c_double, ctypes.c_int, ctypes.c_void_p
        _lib.ccvrp_price.argtypes = [i, p, p, d, p, d, p, p, i, i, d, p, p, p]
        _lib.ccvrp_price.restype = i
        _lib.ccvrp_price_ng.argtypes = [i, p, p, d, p, d, p, p, p, i, d, i, p, p, p]
        _lib.ccvrp_price_ng.restype = i
    return _lib


class FastPricer:
    def __init__(self, inst, ng=0):
        self.inst, self.lib = inst, _load()
        n = inst.n; s = n + 1
        self.ng = ng if ng and min(inst.q[1:]) > 0 else 0      # ng-routes need positive demands (they bound the route length)
        if self.ng:
            w = n // 64 + 1; masks = [0] * s
            for j in range(1, n + 1):
                for v in sorted(range(1, n + 1), key=lambda v: (inst.d[j][v], v))[:self.ng]:   # j itself first (distance 0)
                    masks[j] |= 1 << v
                masks[j] |= 1 << j
            self.ngmask = (ctypes.c_uint64 * (s * w))(*[(masks[j] >> (64 * x)) & 0xFFFFFFFFFFFFFFFF for j in range(s) for x in range(w)])
            qmin = min(inst.q[1:])
            self.maxlen = [int(t.capacity // qmin) + 1 for t in inst.types]
        self.c = [(ctypes.c_double * (s * s))(*[x for row in inst.c[k] for x in row]) for k in range(inst.K)]
        self.q = (ctypes.c_double * s)(*inst.q)
        self.words = n // 64 + 1
        self.base = bytearray(1 if (j != i and j >= 1) else 0 for i in range(s) for j in range(s))
        self.allowed = {}                                   # one arc table per set of forbidden arcs

    def price(self, k, pi, sigma_k, forbidden, banned_mask, exact, max_cols=40, deadline=None):
        inst = self.inst; n = inst.n; s = n + 1
        table = self.allowed.get(forbidden)
        if table is None:
            a = bytearray(self.base)
            for (i, j) in forbidden:
                a[i * s + j] = 0
            if len(self.allowed) > 64:
                self.allowed.clear()
            table = self.allowed[forbidden] = (ctypes.c_ubyte * (s * s)).from_buffer(a)
        banned = (ctypes.c_uint64 * self.words)(*[(banned_mask >> (64 * w)) & 0xFFFFFFFFFFFFFFFF for w in range(self.words)])
        pi_c = (ctypes.c_double * s)(*pi)
        rcs = (ctypes.c_double * max_cols)(); best = ctypes.c_double(0.0)
        left = -1.0 if deadline is None else max(0.0, deadline - time.time())
        if exact and self.ng:
            ml = self.maxlen[k]; b = ml + 1
            routes = (ctypes.c_int * (max_cols * b))()
            m = self.lib.ccvrp_price_ng(n, self.c[k], self.q, float(inst.types[k].capacity), pi_c, float(sigma_k), table, banned, self.ngmask, max_cols,
                                        left, ml, routes, rcs, ctypes.byref(best))
            if m < 0:
                raise TimeoutError
            return [(rcs[x], tuple(routes[x * b + 1:x * b + 1 + routes[x * b]])) for x in range(m)], best.value
        routes = (ctypes.c_int * (max_cols * s))()
        m = self.lib.ccvrp_price(n, self.c[k], self.q, float(inst.types[k].capacity), pi_c, float(sigma_k), table, banned, int(bool(exact)), max_cols,
                                 left, routes, rcs, ctypes.byref(best))
        if m < 0:
            raise TimeoutError
        out = []
        for x in range(m):
            ln = routes[x * s]
            out.append((rcs[x], tuple(routes[x * s + 1:x * s + 1 + ln])))
        return out, best.value
