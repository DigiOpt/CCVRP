"""The pricing step of the branch-and-price (src/ccvrp_mixed_fleet_bp.py, class Pricer) in C++ (cpp/pricer.cpp), loaded with ctypes.

    solver = bp.BranchAndPrice(inst)
    solver.pricer = FastPricer(inst)          # same method price(...) and same results as bp.Pricer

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
    return _lib


class FastPricer:
    def __init__(self, inst):
        self.inst, self.lib = inst, _load()
        n = inst.n; s = n + 1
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
        routes = (ctypes.c_int * (max_cols * s))(); rcs = (ctypes.c_double * max_cols)(); best = ctypes.c_double(0.0)
        left = -1.0 if deadline is None else max(0.0, deadline - time.time())
        m = self.lib.ccvrp_price(n, self.c[k], self.q, float(inst.types[k].capacity), pi_c, float(sigma_k), table, banned, int(bool(exact)), max_cols,
                                 left, routes, rcs, ctypes.byref(best))
        if m < 0:
            raise TimeoutError
        out = []
        for x in range(m):
            ln = routes[x * s]
            out.append((rcs[x], tuple(routes[x * s + 1:x * s + 1 + ln])))
        return out, best.value
