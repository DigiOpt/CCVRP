// core.hpp - the search engine of engine/vrp.js and the shared helpers of engine/methods.js in C++, for the cumulative
// problems of this repository (CCVRP, MDCCVRP, mixed fleet).  Everything here is a port that keeps the order of the
// random draws, the floating-point expressions and the (stable) sort orders of the JavaScript, so that a method written
// on top of it follows the JavaScript trajectory: same seed, same number of iterations -> same final cost.
// Restrictions (true for every problem of the repository): cumulative objective, no route-duration limits, no service
// times, symmetric distances.  The local search therefore always uses the O(1) evaluation (bestMoveCum of vrp.js).
//
// ============================== HOW TO ADD A METHOD (read this first) ==============================
// 1. Write cpp/methods_<group>.hpp.  It is included by cpp/ccvrp.cpp after core.hpp; put private helpers in a namespace
//    of your own (namespace m_<group> { ... }) so that two method files never define the same name.
// 2. A method is a class derived from Method; its constructor is the JavaScript factory  (env, init) => { ... }  and
//    one() is the JavaScript one():
//        struct Lns : Method {
//          Env& env; Sol cur; double curO;
//          Lns(Env& e, const Sol& init) : env(e), cur(init), curO(e.obj(init)) { /* what the factory does before `return {` */ }
//          void one() override { /* ONE iteration; env.it is already the number of this iteration (1, 2, ...) */ }
//        };
// 3. Register it (one statement at file scope; the last arguments are the parameters with the values that C.run uses,
//    i.e. Object.assign({defaults written in the method}, paramsOf(cfg)) with STUDY_CONFIG of vrp.js):
//        REGISTER_METHOD(lns, "lns", Lns, {"qlo", 0.05}, {"qhi", 0.2})
// 4. Add ONE line to cpp/ccvrp.cpp:   #include "methods_<group>.hpp"
// The environment (createEngineSearch of vrp.js):
//    env.I            the instance (Inst): n, t, N, K, Q[d], fleet[d], w[d], dem[c], D (dist(a, b)), x, y, home, mixed (= I.w is set)
//    env.rand()       the random generator of the run (mulberry32); rnd(env.rand, k) = Math.floor(rand() * k)
//    env.iters        planned number of iterations;  env.it  current iteration, starting at 1 in the first one()
//    env.obj(sol)     solCost + 1e6 x fleet excess;  env.bestO, env.best  best objective and solution so far
//    env.offer(sol[, o])   report a candidate; true if it became the new best (o < bestO - 1e-9), a copy is kept
//    env.param("name")     a parameter of the method (registered default, or --set name=value); unknown name = error
//    env.ctx          Ctx: nb (k = 12 nearest customers), adj (all other customers by distance), depotOrder (I.home or by distance)
//    env.ops          operator set of the local search = opsFor(I, cfg) with cfg.ops = PRESETS.full (a bit mask of Op)
// Solutions: Sol = std::vector<Route>, Route {d, nodes}; the fields cost and load of Route are scratch values of the
// helper that last wrote them.  Empty routes may be present, as in the JavaScript.
// Trace a difference: `ccvrp ... --trace` prints "iteration draws bestO offers offered" after every one() (draws = calls of
// rand(), offers / offered = number of env.offer calls and the sum of the offered objectives); tests/cpp_trace.cjs runs both
// sides and names the first iteration where any of them differs.
// Rules that make the trajectories equal: JS Array.sort is stable -> std::stable_sort with the same comparator;
// Math.round(x) = std::floor(x + 0.5); Infinity -> INFJ (not INF of common.hpp, which is 1e300); a JS Set or Map that is
// iterated keeps insertion order (see OrderedSet); never regroup a floating-point expression; draw in the same order.
// ====================================================================================================
#pragma once
#include "common.hpp"
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <unordered_map>
#include <unordered_set>

static const double INFJ = std::numeric_limits<double>::infinity();     // Infinity of the JavaScript

// ------------------------------------------------------------------ instance (binary format 2, written by exportInstance2 of engine/cpp.js)
//   int32   magic 0x32564343 ("CCV2"), n, t, K (-1 = no limit), R (routes of the start solution), flags (1: I.w is set = mixed fleet,
//           2: I.home follows, 4: distances are rounded)
//   float64 Q[t], fleet[t], w[t], dem[n], D[(n+t)^2], x[n+t], y[n+t]
//   int32   home[n*t]            (only with flag 2) order of the vehicle types per customer
//   int32   per route: d, length, customers
// A file without the magic number is read as format 1 (see sisr.cpp): no coordinates, no home.
struct Inst : Instance {
  bool mixed = false, rounded = false;
  std::vector<double> x, y;
  std::vector<std::vector<int>> home;          // empty unless the instance has I.home
  double totalK() const { return K < 0 ? INFJ : (double)K; }
};

inline bool readInstance2(const char* file, Inst& I) {
  FILE* f = fopen(file, "rb"); if (!f) return false;
  int32_t h[6]; if (fread(h, 4, 1, f) != 1) { fclose(f); return false; }
  if (h[0] != 0x32564343) {                                             // format 1
    fclose(f); if (!readInstance(file, I)) return false;
    for (double v : I.w) if (v != 1) I.mixed = true;
    return true;
  }
  if (fread(h + 1, 4, 5, f) != 5) { fclose(f); return false; }
  I.n = h[1]; I.t = h[2]; I.K = h[3]; I.N = I.n + I.t; I.mixed = (h[5] & 1) != 0; I.rounded = (h[5] & 4) != 0;
  auto rd = [&](std::vector<double>& v, size_t k) { v.resize(k); return fread(v.data(), 8, k, f) == k; };
  bool ok = rd(I.Q, I.t) && rd(I.fleet, I.t) && rd(I.w, I.t) && rd(I.dem, I.n) && rd(I.D, (size_t)I.N * I.N) && rd(I.x, I.N) && rd(I.y, I.N);
  if (ok && (h[5] & 2)) {
    std::vector<int32_t> buf((size_t)I.n * I.t); ok = fread(buf.data(), 4, buf.size(), f) == buf.size();
    I.home.resize(I.n); for (int c = 0; ok && c < I.n; c++) I.home[c].assign(buf.begin() + (size_t)c * I.t, buf.begin() + (size_t)(c + 1) * I.t);
  }
  for (int r = 0; ok && r < h[4]; r++) {
    int32_t x[2]; if (fread(x, 4, 2, f) != 2) { ok = false; break; }
    Route R; R.d = x[0]; std::vector<int32_t> buf(x[1]);
    if (x[1] && fread(buf.data(), 4, x[1], f) != (size_t)x[1]) { ok = false; break; }
    R.nodes.assign(buf.begin(), buf.end()); I.start.push_back(R);
  }
  fclose(f);
  return ok;
}
inline bool symmetric(const Inst& I) { for (int a = 0; a < I.N; a++) for (int b = a + 1; b < I.N; b++) if (I.dist(a, b) != I.dist(b, a)) return false; return true; }

// ------------------------------------------------------------------ small helpers
inline int rnd(Rng& rand, int n) { return (int)std::floor(rand() * n); }                       // rint of methods.js
template <class T> inline void shuffle(std::vector<T>& a, Rng& rand) { for (int i = (int)a.size() - 1; i > 0; i--) { const int j = rnd(rand, i + 1); std::swap(a[i], a[j]); } }
inline long long drawsOf(const Rng& r, uint32_t seed) {                                        // number of calls of rand() so far (modulo 2^32)
  uint32_t inv = 0x6D2B79F5u; for (int k = 0; k < 5; k++) inv *= 2u - 0x6D2B79F5u * inv;
  return (long long)(uint32_t)((r.a - seed) * inv);
}
inline void dropEmpty(Sol& s) { size_t k = 0; for (size_t i = 0; i < s.size(); i++) if (!s[i].nodes.empty()) { if (k != i) std::swap(s[k], s[i]); k++; } s.resize(k); }
inline int liveRoutes(const Sol& s) { int k = 0; for (const Route& r : s) if (!r.nodes.empty()) k++; return k; }
inline double loadOf(const Inst& I, const std::vector<int>& nodes) { double q = 0; for (int c : nodes) q += I.dem[c]; return q; }
inline bool feasibleRoute(const Inst& I, int d, const std::vector<int>& nodes) { return loadOf(I, nodes) <= I.Q[d] + EPS; }
inline int nearestDepot(const Inst& I, int c) {
  if (!I.home.empty()) return I.home[c][0];
  int b = 0; double bd = INFJ; for (int d = 0; d < I.t; d++) { const double x = I.dist(c, I.n + d); if (x < bd) { bd = x; b = d; } }
  return b;
}
inline void orient(const Inst& I, Sol& s) {
  for (Route& r : s) if (r.nodes.size() > 1) { std::vector<int> rv(r.nodes.rbegin(), r.nodes.rend()); if (rCost(I, r.d, rv) < rCost(I, r.d, r.nodes) - EPS) r.nodes.swap(rv); }
}
// number of violated rules (partition, capacity, fleet); 0 = feasible (violations of vrp.js returns the messages)
inline int violations(const Inst& I, const Sol& s) {
  int v = 0; std::vector<int> seen(I.n, 0), used(I.t, 0); long long tot = 0;
  for (const Route& r : s) {
    if (r.nodes.empty()) continue;
    used[r.d]++; tot++; double q = 0;
    for (int c : r.nodes) { if (c < 0 || c >= I.n) v++; else { seen[c]++; q += I.dem[c]; } }
    if (q > I.Q[r.d] + 1e-9) v++;
  }
  for (int c = 0; c < I.n; c++) if (seen[c] != 1) v++;
  for (int d = 0; d < I.t; d++) if (used[d] > I.fleet[d]) v++;
  if ((double)tot > I.totalK()) v++;
  return v;
}
// a JavaScript Set of customers that is later iterated: unique values in insertion order
struct OrderedSet {
  std::vector<int> items; std::vector<char> in;
  explicit OrderedSet(int n) : in(n, 0) {}
  void add(int c) { if (!in[c]) { in[c] = 1; items.push_back(c); } }
  bool has(int c) const { return in[c] != 0; }
  size_t size() const { return items.size(); }
};

// cost of `nodes` with c inserted before position p, summed in the order of rCost (so the value equals rCost of the new array); q = its load
inline double rCostIns(const Inst& I, int d, const std::vector<int>& nodes, int p, int c, double& q) {
  const int L = (int)nodes.size(); int prev = I.n + d; double t = 0, s = 0; q = 0;
  for (int k = 0; k <= L; k++) {
    const int v = k < p ? nodes[k] : k == p ? c : nodes[k - 1];
    if (k == 0) { t = I.dist(prev, v); s = t; } else { t += I.dist(prev, v); s += t; }
    q += I.dem[v]; prev = v;
  }
  return s * I.w[d];
}
// repairFleet of vrp.js: dissolve the smallest routes of over-used depots (all or nothing)
inline void repairFleet(const Inst& I, Sol& sol) {
  dropEmpty(sol);
  for (int guard = 0; guard < 4 * I.n; guard++) {
    std::vector<int> cnt(I.t, 0); for (const Route& r : sol) cnt[r.d]++;
    int d0 = -1; for (int d = 0; d < I.t; d++) if (cnt[d] > I.fleet[d]) { d0 = d; break; }
    if (d0 < 0 && (double)sol.size() <= I.totalK()) break;
    std::vector<int> cand; std::vector<double> ld(sol.size());
    for (size_t i = 0; i < sol.size(); i++) { ld[i] = loadOf(I, sol[i].nodes); if (d0 < 0 || sol[i].d == d0) cand.push_back((int)i); }
    std::stable_sort(cand.begin(), cand.end(), [&](int a, int b) { return ld[a] < ld[b]; });
    bool ok = false;
    for (int r0 : cand) {
      std::vector<std::vector<int>> rs(sol.size()); for (size_t i = 0; i < sol.size(); i++) rs[i] = sol[i].nodes;
      bool fail = false;
      for (int c : sol[r0].nodes) {
        int bR = -1, bP = -1; double bd = INFJ;
        for (int r = 0; r < (int)rs.size(); r++) {
          if (r == r0 || rs[r].empty()) continue;
          const int d = sol[r].d; const double base = rCost(I, d, rs[r]);
          for (int p = 0; p <= (int)rs[r].size(); p++) {
            double q; const double ct = rCostIns(I, d, rs[r], p, c, q);
            if (!(q <= I.Q[d] + EPS)) continue;
            const double dl = ct - base;
            if (dl < bd) { bd = dl; bR = r; bP = p; }
          }
        }
        if (bR < 0) { fail = true; break; }
        rs[bR].insert(rs[bR].begin() + bP, c);
      }
      if (!fail) { rs[r0].clear(); for (size_t i = 0; i < sol.size(); i++) sol[i].nodes.swap(rs[i]); dropEmpty(sol); ok = true; break; }
    }
    if (!ok) break;
  }
}

// ------------------------------------------------------------------ shared context (ctxOf of methods.js)
struct Ctx { int k = 12; std::vector<std::vector<int>> nb, adj, depotOrder; };
inline Ctx makeCtx(const Inst& I, int k) {
  Ctx c; c.k = k; c.adj.resize(I.n); c.nb.resize(I.n); c.depotOrder.resize(I.n);
  for (int u = 0; u < I.n; u++) {
    std::vector<int>& a = c.adj[u]; a.reserve(I.n); for (int v = 0; v < I.n; v++) if (v != u) a.push_back(v);
    const double* row = &I.D[(size_t)u * I.N];
    std::stable_sort(a.begin(), a.end(), [row](int p, int q) { return row[p] < row[q]; });
    c.nb[u].assign(a.begin(), a.begin() + std::min((size_t)k, a.size()));
    if (!I.home.empty()) c.depotOrder[u] = I.home[u];
    else { std::vector<int>& o = c.depotOrder[u]; for (int d = 0; d < I.t; d++) o.push_back(d); const int n = I.n; std::stable_sort(o.begin(), o.end(), [row, n](int p, int q) { return row[n + p] < row[n + q]; }); }
  }
  return c;
}

// ------------------------------------------------------------------ local search (class LS of vrp.js, fast evaluation only)
enum Op { RELOCATE = 1, OROPT = 2, SWAP = 4, SWAP2 = 8, TWOOPT = 16, TWOOPTSTAR = 32, SWAPSTAR = 64, ROUTEDEPOT = 128, DEPOTSWAP = 256, ORINTRA = 512 };
static const int OPS_BASIC = RELOCATE | SWAP | TWOOPT | TWOOPTSTAR, OPS_STANDARD = RELOCATE | OROPT | SWAP | TWOOPT | TWOOPTSTAR,
  OPS_FULL = RELOCATE | OROPT | SWAP | SWAP2 | TWOOPT | TWOOPTSTAR | SWAPSTAR | ROUTEDEPOT | DEPOTSWAP;
// opsFor(I, cfg) with cfg.ops = PRESETS.full, as C.run passes it
inline int opsFor(const Inst& I) { return I.t > 1 ? OPS_FULL : OPS_FULL & ~(ROUTEDEPOT | DEPOTSWAP); }
// kinds of the random moves (KINDS, KINDS_NEW of methods.js); also used as the name of a move
enum Kind { K_RELOCATE = 0, K_OROPT, K_SWAP, K_TWOOPT, K_TWOOPTSTAR, K_NEWROUTE, K_SWAP2 };
static const std::vector<int> KINDS = { K_RELOCATE, K_OROPT, K_SWAP, K_TWOOPT, K_TWOOPTSTAR }, KINDS_NEW = { K_RELOCATE, K_OROPT, K_SWAP, K_TWOOPT, K_TWOOPTSTAR, K_NEWROUTE };

// a move: routes ra (and rb, -1 = none) get the customers na (nb); isNew: nb is a new route of depot d.
// puts / leaves of the JavaScript random moves are not kept (only the compact tabu search reads them).
struct Move { int name = 0; bool isNew = false; double delta = 0; int ra = -1, rb = -1, d = -1; std::vector<int> na, nb; };
struct LRoute { int d = 0; std::vector<int> nodes; double cost = 0, load = 0; int stamp = 0; std::vector<double> cd, S, ql; };

inline void cat(std::vector<int>& out, const std::vector<int>& a, int from, int to, bool rev = false) {       // append a[from .. to)
  if (to <= from) return;
  if (rev) out.insert(out.end(), a.rend() - to, a.rend() - from); else out.insert(out.end(), a.begin() + from, a.begin() + to);
}

struct LS {
  const Inst& I; const std::vector<std::vector<int>>* nb;             // nb may be null if run() and randomMove() are not used
  std::vector<LRoute> R; std::vector<int> where, pos, cnt;
  bool soft = false; double pq = 0, pd = 0;                           // setSoft: excess load is priced (pd is kept for symmetry; there are no duration limits)
  bool worse = false;                                                 // true: bestMove also returns the best worsening move
  std::function<bool(const Move&)> admissible;                        // optional filter on candidate moves
  std::unordered_map<long long, std::pair<int, int>> ssSeen;

  LS(const Inst& I_, const Sol& sol, const std::vector<std::vector<int>>* nb_) : I(I_), nb(nb_), where(I_.n, -1), pos(I_.n, 0), cnt(I_.t, 0) {
    R.reserve(sol.size() + 8);
    for (const Route& r : sol) if (!r.nodes.empty()) addRoute(r.d, r.nodes);
  }
  void setSoft(double q, double d) { soft = true; pq = q; pd = d; }
  double pen(int d, double q) const { return pq * std::max(0.0, q - I.Q[d]); }
  double excessLoad() const { double e = 0; for (const LRoute& r : R) if (!r.nodes.empty()) e += std::max(0.0, r.load - I.Q[r.d]); return e; }
  double excessDuration() const { return 0; }
  double totalCost() const { double c = 0; for (const LRoute& r : R) c += r.cost; return c; }
  int addRoute(int d, const std::vector<int>& nodes) { R.emplace_back(); R.back().d = d; setNodes((int)R.size() - 1, nodes); return (int)R.size() - 1; }
  void setNodes(int ri, const std::vector<int>& nodes) {
    LRoute& r = R[ri]; const bool was = !r.nodes.empty();
    if (&r.nodes != &nodes) r.nodes = nodes;
    const std::vector<int>& a = r.nodes; const int L = (int)a.size(); double q = 0;
    for (int k = 0; k < L; k++) { q += I.dem[a[k]]; where[a[k]] = ri; pos[a[k]] = k; }
    r.load = q; r.cost = rCost(I, r.d, a); r.stamp++;
    r.cd.resize(L); r.S.resize(L); r.ql.resize(L + 1); r.ql[0] = 0;
    double t = 0, s = 0;
    for (int k = 0; k < L; k++) { if (k) t += I.dist(a[k - 1], a[k]); s += t; r.cd[k] = t; r.S[k] = s; r.ql[k + 1] = r.ql[k] + I.dem[a[k]]; }
    const bool now = L > 0;
    if (was && !now) cnt[r.d]--; else if (!was && now) cnt[r.d]++;
  }
  // cost change of replacing routes (ra, na) and (rb, nb); false if infeasible (pair of vrp.js; rb < 0: only route ra)
  bool pair(int ra, const std::vector<int>& na, int rb, const std::vector<int>& nbn, double& delta) const {
    const LRoute& A = R[ra]; const double qa = loadOf(I, na), ca = rCost(I, A.d, na);
    if (!soft && qa > I.Q[A.d] + EPS) return false;
    delta = ca - A.cost;
    if (soft) delta += pen(A.d, qa) - pen(A.d, A.load);
    if (rb >= 0) {
      const LRoute& B = R[rb]; const double qb = loadOf(I, nbn), cb = rCost(I, B.d, nbn);
      if (!soft && qb > I.Q[B.d] + EPS) return false;
      delta += cb - B.cost;
      if (soft) delta += pen(B.d, qb) - pen(B.d, B.load);
      if (B.nodes.empty() && !nbn.empty() && fleetFull(I, cnt, B.d)) return false;
    }
    return true;
  }
  std::vector<int> apply(const Move& m) {                             // returns the indices of the changed routes
    std::vector<int> out;
    if (m.isNew) { const int nr = addRoute(m.d, m.nb); setNodes(m.ra, m.na); out.push_back(m.ra); out.push_back(nr); return out; }
    setNodes(m.ra, m.na); out.push_back(m.ra);
    if (m.rb >= 0 && m.rb != m.ra) { setNodes(m.rb, m.nb); out.push_back(m.rb); }
    return out;
  }
  Sol solution() const { Sol s; for (const LRoute& r : R) if (!r.nodes.empty()) { Route x; x.d = r.d; x.nodes = r.nodes; s.push_back(x); } return s; }

  // run of vrp.js; dirty = null: all customers.  (The move statistics of the JavaScript are not kept: no method reads them.)
  void run(int ops, Rng& rand, const std::vector<int>* dirty = nullptr, long long maxSteps = 0) {
    const int n = I.n; std::vector<int> queue;
    if (dirty) queue = *dirty; else { queue.resize(n); for (int i = 0; i < n; i++) queue[i] = i; }
    shuffle(queue, rand);
    std::vector<char> inq(n, 0); for (int c : queue) inq[c] = 1;
    long long steps = 0; const long long cap = maxSteps ? maxSteps : 50LL * n;
    auto push = [&](int ri) { for (int w : R[ri].nodes) if (!inq[w]) { inq[w] = 1; queue.push_back(w); } };
    auto pushAll = [&](const std::vector<int>& t) { for (int ri : t) push(ri); };
    Move best;
    while (steps < cap) {
      while (!queue.empty() && steps < cap) {
        steps++;
        const int u = queue.back(); queue.pop_back(); inq[u] = 0;
        if (bestMove(u, (*nb)[u], ops, best)) {
          pushAll(apply(best));
          if (!inq[u]) { inq[u] = 1; queue.push_back(u); }
        }
      }
      { const std::vector<int> t = reversePass(); if (!t.empty()) { pushAll(t); continue; } }
      if (ops & SWAPSTAR) { const std::vector<int> t = swapStarCum(); if (!t.empty()) { pushAll(t); continue; } }
      if (ops & (ROUTEDEPOT | DEPOTSWAP)) { const std::vector<int> t = depotPass(ops); if (!t.empty()) { pushAll(t); continue; } }
      if (queue.empty()) break;
    }
  }

  // bestMoveCum of vrp.js: the best move of customer u with the customers `neigh`; false if there is none
  bool bestMove(int u, const std::vector<int>& neigh, int ops, Move& best) {
    const double* D = I.D.data(); const size_t N = I.N; const int n = I.n; const double* dem = I.dem.data(); const double* Wt = I.w.data();
    const int ra = where[u]; const LRoute& A = R[ra]; const std::vector<int>& an = A.nodes; const int i = pos[u], LA = (int)an.size();
    const double pqv = soft ? pq : 0, QA = I.Q[A.d], pA0 = soft ? pqv * std::max(0.0, A.load - QA) : 0, c0 = A.cost; const int dA = n + A.d;
    const bool oReloc = ops & RELOCATE, oOr = ops & OROPT, oIntra = ops & ORINTRA, oSwap = ops & SWAP, oSwap2 = ops & SWAP2, o2 = ops & TWOOPT, o2s = ops & TWOOPTSTAR;
    bool found = false; double bd = worse ? INFJ : -1e-7; Move m;
    const bool adm = (bool)admissible; const bool isSoft = soft;
    auto cons = [&](int name, double delta, int rb) {                 // m.na and m.nb are filled by the caller
      m.name = name; m.delta = delta; m.ra = ra; m.rb = rb; m.isNew = false; m.d = -1;
      if (adm && !admissible(m)) return;
      bd = delta; std::swap(best, m); found = true;
    };
    double eT = 0, eC = 0, eW = 1; int eL = 0;
    auto e0 = [&](int dn) { eT = 0; eC = 0; eL = dn; eW = Wt[dn - n]; };
    auto ea = [&](const LRoute& Rt, int x, int y, bool rev) {         // append customers x..y of route Rt (reversed if rev)
      if (x > y) return;
      const int* a = Rt.nodes.data(); const double* cd = Rt.cd.data(); const double* S = Rt.S.data(); const int w = y - x;
      const double t = eT + D[(size_t)eL * N + (rev ? a[y] : a[x])];
      eC += eW * ((w + 1) * t + (rev ? (w ? w * cd[y] - S[y - 1] + (x ? S[x - 1] : 0.0) : 0.0) : S[y] - S[x] - w * cd[x]));
      eT = t + cd[y] - cd[x]; eL = rev ? a[x] : a[y];
    };
    auto pc = [&](double q, double Q, double p0) -> double { return isSoft ? pqv * std::max(0.0, q - Q) - p0 : (q > Q + EPS ? INFJ : 0.0); };
    const double pIntra = pc(A.load, QA, pA0);
    for (int v : neigh) {
      const int rb = where[v]; const LRoute& B = R[rb]; const std::vector<int>& bn = B.nodes; const int j = pos[v], LB = (int)bn.size();
      if (rb == ra) {
        if (pIntra == INFJ) continue;
        if (o2 && i != j) {
          const int lo = std::min(i, j), hi = std::max(i, j);
          if (hi - lo >= 2) {
            e0(dA); ea(A, 0, lo, false); ea(A, lo + 1, hi, true); ea(A, hi + 1, LA - 1, false);
            const double dl = eC - c0;
            if (dl < bd) { m.na.clear(); m.nb.clear(); cat(m.na, an, 0, lo + 1); cat(m.na, an, lo + 1, hi + 1, true); cat(m.na, an, hi + 1, LA); cons(K_TWOOPT, dl, -1); }
          }
        }
        for (int l = 1; l <= 3; l++) {
          if (l == 1 ? !(oReloc || oIntra) : !(oOr || oIntra)) continue;
          if (i + l > LA || (j >= i && j < i + l)) continue;
          const int jj = j > i ? j - l : j;
          for (int rev = 0; rev <= (l > 1 ? 1 : 0); rev++) for (int p = jj; p <= jj + 1; p++) {
            const int q = p < i ? p : p + l;                          // the segment goes before position q of the route
            e0(dA);
            if (q <= i) { ea(A, 0, q - 1, false); ea(A, i, i + l - 1, rev == 1); ea(A, q, i - 1, false); ea(A, i + l, LA - 1, false); }
            else { ea(A, 0, i - 1, false); ea(A, i + l, q - 1, false); ea(A, i, i + l - 1, rev == 1); ea(A, q, LA - 1, false); }
            const double dl = eC - c0;
            if (dl < bd) {
              m.na.clear(); m.nb.clear();
              if (q <= i) { cat(m.na, an, 0, q); cat(m.na, an, i, i + l, rev == 1); cat(m.na, an, q, i); cat(m.na, an, i + l, LA); }
              else { cat(m.na, an, 0, i); cat(m.na, an, i + l, q); cat(m.na, an, i, i + l, rev == 1); cat(m.na, an, q, LA); }
              cons(l == 1 ? K_RELOCATE : K_OROPT, dl, -1);
            }
          }
        }
        continue;
      }
      const double QB = I.Q[B.d], pB0 = isSoft ? pqv * std::max(0.0, B.load - QB) : 0, base = c0 + B.cost; const int dB = n + B.d;
      for (int l = 1; l <= 3; l++) {
        if (l == 1 ? !oReloc : !oOr) continue;
        if (i + l > LA) continue;
        const double sl = A.ql[i + l] - A.ql[i], pl = pc(A.load - sl, QA, pA0) + pc(B.load + sl, QB, pB0);
        if (pl == INFJ) continue;
        e0(dA); ea(A, 0, i - 1, false); ea(A, i + l, LA - 1, false);
        const double ca = eC + pl - base;
        for (int rev = 0; rev <= (l > 1 ? 1 : 0); rev++) for (int p = j; p <= j + 1; p++) {
          e0(dB); ea(B, 0, p - 1, false); ea(A, i, i + l - 1, rev == 1); ea(B, p, LB - 1, false);
          const double dl = ca + eC;
          if (dl < bd) {
            m.na.clear(); m.nb.clear(); cat(m.na, an, 0, i); cat(m.na, an, i + l, LA);
            cat(m.nb, bn, 0, p); cat(m.nb, an, i, i + l, rev == 1); cat(m.nb, bn, p, LB);
            cons(l == 1 ? K_RELOCATE : K_OROPT, dl, rb);
          }
        }
      }
      if (oSwap) {
        const double pl = pc(A.load - dem[u] + dem[v], QA, pA0) + pc(B.load - dem[v] + dem[u], QB, pB0);
        if (pl != INFJ) {
          e0(dA); ea(A, 0, i - 1, false); ea(B, j, j, false); ea(A, i + 1, LA - 1, false);
          const double ca = eC;
          e0(dB); ea(B, 0, j - 1, false); ea(A, i, i, false); ea(B, j + 1, LB - 1, false);
          const double dl = ca + eC + pl - base;
          if (dl < bd) { m.na = an; m.nb = bn; m.na[i] = v; m.nb[j] = u; cons(K_SWAP, dl, rb); }
        }
      }
      if (oSwap2) for (int k = 0; k < 3; k++) {                       // swap(2,*): exchange of segments of 1-2 customers
        const int l1 = k == 0 ? 1 : 2, l2 = k == 1 ? 1 : 2;
        if (i + l1 > LA || j + l2 > LB) continue;
        const double s1 = A.ql[i + l1] - A.ql[i], s2 = B.ql[j + l2] - B.ql[j], pl = pc(A.load - s1 + s2, QA, pA0) + pc(B.load - s2 + s1, QB, pB0);
        if (pl == INFJ) continue;
        e0(dA); ea(A, 0, i - 1, false); ea(B, j, j + l2 - 1, false); ea(A, i + l1, LA - 1, false);
        const double ca = eC;
        e0(dB); ea(B, 0, j - 1, false); ea(A, i, i + l1 - 1, false); ea(B, j + l2, LB - 1, false);
        const double dl = ca + eC + pl - base;
        if (dl < bd) {
          m.na.clear(); m.nb.clear(); cat(m.na, an, 0, i); cat(m.na, bn, j, j + l2); cat(m.na, an, i + l1, LA);
          cat(m.nb, bn, 0, j); cat(m.nb, an, i, i + l1); cat(m.nb, bn, j + l2, LB);
          cons(K_SWAP2, dl, rb);
        }
      }
      if (o2s) {
        const double ha = A.ql[i + 1], hb = B.ql[j + 1];
        double pl = pc(ha + B.load - hb, QA, pA0) + pc(hb + A.load - ha, QB, pB0);
        if (pl != INFJ) {
          e0(dA); ea(A, 0, i, false); ea(B, j + 1, LB - 1, false);
          const double ca = eC;
          e0(dB); ea(B, 0, j, false); ea(A, i + 1, LA - 1, false);
          const double dl = ca + eC + pl - base;
          if (dl < bd) { m.na.clear(); m.nb.clear(); cat(m.na, an, 0, i + 1); cat(m.na, bn, j + 1, LB); cat(m.nb, bn, 0, j + 1); cat(m.nb, an, i + 1, LA); cons(K_TWOOPTSTAR, dl, rb); }
        }
        if (A.d == B.d) {                                             // reversed-heads variant: only valid for a common depot
          pl = pc(ha + hb, QA, pA0) + pc(A.load - ha + B.load - hb, QB, pB0);
          if (pl != INFJ) {
            e0(dA); ea(A, 0, i, false); ea(B, 0, j, true);
            const double ca = eC;
            e0(dB); ea(A, i + 1, LA - 1, true); ea(B, j + 1, LB - 1, false);
            const double dl = ca + eC + pl - base;
            if (dl < bd) { m.na.clear(); m.nb.clear(); cat(m.na, an, 0, i + 1); cat(m.na, bn, 0, j + 1, true); cat(m.nb, an, i + 1, LA, true); cat(m.nb, bn, j + 1, LB); cons(K_TWOOPTSTAR, dl, rb); }
          }
        }
      }
    }
    if (oReloc && LA >= 2) {                                          // open a new route at one of the two nearest depots
      int d1 = -1, d2 = -1;
      for (int d = 0; d < I.t; d++) {
        const double x = D[(size_t)u * N + n + d];
        if (d1 < 0 || x < D[(size_t)u * N + n + d1]) { d2 = d1; d1 = d; } else if (d2 < 0 || x < D[(size_t)u * N + n + d2]) d2 = d;
      }
      e0(dA); ea(A, 0, i - 1, false); ea(A, i + 1, LA - 1, false);
      const double ca = eC + pc(A.load - dem[u], QA, pA0) - c0;
      for (int k = 0; k < (I.mixed ? I.t : 2); k++) {                 // mixed fleet: every vehicle type
        const int d = I.mixed ? k : k ? d2 : d1;
        if (d < 0 || fleetFull(I, cnt, d)) continue;
        const double dl = ca + D[(size_t)(n + d) * N + u] * Wt[d] + pc(dem[u], I.Q[d], 0);
        if (dl < bd) {
          m.name = K_RELOCATE; m.isNew = true; m.delta = dl; m.ra = ra; m.rb = -1; m.d = d;
          m.na.clear(); cat(m.na, an, 0, i); cat(m.na, an, i + 1, LA); m.nb.assign(1, u);
          if (adm && !admissible(m)) continue;
          bd = dl; std::swap(best, m); found = true;
        }
      }
    }
    return found;
  }

  // cumulative objective: reverse a whole route when that is cheaper
  std::vector<int> reversePass() {
    std::vector<int> touched;
    for (int k = 0; k < (int)R.size(); k++) {
      if (R[k].nodes.size() < 2) continue;
      std::vector<int> rv(R[k].nodes.rbegin(), R[k].nodes.rend());
      if (rCost(I, R[k].d, rv) < R[k].cost - 1e-7) { setNodes(k, rv); touched.push_back(k); }
    }
    return touched;
  }

  // SWAP* for the cumulative objective (swapStarCum of vrp.js)
  std::vector<int> swapStarCum() {
    const double* D = I.D.data(); const size_t N = I.N; const int n = I.n; std::vector<int> touched;
    const int take = std::max(5, (int)std::floor(nb && !nb->empty() ? (*nb)[0].size() / 2.0 : 5.0));
    struct PairK { int lo, hi; long long k; }; std::vector<PairK> pairs; std::unordered_set<long long> keys;
    for (int u = 0; u < n; u++) {
      const int ra = where[u]; if (ra < 0) continue;
      const std::vector<int>& nbu = (*nb)[u]; const int mm = std::min(take, (int)nbu.size());
      for (int q = 0; q < mm; q++) {
        const int rb = where[nbu[q]]; if (rb == ra || rb < 0) continue;
        const int lo = std::min(ra, rb), hi = std::max(ra, rb); const long long k = (long long)lo * 1048576 + hi;
        if (keys.insert(k).second) pairs.push_back({ lo, hi, k });
      }
    }
    typedef std::pair<double, int> CP;                                // (cost, position)
    struct Top { CP x[3]; int len = 0; };
    auto cumIns = [&](double t, int prev, int c, int nxt, int after) { return t + D[(size_t)prev * N + c] + (after > 0 ? after * (D[(size_t)prev * N + c] + D[(size_t)c * N + nxt] - D[(size_t)prev * N + nxt]) : 0.0); };
    auto arrOf = [&](const LRoute& Rt, std::vector<double>& a) { a.resize(Rt.nodes.size()); double t = 0; int prev = n + Rt.d; for (size_t k = 0; k < a.size(); k++) { t += D[(size_t)prev * N + Rt.nodes[k]]; a[k] = t; prev = Rt.nodes[k]; } };
    auto top3 = [&](int c, const LRoute& Rt, const std::vector<double>& arr) {      // three cheapest insertion positions of c in the unchanged route (by cost, then position)
      Top T; const std::vector<int>& nodes = Rt.nodes; const int L = (int)nodes.size(), dn = n + Rt.d; int prev = dn;
      for (int p = 0; p <= L; p++) {
        const int nxt = p < L ? nodes[p] : dn; const double v = cumIns(p ? arr[p - 1] : 0.0, prev, c, nxt, L - p); prev = nxt;
        int k = T.len; while (k > 0 && v < T.x[k - 1].first) k--;      // positions come in increasing order, so ties keep the earlier one first
        if (k >= 3) continue;
        for (int q = std::min(T.len, 2); q > k; q--) T.x[q] = T.x[q - 1];
        T.x[k] = CP(v, p); if (T.len < 3) T.len++;
      }
      return T;
    };
    // exact cost change of removing position i from Rt and inserting v before position p (p == i: in place)
    auto exch = [&](const LRoute& Rt, const std::vector<double>& arr, int i, int v, int p) -> double {
      const std::vector<int>& a = Rt.nodes; const int L = (int)a.size(), dn = n + Rt.d, u = a[i], pu = i ? a[i - 1] : dn; const bool last = i == L - 1; const int nu = last ? -1 : a[i + 1];
      if (p == i || p == i + 1) {
        const double tv = (i ? arr[i - 1] : 0.0) + D[(size_t)pu * N + v];
        return tv - arr[i] + (last ? 0.0 : (L - 1 - i) * (D[(size_t)pu * N + v] + D[(size_t)v * N + nu] - D[(size_t)pu * N + u] - D[(size_t)u * N + nu]));
      }
      const double dr = last ? 0.0 : D[(size_t)pu * N + u] + D[(size_t)u * N + nu] - D[(size_t)pu * N + nu], rem = -arr[i] - (L - 1 - i) * dr;
      if (p < i) { const int prev = p ? a[p - 1] : dn, nxt = a[p]; return rem + (p ? arr[p - 1] : 0.0) + D[(size_t)prev * N + v] + (L - p - 1) * (D[(size_t)prev * N + v] + D[(size_t)v * N + nxt] - D[(size_t)prev * N + nxt]); }
      const int prev = a[p - 1]; const double tv = arr[p - 1] - dr + D[(size_t)prev * N + v];
      return rem + tv + (p < L ? (L - p) * (D[(size_t)prev * N + v] + D[(size_t)v * N + a[p]] - D[(size_t)prev * N + a[p]]) : 0.0);
    };
    auto bestEx = [&](const LRoute& Rt, const std::vector<double>& arr, int i, int v, const Top& top) {
      int bp = i; double b = exch(Rt, arr, i, v, i);
      for (int k = 0; k < top.len; k++) { const int p = top.x[k].second; if (p == i || p == i + 1) continue; const double dl = exch(Rt, arr, i, v, p); if (dl < b) { b = dl; bp = p; } }
      return CP(b, bp);
    };
    std::vector<double> arrA, arrB; std::vector<Top> topA, topB;
    for (const PairK& pk : pairs) {
      const int ra = pk.lo, rb = pk.hi; const LRoute& A = R[ra]; const LRoute& B = R[rb];
      if (A.nodes.empty() || B.nodes.empty()) continue;
      auto st = ssSeen.find(pk.k); if (st != ssSeen.end() && st->second.first == A.stamp && st->second.second == B.stamp) continue;
      const std::vector<int>& an = A.nodes; const std::vector<int>& bn = B.nodes; const int LA = (int)an.size(), LB = (int)bn.size();
      arrOf(A, arrA); arrOf(B, arrB);
      topB.resize(LA); for (int i = 0; i < LA; i++) topB[i] = top3(an[i], B, arrB);
      topA.resize(LB); for (int j = 0; j < LB; j++) topA[j] = top3(bn[j], A, arrA);
      bool found = false; int bi = 0, bj = 0, bpA = 0, bpB = 0; double bd = -1e-7;
      for (int i = 0; i < LA; i++) {
        const int u = an[i];
        for (int j = 0; j < LB; j++) {
          const int v = bn[j];
          if (A.load - I.dem[u] + I.dem[v] > I.Q[A.d] + EPS || B.load - I.dem[v] + I.dem[u] > I.Q[B.d] + EPS) continue;
          const CP xa = bestEx(A, arrA, i, v, topA[j]), xb = bestEx(B, arrB, j, u, topB[i]); const double delta = I.w[A.d] * xa.first + I.w[B.d] * xb.first;
          if (delta < bd) { bd = delta; found = true; bi = i; bj = j; bpA = xa.second; bpB = xb.second; }
        }
      }
      if (found) {
        const int u = an[bi], v = bn[bj]; std::vector<int> na = an, nbb = bn;
        na.erase(na.begin() + bi); nbb.erase(nbb.begin() + bj);
        na.insert(na.begin() + (bpA <= bi ? bpA : bpA - 1), v); nbb.insert(nbb.begin() + (bpB <= bj ? bpB : bpB - 1), u);
        setNodes(ra, na); setNodes(rb, nbb); touched.push_back(ra); touched.push_back(rb);
      }
      ssSeen[pk.k] = std::make_pair(R[ra].stamp, R[rb].stamp);
    }
    return touched;
  }

  std::vector<int> depotPass(int ops) {
    std::vector<int> touched; if (I.t < 2) return touched;
    std::vector<int> live; for (int k = 0; k < (int)R.size(); k++) if (!R[k].nodes.empty()) live.push_back(k);
    if (ops & ROUTEDEPOT) for (int k : live) {
      LRoute& r = R[k]; double bd = -1e-7; int bdp = -1;
      for (int d2 = 0; d2 < I.t; d2++) {
        if (d2 == r.d || r.load > I.Q[d2] + EPS || cnt[d2] >= I.fleet[d2]) continue;
        const double c2 = rCost(I, d2, r.nodes);
        if (c2 - r.cost < bd) { bd = c2 - r.cost; bdp = d2; }
      }
      if (bdp >= 0) { cnt[r.d]--; cnt[bdp]++; r.d = bdp; r.cost = rCost(I, bdp, r.nodes); touched.push_back(k); }
    }
    if (ops & DEPOTSWAP) for (size_t a = 0; a < live.size(); a++) for (size_t b = a + 1; b < live.size(); b++) {
      LRoute& A = R[live[a]]; LRoute& B = R[live[b]];
      if (A.nodes.empty() || B.nodes.empty() || A.d == B.d) continue;
      if (A.load > I.Q[B.d] + EPS || B.load > I.Q[A.d] + EPS) continue;
      const double c1 = rCost(I, B.d, A.nodes), c2 = rCost(I, A.d, B.nodes);
      if (c1 + c2 - A.cost - B.cost < -1e-7) { std::swap(A.d, B.d); A.cost = c1; B.cost = c2; touched.push_back(live[a]); touched.push_back(live[b]); }
    }
    return touched;
  }

  // one random move between a random customer u and a random granular neighbour v (LS.prototype.randomMove of methods.js); false = null
  bool randomMove(Rng& rand, const std::vector<int>& kinds, Move& m) {
    const int u = rnd(rand, I.n), ra = where[u]; const LRoute& A = R[ra]; const std::vector<int>& an = A.nodes; const int i = pos[u], LA = (int)an.size();
    const int kind = kinds[rnd(rand, (int)kinds.size())];
    m.name = kind; m.isNew = false; m.ra = ra; m.rb = -1; m.d = -1; m.na.clear(); m.nb.clear();
    if (kind == K_NEWROUTE) {                                         // open a new route at one of the two nearest depots
      if (LA < 2) return false;
      std::vector<int> order(I.t); for (int d = 0; d < I.t; d++) order[d] = d;
      const double* row = &I.D[(size_t)u * I.N + I.n];
      std::stable_sort(order.begin(), order.end(), [row](int a, int b) { return row[a] < row[b]; });
      const int d = order[rnd(rand, I.mixed ? I.t : std::min(2, I.t))];
      if (fleetFull(I, cnt, d)) return false;
      cat(m.na, an, 0, i); cat(m.na, an, i + 1, LA); m.nb.assign(1, u);
      const double ca = rCost(I, A.d, m.na), cb = rCost(I, d, m.nb);
      if (I.dem[u] > I.Q[d] + EPS) return false;
      m.isNew = true; m.d = d; m.delta = ca + cb - A.cost; return true;
    }
    const std::vector<int>& neigh = (*nb)[u]; if (neigh.empty()) return false;
    const int v = neigh[rnd(rand, (int)neigh.size())], rb = where[v]; const LRoute& B = R[rb]; const std::vector<int>& bn = B.nodes; const int j = pos[v], LB = (int)bn.size();
    int rbOut = rb;
    if (kind == K_RELOCATE || kind == K_OROPT) {
      const int l = kind == K_RELOCATE ? 1 : 2 + rnd(rand, 2);
      if (i + l > LA) return false;
      const bool rev = l > 1 && rand() < 0.5; const int after = rand() < 0.5 ? 1 : 0;
      if (rb == ra) {
        if (j >= i && j < i + l) return false;
        std::vector<int> rest; cat(rest, an, 0, i); cat(rest, an, i + l, LA); const int jj = j > i ? j - l : j, p = jj + after;
        cat(m.na, rest, 0, p); cat(m.na, an, i, i + l, rev); cat(m.na, rest, p, (int)rest.size()); rbOut = -1;
      } else {
        cat(m.na, an, 0, i); cat(m.na, an, i + l, LA); const int p = j + after;
        cat(m.nb, bn, 0, p); cat(m.nb, an, i, i + l, rev); cat(m.nb, bn, p, LB);
      }
    } else if (kind == K_SWAP) {
      if (rb == ra) { if (i == j) return false; m.na = an; m.na[i] = v; m.na[j] = u; rbOut = -1; }
      else { m.na = an; m.nb = bn; m.na[i] = v; m.nb[j] = u; }
    } else if (kind == K_TWOOPT) {
      if (rb != ra || i == j) return false;
      const int lo = std::min(i, j), hi = std::max(i, j); if (hi - lo < 2) return false;
      cat(m.na, an, 0, lo + 1); cat(m.na, an, lo + 1, hi + 1, true); cat(m.na, an, hi + 1, LA); rbOut = -1;
    } else {                                                          // twooptstar (tail exchange; reversed variant only for a common depot)
      if (rb == ra) return false;
      if (A.d == B.d && rand() < 0.5) { cat(m.na, an, 0, i + 1); cat(m.na, bn, 0, j + 1, true); cat(m.nb, an, i + 1, LA, true); cat(m.nb, bn, j + 1, LB); }
      else { cat(m.na, an, 0, i + 1); cat(m.na, bn, j + 1, LB); cat(m.nb, bn, 0, j + 1); cat(m.nb, an, i + 1, LA); }
    }
    m.rb = rbOut;
    return pair(ra, m.na, rbOut, m.nb, m.delta);
  }
};

// localSearch of vrp.js (the solution only)
inline Sol localSearch(const Inst& I, const Sol& sol, int ops, const std::vector<std::vector<int>>& nb, Rng& rand, const std::vector<int>* dirty = nullptr) {
  LS ls(I, sol, &nb); ls.run(ops, rand, dirty); return ls.solution();
}
// apply s random feasible moves regardless of their cost (shake of methods.js); returns the touched customers in the order of the JavaScript Set
inline OrderedSet shake(LS& ls, int s, Rng& rand, const std::vector<int>& kinds) {
  OrderedSet touched(ls.I.n); int done = 0, tries = 0; Move m;
  while (done < s && tries < 30 * s) {
    tries++; if (!ls.randomMove(rand, kinds, m)) continue;
    ls.apply(m); done++; for (int c : m.na) touched.add(c); if (m.rb >= 0 || m.isNew) for (int c : m.nb) touched.add(c);
  }
  return touched;
}

// ------------------------------------------------------------------ giant tours, split, random-key decoder
// optimal split of a giant tour for depot d with closed-route costs (splitTour of methods.js; used only when the total fleet is unlimited)
inline void splitTour(const Inst& I, int d, const std::vector<int>& tour, Sol& out) {
  const int m = (int)tour.size(), dn = I.n + d; const double Q = I.Q[d];
  std::vector<double> f(m + 1, INFJ); std::vector<int> pred(m + 1, -1); f[0] = 0;
  for (int i = 0; i < m; i++) {
    if (f[i] == INFJ) continue;
    double q = 0, c = 0;
    for (int j = i; j < m; j++) {
      const int v = tour[j]; q += I.dem[v]; c += j == i ? I.dist(dn, v) : I.dist(tour[j - 1], v);
      if (q > Q + EPS) break;
      const double full = c + I.dist(v, dn);
      if (f[i] + full < f[j + 1]) { f[j + 1] = f[i] + full; pred[j + 1] = i; }
    }
  }
  if (f[m] == INFJ) { for (int c : tour) { Route r; r.d = d; r.nodes.assign(1, c); out.push_back(r); } return; }
  std::vector<Route> rs; int j = m;
  while (j > 0) { const int i = pred[j]; Route r; r.d = d; r.nodes.assign(tour.begin() + i, tour.begin() + j); rs.push_back(r); j = i; }
  for (size_t k = rs.size(); k-- > 0;) out.push_back(rs[k]);
}
// split of a giant tour into at most kmax routes (splitTourK of methods.js)
inline void splitTourK(const Inst& I, int d, const std::vector<int>& tour, int kmax, Sol& out) {
  const int m = (int)tour.size(), dn = I.n + d, W = m + 1; const double Q = I.Q[d];
  if (!m) return;
  std::vector<double> f; std::vector<int> pred;
  for (int K = std::max(1, std::min(kmax, m));; K = std::min(m, K + 2)) {
    f.assign((size_t)(K + 1) * W, INFJ); pred.assign((size_t)(K + 1) * W, -1); f[0] = 0;
    for (int k = 0; k < K; k++) for (int i = k; i < m; i++) {
      const double fi = f[(size_t)k * W + i]; if (fi == INFJ) continue;
      double q = 0, t = 0, sum = 0;
      for (int j = i; j < m; j++) {
        const int v = tour[j]; q += I.dem[v]; if (q > Q + EPS) break;
        t += j == i ? I.dist(dn, v) : I.dist(tour[j - 1], v); sum += t;
        const double c = fi + sum; const size_t x = (size_t)(k + 1) * W + j + 1;
        if (c < f[x]) { f[x] = c; pred[x] = i; }
      }
    }
    int bk = -1; double bc = INFJ;
    for (int k = 1; k <= K; k++) { const double c = f[(size_t)k * W + m]; if (k <= kmax ? c < bc : bk < 0 && c < INFJ) { bc = c; bk = k; } }
    if (bk < 0) { if (K >= m) { for (int c : tour) { Route r; r.d = d; r.nodes.assign(1, c); out.push_back(r); } return; } continue; }
    std::vector<Route> rs; int j = m;
    for (int k = bk; k > 0; k--) { const int i = pred[(size_t)k * W + j]; Route r; r.d = d; r.nodes.assign(tour.begin() + i, tour.begin() + j); rs.push_back(r); j = i; }
    for (size_t k = rs.size(); k-- > 0;) out.push_back(rs[k]);
    return;
  }
}
// routes each depot may use when the total fleet is fixed (routeBudget of methods.js)
inline std::vector<int> routeBudget(const Inst& I, const std::vector<std::vector<int>>& per) {
  std::vector<int> b(I.t, 0); double sum = 0;
  for (int d = 0; d < I.t; d++) { if (!per[d].empty()) { double q = 0; for (int c : per[d]) q += I.dem[c]; b[d] = (int)std::max(1.0, std::ceil(q / I.Q[d] - 1e-9)); } sum += b[d]; }
  double left = I.totalK() - sum;
  while (left > 0) {
    int bd = -1; double br = 0;
    for (int d = 0; d < I.t; d++) if (b[d] && b[d] < std::min((double)per[d].size(), I.fleet[d]) && (double)per[d].size() / b[d] > br) { br = (double)per[d].size() / b[d]; bd = d; }
    if (bd < 0) break;
    b[bd]++; left--;
  }
  return b;
}
inline int keyLen(const Inst& I) { return I.t > 1 ? 2 * I.n : I.n; }
inline std::vector<double> randomKeys(const Inst& I, Rng& rand) { std::vector<double> k(keyLen(I)); for (double& x : k) x = rand(); return k; }
// keys: n customer priorities, then (several depots) n depot keys (decodeKeys of methods.js)
inline Sol decodeKeys(const Inst& I, const Ctx& ctx, const std::vector<double>& keys) {
  const int n = I.n; std::vector<std::vector<int>> per(I.t);
  for (int c = 0; c < n; c++) { const std::vector<int>& o = ctx.depotOrder[c]; per[I.t > 1 && o.size() > 1 && keys[n + c] >= 0.75 ? o[1] : o[0]].push_back(c); }
  Sol routes; const bool useBudget = I.K >= 0; std::vector<int> budget; if (useBudget) budget = routeBudget(I, per);
  for (int d = 0; d < I.t; d++) if (!per[d].empty()) {
    std::stable_sort(per[d].begin(), per[d].end(), [&keys](int a, int b) { return keys[a] < keys[b]; });
    if (useBudget) splitTourK(I, d, per[d], budget[d], routes); else splitTour(I, d, per[d], routes);
  }
  repairFleet(I, routes); return routes;
}
// a permutation of all customers -> solution
inline Sol decodeTour(const Inst& I, const Ctx& ctx, const std::vector<int>& tour) { std::vector<double> keys(keyLen(I), 0.0); for (size_t p = 0; p < tour.size(); p++) keys[tour[p]] = (double)p; return decodeKeys(I, ctx, keys); }
// solution -> giant tour: routes ordered by depot, then by the polar angle of their centroid around the depot (needs coordinates: format 2)
inline std::vector<int> giantTour(const Inst& I, const Sol& sol) {
  struct RA { const Route* r; double ang; }; std::vector<RA> rs;
  for (const Route& r : sol) if (!r.nodes.empty()) {
    const int dn = I.n + r.d; double sx = 0, sy = 0; for (int c : r.nodes) { sx += I.x[c]; sy += I.y[c]; }
    rs.push_back({ &r, std::atan2(sy / (double)r.nodes.size() - I.y[dn], sx / (double)r.nodes.size() - I.x[dn]) });
  }
  std::stable_sort(rs.begin(), rs.end(), [](const RA& a, const RA& b) { return a.r->d != b.r->d ? a.r->d < b.r->d : a.ang < b.ang; });
  std::vector<int> t; for (const RA& x : rs) for (int c : x.r->nodes) t.push_back(c);
  return t;
}
inline std::vector<int> orderCrossover(const std::vector<int>& a, const std::vector<int>& b, Rng& rand) {        // OX on permutations
  const int n = (int)a.size(); int i = rnd(rand, n), j = rnd(rand, n); if (i > j) std::swap(i, j);
  std::vector<int> child(n, -1); std::vector<char> used(n, 0);
  for (int k = i; k <= j; k++) { child[k] = a[k]; used[a[k]] = 1; }
  int p = (j + 1) % n; for (int q = 0; q < n; q++) { const int c = b[(j + 1 + q) % n]; if (!used[c]) { child[p] = c; p = (p + 1) % n; } }
  return child;
}
// chromosome helpers of the population methods (depGenes, decodeChrom, seedKeys, brokenPairs, relink of methods.js)
inline std::vector<unsigned char> depGenes(const Inst& I, const Ctx& ctx, const Sol& sol) {
  std::vector<unsigned char> g(I.n, 0);
  if (I.t > 1) for (const Route& r : sol) for (int c : r.nodes) g[c] = ctx.depotOrder[c][1] == r.d ? 1 : 0;
  return g;
}
inline Sol decodeChrom(const Inst& I, const Ctx& ctx, const std::vector<int>& tour, const std::vector<unsigned char>& dep) {
  std::vector<double> keys(keyLen(I), 0.0); for (size_t p = 0; p < tour.size(); p++) keys[tour[p]] = (double)p;
  if (I.t > 1) for (int c = 0; c < I.n; c++) keys[I.n + c] = dep[c] ? 0.9 : 0.1;
  return decodeKeys(I, ctx, keys);
}
inline std::vector<double> seedKeys(const Inst& I, const Ctx& ctx, const Sol& sol) {
  std::vector<double> k(keyLen(I), 0.0); const std::vector<int> t = giantTour(I, sol); const std::vector<unsigned char> g = depGenes(I, ctx, sol);
  for (size_t p = 0; p < t.size(); p++) k[t[p]] = ((double)p + 0.5) / I.n;
  if (I.t > 1) for (int c = 0; c < I.n; c++) k[I.n + c] = g[c] ? 0.9 : 0.1;
  return k;
}
inline int brokenPairs(const std::vector<int>& a, const std::vector<int>& b) {
  const int n = (int)b.size(); std::vector<int> l(n, -1), r(n, -1);
  for (int i = 0; i < n; i++) { if (i) l[b[i]] = b[i - 1]; if (i + 1 < n) r[b[i]] = b[i + 1]; }
  int d = 0; for (int i = 0; i + 1 < (int)a.size(); i++) { const int x = a[i], y = a[i + 1]; if (l[x] != y && r[x] != y) d++; }
  return d;
}
inline std::vector<std::vector<int>> relink(const std::vector<int>& a, const std::vector<int>& b, const std::vector<double>& fracs) {
  const int n = (int)a.size(); std::vector<int> cur = a, pos(n), sw; for (int p = 0; p < n; p++) pos[cur[p]] = p;
  for (int i = 0; i < n; i++) if (cur[i] != b[i]) { const int j = pos[b[i]], x = cur[i]; cur[i] = cur[j]; cur[j] = x; pos[cur[i]] = i; pos[cur[j]] = j; sw.push_back(i); sw.push_back(j); }
  const int S = (int)sw.size() / 2; std::vector<std::vector<int>> out; if (S < 2) return out;
  for (double f : fracs) {
    const int k = std::max(1, std::min(S - 1, (int)std::floor(f * S + 0.5))); std::vector<int> t = a;
    for (int s = 0; s < k; s++) std::swap(t[sw[2 * s]], t[sw[2 * s + 1]]);
    out.push_back(t);
  }
  return out;
}

// ------------------------------------------------------------------ randomised greedy construction (graspConstruct of methods.js)
inline Sol graspConstruct(const Inst& I, const Ctx& ctx, Rng& rand, double alpha) {
  Sol routes; std::vector<std::vector<int>> todo(I.t);
  for (int c = 0; c < I.n; c++) todo[ctx.depotOrder[c][0]].push_back(c);
  std::vector<std::pair<double, int>> cand;
  for (int d = 0; d < I.t; d++) {
    const int dn = I.n + d; std::vector<int>& left = todo[d];
    while (!left.empty()) {
      Route cur; cur.d = d; double q = 0; int pos = dn;
      for (;;) {
        cand.clear();
        for (int k = 0; k < (int)left.size(); k++) { const int c = left[k]; if (q + I.dem[c] > I.Q[d] + EPS) continue; cand.push_back(std::make_pair(I.dist(pos, c), k)); }
        if (cand.empty()) break;
        std::stable_sort(cand.begin(), cand.end(), [](const std::pair<double, int>& a, const std::pair<double, int>& b) { return a.first < b.first; });
        const int pk = cand[rnd(rand, (int)std::max(1.0, std::ceil(alpha * (double)cand.size())))].second, c = left[pk];
        left.erase(left.begin() + pk); cur.nodes.push_back(c); q += I.dem[c]; pos = c;
      }
      if (cur.nodes.empty()) { cur.nodes.push_back(left.back()); left.pop_back(); }
      routes.push_back(cur);
    }
  }
  repairFleet(I, routes); return routes;
}

// ------------------------------------------------------------------ destroy / repair on route lists (mkPart ... addSpares of methods.js)
struct Part {
  const Inst& I; Sol routes; std::vector<int> cnt, where; bool hasFree = false; long long free = 0;      // hasFree: P.free !== undefined
  Part(const Inst& I_, const Sol& s) : I(I_), cnt(I_.t, 0), where(I_.n, -1) {
    for (const Route& r : s) if (!r.nodes.empty()) routes.push_back(r);
    for (size_t k = 0; k < routes.size(); k++) { fix(routes[k]); cnt[routes[k].d]++; for (int c : routes[k].nodes) where[c] = (int)k; }
  }
  void fix(Route& r) const { r.load = loadOf(I, r.nodes); }           // the route cost is not kept: no cumulative operator reads it
  void compact() {
    dropEmpty(routes); std::fill(cnt.begin(), cnt.end(), 0);
    for (size_t r = 0; r < routes.size(); r++) { cnt[routes[r].d]++; for (int c : routes[r].nodes) where[c] = (int)r; }
  }
  Sol sol() const { Sol s; for (const Route& r : routes) if (!r.nodes.empty()) s.push_back(r); return s; }      // partSol
  void removeCust(int c) { Route& R = routes[where[c]]; R.nodes.erase(std::find(R.nodes.begin(), R.nodes.end(), c)); fix(R); where[c] = -1; }
  double removalGain(const Route& R, int i) const {
    const int dn = I.n + R.d, L = (int)R.nodes.size(), c = R.nodes[i], pv = i ? R.nodes[i - 1] : dn, nx = i + 1 < L ? R.nodes[i + 1] : dn;
    double t = 0; int prev = dn; for (int k = 0; k <= i; k++) { t += I.dist(prev, R.nodes[k]); prev = R.nodes[k]; }
    const int after = L - 1 - i;
    return I.w[R.d] * (t + (after ? after * (I.dist(pv, c) + I.dist(c, nx) - I.dist(pv, nx)) : 0));
  }
  bool bestPos(const Route& R, int c, double& delta, int& pos) const {       // cheapest feasible insertion of c into R
    const int d = R.d, dn = I.n + d;
    if (R.load + I.dem[c] > I.Q[d] + EPS) return false;
    const int L = (int)R.nodes.size();
    if (!L && hasFree && free <= 0) return false;                            // a spare vehicle that is no longer free
    const double* D = I.D.data(); const size_t N = I.N; const double* Dc = D + (size_t)c * N;
    int prev = dn, bp = -1; double bd = INFJ, t = 0;
    for (int p = 0; p <= L; p++) {
      const int nx = p < L ? R.nodes[p] : dn; const double dpc = D[(size_t)prev * N + c], dpn = D[(size_t)prev * N + nx]; const int after = L - p;
      const double dl = t + dpc + (after > 0 ? after * (dpc + Dc[nx] - dpn) : 0);
      if (dl < bd) { bd = dl; bp = p; }
      if (p < L) t += dpn;
      prev = nx;
    }
    if (bp < 0) return false;
    delta = bd * I.w[d]; pos = bp; return true;
  }
  int openRoute(int c) {                                                     // new route of the cheapest depot or type that still has a vehicle
    std::vector<int> o(I.t); for (int d = 0; d < I.t; d++) o[d] = d;
    const double* Dc = &I.D[(size_t)c * I.N]; const Inst& J = I;
    std::stable_sort(o.begin(), o.end(), [&](int a, int b) { return Dc[J.n + a] * J.w[a] < Dc[J.n + b] * J.w[b]; });
    int dd = o[0]; for (int d : o) if (!fleetFull(I, cnt, d) && I.dem[c] <= I.Q[d] + EPS) { dd = d; break; }
    Route R; R.d = dd; R.nodes.push_back(c); fix(R); routes.push_back(R); cnt[dd]++; where[c] = (int)routes.size() - 1;
    return (int)routes.size() - 1;
  }
  void insertAt(int r, int p, int c) {
    Route& R = routes[r];
    if (R.nodes.empty() && hasFree) { free--; cnt[R.d]++; }
    R.nodes.insert(R.nodes.begin() + p, c); fix(R); where[c] = r;
  }
  void addSpares() {                                                         // the vehicles that are not in use, as empty routes
    if (I.K < 0) return;
    long long used = 0; for (const Route& R : routes) if (!R.nodes.empty()) used++;
    hasFree = true; free = std::max(0LL, I.K - used);
    for (int d = 0; d < I.t; d++) {
      double m = std::min((double)free, I.fleet[d] - cnt[d]); if (I.t > 1) m = std::min(m, 3.0);
      for (int k = 0; k < m; k++) { Route R; R.d = d; routes.push_back(R); }
    }
  }
};
enum Destroy { D_RANDOM = 0, D_WORST = 1, D_RELATED = 2 };                   // D_NAMES of methods.js
enum Repair { R_GREEDY = 0, R_REGRET2 = 1 };                                 // R_NAMES
inline std::vector<int> destroyRandom(Part& P, int q, Rng& rand) {
  const int n = P.I.n; std::vector<int> all(n); for (int c = 0; c < n; c++) all[c] = c;
  shuffle(all, rand); std::vector<int> rm(all.begin(), all.begin() + std::min(q, n)); for (int c : rm) P.removeCust(c); return rm;
}
inline std::vector<int> destroyWorst(Part& P, int q, Rng& rand) {            // largest removal gain, randomisation p = 3
  std::vector<int> rm; std::vector<std::pair<double, int>> cand;
  for (int k = 0; k < q; k++) {
    cand.clear(); for (const Route& R : P.routes) for (int i = 0; i < (int)R.nodes.size(); i++) cand.push_back(std::make_pair(P.removalGain(R, i), R.nodes[i]));
    if (cand.empty()) break;
    std::stable_sort(cand.begin(), cand.end(), [](const std::pair<double, int>& a, const std::pair<double, int>& b) { return a.first > b.first; });
    const int c = cand[(size_t)std::floor(std::pow(rand(), 3) * (double)cand.size())].second; P.removeCust(c); rm.push_back(c);
  }
  return rm;
}
inline std::vector<int> destroyRelated(Part& P, int q, Rng& rand, const Ctx& ctx) {      // Shaw removal by distance, randomisation p = 3
  const int n = P.I.n; std::vector<int> rm(1, rnd(rand, n)), cand; std::vector<char> gone(n, 0); gone[rm[0]] = 1;
  while ((int)rm.size() < q) {
    const int r = rm[rnd(rand, (int)rm.size())]; cand.clear();
    for (int c : ctx.adj[r]) if (!gone[c]) { cand.push_back(c); if (cand.size() >= 24) break; }
    if (cand.empty()) break;
    const int c = cand[(size_t)std::floor(std::pow(rand(), 3) * (double)cand.size())]; gone[c] = 1; rm.push_back(c);
  }
  for (int c : rm) P.removeCust(c);
  return rm;
}
inline std::vector<int> destroy(int name, Part& P, int q, Rng& rand, const Ctx& ctx) { return name == D_RANDOM ? destroyRandom(P, q, rand) : name == D_WORST ? destroyWorst(P, q, rand) : destroyRelated(P, q, rand, ctx); }
inline void repairGreedy(Part& P, std::vector<int> rm, Rng& rand) {          // random order, cheapest feasible insertion over all routes
  shuffle(rm, rand); P.addSpares();
  for (int c : rm) {
    int bR = -1, bp = -1; double bd = INFJ, dl; int p;
    for (int r = 0; r < (int)P.routes.size(); r++) if (P.bestPos(P.routes[r], c, dl, p) && dl < bd) { bd = dl; bR = r; bp = p; }
    if (bR >= 0) P.insertAt(bR, bp, c); else P.openRoute(c);
  }
}
inline void repairRegret2(Part& P, std::vector<int> left) {                  // largest difference between the best and the second-best route first
  P.addSpares();
  while (!left.empty()) {
    int pc = -1, pR = -1, pp = -1; double pr = -INFJ;
    for (int k = 0; k < (int)left.size(); k++) {
      const int c = left[k]; double b1 = INFJ, b2 = INFJ, dl; int R1 = -1, p1 = -1, p;
      for (int r = 0; r < (int)P.routes.size(); r++) { if (!P.bestPos(P.routes[r], c, dl, p)) continue; if (dl < b1) { b2 = b1; b1 = dl; R1 = r; p1 = p; } else if (dl < b2) b2 = dl; }
      const double reg = R1 >= 0 ? (b2 == INFJ ? 1e9 - b1 : b2 - b1) : -INFJ;
      if (R1 >= 0 && reg > pr) { pr = reg; pc = k; pR = R1; pp = p1; }
      else if (R1 < 0 && pc < 0) { pc = k; pR = -1; }                        // nothing feasible: a route is opened below
    }
    if (pc < 0) break;                                                       // cannot happen (left is not empty); keeps the compiler quiet
    const int c = left[pc]; left.erase(left.begin() + pc);
    if (pR >= 0) P.insertAt(pR, pp, c); else P.openRoute(c);
  }
}
inline void repair(int name, Part& P, const std::vector<int>& rm, Rng& rand) { if (name == R_GREEDY) repairGreedy(P, rm, rand); else repairRegret2(P, rm); }
inline Sol destroyRepair(const Inst& I, const Ctx& ctx, Rng& rand, const Sol& sol, int dName, int rName, int q) {
  Part P(I, sol); const std::vector<int> rm = destroy(dName, P, q, rand, ctx); P.compact();
  repair(rName, P, rm, rand); P.compact();
  return P.sol();
}
inline void qRange(const Inst& I, double lo, double hi, int& qa, int& qb) { qa = (int)std::max(2.0, std::ceil(lo * I.n)); qb = (int)std::max(3.0, std::min(60.0, std::ceil(hi * I.n))); }

// ------------------------------------------------------------------ the environment of a method and the registry
struct Method { virtual ~Method() {} virtual void one() = 0; };
struct Env {
  const Inst& I; const Ctx& ctx; Rng rand; uint32_t seed; long long iters; long long it = 0; int ops;
  Sol best; double bestO = 0; std::map<std::string, double> params;
  double active = 0, t0 = 0, timeToBest = 0; long long itBest = 0;      // clock as in createEngineSearch: active = time spent in the iterations
  long long offers = 0; double offered = 0;                             // number and sum of the objectives of all offers (a fingerprint for --trace)
  Env(const Inst& I_, const Ctx& c, uint32_t seed_, long long iters_) : I(I_), ctx(c), rand(seed_ ? seed_ : 1), seed(seed_ ? seed_ : 1), iters(iters_ ? iters_ : 20000), ops(opsFor(I_)) {
    best = I.start; bestO = obj(best); t0 = nowSec();
  }
  double obj(const Sol& s) const { return objective(I, s); }
  bool offer(const Sol& s, double o) {
    offers++; offered += o;
    if (o < bestO - EPS) { best = s; bestO = o; itBest = it; timeToBest = active + (nowSec() - t0); return true; }
    return false;
  }
  bool offer(const Sol& s) { return offer(s, obj(s)); }
  double param(const char* name) const {
    auto f = params.find(name); if (f == params.end()) { fprintf(stderr, "method parameter '%s' is not registered\n", name); exit(2); }
    return f->second;
  }
};
typedef std::unique_ptr<Method> (*Factory)(Env&, const Sol&);
struct MethodDef { std::string name; Factory make; std::vector<std::pair<std::string, double>> params; };
inline std::vector<MethodDef>& registry() { static std::vector<MethodDef> r; return r; }
struct Registrar { Registrar(const char* name, Factory f, std::initializer_list<std::pair<std::string, double>> p) { registry().push_back({ name, f, std::vector<std::pair<std::string, double>>(p) }); } };
template <class T> std::unique_ptr<Method> makeMethod(Env& env, const Sol& init) { return std::unique_ptr<Method>(new T(env, init)); }
// REGISTER_METHOD(c_identifier, "name", Class[, {"param", value}...])
#define REGISTER_METHOD(id, name, cls, ...) static const Registrar registrar_##id(name, &makeMethod<cls>, { __VA_ARGS__ });

// descend of methods.js: local search with the operators of the run
inline Sol descend(Env& env, const Sol& sol, const std::vector<int>* dirty = nullptr) { return localSearch(env.I, sol, env.ops, env.ctx.nb, env.rand, dirty); }
inline Sol randomStart(Env& env) { return descend(env, decodeKeys(env.I, env.ctx, randomKeys(env.I, env.rand))); }

// common skeleton of sa / ta / rtr (walker of methods.js): random move, accept by a rule(delta, cur, it), keep the best
struct Walker : Method {
  Env& env; LS ls; double cur, avg; Move m;
  std::function<bool(double, double, long long)> rule;
  Walker(Env& e, const Sol& init) : env(e), ls(e.I, init, &e.ctx.nb), cur(solCost(e.I, init)) { avg = cur / (e.I.n + (double)init.size()); }
  void one() override {
    if (!ls.randomMove(env.rand, KINDS_NEW, m)) return;
    if (rule(m.delta, cur, env.it)) {
      ls.apply(m); cur += m.delta;
      if (cur < env.bestO - 1e-7) { const Sol sol = ls.solution(); env.offer(sol); cur = solCost(env.I, sol); }
    }
  }
};

// rvnd of methods.js: randomised variable neighbourhood descent; dirty = null: all customers
inline Sol rvnd(Env& env, const Sol& sol, const std::vector<int>* dirty = nullptr) {
  const Inst& I = env.I; int allow = env.ops; Rng& rand = env.rand;
  if (allow & SWAP) allow |= SWAP2;
  if (allow & OROPT) allow |= ORINTRA;
  std::vector<int> all = { RELOCATE, RELOCATE | OROPT, SWAP, SWAP | SWAP2, TWOOPTSTAR };
  if (I.t > 1) all.push_back(ROUTEDEPOT | DEPOTSWAP);
  LS ls(I, sol, &env.ctx.nb);
  auto run = [&](int ops) { const int set = ops & allow; if (!set) return false; const double b = ls.totalCost(); ls.run(set, rand, dirty); return ls.totalCost() < b - EPS; };
  const int intra = TWOOPT | ORINTRA;
  run(intra);
  std::vector<int> list = all;
  while (!list.empty()) {
    const int k = rnd(rand, (int)list.size());
    if (run(list[k])) { run(intra); list = all; } else list.erase(list.begin() + k);
  }
  return ls.solution();
}
// shakeCross of methods.js (CROSS exchange between two nearby routes); false = null
inline bool shakeCross(const Inst& I, const Ctx& ctx, const Sol& sol, int k, Rng& rand, Sol& out, std::vector<int>& touched) {
  Sol routes; for (const Route& r : sol) if (!r.nodes.empty()) routes.push_back(r);
  std::vector<int> where(I.n, -1), pos(I.n, 0);
  for (size_t ri = 0; ri < routes.size(); ri++) for (size_t p = 0; p < routes[ri].nodes.size(); p++) { where[routes[ri].nodes[p]] = (int)ri; pos[routes[ri].nodes[p]] = (int)p; }
  for (int attempt = 0; attempt < 30; attempt++) {
    const int u = rnd(rand, I.n); const std::vector<int>& nbu = ctx.nb[u]; if (nbu.empty()) return false;
    const int v = nbu[rnd(rand, (int)nbu.size())], ra = where[u], rb = where[v]; if (ra == rb) continue;
    const std::vector<int>& a = routes[ra].nodes; const std::vector<int>& b = routes[rb].nodes; const int i = pos[u], j = pos[v], La = (int)a.size(), Lb = (int)b.size();
    const int la = 1 + rnd(rand, std::min(k, La - i)), lb = rnd(rand, std::min(k, Lb - j) + 1);
    std::vector<int> na, nb2; cat(na, a, 0, i); cat(na, b, j, j + lb); cat(na, a, i + la, La); cat(nb2, b, 0, j); cat(nb2, a, i, i + la); cat(nb2, b, j + lb, Lb);
    if (!feasibleRoute(I, routes[ra].d, na) || !feasibleRoute(I, routes[rb].d, nb2)) continue;
    touched = na; touched.insert(touched.end(), nb2.begin(), nb2.end());
    routes[ra].nodes.swap(na); routes[rb].nodes.swap(nb2); dropEmpty(routes); out.swap(routes);
    return true;
  }
  return false;
}

// ------------------------------------------------------------------ one run (createEngineSearch of vrp.js)
struct Search {
  Env env; std::unique_ptr<Method> body; bool trace = false;
  Search(const Inst& I, const Ctx& ctx, const MethodDef& def, const std::map<std::string, double>& params, uint32_t seed, long long iters) : env(I, ctx, seed, iters) {
    env.params = params; body = def.make(env, I.start);
  }
  bool done() const { return env.it >= env.iters; }
  bool step(long long k) {
    env.t0 = nowSec();
    for (long long q = 0; q < k && env.it < env.iters; q++) {
      env.it++; body->one();
      if (trace) fprintf(stderr, "%lld %lld %.17g %lld %.17g\n", env.it, drawsOf(env.rand, env.seed), env.bestO, env.offers, env.offered);
    }
    env.active += nowSec() - env.t0;
    return done();
  }
  bool stepFor(double seconds, long long chunk) { const double a = nowSec(); bool d = done(); while (!d && nowSec() - a < seconds) d = step(chunk); return d; }
};
