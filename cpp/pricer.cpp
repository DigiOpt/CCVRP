// pricer.cpp - the pricing step of the branch-and-price for the mixed-fleet CCVRP (src/ccvrp_mixed_fleet_bp.py, Pricer.price)
// as a shared library that Python loads with ctypes (src/ccvrp/fast_pricer.py).
//
// The same forward labeling, level by level, with the same order of labels, the same dominance tests and the same
// arithmetic as the Python method, so that it returns the same routes and the same smallest reduced cost.
// A label is (reduced cost without sigma, arrival time, set U of customers that cannot be visited any more, node, load, parent).
//
// Build:  g++ -O2 -std=c++17 -shared -static -o cpp/build/pricer.dll cpp/pricer.cpp          (Windows)
//         g++ -O2 -std=c++17 -shared -fPIC -o cpp/build/libpricer.so cpp/pricer.cpp          (Linux, macOS)
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <unordered_map>
#include <vector>

#if defined(_WIN32)
#define API extern "C" __declspec(dllexport)
#else
#define API extern "C" __attribute__((visibility("default")))
#endif

namespace {
const double EPS = 1e-6;

struct Labels {                                   // structure of arrays; the sets U are W 64-bit words per label
  int W; std::vector<double> rc, T, load; std::vector<int> node, parent; std::vector<uint64_t> U;
  int add(double r, double t, double l, int v, int p, const uint64_t* u) {
    rc.push_back(r); T.push_back(t); load.push_back(l); node.push_back(v); parent.push_back(p); U.insert(U.end(), u, u + W);
    return (int)rc.size() - 1;
  }
  const uint64_t* u(int i) const { return &U[(size_t)i * W]; }
};
inline bool subset(const uint64_t* a, const uint64_t* b, int W) { for (int w = 0; w < W; w++) if ((a[w] & b[w]) != a[w]) return false; return true; }
}

// n customers 1..n, depot 0.  c: travel times of the type, (n+1) x (n+1).  q: demands (q[0] unused).  pi: duals (pi[0] unused).
// allowed[i*(n+1)+j] = 1 if the arc (i, j) may be used.  banned: W = n/64+1 words, bit j set if the type may not serve j.
// seconds_left < 0: no time limit.  out_routes: max_cols blocks of n+1 integers (length, customers).
// Returns the number of routes written, or -1 when the time limit was reached.
API int ccvrp_price(int n, const double* c, const double* q, double cap, const double* pi, double sigma, const unsigned char* allowed,
                    const uint64_t* banned, int exact, int max_cols, double seconds_left, int* out_routes, double* out_rc, double* out_best_rc) {
  const int S = n + 1, W = n / 64 + 1;
  const auto t0 = std::chrono::steady_clock::now();
  std::vector<std::vector<int>> succ(S);
  for (int i = 0; i < S; i++) for (int j = 1; j <= n; j++) if (j != i && allowed[i * S + j] && !((banned[j >> 6] >> (j & 63)) & 1)) succ[i].push_back(j);
  // customers that do not fit in a vehicle carrying a given load, one mask per load value
  std::unordered_map<double, int> unreachIdx; std::vector<uint64_t> unreachU;
  auto unreach = [&](double load) -> int {
    auto it = unreachIdx.find(load); if (it != unreachIdx.end()) return it->second;
    const int id = (int)unreachIdx.size(); unreachU.resize((size_t)(id + 1) * W, 0);
    for (int v = 1; v <= n; v++) if (load + q[v] > cap + 1e-9) unreachU[(size_t)id * W + (v >> 6)] |= 1ULL << (v & 63);
    unreachIdx.emplace(load, id); return id;
  };
  Labels L; L.W = W;
  std::vector<std::vector<int>> kept(S), bucket(S);
  std::vector<int> level, found, order, keep; std::vector<char> touched(S, 0); std::vector<uint64_t> U2(W);
  {
    const int z = unreach(0.0); std::vector<uint64_t> zero(unreachU.begin() + (size_t)z * W, unreachU.begin() + (size_t)(z + 1) * W);
    for (int j : succ[0]) {
      const int id = unreach(q[j]);
      for (int w = 0; w < W; w++) U2[w] = banned[w] | unreachU[(size_t)id * W + w];
      U2[j >> 6] |= 1ULL << (j & 63);
      if (!((zero[j >> 6] >> (j & 63)) & 1)) level.push_back(L.add(c[j] - pi[j], c[j], q[j], j, -1, U2.data()));
    }
  }
  double best_rc = 0.0;
  while (!level.empty()) {
    for (int lab : level) {
      const double r = L.rc[lab] - sigma;
      if (r < -EPS) { found.push_back(lab); if (r < best_rc) best_rc = r; }
      kept[L.node[lab]].push_back(lab);
    }
    order.clear();
    for (size_t pos = 0; pos < level.size(); pos++) {
      if (seconds_left >= 0 && pos % 500 == 0 && std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() > seconds_left) return -1;
      const int lab = level[pos], i = L.node[lab]; const double rc = L.rc[lab], T = L.T[lab], load = L.load[lab]; const double* ci = c + (size_t)i * S;
      for (int j : succ[i]) {
        const uint64_t bit = 1ULL << (j & 63);
        if (L.U[(size_t)lab * W + (j >> 6)] & bit) continue;                 // visited, banned or does not fit
        const double T2 = T + ci[j], rc2 = rc + T2 - pi[j], load2 = load + q[j];
        const int id = unreach(load2); const uint64_t* un = &unreachU[(size_t)id * W]; const uint64_t* Ul = L.u(lab);
        for (int w = 0; w < W; w++) U2[w] = Ul[w] | un[w];
        U2[j >> 6] |= bit;
        bool dom = false;
        for (int o : kept[j]) if (L.rc[o] <= rc2 + 1e-9 && L.T[o] <= T2 + 1e-9 && (!exact || subset(L.u(o), U2.data(), W))) { dom = true; break; }   // labels of earlier levels
        if (dom) continue;
        std::vector<int>& b = bucket[j];                                     // labels of the new level
        if (!touched[j]) { touched[j] = 1; order.push_back(j); }
        keep.clear();
        for (int o : b) {
          if (L.rc[o] <= rc2 + 1e-9 && L.T[o] <= T2 + 1e-9 && (!exact || subset(L.u(o), U2.data(), W))) { dom = true; break; }
          if (!(rc2 <= L.rc[o] + 1e-9 && T2 <= L.T[o] + 1e-9 && (!exact || subset(U2.data(), L.u(o), W)))) keep.push_back(o);
        }
        if (dom) continue;
        keep.push_back(L.add(rc2, T2, load2, j, lab, U2.data()));
        b.swap(keep);
      }
    }
    level.clear();
    for (int j : order) { level.insert(level.end(), bucket[j].begin(), bucket[j].end()); bucket[j].clear(); touched[j] = 0; }
  }
  std::stable_sort(found.begin(), found.end(), [&](int a, int b) { return L.rc[a] < L.rc[b]; });
  const int m = std::min((int)found.size(), max_cols);
  for (int k = 0; k < m; k++) {
    int* out = out_routes + (size_t)k * S; int len = 0;
    for (int cur = found[k]; cur >= 0; cur = L.parent[cur]) out[1 + len++] = L.node[cur];
    std::reverse(out + 1, out + 1 + len); out[0] = len; out_rc[k] = L.rc[found[k]] - sigma;
  }
  *out_best_rc = best_rc;
  return m;
}

// ---------------------------------------------------------------------------------------------------------------------
// Pricing over ng-routes (Baldacci, Mingozzi & Roberti 2011): a relaxation of the elementary pricing above.
// Every customer j has a neighbourhood NG(j) (itself and its nearest customers).  A label remembers only the visited
// customers that are in the neighbourhood of every customer visited since, M; the extension to j is forbidden if j is in M,
// and M becomes (M and NG(j)) + j.  Routes may therefore repeat a customer outside such a neighbourhood, the number of states
// is far smaller, and the smallest reduced cost is a lower bound on the elementary one, so the bounds of the branch-and-price
// stay valid (weaker).  Integer solutions of the master problem cannot use a route with a repeated customer (its column has
// a 2 in a row with right-hand side 1), so the optimum found is still the optimum of the problem.
// Dominance: label a dominates b at the same node if rc_a <= rc_b, T_a <= T_b, load_a <= load_b and M_a is a subset of M_b.
// ng: W words per node 0..n (ng[0] unused).  out_routes: max_cols blocks of maxlen+1 integers (length, customers).
API int ccvrp_price_ng(int n, const double* c, const double* q, double cap, const double* pi, double sigma, const unsigned char* allowed,
                       const uint64_t* banned, const uint64_t* ng, int max_cols, double seconds_left, int maxlen,
                       int* out_routes, double* out_rc, double* out_best_rc) {
  const int S = n + 1, W = n / 64 + 1;
  const auto t0 = std::chrono::steady_clock::now();
  std::vector<std::vector<int>> succ(S);
  for (int i = 0; i < S; i++) for (int j = 1; j <= n; j++) if (j != i && allowed[i * S + j] && !((banned[j >> 6] >> (j & 63)) & 1) && q[j] <= cap + 1e-9) succ[i].push_back(j);
  Labels L; L.W = W;
  std::vector<std::vector<int>> kept(S), bucket(S);
  std::vector<int> level, found, order, keep, depth; std::vector<char> touched(S, 0); std::vector<uint64_t> M2(W);
  auto dominates = [&](int o, double rc2, double T2, double load2, const uint64_t* m2) {
    return L.rc[o] <= rc2 + 1e-9 && L.T[o] <= T2 + 1e-9 && L.load[o] <= load2 + 1e-9 && subset(L.u(o), m2, W);
  };
  for (int j : succ[0]) {
    std::fill(M2.begin(), M2.end(), 0); M2[j >> 6] |= 1ULL << (j & 63);
    level.push_back(L.add(c[j] - pi[j], c[j], q[j], j, -1, M2.data()));
  }
  double best_rc = 0.0; int len = 1;
  while (!level.empty() && len <= maxlen) {
    for (int lab : level) {
      const double r = L.rc[lab] - sigma;
      if (r < -EPS) { found.push_back(lab); if (r < best_rc) best_rc = r; }
      kept[L.node[lab]].push_back(lab);
    }
    if (len == maxlen) break;
    order.clear();
    for (size_t pos = 0; pos < level.size(); pos++) {
      if (seconds_left >= 0 && pos % 500 == 0 && std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() > seconds_left) return -1;
      const int lab = level[pos], i = L.node[lab]; const double rc = L.rc[lab], T = L.T[lab], load = L.load[lab]; const double* ci = c + (size_t)i * S;
      for (int j : succ[i]) {
        const uint64_t bit = 1ULL << (j & 63);
        if (L.U[(size_t)lab * W + (j >> 6)] & bit) continue;                 // j is remembered as visited
        const double load2 = load + q[j]; if (load2 > cap + 1e-9) continue;
        const double T2 = T + ci[j], rc2 = rc + T2 - pi[j];
        const uint64_t* Ml = L.u(lab); const uint64_t* nj = ng + (size_t)j * W;
        for (int w = 0; w < W; w++) M2[w] = Ml[w] & nj[w];
        M2[j >> 6] |= bit;
        bool dom = false;
        for (int o : kept[j]) if (dominates(o, rc2, T2, load2, M2.data())) { dom = true; break; }
        if (dom) continue;
        std::vector<int>& b = bucket[j];
        if (!touched[j]) { touched[j] = 1; order.push_back(j); }
        keep.clear();
        for (int o : b) {
          if (dominates(o, rc2, T2, load2, M2.data())) { dom = true; break; }
          if (!(rc2 <= L.rc[o] + 1e-9 && T2 <= L.T[o] + 1e-9 && load2 <= L.load[o] + 1e-9 && subset(M2.data(), L.u(o), W))) keep.push_back(o);
        }
        if (dom) continue;
        keep.push_back(L.add(rc2, T2, load2, j, lab, M2.data()));
        b.swap(keep);
      }
    }
    level.clear();
    for (int j : order) { level.insert(level.end(), bucket[j].begin(), bucket[j].end()); bucket[j].clear(); touched[j] = 0; }
    len++;
  }
  std::stable_sort(found.begin(), found.end(), [&](int a, int b) { return L.rc[a] < L.rc[b]; });
  const int m = std::min((int)found.size(), max_cols);
  for (int k = 0; k < m; k++) {
    int* out = out_routes + (size_t)k * (maxlen + 1); int ln = 0;
    for (int cur = found[k]; cur >= 0; cur = L.parent[cur]) out[1 + ln++] = L.node[cur];
    std::reverse(out + 1, out + 1 + ln); out[0] = ln; out_rc[k] = L.rc[found[k]] - sigma;
  }
  *out_best_rc = best_rc;
  return m;
}
