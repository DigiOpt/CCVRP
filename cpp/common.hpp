// common.hpp - what the C++ programs of this folder share: the random generator of the engine (mulberry32), the instance
// (binary file written by engine/cpp.js, format at the head of sisr.cpp), route costs and the fleet rules.
#pragma once
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

static const double EPS = 1e-9, INF = 1e300, PEN = 1e6;

struct Rng {                                   // mulberry32, as in engine/vrp.js
  uint32_t a;
  explicit Rng(uint32_t seed) : a(seed) {}
  double operator()() {
    a += 0x6D2B79F5u;
    uint32_t t = (a ^ (a >> 15)) * (1u | a);
    t = (t + ((t ^ (t >> 7)) * (61u | t))) ^ t;
    return double(t ^ (t >> 14)) / 4294967296.0;
  }
};

struct Route { int d; std::vector<int> nodes; double cost = 0, load = 0; };
typedef std::vector<Route> Sol;

struct Instance {
  int n = 0, t = 0, N = 0; long long K = -1;
  std::vector<double> Q, fleet, w, dem, D;
  std::vector<std::vector<int>> adj;           // adj[u]: all customers by distance from u (u itself first)
  std::vector<double> nd;                      // distance to the nearest depot
  Sol start;
  double dist(int a, int b) const { return D[(size_t)a * N + b]; }
};

static bool readInstance(const char* file, Instance& I) {
  FILE* f = fopen(file, "rb"); if (!f) return false;
  int32_t h[4]; if (fread(h, 4, 4, f) != 4) { fclose(f); return false; }
  I.n = h[0]; I.t = h[1]; I.K = h[2]; I.N = I.n + I.t;
  auto rd = [&](std::vector<double>& v, size_t k) { v.resize(k); return fread(v.data(), 8, k, f) == k; };
  bool ok = rd(I.Q, I.t) && rd(I.fleet, I.t) && rd(I.w, I.t) && rd(I.dem, I.n) && rd(I.D, (size_t)I.N * I.N);
  for (int r = 0; ok && r < h[3]; r++) {
    int32_t x[2]; if (fread(x, 4, 2, f) != 2) { ok = false; break; }
    Route R; R.d = x[0]; std::vector<int32_t> buf(x[1]);
    if (x[1] && fread(buf.data(), 4, x[1], f) != (size_t)x[1]) { ok = false; break; }
    R.nodes.assign(buf.begin(), buf.end()); I.start.push_back(R);
  }
  fclose(f);
  if (!ok) return false;
  I.adj.resize(I.n); I.nd.resize(I.n);
  for (int u = 0; u < I.n; u++) {
    std::vector<int>& a = I.adj[u]; a.resize(I.n);
    for (int v = 0; v < I.n; v++) a[v] = v;
    const double* row = &I.D[(size_t)u * I.N];
    std::stable_sort(a.begin(), a.end(), [row](int p, int q) { return row[p] < row[q]; });
    double b = INF; for (int d = 0; d < I.t; d++) b = std::min(b, I.dist(u, I.n + d));
    I.nd[u] = b;
  }
  return true;
}

static double rCost(const Instance& I, int d, const std::vector<int>& nodes) {
  if (nodes.empty()) return 0;
  const int dn = I.n + d;
  double t = I.dist(dn, nodes[0]), s = t;
  for (size_t k = 1; k < nodes.size(); k++) { t += I.dist(nodes[k - 1], nodes[k]); s += t; }
  return s * I.w[d];
}
static double solCost(const Instance& I, const Sol& s) { double c = 0; for (const Route& r : s) c += rCost(I, r.d, r.nodes); return c; }
static bool fleetFull(const Instance& I, const std::vector<int>& cnt, int d) {
  if (cnt[d] >= I.fleet[d]) return true;
  if (I.K < 0) return false;
  long long s = 0; for (int x : cnt) s += x;
  return s >= I.K;
}
static double excess(const Instance& I, const Sol& s) {
  std::vector<int> cnt(I.t, 0); for (const Route& r : s) if (!r.nodes.empty()) cnt[r.d]++;
  double e = 0, tot = 0; for (int d = 0; d < I.t; d++) { e += std::max(0.0, cnt[d] - I.fleet[d]); tot += cnt[d]; }
  return I.K < 0 ? e : std::max(e, tot - (double)I.K);
}
static double objective(const Instance& I, const Sol& s) { return solCost(I, s) + PEN * excess(I, s); }
static double nowSec() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
