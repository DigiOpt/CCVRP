// sisr.cpp - SISR (ruin and recreate with simulated annealing, Christiaens & Vanden Berghe 2020) for the cumulative
// problems of this repository: CCVRP, MDCCVRP and the mixed-fleet CCVRP.
//
// A line-by-line port of the method "sisr" of engine/vrp.js (ruinRecreate and createSearch): same random generator
// (mulberry32), same order of random draws, same arithmetic.  For a fixed seed and number of iterations it follows the
// trajectory of the JavaScript engine as long as pow() and log() of the two run-times agree in the last bit.
//
// The instance is the binary file written by engine/cpp.js (exportInstance): the engine's own view of the problem, so
// this program needs no file parsers and no knowledge of the benchmark conventions.
//   int32   n, t, K (-1 = no limit on the total fleet), R (routes of the start solution)
//   float64 Q[t], fleet[t], w[t]       capacity, number of vehicles and cost factor (1 / speed) of each depot or vehicle type
//   float64 dem[n]
//   float64 D[(n+t)*(n+t)]             distances; customers are 0..n-1, depot d is node n+d
//   int32   per route: d, length, customers
// Objective: sum over the routes of w[d] * (sum of the arrival times at the customers); vehicles leave at time 0 and the
// return to the depot is not counted.  At most fleet[d] routes per depot and K routes in total.
//
// Usage:  sisr <instance.bin> <solution.txt> --seed S (--iters N | --seconds T) [--cbar 10 --lmax 10 --alpha 0.01 --blink 0.01 --t0 0.45 --tf 0.0045]
// Output: solution.txt with one route per line "d c1 c2 ..." (engine numbering), and one line of JSON on stdout.
// Build:  g++ -O2 -std=c++17 -o sisr cpp/sisr.cpp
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

struct Params { double cbar = 10, lmax = 10, alpha = 0.01, blink = 0.01, t0 = 0.45, tf = 0.0045; };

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

// one ruin-and-recreate step on a copy of S (engine/vrp.js ruinRecreate)
static void ruinRecreate(const Instance& I, const Sol& S, Rng& rand, const Params& p, Sol& routes,
                         std::vector<int>& rid, std::vector<char>& gone, std::vector<char>& ruined, std::vector<int>& removed) {
  const int n = I.n;
  routes.clear(); for (const Route& r : S) if (!r.nodes.empty()) routes.push_back(r);
  std::fill(rid.begin(), rid.end(), -1); std::fill(gone.begin(), gone.end(), 0);
  ruined.assign(routes.size(), 0); removed.clear();
  double tot = 0;
  for (size_t k = 0; k < routes.size(); k++) { for (int c : routes[k].nodes) rid[c] = (int)k; tot += routes[k].nodes.size(); }
  const double live = (double)routes.size(), lsMax = std::min(p.lmax, tot / live), ksMax = 4 * p.cbar / (1 + lsMax) - 1;
  const int ks = (int)std::floor(1 + rand() * ksMax), seed = (int)std::floor(rand() * n);
  int nRuined = 0;
  std::vector<int> take, win, rest;
  for (int c : I.adj[seed]) {
    if (nRuined >= ks) break;
    if (gone[c]) continue;
    const int r = rid[c]; if (r < 0 || ruined[r]) continue;
    std::vector<int>& route = routes[r].nodes; const int L = (int)route.size(); const double ltMax = std::min((double)L, lsMax);
    const int lt = std::max(1, (int)std::floor(1 + rand() * ltMax));
    const int pos = (int)(std::find(route.begin(), route.end(), c) - route.begin());
    take.clear();
    if (lt == L || rand() < 0.5) {                                // a string of lt customers that contains c
      const int lo = std::max(0, pos - lt + 1), hi = std::min(pos, L - lt), s = lo + (int)std::floor(rand() * (hi - lo + 1));
      take.assign(route.begin() + s, route.begin() + s + lt); route.erase(route.begin() + s, route.begin() + s + lt);
    } else {                                                      // split string: m customers in the middle stay
      int m = 1; while (m < L - lt && rand() > p.alpha) m++;
      const int w = lt + m, lo = std::max(0, pos - w + 1), hi = std::min(pos, L - w), s = lo + (int)std::floor(rand() * (hi - lo + 1));
      win.assign(route.begin() + s, route.begin() + s + w);
      const int off = (int)std::floor(rand() * (lt + 1));
      take.assign(win.begin(), win.begin() + off); take.insert(take.end(), win.begin() + off + m, win.end());
      rest.assign(route.begin(), route.begin() + s); rest.insert(rest.end(), win.begin() + off, win.begin() + off + m);
      rest.insert(rest.end(), route.begin() + s + w, route.end()); route.swap(rest);
    }
    ruined[r] = 1; nRuined++;
    for (int c2 : take) { removed.push_back(c2); gone[c2] = 1; }
  }
  { size_t k = 0; for (size_t i = 0; i < routes.size(); i++) if (!routes[i].nodes.empty()) { if (k != i) std::swap(routes[k], routes[i]); k++; } routes.resize(k); }
  std::vector<int> cnt(I.t, 0);
  for (Route& r : routes) { r.cost = rCost(I, r.d, r.nodes); double q = 0; for (int c : r.nodes) q += I.dem[c]; r.load = q; cnt[r.d]++; }
  // recreate: order of the removed customers
  const double x = rand() * 11; const int mode = x < 4 ? 0 : x < 8 ? 1 : x < 10 ? 2 : 3;
  if (mode == 0) { for (int i = (int)removed.size() - 1; i > 0; i--) { const int j = (int)std::floor(rand() * (i + 1)); std::swap(removed[i], removed[j]); } }
  else if (mode == 1) std::stable_sort(removed.begin(), removed.end(), [&I](int a, int b) { return I.dem[a] > I.dem[b]; });
  else if (mode == 2) std::stable_sort(removed.begin(), removed.end(), [&I](int a, int b) { return I.nd[a] > I.nd[b]; });
  else std::stable_sort(removed.begin(), removed.end(), [&I](int a, int b) { return I.nd[a] < I.nd[b]; });
  const double* D = I.D.data(); const size_t N = I.N;
  for (int c : removed) {
    int bestR = -1, bestP = -1; double bd = INF; const double dc = I.dem[c]; const double* Dc = D + (size_t)c * N;
    for (size_t r = 0; r < routes.size(); r++) {
      const Route& R = routes[r]; const int d = R.d; if (R.load + dc > I.Q[d] + EPS) continue;
      const std::vector<int>& nodes = R.nodes; const int L = (int)nodes.size(), dn = n + d; const double wd = I.w[d];
      int prev = dn; double tArr = 0;
      for (int q = 0; q <= L; q++) {
        const int nxt = q < L ? nodes[q] : dn; const double dpn = D[(size_t)prev * N + nxt];
        if (rand() >= p.blink) {
          const double dpc = D[(size_t)prev * N + c], after = L - q;
          const double dl = wd * (tArr + dpc + (after > 0 ? after * (dpc + Dc[nxt] - dpn) : 0));
          if (dl < bd) { bd = dl; bestR = (int)r; bestP = q; }
        }
        if (q < L) tArr += dpn;
        prev = nxt;
      }
    }
    int nd2 = -1; double bdn = bd;                                // a free vehicle is an insertion position too
    for (int d = 0; d < I.t; d++) { const double v = D[(size_t)(n + d) * N + c] * I.w[d]; if (v < bdn && dc <= I.Q[d] + EPS && !fleetFull(I, cnt, d)) { bdn = v; nd2 = d; } }
    if (nd2 >= 0) { Route R; R.d = nd2; R.nodes.push_back(c); R.cost = bdn; R.load = dc; routes.push_back(R); cnt[nd2]++; continue; }
    if (bestR >= 0) { Route& R = routes[bestR]; R.nodes.insert(R.nodes.begin() + bestP, c); R.cost += bd; R.load += dc; }
    else {
      std::vector<int> cand(I.t); for (int d = 0; d < I.t; d++) cand[d] = d;
      std::stable_sort(cand.begin(), cand.end(), [&](int a, int b) { return Dc[n + a] * I.w[a] < Dc[n + b] * I.w[b]; });
      int dd = cand[0]; for (int d : cand) if (!fleetFull(I, cnt, d) && dc <= I.Q[d] + EPS) { dd = d; break; }
      Route R; R.d = dd; R.nodes.push_back(c); R.cost = rCost(I, dd, R.nodes); R.load = dc; routes.push_back(R); cnt[dd]++;
    }
  }
}

struct Result { Sol best; double bestO = 0; long long iters = 0; double seconds = 0, timeToBest = 0; long long itBest = 0; };

static double nowSec() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

// the search of engine/vrp.js createSearch (mode 'sisr'); stops after iters iterations or after maxSeconds
static Result search(const Instance& I, const Params& p, uint32_t seed, long long iters, double maxSeconds) {
  Rng rand(seed);
  Sol cur = I.start, cand; Result R;
  double curO = objective(I, cur); R.best = cur; R.bestO = curO;
  const double avg = solCost(I, cur) / (I.n + (double)cur.size());
  const double T0 = p.t0 * avg, Tf = p.tf * avg, cool = std::pow(Tf / T0, 1.0 / (double)iters);
  double T = T0; const double t0 = nowSec();
  std::vector<int> rid(I.n), removed; std::vector<char> gone(I.n), ruined;
  long long it = 0;
  for (; it < iters; ) {
    it++;
    ruinRecreate(I, cur, rand, p, cand, rid, gone, ruined, removed);
    const double o = objective(I, cand);
    const bool acc = o < curO - T * std::log(1 - rand());
    if (acc) {
      cur.swap(cand); curO = o;
      if (o < R.bestO - EPS) { R.best = cur; R.bestO = o; R.itBest = it; R.timeToBest = nowSec() - t0; }
    }
    T *= cool;
    if ((it & 255) == 0 && nowSec() - t0 > maxSeconds) break;
  }
  R.iters = it; R.seconds = nowSec() - t0;
  return R;
}

int main(int argc, char** argv) {
  if (argc < 3) { fprintf(stderr, "usage: sisr <instance.bin> <solution.txt> --seed S (--iters N | --seconds T) [parameters]\n"); return 2; }
  Instance I; if (!readInstance(argv[1], I)) { fprintf(stderr, "cannot read %s\n", argv[1]); return 2; }
  Params p; uint32_t seed = 1; long long iters = 0; double seconds = 0;
  for (int k = 3; k + 1 < argc; k += 2) {
    const std::string a = argv[k]; const double v = atof(argv[k + 1]);
    if (a == "--seed") seed = (uint32_t)strtoul(argv[k + 1], nullptr, 10); else if (a == "--iters") iters = atoll(argv[k + 1]); else if (a == "--seconds") seconds = v;
    else if (a == "--cbar") p.cbar = v; else if (a == "--lmax") p.lmax = v; else if (a == "--alpha") p.alpha = v; else if (a == "--blink") p.blink = v;
    else if (a == "--t0") p.t0 = v; else if (a == "--tf") p.tf = v; else { fprintf(stderr, "unknown option %s\n", a.c_str()); return 2; }
  }
  long long planned = iters;
  if (!iters) {                                                   // time budget: the cooling schedule needs the number of iterations, so measure the speed first
    if (seconds <= 0) { fprintf(stderr, "give --iters or --seconds\n"); return 2; }
    const double probe = std::max(0.1, std::min(1.5, seconds * 0.15));
    Result a = search(I, p, 12345, 1000000000LL, probe * 0.4), b = search(I, p, 12345, 1000000000LL, probe);
    const double per = (b.seconds - a.seconds) / std::max(1.0, (double)(b.iters - a.iters));
    planned = std::max(20LL, (long long)std::llround(seconds / std::max(per, 1e-9)));
  }
  Result R = search(I, p, seed, planned, iters ? 1e300 : seconds * 1.25);
  FILE* f = fopen(argv[2], "w"); if (!f) { fprintf(stderr, "cannot write %s\n", argv[2]); return 2; }
  int nr = 0;
  for (const Route& r : R.best) { if (r.nodes.empty()) continue; nr++; fprintf(f, "%d", r.d); for (int c : r.nodes) fprintf(f, " %d", c); fprintf(f, "\n"); }
  fclose(f);
  printf("{\"cost\": %.10f, \"excess\": %.0f, \"routes\": %d, \"iterations\": %lld, \"planned\": %lld, \"seconds\": %.4f, \"time_to_best\": %.4f, \"start_cost\": %.10f}\n",
         solCost(I, R.best), excess(I, R.best), nr, R.iters, planned, R.seconds, R.timeToBest, solCost(I, I.start));
  return 0;
}
