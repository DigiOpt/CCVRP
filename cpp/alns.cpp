// alns.cpp - adaptive large neighbourhood search (Ropke & Pisinger 2006, Pisinger & Ropke 2007) for the cumulative
// problems of this repository: CCVRP, MDCCVRP and the mixed-fleet CCVRP.
//
// A port of the method "alns-f" of engine/methods.js with its tuned parameters: random, worst, Shaw, cluster and
// historical node-pair removal; greedy, regret-2, regret-3 and regret-m insertion, each with or without noise; roulette
// wheel with adaptive weights; simulated-annealing acceptance.  Same random generator and order of random draws as the
// engine, so that for a fixed seed and number of iterations it follows the engine's trajectory as long as pow() and
// log() of the two run-times agree in the last bit.
//
// Instance file and objective: see sisr.cpp.
// Usage:  alns <instance.bin> <solution.txt> --seed S (--iters N | --seconds T)
// Build:  g++ -O2 -std=c++17 -o alns cpp/alns.cpp
#include "common.hpp"
#include <unordered_set>

struct Params { double w = 0.0966, cool = 0.0101, react = 0.1355, eta = 0.0633, xi = 0.3906, qmax = 83, s1 = 23.2075, s2 = 38.4836, s3 = 35.1109, seg = 130; };

// a solution that is being destroyed and repaired (mkPart, compact, bestPos, ... of engine/methods.js)
struct Part {
  const Instance& I; Sol routes; std::vector<int> cnt, where; bool hasFree = false; long long free = 0;
  explicit Part(const Instance& I_, const Sol& s) : I(I_), cnt(I_.t, 0), where(I_.n, -1) {
    for (const Route& r : s) if (!r.nodes.empty()) routes.push_back(r);
    for (size_t k = 0; k < routes.size(); k++) { fix(routes[k]); cnt[routes[k].d]++; for (int c : routes[k].nodes) where[c] = (int)k; }
  }
  void fix(Route& r) const { double q = 0; for (int c : r.nodes) q += I.dem[c]; r.load = q; }
  void compact() {
    size_t k = 0; for (size_t i = 0; i < routes.size(); i++) if (!routes[i].nodes.empty()) { if (k != i) std::swap(routes[k], routes[i]); k++; }
    routes.resize(k); std::fill(cnt.begin(), cnt.end(), 0);
    for (size_t r = 0; r < routes.size(); r++) { cnt[routes[r].d]++; for (int c : routes[r].nodes) where[c] = (int)r; }
  }
  void removeCust(int c) { Route& R = routes[where[c]]; R.nodes.erase(std::find(R.nodes.begin(), R.nodes.end(), c)); fix(R); where[c] = -1; }
  double removalGain(const Route& R, int i) const {
    const int dn = I.n + R.d, L = (int)R.nodes.size(), c = R.nodes[i], pv = i ? R.nodes[i - 1] : dn, nx = i + 1 < L ? R.nodes[i + 1] : dn;
    double t = 0; int prev = dn; for (int k = 0; k <= i; k++) { t += I.dist(prev, R.nodes[k]); prev = R.nodes[k]; }
    const int after = L - 1 - i;
    return I.w[R.d] * (t + (after ? after * (I.dist(pv, c) + I.dist(c, nx) - I.dist(pv, nx)) : 0));
  }
  bool bestPos(const Route& R, int c, double& delta, int& pos) const {     // cheapest feasible insertion of c into R
    const int d = R.d, dn = I.n + d;
    if (R.load + I.dem[c] > I.Q[d] + EPS) return false;
    const int L = (int)R.nodes.size();
    if (!L && hasFree && free <= 0) return false;                          // a spare vehicle that is no longer free
    const double* D = I.D.data(); const size_t N = I.N; const double* Dc = D + (size_t)c * N;
    int prev = dn, bp = -1; double bd = INF, t = 0;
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
  int openRoute(int c) {                                                   // new route of the cheapest depot or type that still has a vehicle
    std::vector<int> o(I.t); for (int d = 0; d < I.t; d++) o[d] = d;
    const double* Dc = &I.D[(size_t)c * I.N]; const Instance& J = I;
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
  void addSpares() {                                                       // the vehicles that are not in use, as empty routes
    if (I.K < 0) return;
    long long used = 0; for (const Route& R : routes) if (!R.nodes.empty()) used++;
    hasFree = true; free = std::max(0LL, I.K - used);
    for (int d = 0; d < I.t; d++) {
      double m = std::min((double)free, I.fleet[d] - cnt[d]); if (I.t > 1) m = std::min(m, 3.0);
      for (int k = 0; k < m; k++) { Route R; R.d = d; routes.push_back(R); }
    }
  }
};

typedef std::pair<double, int> Ins;                                        // (cost change, position)

static void repairRegretK(Part& P, const std::vector<int>& left, int K, double noise, Rng& rand) {
  P.addSpares(); const int q = (int)left.size(); K = std::max(1, std::min(K, (int)P.routes.size()));
  auto calc = [&](int c, const Route& R) -> Ins {
    double dl; int p; if (!P.bestPos(R, c, dl, p)) return Ins(INF, -1);
    if (noise > 0) dl = std::max(0.0, dl + noise * (2 * rand() - 1));
    return Ins(dl, p);
  };
  std::vector<std::vector<Ins>> ins(q);
  for (int k = 0; k < q; k++) { ins[k].reserve(P.routes.size() + 4); for (const Route& R : P.routes) ins[k].push_back(calc(left[k], R)); }
  std::vector<char> done(q, 0); std::vector<double> b(K);
  for (int remaining = q; remaining > 0; remaining--) {
    int pk = -1, pr = -1, stuck = -1; double pv = -INF;
    for (int k = 0; k < q; k++) {
      if (done[k]) continue;
      std::fill(b.begin(), b.end(), INF); int r1 = -1; const std::vector<Ins>& row = ins[k];
      for (int r = 0; r < (int)row.size(); r++) {
        const double d = row[r].first; if (d >= b[K - 1]) continue;
        int j = K - 1; while (j > 0 && b[j - 1] > d) { b[j] = b[j - 1]; j--; }
        b[j] = d; if (j == 0) r1 = r;
      }
      if (r1 < 0) { if (stuck < 0) stuck = k; continue; }
      double val = K == 1 ? -b[0] : -1e-6 * b[0];                          // ties of the regret: cheapest insertion first
      for (int j = 1; j < K; j++) val += (b[j] < INF ? b[j] : 1e9) - b[0];
      if (val > pv) { pv = val; pk = k; pr = r1; }
    }
    if (pk < 0) {                                                          // no customer fits anywhere: open a route
      pk = stuck; const int r = P.openRoute(left[pk]); done[pk] = 1;
      for (int k = 0; k < q; k++) ins[k].push_back(done[k] ? Ins(INF, -1) : calc(left[k], P.routes[r]));
      continue;
    }
    const bool opened = P.routes[pr].nodes.empty(); P.insertAt(pr, ins[pk][pr].second, left[pk]); done[pk] = 1;
    if (opened && P.hasFree && P.free == 0) for (size_t r = 0; r < P.routes.size(); r++) if (P.routes[r].nodes.empty()) for (int k = 0; k < q; k++) ins[k][r] = Ins(INF, -1);
    for (int k = 0; k < q; k++) if (!done[k]) ins[k][pr] = calc(left[k], P.routes[pr]);
  }
}

static inline uint32_t mix(uint32_t x) { x = (x ^ (x >> 16)) * 0x45d9f3bu; x = (x ^ (x >> 16)) * 0x45d9f3bu; return x ^ (x >> 16); }
static inline int rint_(Rng& rand, int n) { return (int)std::floor(rand() * n); }

struct Result { Sol best; double bestO = 0; long long iters = 0; double seconds = 0, timeToBest = 0; };
typedef std::pair<double, int> Cand;

static Result search(const Instance& I, const Params& P, uint32_t seed, long long iters, double maxSeconds) {
  Rng rand(seed); const int n = I.n, N = I.N; const double* D = I.D.data();
  std::vector<std::vector<int>> adj(n);                                    // the other customers by distance
  for (int u = 0; u < n; u++) {
    std::vector<int>& a = adj[u]; a.reserve(n - 1); for (int v = 0; v < n; v++) if (v != u) a.push_back(v);
    const double* row = D + (size_t)u * N; std::stable_sort(a.begin(), a.end(), [row](int p, int q) { return row[p] < row[q]; });
  }
  const long long seg = std::max(1LL, (long long)std::llround(P.seg));
  double maxD = 0, maxQ = 1e-9; for (double x : I.D) if (x > maxD) maxD = x; for (int c = 0; c < n; c++) maxQ = std::max(maxQ, I.dem[c]);
  const int qa = std::max(1, std::min(4, n - 1)), qb = std::max(qa, std::min((int)std::llround(P.qmax), (int)std::floor(P.xi * n)));
  Result R; Sol cur = I.start; double curO = objective(I, cur); R.best = cur; R.bestO = curO;
  const double Tstart = -P.w * std::max(solCost(I, cur), 1e-9) / std::log(0.5), cool = std::pow(P.cool, 1.0 / (double)std::max(1LL, iters)); double temp = Tstart;
  const bool useHist = (long long)N * N <= 4000000; std::vector<float> H; if (useHist) H.assign((size_t)N * N, 3.4e38f);
  auto record = [&](const Sol& s, double o) {
    if (!useHist) return;
    for (const Route& r : s) { int a = n + r.d; for (int c : r.nodes) { float& h = H[(size_t)a * N + c]; if (o < h) h = (float)o; a = c; } float& h = H[(size_t)a * N + n + r.d]; if (o < h) h = (float)o; }
  };
  auto hashOf = [&](const Sol& s) -> uint64_t {
    uint32_t h1 = 0, h2 = 0;
    auto arc = [&](int u, int v) { const uint32_t k = (uint32_t)(u * N + v); h1 += mix(k); h2 += mix(k ^ 0x5bd1e995u); };
    for (const Route& r : s) { int a = n + r.d; for (int c : r.nodes) { arc(a, c); a = c; } arc(a, n + r.d); }
    return ((uint64_t)h1 << 32) | h2;
  };
  std::unordered_set<uint64_t> visited; visited.insert(hashOf(cur)); record(cur, curO);
  auto pick3 = [&](std::vector<Cand>& cand, int q, std::vector<int>& rm) {          // randomised choice with p = 3 from a sorted list
    while ((int)rm.size() < q && !cand.empty()) {
      const int len = (int)cand.size(), idx = std::min(len - 1, (int)std::floor(std::pow(rand(), 3) * len));
      rm.push_back(cand[idx].second); cand.erase(cand.begin() + idx);
    }
  };
  const auto desc = [](const Cand& a, const Cand& b) { return a.first > b.first; };
  const auto asc = [](const Cand& a, const Cand& b) { return a.first < b.first; };
  auto destroy = [&](int di, Part& Pt, int q, std::vector<int>& rm) {
    rm.clear(); std::vector<Cand> cand;
    if (di == 0) {                                                         // random
      std::vector<int> all(n); for (int c = 0; c < n; c++) all[c] = c;
      for (int i = n - 1; i > 0; i--) { const int j = rint_(rand, i + 1); std::swap(all[i], all[j]); }
      rm.assign(all.begin(), all.begin() + std::min(q, n));
    } else if (di == 1) {                                                  // worst, p = 3
      for (const Route& Rt : Pt.routes) for (int i = 0; i < (int)Rt.nodes.size(); i++) cand.push_back(Cand(Pt.removalGain(Rt, i), Rt.nodes[i]));
      std::stable_sort(cand.begin(), cand.end(), desc); pick3(cand, q, rm);
    } else if (di == 2) {                                                  // Shaw, p = 6
      std::vector<char> gone(n, 0); rm.push_back(rint_(rand, n)); gone[rm[0]] = 1;
      while ((int)rm.size() < q) {
        const int r = rm[rint_(rand, (int)rm.size())]; cand.clear();
        for (int c : adj[r]) { if (gone[c]) continue; cand.push_back(Cand(9 * D[(size_t)r * N + c] / maxD + 2 * std::fabs(I.dem[r] - I.dem[c]) / maxQ + (Pt.where[c] == Pt.where[r] ? 0 : 3), c)); if (cand.size() >= 100) break; }
        if (cand.empty()) break;
        std::stable_sort(cand.begin(), cand.end(), asc);
        const int len = (int)cand.size(), c = cand[std::min(len - 1, (int)std::floor(std::pow(rand(), 6) * len))].second; gone[c] = 1; rm.push_back(c);
      }
    } else if (di == 3) {                                                  // cluster: a route split in two by Kruskal's algorithm
      std::vector<char> used(Pt.routes.size(), 0), gone(n, 0); int sd = rint_(rand, n); std::vector<int> take, comp;
      struct Edge { double w; int a, b; }; std::vector<Edge> es;
      while ((int)rm.size() < q) {
        int r = used[Pt.where[sd]] ? -1 : Pt.where[sd];
        if (r < 0) for (int c : adj[sd]) if (!gone[c] && !used[Pt.where[c]]) { r = Pt.where[c]; break; }
        if (r < 0) break;
        used[r] = 1; const std::vector<int>& nodes = Pt.routes[r].nodes; const int L = (int)nodes.size(); take.clear();
        if (L <= 2) take = nodes;
        else {
          es.clear(); for (int a = 0; a < L; a++) for (int b = a + 1; b < L; b++) es.push_back({ D[(size_t)nodes[a] * N + nodes[b]], a, b });
          std::stable_sort(es.begin(), es.end(), [](const Edge& x, const Edge& y) { return x.w < y.w; });
          comp.resize(L); for (int k = 0; k < L; k++) comp[k] = k;
          auto find = [&](int x) { int root = x; while (comp[root] != root) root = comp[root]; while (comp[x] != root) { const int nx = comp[x]; comp[x] = root; x = nx; } return root; };
          int comps = L; for (const Edge& e : es) { if (comps == 2) break; const int a = find(e.a), b = find(e.b); if (a != b) { comp[a] = b; comps--; } }
          const int pick = find(rint_(rand, L)); for (int a = 0; a < L; a++) if (find(a) == pick) take.push_back(nodes[a]);
        }
        for (int c : take) { gone[c] = 1; rm.push_back(c); }
        sd = take[rint_(rand, (int)take.size())];
      }
    } else {                                                               // historical node-pair, p = 3
      for (const Route& Rt : Pt.routes) { const int dn = n + Rt.d, L = (int)Rt.nodes.size(); for (int i = 0; i < L; i++) { const int c = Rt.nodes[i], pv = i ? Rt.nodes[i - 1] : dn, nx = i + 1 < L ? Rt.nodes[i + 1] : dn; cand.push_back(Cand((double)H[(size_t)pv * N + c] + (double)H[(size_t)c * N + nx], c)); } }
      std::stable_sort(cand.begin(), cand.end(), desc); pick3(cand, q, rm);
    }
    for (int c : rm) Pt.removeCust(c);
  };
  const int ND = useHist ? 5 : 4, NR = 4, NNS = 2;
  std::vector<double> wd(ND, 1), wr(NR, 1), wn(NNS, 1), scd(ND, 0), scr(NR, 0), scn(NNS, 0), usd(ND, 0), usr(NR, 0), usn(NNS, 0);
  auto roulette = [&](const std::vector<double>& ws) { double sum = 0; for (double x : ws) sum += x; double x = rand() * sum; for (int i = 0; i < (int)ws.size(); i++) { x -= ws[i]; if (x <= 0) return i; } return (int)ws.size() - 1; };
  auto adapt = [&](std::vector<double>& ws, std::vector<double>& sc, std::vector<double>& us) { for (size_t i = 0; i < ws.size(); i++) { if (us[i] > 0) ws[i] = std::max(0.01, (1 - P.react) * ws[i] + P.react * sc[i] / us[i]); sc[i] = 0; us[i] = 0; } };
  const double t0 = nowSec(); long long it = 0; std::vector<int> rm; Sol cand;
  while (it < iters) {
    it++;
    const int di = roulette(wd), ri = roulette(wr), ni = roulette(wn), q = qa + rint_(rand, qb - qa + 1);
    Part Pt(I, cur); destroy(di, Pt, q, rm); Pt.compact();
    repairRegretK(Pt, rm, ri == 0 ? 1 : ri == 1 ? 2 : ri == 2 ? 3 : (int)Pt.routes.size(), ni == 1 ? P.eta * maxD : 0, rand); Pt.compact();
    cand.swap(Pt.routes); const double o = objective(I, cand); record(cand, o);
    double score = 0;
    if (o < curO - temp * std::log(1 - rand())) {
      const bool isNew = visited.insert(hashOf(cand)).second;
      if (o < R.bestO - EPS) { R.best = cand; R.bestO = o; R.timeToBest = nowSec() - t0; score = P.s1; } else if (isNew) score = o < curO - EPS ? P.s2 : P.s3;
      cur.swap(cand); curO = o; if (visited.size() > 2000000) visited.clear();
    }
    scd[di] += score; scr[ri] += score; scn[ni] += score; usd[di]++; usr[ri]++; usn[ni]++;
    if (it % seg == 0) { adapt(wd, scd, usd); adapt(wr, scr, usr); adapt(wn, scn, usn); }
    temp *= cool;
    if ((it & 15) == 0 && nowSec() - t0 > maxSeconds) break;
  }
  R.iters = it; R.seconds = nowSec() - t0;
  return R;
}

int main(int argc, char** argv) {
  if (argc < 3) { fprintf(stderr, "usage: alns <instance.bin> <solution.txt> --seed S (--iters N | --seconds T)\n"); return 2; }
  Instance I; if (!readInstance(argv[1], I)) { fprintf(stderr, "cannot read %s\n", argv[1]); return 2; }
  Params p; uint32_t seed = 1; long long iters = 0; double seconds = 0;
  for (int k = 3; k + 1 < argc; k += 2) {
    const std::string a = argv[k];
    if (a == "--seed") seed = (uint32_t)strtoul(argv[k + 1], nullptr, 10); else if (a == "--iters") iters = atoll(argv[k + 1]); else if (a == "--seconds") seconds = atof(argv[k + 1]);
    else { fprintf(stderr, "unknown option %s\n", a.c_str()); return 2; }
  }
  long long planned = iters;
  if (!iters) {                                                   // time budget: the cooling schedule needs the number of iterations, so measure the speed first
    if (seconds <= 0) { fprintf(stderr, "give --iters or --seconds\n"); return 2; }
    const double probe = std::max(0.1, std::min(1.5, seconds * 0.15));
    Result a = search(I, p, 12345, 1000000000LL, probe * 0.4), b = search(I, p, 12345, 1000000000LL, probe);
    const double per = b.iters - a.iters >= 5 ? (b.seconds - a.seconds) / (double)(b.iters - a.iters) : b.seconds / std::max(1.0, (double)b.iters);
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
