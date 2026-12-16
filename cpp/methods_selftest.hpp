// methods_selftest.hpp - not methods of the study: two checks of core.hpp helpers that no ported method exercised when the
// core was written.  Their JavaScript twins are in tests/cpp_selftest.cjs; tests/cpp_methods.cjs compares the traces.
//   _chrom  giantTour, depGenes, brokenPairs, relink, decodeTour, orderCrossover, decodeChrom
//   _soft   the local search with priced excess load (setSoft), and bestMove with `worse` and an `admissible` filter
// A value that is not an objective is passed through env.offer(sol, value), so that it enters the fingerprint of --trace.
#pragma once
#include "core.hpp"

namespace m_selftest {

struct Chrom : Method {
  Env& env; std::vector<int> prev;
  Chrom(Env& e, const Sol& init) : env(e), prev(giantTour(e.I, init)) {}
  void one() override {
    const Inst& I = env.I; const Sol s = randomStart(env); env.offer(s);
    const std::vector<int> t = giantTour(I, s); const std::vector<unsigned char> dep = depGenes(I, env.ctx, s);
    env.offer(s, 1e7 + brokenPairs(t, prev));
    for (const std::vector<int>& mid : relink(t, prev, { 0.25, 0.5, 0.75 })) env.offer(decodeTour(I, env.ctx, mid));
    const std::vector<int> child = orderCrossover(t, prev, env.rand); env.offer(decodeChrom(I, env.ctx, child, dep));
    prev = t;
  }
};
struct Soft : Method {
  Env& env; Sol init; double pen0;
  Soft(Env& e, const Sol& in) : env(e), init(in) {
    double tot = 0; for (int c = 0; c < e.I.n; c++) tot += e.I.dem[c];
    pen0 = solCost(e.I, in) / (e.I.n + (double)in.size()) / (tot / e.I.n);
  }
  void one() override {
    const Inst& I = env.I; Rng& rand = env.rand;
    LS ls(I, decodeKeys(I, env.ctx, randomKeys(I, rand)), &env.ctx.nb); ls.setSoft(pen0 * (0.05 + 0.2 * rand()), 1); ls.run(env.ops | SWAP2, rand);
    env.offer(init, 1e7 + ls.totalCost()); env.offer(init, 1e7 + ls.excessLoad());
    ls.worse = true; ls.admissible = [](const Move& m) { return (m.na.size() + m.nb.size() + (m.isNew ? 1 : 0)) % 3 != 0; };
    const int gops = RELOCATE | OROPT | SWAP | SWAP2 | TWOOPT | TWOOPTSTAR; double sum = 0; Move m;
    for (int u = 0; u < I.n; u++) { const std::vector<int> g(env.ctx.adj[u].begin(), env.ctx.adj[u].begin() + std::min(5, I.n - 1)); if (ls.bestMove(u, g, gops, m)) sum += m.delta; }
    env.offer(init, 1e7 + sum);
    for (int u = 0; u < I.n; u += 7) if (ls.bestMove(u, env.ctx.nb[u], gops, m)) ls.apply(m);
    env.offer(init, 1e7 + ls.totalCost()); env.offer(init, 1e7 + ls.excessLoad());
  }
};
REGISTER_METHOD(selftest_chrom, "_chrom", Chrom)
REGISTER_METHOD(selftest_soft, "_soft", Soft)

}  // namespace m_selftest
