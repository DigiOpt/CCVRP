// methods_basic.hpp - the study methods vns-f, brkga-f and de-f, and also ta, rtr, grasp, msls, lns, ils-f and ig-f, of engine/methods.js on the core of core.hpp (the
// registration interface is described at the top of core.hpp).  Parameters: the values that C.run of engine/ccvrp.js uses
// (STUDY_CONFIG of engine/vrp.js: ta, rtr, grasp, ils-f, ig-f, brkga-f and de-f tuned, lns and vns-f literature; msls has none).
#pragma once
#include "core.hpp"

namespace m_basic {

// ta: threshold accepting (Dueck & Scheuer 1990): accept every move that worsens the cost by less than a threshold that shrinks linearly to 0
struct Ta : Walker {
  Ta(Env& e, const Sol& init) : Walker(e, init) {
    const double th0 = e.param("th0"), a = avg; Env* v = &e;
    rule = [th0, a, v](double delta, double, long long it) { return delta <= th0 * a * (1 - (double)(it - 1) / (double)v->iters); };
  }
};
// rtr: record-to-record travel (Dueck 1993): accept a move if the new cost stays within (1 + dev) of the record; dev shrinks linearly
struct Rtr : Walker {
  Rtr(Env& e, const Sol& init) : Walker(e, init) {
    const double dev0 = e.param("dev0"); Env* v = &e;
    rule = [dev0, v](double delta, double cur, long long it) { return cur + delta <= v->bestO * (1 + dev0 * (1 - (double)(it - 1) / (double)v->iters)) + 1e-9; };
  }
};
// grasp: randomised nearest-neighbour construction (restricted candidate list alpha) + local search
struct Grasp : Method {
  Env& env; double alpha;
  Grasp(Env& e, const Sol&) : env(e), alpha(e.param("alpha")) {}
  void one() override { env.offer(descend(env, graspConstruct(env.I, env.ctx, env.rand, alpha))); }
};
// msls: multi-start local search from random-key decodes
struct Msls : Method {
  Env& env;
  Msls(Env& e, const Sol&) : env(e) {}
  void one() override { env.offer(randomStart(env)); }
};
// lns: large neighbourhood search (Shaw 1998): operators chosen uniformly, only non-worsening solutions are accepted
struct Lns : Method {
  Env& env; Sol cur; double curO; int qa, qb;
  Lns(Env& e, const Sol& init) : env(e), cur(init), curO(e.obj(init)) { qRange(e.I, e.param("qlo"), e.param("qhi"), qa, qb); }
  void one() override {
    const int di = rnd(env.rand, 3), ri = rnd(env.rand, 2), q = qa + rnd(env.rand, qb - qa + 1);
    Sol cand = destroyRepair(env.I, env.ctx, env.rand, cur, di, ri, q); const double o = env.obj(cand);
    if (o <= curO + 1e-9) { cur.swap(cand); curO = o; env.offer(cur, o); }
  }
};

// ils-f: multi-start iterated local search in the scheme of ILS-RVND: perturbation by pmin + U{0..prange-1} random swap / shift moves + rvnd of
// the touched customers; only improvements are accepted; after n + failfactor x routes failures a new start (randomised construction + rvnd)
struct IlsF : Method {
  Env& env; Sol cur; double curO, alpha; int maxFails, pMin, pRange, fails = 0; const std::vector<int> kinds = { K_SWAP, K_RELOCATE };
  IlsF(Env& e, const Sol& init) : env(e), cur(init), curO(e.obj(init)), alpha(e.param("alpha")) {
    maxFails = e.I.n + (int)std::floor(e.param("failfactor") * std::max(1, liveRoutes(init)));
    pMin = std::max(1, (int)std::floor(e.param("pmin") + 0.5)); pRange = std::max(1, (int)std::floor(e.param("prange") + 0.5));
  }
  void one() override {
    if (env.it == 1 || fails >= maxFails) {
      cur = rvnd(env, env.it == 1 ? cur : graspConstruct(env.I, env.ctx, env.rand, alpha)); curO = env.obj(cur); env.offer(cur, curO); fails = 0; return;
    }
    LS ls(env.I, cur, &env.ctx.nb); const int s = pMin + rnd(env.rand, pRange); const OrderedSet touched = shake(ls, s, env.rand, kinds);
    if (!touched.size()) { fails++; return; }
    Sol cand = rvnd(env, ls.solution(), &touched.items); const double o = env.obj(cand);
    if (o < curO - EPS) { cur.swap(cand); curO = o; fails = 0; env.offer(cur, curO); } else fails++;
  }
};
// vns-f: variable neighbourhood search with CROSS-exchange shaking and annealing-type acceptance (Hemmelmayr, Doerner & Hartl 2009)
struct VnsF : Method {
  Env& env; Sol init, cur; bool started = false; double curO = INFJ, T0 = 0, t0; int kmax, k = 1;
  VnsF(Env& e, const Sol& in) : env(e), init(in), t0(e.param("t0")), kmax(std::max(1, (int)std::floor(e.param("kmax") + 0.5))) {}
  void one() override {
    if (!started) {                                                // the first descent belongs to iteration 1
      started = true; cur = descend(env, init); curO = env.obj(cur); env.offer(cur, curO);
      T0 = t0 * solCost(env.I, cur) / (env.I.n + (double)cur.size());
    }
    Sol sh; std::vector<int> touched;
    if (!shakeCross(env.I, env.ctx, cur, k, env.rand, sh, touched)) { k = k % kmax + 1; return; }
    Sol cand = descend(env, sh, &touched); const double o = env.obj(cand), temp = T0 * (1 - (double)(env.it - 1) / (double)env.iters); const bool better = o < curO - EPS;
    if (better || (temp > 0 && env.rand() < std::exp(-(o - curO) / temp))) { cur.swap(cand); curO = o; env.offer(cur, curO); }
    k = better ? 1 : k % kmax + 1;
  }
};
// ig-f: iterated greedy with local search and constant-temperature acceptance (Ruiz & Stutzle 2007)
struct IgF : Method {
  Env& env; Sol init, cur; bool started = false; double curO = INFJ, temp = 0, ptemp; int q;
  IgF(Env& e, const Sol& in) : env(e), init(in), ptemp(e.param("temp")) { q = std::max(std::min(2, e.I.n - 1), std::min(60, (int)std::floor(e.param("frac") * e.I.n + 0.5))); }
  void one() override {
    if (!started) { started = true; cur = descend(env, init); curO = env.obj(cur); env.offer(cur, curO); temp = ptemp * solCost(env.I, cur) / (env.I.n + (double)cur.size()); }
    Part Pt(env.I, cur); const std::vector<int> rm = destroyRandom(Pt, q, env.rand); Pt.compact();
    repairGreedy(Pt, rm, env.rand); Pt.compact();
    Sol cand = descend(env, Pt.sol(), &rm); const double o = env.obj(cand);
    if (o < curO - EPS || env.rand() < std::exp(-(o - curO) / temp)) { cur.swap(cand); curO = o; env.offer(cur, curO); }
  }
};

// random-key methods with a local-search decoder (keyEvalLS of methods.js): every decoded key vector is improved by local search, the
// fitness is the cost after it and the improved solution is written back to the keys
struct KeyInd { std::vector<double> keys; double o = 0; };
inline KeyInd keyEvalLS(Env& env, const std::vector<double>& keys) {
  const Sol s = descend(env, decodeKeys(env.I, env.ctx, keys)); KeyInd r; r.o = env.obj(s); env.offer(s, r.o);
  r.keys = seedKeys(env.I, env.ctx, s); return r;
}
inline bool byO(const KeyInd& a, const KeyInd& b) { return a.o < b.o; }
// brkga-f: multi-parent BRKGA (Andrade et al. 2021): 3 parents (2 elite, 1 non-elite), a gene comes from the parent of rank r with
// probability proportional to 1 / r; restart (best kept) after `restart` generations without improvement
struct BrkgaF : Method {
  Env& env; Sol init; int pop, ne, nm, restartAfter, dim, stale = 0; std::vector<KeyInd> cur, nxt; bool evolving = false; double genBest = INFJ;
  BrkgaF(Env& e, const Sol& in) : env(e), init(in), dim(keyLen(e.I)) {
    pop = std::max(6, (int)std::floor(e.param("pop") + 0.5)); ne = std::max(2, std::min(pop - 2, (int)std::floor(e.param("pe") * pop + 0.5)));
    nm = std::max(0, std::min(pop - ne - 1, (int)std::floor(e.param("pm") * pop + 0.5))); restartAfter = std::max(1, (int)std::floor(e.param("restart") + 0.5));
  }
  void one() override {
    const Inst& I = env.I; Rng& rand = env.rand;
    if (!evolving) {
      cur.push_back(keyEvalLS(env, cur.empty() ? seedKeys(I, env.ctx, init) : randomKeys(I, rand)));
      if ((int)cur.size() >= pop) { std::stable_sort(cur.begin(), cur.end(), byO); nxt.assign(cur.begin(), cur.begin() + ne); evolving = true; genBest = cur[0].o; }
      return;
    }
    const int idx = (int)nxt.size() - ne, nOff = pop - ne; std::vector<double> k;
    if (idx >= nOff - nm) k = randomKeys(I, rand);
    else {
      const int e1 = rnd(rand, ne); int e2 = rnd(rand, ne - 1); if (e2 >= e1) e2++;
      int par[3] = { e1, e2, ne + rnd(rand, pop - ne) }; std::sort(par, par + 3);
      k.resize(dim);
      for (int i = 0; i < dim; i++) { const double u = rand() * (11.0 / 6.0); k[i] = cur[par[u < 1 ? 0 : u < 1.5 ? 1 : 2]].keys[i]; }
    }
    nxt.push_back(keyEvalLS(env, k));
    if ((int)nxt.size() >= pop) {
      cur.swap(nxt); std::stable_sort(cur.begin(), cur.end(), byO);
      if (cur[0].o < genBest - EPS) { genBest = cur[0].o; stale = 0; } else stale++;
      if (stale >= restartAfter) { cur.resize(1); evolving = false; stale = 0; nxt.clear(); } else nxt.assign(cur.begin(), cur.begin() + ne);
    }
  }
};
// de-f: DE/rand/1/bin with local search, F drawn from [fmin, fmin + fspan] for every trial vector
struct DeF : Method {
  Env& env; Sol init; int np, dim, tgt = 0; double cr, fmin, fspan; std::vector<KeyInd> pop;
  DeF(Env& e, const Sol& in) : env(e), init(in), np(std::max(4, (int)std::floor(e.param("np") + 0.5))), dim(keyLen(e.I)), cr(e.param("cr")), fmin(e.param("fmin")), fspan(e.param("fspan")) {}
  void one() override {
    const Inst& I = env.I; Rng& rand = env.rand;
    if ((int)pop.size() < np) { pop.push_back(keyEvalLS(env, pop.empty() ? seedKeys(I, env.ctx, init) : randomKeys(I, rand))); return; }
    const int i = tgt; tgt = (tgt + 1) % np; int a, b, c;
    do { a = rnd(rand, np); } while (a == i);
    do { b = rnd(rand, np); } while (b == i || b == a);
    do { c = rnd(rand, np); } while (c == i || c == a || c == b);
    const int jr = rnd(rand, dim); const double F = fmin + fspan * rand(); std::vector<double> t(dim);
    for (int j = 0; j < dim; j++) {
      if (rand() < cr || j == jr) { const double v = pop[a].keys[j] + F * (pop[b].keys[j] - pop[c].keys[j]); t[j] = v - std::floor(v); } else t[j] = pop[i].keys[j];
    }
    KeyInd r = keyEvalLS(env, t);
    if (r.o <= pop[i].o) pop[i] = r;
  }
};

REGISTER_METHOD(brkga_f, "brkga-f", BrkgaF, {"pop", 7}, {"pe", 0.2832}, {"pm", 0.0566}, {"restart", 69})
REGISTER_METHOD(de_f, "de-f", DeF, {"np", 10}, {"cr", 0.8071}, {"fmin", 0.0252}, {"fspan", 0.1152})
REGISTER_METHOD(ta, "ta", Ta, {"th0", 0.5893})
REGISTER_METHOD(ils_f, "ils-f", IlsF, {"pmin", 2}, {"prange", 47}, {"failfactor", 12.67}, {"alpha", 0.0011})
REGISTER_METHOD(vns_f, "vns-f", VnsF, {"kmax", 6}, {"t0", 0.5})
REGISTER_METHOD(ig_f, "ig-f", IgF, {"frac", 0.1107}, {"temp", 0.2143})
REGISTER_METHOD(rtr, "rtr", Rtr, {"dev0", 0.0106})
REGISTER_METHOD(grasp, "grasp", Grasp, {"alpha", 0.056})
REGISTER_METHOD(msls, "msls", Msls)
REGISTER_METHOD(lns, "lns", Lns, {"qlo", 0.05}, {"qhi", 0.2})

}  // namespace m_basic
