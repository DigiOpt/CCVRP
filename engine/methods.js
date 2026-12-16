/* methods.js - the metaheuristics of VRP-Learn (github.com/MicheleCedolin/VRP-Learn, commit bd624d3, MIT), extended here for the
 * cumulative problems CCVRP / MDCCVRP (see the header of vrp.js: I.cum, I.K).  Changes: fleet tests, insertion and removal costs,
 * a split with a limited number of routes, and free vehicles offered as insertion positions in the repair operators.
 *
 * Original header: the metaheuristics of the browser Solver (all sharing the engine of vrp.js).
 *
 * Every method is a factory registered in VRP.engines:  (env, init) -> { one(), current }.  one() performs one iteration
 * (the unit of work is stated in VRP.METHODS[id].unit); env.offer(sol) reports a candidate for the best-so-far.  The
 * wrapper of vrp.js supplies seeds, history, time accounting and resumable stepping, so all methods are used alike.
 *
 * Methods (families as in the Learn page):
 *   trajectory   sa  ta  rtr  tabu  vns            (random single-customer / route-pair moves, 5 operators)
 *   multi-start  grasp  msls
 *   destroy/rep. alns  lns  ig                      (random / worst / related removal, greedy / regret-2 insertion)
 *   population   ga  aco  grasppr  scatter
 *   random-key   brkga  pso  de  rkrs               (keys -> priorities -> giant tours -> optimal split)
 *   (sisr and ils live in vrp.js)
 * All are teaching-grade, written from the cited literature. Each method runs with the parameter set it had in the main
 * study (VRP.STUDY_CONFIG in vrp.js): irace values (VRP.TUNED_PARAMS) or the values of the cited papers.
 * Operators work on the same solution model as the local search of vrp.js (any depot may serve any customer).
 */
(function (root, factory) {
  if (typeof module === 'object' && module.exports) module.exports = factory(require('./vrp.js'));
  else factory(root.VRP);
})(typeof self !== 'undefined' ? self : this, function (V) {
  'use strict';
  const { LS, rCost, solCost, copySol, repairFleet, neighbours, localSearch, PRESETS, EPS, INF, fleetFull, totalK, cumIns } = V.internals;
  const E = V.engines;
  const rint = (rand, n) => Math.floor(rand() * n);
  const shuffle = (a, rand) => { for (let i = a.length - 1; i > 0; i--) { const j = rint(rand, i + 1); const t = a[i]; a[i] = a[j]; a[j] = t; } return a; };

  /* ------------------------------------------------------------------ shared context (per instance) */
  const ctxCache = new WeakMap();
  function ctxOf(I, cfg) {
    const k = (cfg && cfg.k) || 12; let c = ctxCache.get(I);
    if (c && c.k === k) return c;
    const adj = []; for (let u = 0; u < I.n; u++) { const a = []; for (let v = 0; v < I.n; v++) if (v !== u) a.push(v); a.sort((p, q) => I.D[u * I.N + p] - I.D[u * I.N + q]); adj.push(a); }
    const depotOrder = []; for (let c2 = 0; c2 < I.n; c2++) { const o = []; for (let d = 0; d < I.t; d++) o.push(d); o.sort((a, b) => I.D[c2 * I.N + I.n + a] - I.D[c2 * I.N + I.n + b]); depotOrder.push(I.home ? I.home[c2] : o); }
    c = { k, nb: neighbours(I, k), adj, depotOrder }; ctxCache.set(I, c); return c;
  }
  const opsFor = (I, cfg) => (cfg && cfg.ops && cfg.ops.length ? cfg.ops.filter(o => I.t > 1 || (o !== 'routedepot' && o !== 'depotswap')) : (I.t > 1 ? PRESETS.full : PRESETS.standard));     // the operators chosen on the Solver page, else a default
  const descend = (I, ctx, env, sol, dirty) => localSearch(I, sol, { ops: opsFor(I, env.cfg), nb: ctx.nb, rand: env.rand, dirty }).sol;

  /* ------------------------------------------------------------------ random moves on the local-search state */
  const KINDS = ['relocate', 'oropt', 'swap', 'twoopt', 'twooptstar'];
  const KINDS_NEW = KINDS.concat(['newroute']);
  /* one random move between a random customer u and a random granular neighbour v; null if infeasible/degenerate.
   * Result: {name, delta, ra, rb, na, nb, [kind, d], puts: [[customer, destination route]], leaves: [[customer, origin route]]} */
  LS.prototype.randomMove = function (rand, kinds) {
    const I = this.I, u = rint(rand, I.n), ra = this.where[u], A = this.R[ra], an = A.nodes, i = this.pos[u], LA = an.length;
    const kind = kinds[rint(rand, kinds.length)];
    if (kind === 'newroute') {                                   // open a new route at one of the two nearest depots
      if (LA < 2) return null;
      const order = []; for (let d = 0; d < I.t; d++) order.push(d);
      order.sort((a, b) => I.D[u * I.N + I.n + a] - I.D[u * I.N + I.n + b]);
      const d = order[rint(rand, I.w ? order.length : Math.min(2, order.length))];
      if (fleetFull(I, this.cnt, d)) return null;
      const na = an.slice(0, i).concat(an.slice(i + 1)), nb = [u], ca = rCost(I, A.d, na), cb = rCost(I, d, nb);
      if (ca + (A.dur - A.cost) - I.srv[u] > I.Dmax[A.d] + EPS) return null;
      if (cb + I.srv[u] > I.Dmax[d] + EPS || I.dem[u] > I.Q[d] + EPS) return null;
      return { name: 'newroute', kind: 'new', delta: ca + cb - A.cost, ra, rb: null, na, nb, d, puts: [[u, -1]], leaves: [[u, ra]] };
    }
    const neigh = this.nb[u]; if (!neigh.length) return null;
    const v = neigh[rint(rand, neigh.length)], rb = this.where[v], B = this.R[rb], bn = B.nodes, j = this.pos[v];
    let na, nb = null, rbOut = rb, puts = [], leaves = [];
    if (kind === 'relocate' || kind === 'oropt') {
      const l = kind === 'relocate' ? 1 : 2 + rint(rand, 2);
      if (i + l > LA) return null;
      const seg = an.slice(i, i + l), s = (l > 1 && rand() < 0.5) ? seg.slice().reverse() : seg, after = rand() < 0.5 ? 1 : 0;
      if (rb === ra) {
        if (j >= i && j < i + l) return null;
        const rest = an.slice(0, i).concat(an.slice(i + l)), jj = j > i ? j - l : j, p = jj + after;
        na = rest.slice(0, p).concat(s, rest.slice(p)); rbOut = null;
      } else {
        na = an.slice(0, i).concat(an.slice(i + l)); const p = j + after; nb = bn.slice(0, p).concat(s, bn.slice(p));
        puts = seg.map(c => [c, rb]); leaves = seg.map(c => [c, ra]);
      }
    } else if (kind === 'swap') {
      if (rb === ra) { if (i === j) return null; na = an.slice(); na[i] = v; na[j] = u; rbOut = null; }
      else { na = an.slice(); nb = bn.slice(); na[i] = v; nb[j] = u; puts = [[u, rb], [v, ra]]; leaves = [[u, ra], [v, rb]]; }
    } else if (kind === 'twoopt') {
      if (rb !== ra || i === j) return null;
      const lo = Math.min(i, j), hi = Math.max(i, j); if (hi - lo < 2) return null;
      na = an.slice(0, lo + 1).concat(an.slice(lo + 1, hi + 1).reverse(), an.slice(hi + 1)); rbOut = null;
    } else {                                                     // twooptstar (tail exchange; reversed variant only for a common depot)
      if (rb === ra) return null;
      if (A.d === B.d && rand() < 0.5) { na = an.slice(0, i + 1).concat(bn.slice(0, j + 1).reverse()); nb = an.slice(i + 1).reverse().concat(bn.slice(j + 1)); }
      else { na = an.slice(0, i + 1).concat(bn.slice(j + 1)); nb = bn.slice(0, j + 1).concat(an.slice(i + 1)); }
    }
    const delta = this.pair(ra, na, rbOut, nb);
    if (delta === null) return null;
    return { name: kind, delta, ra, rb: rbOut, na, nb, puts, leaves };
  };
  /* apply s random feasible moves regardless of their cost (shaking); returns the touched customers */
  function shake(ls, s, rand, kinds) {
    const touched = new Set(); let done = 0, tries = 0;
    while (done < s && tries < 30 * s) {
      tries++; const m = ls.randomMove(rand, kinds); if (!m) continue;
      ls.apply(m); done++; m.na.forEach(c => touched.add(c)); if (m.nb) m.nb.forEach(c => touched.add(c));
    }
    return touched;
  }

  /* ------------------------------------------------------------------ giant tours, optimal split, random-key decoder */
  /* optimal split of a giant tour for depot d (Prins 2004): shortest path over tour positions, capacity and duration respected */
  function splitTour(I, d, tour) {
    const m = tour.length, dn = I.n + d, D = I.D, N = I.N, Q = I.Q[d], Dm = I.Dmax[d];
    const f = new Float64Array(m + 1).fill(INF), pred = new Int32Array(m + 1).fill(-1); f[0] = 0;
    for (let i = 0; i < m; i++) {
      if (f[i] === INF) continue;
      let q = 0, sv = 0, c = 0;
      for (let j = i; j < m; j++) {
        const v = tour[j];
        q += I.dem[v]; sv += I.srv[v]; c += j === i ? D[dn * N + v] : D[tour[j - 1] * N + v];
        if (q > Q + EPS) break;
        const full = c + D[v * N + dn];
        if (full + sv > Dm + EPS && j > i) break;
        if (f[i] + full < f[j + 1]) { f[j + 1] = f[i] + full; pred[j + 1] = i; }
      }
    }
    const routes = []; let j = m;
    if (f[m] === INF) { tour.forEach(c => routes.push({ d, nodes: [c] })); return routes; }
    while (j > 0) { const i = pred[j]; routes.push({ d, nodes: tour.slice(i, j) }); j = i; }
    return routes.reverse();
  }
  /* split of a giant tour into at most kmax routes (a shortest path with a route counter).  Used when the total fleet is fixed and the
   * objective is cumulative: there the unlimited split would give every customer its own vehicle.  If the order admits no split into kmax
   * routes (capacity), the smallest feasible number of routes is used and repairFleet deals with the surplus. */
  function splitTourK(I, d, tour, kmax) {
    const m = tour.length, dn = I.n + d, D = I.D, N = I.N, Q = I.Q[d], cum = !!I.cum, W = m + 1;
    if (!m) return [];
    for (let K = Math.max(1, Math.min(kmax, m)); ; K = Math.min(m, K + 2)) {
      const f = new Float64Array((K + 1) * W).fill(INF), pred = new Int32Array((K + 1) * W).fill(-1); f[0] = 0;
      for (let k = 0; k < K; k++) for (let i = k; i < m; i++) {
        const fi = f[k * W + i]; if (fi === INF) continue;
        let q = 0, t = 0, sum = 0;
        for (let j = i; j < m; j++) {
          const v = tour[j]; q += I.dem[v]; if (q > Q + EPS) break;
          t += j === i ? D[dn * N + v] : D[tour[j - 1] * N + v]; sum += t;
          const c = fi + (cum ? sum : t + D[v * N + dn]), x = (k + 1) * W + j + 1;
          if (c < f[x]) { f[x] = c; pred[x] = i; }
        }
      }
      let bk = -1, bc = INF;
      for (let k = 1; k <= K; k++) { const c = f[k * W + m]; if (k <= kmax ? c < bc : bk < 0 && c < INF) { bc = c; bk = k; } }
      if (bk < 0) { if (K >= m) { return tour.map(c => ({ d, nodes: [c] })); } continue; }
      const routes = []; let j = m;
      for (let k = bk; k > 0; k--) { const i = pred[k * W + j]; routes.push({ d, nodes: tour.slice(i, j) }); j = i; }
      return routes.reverse();
    }
  }
  /* routes each depot may use when the total fleet is fixed: its minimum by load, the rest to the depots with the longest routes */
  function routeBudget(I, per) {
    const K = totalK(I), b = per.map((cs, d) => (cs.length ? Math.max(1, Math.ceil(cs.reduce((a, c) => a + I.dem[c], 0) / I.Q[d] - 1e-9)) : 0));
    let left = K - b.reduce((a, x) => a + x, 0);
    while (left > 0) {
      let bd = -1, br = 0;
      for (let d = 0; d < I.t; d++) if (b[d] && b[d] < Math.min(per[d].length, I.fleet[d]) && per[d].length / b[d] > br) { br = per[d].length / b[d]; bd = d; }
      if (bd < 0) break; b[bd]++; left--;
    }
    return b;
  }
  /* keys: n customer priorities, then (if several depots) n depot keys; a customer goes to its nearest depot unless its depot key is >= 0.75 (second nearest) */
  function decodeKeys(I, ctx, keys) {
    const n = I.n, per = []; for (let d = 0; d < I.t; d++) per.push([]);
    for (let c = 0; c < n; c++) { const o = ctx.depotOrder[c]; per[I.t > 1 && o.length > 1 && keys[n + c] >= 0.75 ? o[1] : o[0]].push(c); }
    const routes = [], budget = I.cum && totalK(I) < Infinity ? routeBudget(I, per) : null;
    for (let d = 0; d < I.t; d++) if (per[d].length) { per[d].sort((a, b) => keys[a] - keys[b]); (budget ? splitTourK(I, d, per[d], budget[d]) : splitTour(I, d, per[d])).forEach(r => routes.push(r)); }
    return repairFleet(I, { routes });
  }
  const keyLen = I => (I.t > 1 ? 2 * I.n : I.n);
  const randomKeys = (I, rand) => { const k = new Float64Array(keyLen(I)); for (let i = 0; i < k.length; i++) k[i] = rand(); return k; };
  /* a permutation of all customers -> solution (nearest depot, optimal split) */
  function decodeTour(I, ctx, tour) { const keys = new Float64Array(keyLen(I)); tour.forEach((c, p) => { keys[c] = p; }); return decodeKeys(I, ctx, keys); }
  /* solution -> giant tour: routes ordered by depot, then by the polar angle of their centroid around the depot */
  function giantTour(I, sol) {
    const rs = sol.routes.filter(r => r.nodes.length).map(r => {
      const dn = I.n + r.d; let sx = 0, sy = 0; r.nodes.forEach(c => { sx += I.x[c]; sy += I.y[c]; });
      return { r, ang: Math.atan2(sy / r.nodes.length - I.y[dn], sx / r.nodes.length - I.x[dn]) };
    });
    rs.sort((a, b) => a.r.d - b.r.d || a.ang - b.ang);
    const t = []; rs.forEach(x => x.r.nodes.forEach(c => t.push(c))); return t;
  }
  const orderCrossover = (a, b, rand) => {                       // OX on permutations
    const n = a.length; let i = rint(rand, n), j = rint(rand, n); if (i > j) { const t = i; i = j; j = t; }
    const child = new Array(n).fill(-1), used = new Uint8Array(n);
    for (let k = i; k <= j; k++) { child[k] = a[k]; used[a[k]] = 1; }
    let p = (j + 1) % n; for (let q = 0; q < n; q++) { const c = b[(j + 1 + q) % n]; if (!used[c]) { child[p] = c; p = (p + 1) % n; } }
    return child;
  };

  /* ------------------------------------------------------------------ randomised greedy construction (GRASP) */
  function graspConstruct(I, ctx, rand, alpha) {
    const N = I.N, D = I.D, routes = [], todo = []; for (let d = 0; d < I.t; d++) todo.push([]);
    for (let c = 0; c < I.n; c++) todo[ctx.depotOrder[c][0]].push(c);
    for (let d = 0; d < I.t; d++) {
      const dn = I.n + d, left = todo[d];
      while (left.length) {
        const cur = []; let q = 0, pos = dn, dur = 0;
        for (;;) {
          const cand = [];
          for (let k = 0; k < left.length; k++) {
            const c = left[k];
            if (q + I.dem[c] > I.Q[d] + EPS || dur + D[pos * N + c] + I.srv[c] + D[c * N + dn] > I.Dmax[d] + EPS) continue;
            cand.push([D[pos * N + c], k]);
          }
          if (!cand.length) break;
          cand.sort((a, b) => a[0] - b[0]);
          const pick = cand[rint(rand, Math.max(1, Math.ceil(alpha * cand.length)))], c = left[pick[1]];
          left.splice(pick[1], 1); cur.push(c); q += I.dem[c]; dur += D[pos * N + c] + I.srv[c]; pos = c;
        }
        if (!cur.length) cur.push(left.pop());
        routes.push({ d, nodes: cur });
      }
    }
    return repairFleet(I, { routes });
  }

  /* ------------------------------------------------------------------ destroy / repair on route lists */
  function mkPart(I, sol) {
    const P = { I, routes: sol.routes.filter(r => r.nodes.length).map(r => ({ d: r.d, nodes: r.nodes.slice() })), cnt: new Array(I.t).fill(0), where: new Int32Array(I.n).fill(-1) };
    P.routes.forEach((r, k) => { fixRoute(I, r); P.cnt[r.d]++; r.nodes.forEach(c => { P.where[c] = k; }); });
    return P;
  }
  function fixRoute(I, r) { r.cost = rCost(I, r.d, r.nodes); let q = 0, s = 0; for (const c of r.nodes) { q += I.dem[c]; s += I.srv[c]; } r.load = q; r.sv = s; }
  function compact(P) {
    P.routes = P.routes.filter(r => r.nodes.length); P.cnt.fill(0);
    P.routes.forEach((r, k) => { P.cnt[r.d]++; r.nodes.forEach(c => { P.where[c] = k; }); });
  }
  const partSol = P => ({ routes: P.routes.filter(r => r.nodes.length).map(r => ({ d: r.d, nodes: r.nodes })) });
  function removeCust(P, c) {
    const R = P.routes[P.where[c]]; R.nodes.splice(R.nodes.indexOf(c), 1); fixRoute(P.I, R); P.where[c] = -1;
  }
  function removalGain(P, R, i) {
    const I = P.I, N = I.N, D = I.D, dn = I.n + R.d, c = R.nodes[i], pv = i ? R.nodes[i - 1] : dn, nx = i + 1 < R.nodes.length ? R.nodes[i + 1] : dn;
    if (I.cum) {                                                 // its arrival time, plus the time the later customers gain
      let t = 0, prev = dn; for (let k = 0; k <= i; k++) { t += D[prev * N + R.nodes[k]]; prev = R.nodes[k]; }
      const after = R.nodes.length - 1 - i;
      return (I.w ? I.w[R.d] : 1) * (t + (after ? after * (D[pv * N + c] + D[c * N + nx] - D[pv * N + nx]) : 0));
    }
    return D[pv * N + c] + D[c * N + nx] - D[pv * N + nx];
  }
  const DESTROY = {
    random(P, q, rand) { const all = []; for (let c = 0; c < P.I.n; c++) all.push(c); shuffle(all, rand); const rm = all.slice(0, q); rm.forEach(c => removeCust(P, c)); return rm; },
    worst(P, q, rand) {                                          // Ropke & Pisinger: remove customers with the largest removal gain, with randomisation p = 3
      const rm = [];
      for (let k = 0; k < q; k++) {
        const cand = []; P.routes.forEach(R => R.nodes.forEach((c, i) => cand.push([removalGain(P, R, i), c])));
        if (!cand.length) break; cand.sort((a, b) => b[0] - a[0]);
        const c = cand[Math.floor(Math.pow(rand(), 3) * cand.length)][1]; removeCust(P, c); rm.push(c);
      }
      return rm;
    },
    related(P, q, rand, ctx) {                                   // Shaw removal by distance relatedness, randomisation p = 3
      const rm = [rint(rand, P.I.n)], gone = new Uint8Array(P.I.n); gone[rm[0]] = 1;
      while (rm.length < q) {
        const r = rm[rint(rand, rm.length)], cand = [];
        for (const c of ctx.adj[r]) { if (!gone[c]) { cand.push(c); if (cand.length >= 24) break; } }
        if (!cand.length) break;
        const c = cand[Math.floor(Math.pow(rand(), 3) * cand.length)]; gone[c] = 1; rm.push(c);
      }
      rm.forEach(c => removeCust(P, c)); return rm;
    },
  };
  /* cheapest feasible insertion of c into route R: {delta, p} or null */
  function bestPos(P, R, c) {
    const I = P.I, N = I.N, D = I.D, d = R.d, dn = I.n + d;
    if (R.load + I.dem[c] > I.Q[d] + EPS) return null;
    const nodes = R.nodes, L = nodes.length, cum = !!I.cum; let prev = dn, bd = INF, bp = -1, t = 0;
    if (!L && P.free !== undefined && P.free <= 0) return null;   // a spare vehicle that is no longer free (see addSpares)
    for (let p = 0; p <= L; p++) {
      const nx = p < L ? nodes[p] : dn, dl = cum ? cumIns(D, N, t, prev, c, nx, L - p) : D[prev * N + c] + D[c * N + nx] - D[prev * N + nx];
      if (dl < bd && (cum || R.cost + dl + R.sv + I.srv[c] <= I.Dmax[d] + EPS)) { bd = dl; bp = p; }
      if (cum && p < L) t += D[prev * N + nx];
      prev = nx;
    }
    return bp < 0 ? null : { delta: cum && I.w ? bd * I.w[d] : bd, p: bp };
  }
  function openRoute(P, c) {                                     // new route at the nearest depot that still has fleet
    const I = P.I, o = []; for (let d = 0; d < I.t; d++) o.push(d);
    o.sort((a, b) => I.D[c * I.N + I.n + a] * (I.w ? I.w[a] : 1) - I.D[c * I.N + I.n + b] * (I.w ? I.w[b] : 1));
    const d = o.find(x => !fleetFull(I, P.cnt, x) && I.dem[c] <= I.Q[x] + EPS), dd = d === undefined ? o[0] : d;
    const R = { d: dd, nodes: [c] }; fixRoute(I, R); P.routes.push(R); P.cnt[dd]++; P.where[c] = P.routes.length - 1; return R;
  }
  function insertAt(P, R, p, c) {
    if (!R.nodes.length && P.free !== undefined) { P.free--; P.cnt[R.d]++; }
    R.nodes.splice(p, 0, c); fixRoute(P.I, R); P.where[c] = P.routes.indexOf(R);
  }
  /* cumulative objective with a fixed total fleet: the vehicles that are not in use are offered to the repair operators as empty
   * routes, because a customer served first by a free vehicle is often the cheapest insertion.  P.free counts the free vehicles. */
  function addSpares(P) {
    const I = P.I, K = totalK(I); if (!I.cum || K === Infinity) return;
    let used = 0; for (const R of P.routes) if (R.nodes.length) used++;
    P.free = Math.max(0, K - used);
    for (let d = 0; d < I.t; d++) {
      const m = Math.min(P.free, I.fleet[d] - P.cnt[d], I.t > 1 ? 3 : Infinity);
      for (let k = 0; k < m; k++) { const R = { d, nodes: [] }; fixRoute(I, R); P.routes.push(R); }
    }
  }
  const REPAIR = {
    greedy(P, rm, rand) {                                        // random order, cheapest feasible insertion over all routes of all depots
      shuffle(rm, rand); addSpares(P);
      for (const c of rm) {
        let bR = null, bp = -1, bd = INF;
        for (const R of P.routes) { const x = bestPos(P, R, c); if (x && x.delta < bd) { bd = x.delta; bR = R; bp = x.p; } }
        if (bR) insertAt(P, bR, bp, c); else openRoute(P, c);
      }
    },
    regret2(P, rm) {                                             // insert the customer with the largest difference between its best and second-best route
      const left = rm.slice(); addSpares(P);
      while (left.length) {
        let pc = -1, pR = null, pp = -1, pr = -INF;
        for (let k = 0; k < left.length; k++) {
          const c = left[k]; let b1 = INF, b2 = INF, R1 = null, p1 = -1;
          for (const R of P.routes) { const x = bestPos(P, R, c); if (!x) continue; if (x.delta < b1) { b2 = b1; b1 = x.delta; R1 = R; p1 = x.p; } else if (x.delta < b2) b2 = x.delta; }
          const reg = R1 ? (b2 === INF ? 1e9 - b1 : b2 - b1) : -INF + 1;
          if (R1 && reg > pr) { pr = reg; pc = k; pR = R1; pp = p1; }
          else if (!R1 && pc < 0) { pc = k; pR = null; }          // nothing feasible: handled below
        }
        const c = left.splice(pc, 1)[0];
        if (pR) insertAt(P, pR, pp, c); else openRoute(P, c);
      }
    },
  };
  function destroyRepair(I, ctx, rand, sol, dName, rName, q) {
    const P = mkPart(I, sol), rm = DESTROY[dName](P, q, rand, ctx); compact(P);
    REPAIR[rName](P, rm.slice(), rand); compact(P);
    return partSol(P);
  }
  const qRange = (I, lo, hi) => [Math.max(2, Math.ceil(lo * I.n)), Math.max(3, Math.min(60, Math.ceil(hi * I.n)))];

  V.methodsInternals = { ctxOf, decodeKeys, decodeTour, giantTour, splitTour, graspConstruct, destroyRepair, DESTROY, REPAIR, shake, randomKeys, keyLen, orderCrossover, descend, opsFor, KINDS, KINDS_NEW, mkPart, compact, partSol, removeCust, removalGain, bestPos, openRoute, insertAt, addSpares, splitTourK, routeBudget, rint, shuffle, qRange };
    const M = V.methodsInternals;

  /* ================================================================== trajectory methods */
  /* common skeleton of sa / ta / rtr: random move, accept by a rule, keep the best */
  function walker(accept) {
    return (env, init) => {
      const I = env.I, rand = env.rand, ctx = ctxOf(I, env.cfg), ls = new LS(I, init, ctx.nb), kinds = KINDS_NEW;
      let cur = solCost(I, init); const avg = cur / (I.n + init.routes.length);
      const rule = accept(env, avg);
      return {
        one() {
          const m = ls.randomMove(rand, kinds); if (!m) return;
          if (rule(m.delta, cur, env.it)) {
            ls.apply(m); cur += m.delta;
            if (cur < env.bestO - 1e-7) { const sol = ls.solution(); env.offer(sol); cur = solCost(I, sol); }
          }
        },
        get current() { return ls.solution(); },
      };
    };
  }

  /* sa: simulated annealing (Kirkpatrick et al. 1983) on random feasible moves; geometric cooling in `cycles` cycles, each restarting
   * (reheating) at reheat x the previous start temperature.  Temperatures are relative to the mean edge length. */
  E.sa = walker((env, avg) => {
    const P = Object.assign({ t0: 0.1, tf: 0.002, cycles: 3, reheat: 0.5 }, env.params), len = Math.ceil(env.iters / P.cycles);
    return (delta, cur, it) => {
      const c = Math.floor((it - 1) / len), k = (it - 1) - c * len, T0 = P.t0 * avg * Math.pow(P.reheat, c), Tf = Math.min(P.tf * avg, T0 * 0.05);
      const T = T0 * Math.pow(Tf / T0, k / len);
      return delta <= 0 || env.rand() < Math.exp(-delta / T);
    };
  });
  /* ta: threshold accepting (Dueck & Scheuer 1990): accept every move that worsens the cost by less than a threshold that shrinks linearly to 0 */
  E.ta = walker((env, avg) => {
    const P = Object.assign({ th0: 0.05 }, env.params);
    return (delta, cur, it) => delta <= P.th0 * avg * (1 - (it - 1) / env.iters);
  });
  /* rtr: record-to-record travel (Dueck 1993): accept a move if the new cost stays within (1 + dev) of the best cost found (the record); dev shrinks linearly */
  E.rtr = walker((env) => {
    const P = Object.assign({ dev0: 0.02 }, env.params);
    return (delta, cur, it) => cur + delta <= env.bestO * (1 + P.dev0 * (1 - (it - 1) / env.iters)) + 1e-9;
  });
  /* tabu: tabu search (Glover 1989) with a randomised candidate list: one iteration samples cs random moves and applies the best one that is
   * not tabu (or that beats the best solution, aspiration).  Attribute: a customer that left route r may not re-enter r for `tenure` iterations. */
  E.tabu = (env, init) => {
    const I = env.I, rand = env.rand, ctx = ctxOf(I, env.cfg), P = Object.assign({ cs: 30, tenure: 8, spread: 8 }, env.params);
    const ls = new LS(I, init, ctx.nb), tabu = new Map(); let cur = solCost(I, init);
    const key = (c, r) => c * 1000003 + r;
    return {
      one() {
        let best = null;
        for (let q = 0; q < P.cs; q++) {
          const m = ls.randomMove(rand, KINDS_NEW); if (!m) continue;
          let isTabu = false;
          for (const pr of m.puts) { const e = tabu.get(key(pr[0], pr[1])); if (e !== undefined && e > env.it) { isTabu = true; break; } }
          if (isTabu && !(cur + m.delta < env.bestO - EPS)) continue;
          if (!best || m.delta < best.delta) best = m;
        }
        if (!best) return;
        ls.apply(best); cur += best.delta;
        for (const lv of best.leaves) tabu.set(key(lv[0], lv[1]), env.it + P.tenure + rint(rand, P.spread + 1));
        if (tabu.size > 60000) for (const [k, e] of tabu) if (e <= env.it) tabu.delete(k);
        if (cur < env.bestO - 1e-7) { const sol = ls.solution(); env.offer(sol); cur = solCost(I, sol); }
      },
      get current() { return ls.solution(); },
    };
  };
  /* vns: basic variable neighbourhood search (Mladenovic & Hansen 1997): shake with 2k random moves (k = 1..kmax), local search, move if better, else k + 1 */
  E.vns = (env, init) => {
    const I = env.I, rand = env.rand, ctx = ctxOf(I, env.cfg), P = Object.assign({ kmax: 5 }, env.params), ops = new Set(M.opsFor(I, env.cfg));
    let cur = copySol(init), curO = env.obj(cur), k = 1;
    return {
      one() {
        const ls = new LS(I, cur, ctx.nb), touched = M.shake(ls, 2 * k, rand, KINDS);
        ls.run(ops, rand, [...touched]);
        const cand = ls.solution(), o = env.obj(cand);
        if (o < curO - EPS) { cur = cand; curO = o; k = 1; env.offer(cand, o); } else k = k % P.kmax + 1;
      },
      get current() { return cur; },
    };
  };

  /* ================================================================== multi-start methods */
  /* grasp: greedy randomised adaptive search (Feo & Resende 1995): randomised nearest-neighbour construction (restricted candidate list alpha) + local search */
  E.grasp = (env, init) => {
    const I = env.I, ctx = ctxOf(I, env.cfg), P = Object.assign({ alpha: 0.2 }, env.params); let last = null;
    return { one() { last = M.descend(I, ctx, env, M.graspConstruct(I, ctx, env.rand, P.alpha)); env.offer(last); }, get current() { return last || env.bestSol; } };
  };
  /* msls: multi-start local search from random-key decodes (random priorities -> giant tour -> optimal split) */
  E.msls = (env, init) => {
    const I = env.I, ctx = ctxOf(I, env.cfg); let last = null;
    return { one() { last = M.descend(I, ctx, env, M.decodeKeys(I, ctx, M.randomKeys(I, env.rand))); env.offer(last); }, get current() { return last || env.bestSol; } };
  };

  /* ================================================================== destroy & repair methods */
  const D_NAMES = ['random', 'worst', 'related'], R_NAMES = ['greedy', 'regret2'];
  /* alns: adaptive large neighbourhood search (Ropke & Pisinger 2006): 3 destroy and 2 repair operators chosen by roulette wheel on weights adapted
   * every `seg` iterations from the scores (new best / better / accepted worse); simulated-annealing acceptance */
  E.alns = (env, init) => {
    const I = env.I, rand = env.rand, ctx = ctxOf(I, env.cfg), P = Object.assign({ t0: 0.1, tf: 0.001, seg: 100, rho: 0.1, s1: 33, s2: 9, s3: 3, qlo: 0.05, qhi: 0.2 }, env.params);
    const [qa, qb] = M.qRange(I, P.qlo, P.qhi);
    let cur = copySol(init), curO = env.obj(cur); const avg = solCost(I, cur) / (I.n + cur.routes.length);
    const T0 = P.t0 * avg, Tf = P.tf * avg, cool = Math.pow(Tf / T0, 1 / env.iters); let T = T0;
    const w = { d: [1, 1, 1], r: [1, 1] }, sc = { d: [0, 0, 0], r: [0, 0] }, us = { d: [0, 0, 0], r: [0, 0] };
    const roulette = ws => { let s = 0; ws.forEach(x => { s += x; }); let x = rand() * s; for (let i = 0; i < ws.length; i++) { x -= ws[i]; if (x <= 0) return i; } return ws.length - 1; };
    return {
      one() {
        const di = roulette(w.d), ri = roulette(w.r), q = qa + rint(rand, qb - qa + 1);
        const cand = M.destroyRepair(I, ctx, rand, cur, D_NAMES[di], R_NAMES[ri], q), o = env.obj(cand);
        let score = 0;
        if (o < curO - T * Math.log(1 - rand())) {
          if (o < env.bestO - EPS) { score = P.s1; env.offer(cand, o); } else if (o < curO - EPS) score = P.s2; else score = P.s3;
          cur = cand; curO = o;
        }
        sc.d[di] += score; sc.r[ri] += score; us.d[di]++; us.r[ri]++;
        env.stats['d:' + D_NAMES[di]] = (env.stats['d:' + D_NAMES[di]] || 0) + 1; env.stats['r:' + R_NAMES[ri]] = (env.stats['r:' + R_NAMES[ri]] || 0) + 1;
        if (env.it % P.seg === 0) for (const g of ['d', 'r']) for (let i = 0; i < w[g].length; i++) { if (us[g][i]) w[g][i] = Math.max(0.05, (1 - P.rho) * w[g][i] + P.rho * sc[g][i] / us[g][i]); sc[g][i] = 0; us[g][i] = 0; }
        T *= cool;
      },
      get current() { return cur; },
    };
  };
  /* lns: large neighbourhood search (Shaw 1998): the same operators chosen uniformly, only non-worsening solutions are accepted */
  E.lns = (env, init) => {
    const I = env.I, rand = env.rand, ctx = ctxOf(I, env.cfg), P = Object.assign({ qlo: 0.05, qhi: 0.2 }, env.params), [qa, qb] = M.qRange(I, P.qlo, P.qhi);
    let cur = copySol(init), curO = env.obj(cur);
    return {
      one() {
        const cand = M.destroyRepair(I, ctx, rand, cur, D_NAMES[rint(rand, 3)], R_NAMES[rint(rand, 2)], qa + rint(rand, qb - qa + 1)), o = env.obj(cand);
        if (o <= curO + 1e-9) { cur = cand; curO = o; env.offer(cand, o); }
      },
      get current() { return cur; },
    };
  };
  /* ig: iterated greedy (Ruiz & Stutzle 2007, here for routing): remove a fixed fraction of random customers, reinsert greedily, accept within an acceptance band */
  E.ig = (env, init) => {
    const I = env.I, rand = env.rand, ctx = ctxOf(I, env.cfg), P = Object.assign({ frac: 0.1, band: 0.002 }, env.params), q = Math.max(2, Math.round(P.frac * I.n));
    let cur = copySol(init), curO = env.obj(cur);
    return {
      one() {
        const cand = M.destroyRepair(I, ctx, rand, cur, 'random', 'greedy', q), o = env.obj(cand);
        if (o <= curO * (1 + P.band) + 1e-9) { cur = cand; curO = o; env.offer(cand, o); }
      },
      get current() { return cur; },
    };
  };


  /* ================================================================== upgraded variants (suffix -f), phase 1
   * Ports of the upgraded variants of the reference C++ implementation (cpp/src/methods_full.inc of VRP-Learn-core), which the
   * accompanying study compares.  They run on this engine's local search, so single runs differ from the C++ runs; the scheme,
   * the parameters and their meaning are the same.  One iteration = the unit given in the catalogue. */
  const lsCost = ls => { let c = 0; for (const R of ls.R) c += R.cost; return c; };
  /* rvnd: randomised variable neighbourhood descent (Subramanian et al. 2010): shift(1,0), shift(2,0), swap(1,1), swap(2,*), 2-opt* (and the depot
   * moves when there are several depots) in random order; a neighbourhood that does not improve leaves the list; after an improvement the
   * intra-route search (2-opt, Or-opt) runs and every neighbourhood returns.  Operators switched off on the Solver page are left out. */
  function rvnd(I, ctx, env, sol, dirty) {
    const allow = new Set(M.opsFor(I, env.cfg)), rand = env.rand;
    if (allow.has('swap')) allow.add('swap2'); if (allow.has('oropt')) allow.add('orintra');
    const all = [['relocate'], ['relocate', 'oropt'], ['swap'], ['swap', 'swap2'], ['twooptstar']];
    if (I.t > 1) all.push(['routedepot', 'depotswap']);
    const ls = new LS(I, sol, ctx.nb), dl = dirty ? [...dirty] : undefined;
    const run = ops => { const set = new Set(ops.filter(o => allow.has(o))); if (!set.size) return false; const b = lsCost(ls); ls.run(set, rand, dl); return lsCost(ls) < b - EPS; };
    const intra = ['twoopt', 'orintra'];
    run(intra);
    let list = all.slice();
    while (list.length) {
      const k = rint(rand, list.length);
      if (run(list[k])) { run(intra); list = all.slice(); } else list.splice(k, 1);
    }
    return ls.solution();
  }
  /* ils-f: multi-start iterated local search in the scheme of ILS-RVND (Subramanian et al. 2010; Penna, Subramanian & Ochi 2013): perturbation by
   * pmin + U{0..prange-1} random swap / shift moves + rvnd of the touched routes; only improvements of the start's incumbent are accepted; after
   * n + failfactor x routes failures a new start (randomised construction, restricted candidate list alpha + rvnd).  The set-partitioning phase is not included. */
  E['ils-f'] = (env, init) => {
    const I = env.I, rand = env.rand, ctx = ctxOf(I, env.cfg), P = Object.assign({ pmin: 2, prange: 3, failfactor: 5, alpha: 0.3 }, env.params);
    const maxFails = I.n + Math.floor(P.failfactor * Math.max(1, init.routes.filter(r => r.nodes.length).length));
    const pMin = Math.max(1, Math.round(P.pmin)), pRange = Math.max(1, Math.round(P.prange));
    let cur = copySol(init), curO = env.obj(cur), fails = 0;
    return {
      one() {
        if (env.it === 1 || fails >= maxFails) {
          cur = rvnd(I, ctx, env, env.it === 1 ? cur : M.graspConstruct(I, ctx, rand, P.alpha)); curO = env.obj(cur); env.offer(cur, curO); fails = 0; return;
        }
        const ls = new LS(I, cur, ctx.nb), touched = M.shake(ls, pMin + rint(rand, pRange), rand, ['swap', 'relocate']);
        if (!touched.size) { fails++; return; }
        const cand = rvnd(I, ctx, env, ls.solution(), touched), o = env.obj(cand);
        if (o < curO - EPS) { cur = cand; curO = o; fails = 0; env.offer(cur, curO); } else fails++;
      },
      get current() { return cur; },
    };
  };
  /* sa-f: simulated annealing with the cooling scheme of Osman (1993): start and final temperature = largest and smallest positive cost change among
   * 5000 sampled moves (the latter not below tfloor x mean edge); T <- T / (1 + beta T) after every move; after resetfactor x n consecutive rejections
   * T is reset to max(T_reset / 2, T at which the best solution was found).  Moves as in sa. */
  E['sa-f'] = (env, init) => {
    const I = env.I, rand = env.rand, ctx = ctxOf(I, env.cfg), P = Object.assign({ resetfactor: 20, tfloor: 0.002 }, env.params);
    const ls = new LS(I, init, ctx.nb); let cur = solCost(I, init), dmax = 0, dmin = INF;
    for (let k = 0; k < 5000; k++) { const m = ls.randomMove(rand, KINDS_NEW); if (m && m.delta > 1e-9) { dmax = Math.max(dmax, m.delta); dmin = Math.min(dmin, m.delta); } }
    if (dmax <= 0) { dmax = 1; dmin = 0.01; }
    dmin = Math.max(dmin, Math.min(dmax, P.tfloor * cur / (I.n + init.routes.filter(r => r.nodes.length).length)));
    const Ts = dmax, Tf = dmin, beta = (Ts - Tf) / (Math.max(1, env.iters) * Ts * Tf), resetAfter = Math.max(1, Math.floor(P.resetfactor * I.n));
    let temp = Ts, Treset = Ts, Tbest = Tf, rejected = 0;
    return {
      one() {
        let taken = false; const m = ls.randomMove(rand, KINDS_NEW);
        if (m && (m.delta <= 0 || rand() < Math.exp(-m.delta / temp))) {
          ls.apply(m); cur += m.delta; taken = true;
          if (cur < env.bestO - 1e-7) { const sol = ls.solution(); env.offer(sol); cur = solCost(I, sol); Tbest = temp; }
        }
        temp = temp / (1 + beta * temp);
        if (taken) rejected = 0; else if (++rejected >= resetAfter) { Treset = Math.max(Treset / 2, Tbest); temp = Treset; rejected = 0; }
      },
      get current() { return ls.solution(); },
    };
  };
  /* vns-f: variable neighbourhood search with CROSS-exchange shaking and annealing-type acceptance (Hemmelmayr, Doerner & Hartl 2009): shaking k = 1..kmax
   * exchanges a segment of up to k customers of one route with a segment of 0..k customers of a nearby route, then local search of the two routes;
   * a worse solution is accepted with probability exp(-increase / T), T falling linearly from t0 x mean edge to 0; k returns to 1 after an improvement. */
  function shakeCross(I, ctx, sol, k, rand) {
    const routes = sol.routes.filter(r => r.nodes.length), where = new Int32Array(I.n).fill(-1), pos = new Int32Array(I.n);
    routes.forEach((r, ri) => r.nodes.forEach((c, p) => { where[c] = ri; pos[c] = p; }));
    const ok = (d, nodes) => { let q = 0, sv = 0; for (const c of nodes) { q += I.dem[c]; sv += I.srv[c]; } return q <= I.Q[d] + EPS && (nodes.length ? rCost(I, d, nodes) : 0) + sv <= I.Dmax[d] + EPS; };
    for (let attempt = 0; attempt < 30; attempt++) {
      const u = rint(rand, I.n), nb = ctx.nb[u]; if (!nb.length) return null;
      const v = nb[rint(rand, nb.length)], ra = where[u], rb = where[v]; if (ra === rb) continue;
      const a = routes[ra].nodes, b = routes[rb].nodes, i = pos[u], j = pos[v];
      const la = 1 + rint(rand, Math.min(k, a.length - i)), lb = rint(rand, Math.min(k, b.length - j) + 1);
      const na = a.slice(0, i).concat(b.slice(j, j + lb), a.slice(i + la)), nb2 = b.slice(0, j).concat(a.slice(i, i + la), b.slice(j + lb));
      if (!ok(routes[ra].d, na) || !ok(routes[rb].d, nb2)) continue;
      const out = routes.map(r => ({ d: r.d, nodes: r.nodes }));
      out[ra] = { d: routes[ra].d, nodes: na }; out[rb] = { d: routes[rb].d, nodes: nb2 };
      return { sol: { routes: out.filter(r => r.nodes.length) }, touched: na.concat(nb2) };
    }
    return null;
  }
  E['vns-f'] = (env, init) => {
    const I = env.I, rand = env.rand, ctx = ctxOf(I, env.cfg), P = Object.assign({ kmax: 6, t0: 0.5 }, env.params), kmax = Math.max(1, Math.round(P.kmax));
    let cur = null, curO = INF, T0 = 0, k = 1;
    return {
      one() {
        if (!cur) {                                              // the first descent belongs to iteration 1
          cur = M.descend(I, ctx, env, copySol(init)); curO = env.obj(cur); env.offer(cur, curO);
          T0 = P.t0 * solCost(I, cur) / (I.n + cur.routes.length);
        }
        const sh = shakeCross(I, ctx, cur, k, rand);
        if (!sh) { k = k % kmax + 1; return; }
        const cand = M.descend(I, ctx, env, sh.sol, sh.touched), o = env.obj(cand), temp = T0 * (1 - (env.it - 1) / env.iters), better = o < curO - EPS;
        if (better || (temp > 0 && rand() < Math.exp(-(o - curO) / temp))) { cur = cand; curO = o; env.offer(cur, curO); }
        k = better ? 1 : k % kmax + 1;
      },
      get current() { return cur || init; },
    };
  };
  /* ig-f: iterated greedy with local search and constant-temperature acceptance (Ruiz & Stutzle 2007): remove frac x n random customers (2..60),
   * reinsert them by cheapest insertion in random order, local search of the reinserted customers; a worse solution is accepted with probability
   * exp(-increase / T), T = temp x mean edge (constant). */
  E['ig-f'] = (env, init) => {
    const I = env.I, rand = env.rand, ctx = ctxOf(I, env.cfg), P = Object.assign({ frac: 0.1, temp: 0.05 }, env.params);
    const q = Math.max(Math.min(2, I.n - 1), Math.min(60, Math.floor(P.frac * I.n + 0.5)));
    let cur = null, curO = INF, temp = 0;
    return {
      one() {
        if (!cur) { cur = M.descend(I, ctx, env, copySol(init)); curO = env.obj(cur); env.offer(cur, curO); temp = P.temp * solCost(I, cur) / (I.n + cur.routes.length); }
        const Pt = M.mkPart(I, cur), rm = M.DESTROY.random(Pt, q, rand); M.compact(Pt);
        M.REPAIR.greedy(Pt, rm.slice(), rand); M.compact(Pt);
        const cand = M.descend(I, ctx, env, M.partSol(Pt), rm), o = env.obj(cand);
        if (o < curO - EPS || rand() < Math.exp(-(o - curO) / temp)) { cur = cand; curO = o; env.offer(cur, curO); }
      },
      get current() { return cur || init; },
    };
  };
  
  /* ================================================================== population methods */
  /* chromosome helpers: giant tour (permutation) + depot genes (0 = nearest depot, 1 = second nearest) */
  const depGenes = (I, ctx, sol) => {
    const g = new Uint8Array(I.n);
    if (I.t > 1) sol.routes.forEach(r => r.nodes.forEach(c => { g[c] = ctx.depotOrder[c][1] === r.d ? 1 : 0; }));
    return g;
  };
  const decodeChrom = (I, ctx, tour, dep) => {
    const keys = new Float64Array(M.keyLen(I)); tour.forEach((c, p) => { keys[c] = p; });
    if (I.t > 1) for (let c = 0; c < I.n; c++) keys[I.n + c] = dep[c] ? 0.9 : 0.1;
    return M.decodeKeys(I, ctx, keys);
  };
  const mkInd = (I, ctx, env, sol) => ({ sol, o: env.obj(sol), tour: M.giantTour(I, sol), dep: depGenes(I, ctx, sol) });
  const randomStart = (I, ctx, env) => M.descend(I, ctx, env, M.decodeKeys(I, ctx, M.randomKeys(I, env.rand)));
  /* broken-pairs distance between two giant tours = adjacent pairs of a that are not adjacent in b */
  function brokenPairs(a, b) {
    const n = b.length, l = new Int32Array(n).fill(-1), r = new Int32Array(n).fill(-1);
    for (let i = 0; i < n; i++) { if (i) l[b[i]] = b[i - 1]; if (i + 1 < n) r[b[i]] = b[i + 1]; }
    let d = 0; for (let i = 0; i + 1 < a.length; i++) { const x = a[i], y = a[i + 1]; if (l[x] !== y && r[x] !== y) d++; }
    return d;
  }
  /* path relinking on permutations: move a towards b by position swaps; returns the tours at the given fractions of the path */
  function relink(a, b, fracs) {
    const n = a.length, cur = a.slice(), pos = new Int32Array(n); for (let p = 0; p < n; p++) pos[cur[p]] = p;
    const sw = [];
    for (let i = 0; i < n; i++) if (cur[i] !== b[i]) { const j = pos[b[i]], x = cur[i]; cur[i] = cur[j]; cur[j] = x; pos[cur[i]] = i; pos[cur[j]] = j; sw.push(i, j); }
    const S = sw.length / 2, out = []; if (S < 2) return out;
    for (const f of fracs) {
      const k = Math.max(1, Math.min(S - 1, Math.round(f * S))), t = a.slice();
      for (let s = 0; s < k; s++) { const i = sw[2 * s], j = sw[2 * s + 1], x = t[i]; t[i] = t[j]; t[j] = x; }
      out.push(t);
    }
    return out;
  }

  /* ga: memetic genetic algorithm (steady state).  Chromosome = giant tour + depot genes; binary tournament, order crossover (OX) on the tour,
   * uniform crossover on the depot genes, swap mutation, optimal split decoding, descent on every child; a child replaces the worst individual
   * if it is better and not a duplicate (Prins 2004 style memetic algorithm; depot genes as in MJL16/Z24 for the multi-depot case). */
  E.ga = (env, init) => {
    const I = env.I, rand = env.rand, ctx = ctxOf(I, env.cfg), P = Object.assign({ pop: 20, tourn: 2, pmut: 0.1, pls: 1 }, env.params);
    const pop = [mkInd(I, ctx, env, copySol(init))]; let last = null;
    const pick = () => { let b = pop[rint(rand, pop.length)]; for (let k = 1; k < P.tourn; k++) { const c = pop[rint(rand, pop.length)]; if (c.o < b.o) b = c; } return b; };
    return {
      one() {
        if (pop.length < P.pop) { last = randomStart(I, ctx, env); env.offer(last); pop.push(mkInd(I, ctx, env, last)); return; }
        const p1 = pick(); let p2 = pick(); for (let t = 0; t < 5 && p2 === p1; t++) p2 = pick();
        const tour = M.orderCrossover(p1.tour, p2.tour, rand), dep = new Uint8Array(I.n);
        for (let c = 0; c < I.n; c++) dep[c] = rand() < 0.5 ? p1.dep[c] : p2.dep[c];
        if (rand() < P.pmut) { const i = rint(rand, I.n), j = rint(rand, I.n), x = tour[i]; tour[i] = tour[j]; tour[j] = x; if (I.t > 1) dep[tour[i]] ^= 1; }
        let s = decodeChrom(I, ctx, tour, dep);
        if (rand() < P.pls) s = M.descend(I, ctx, env, s);
        env.offer(s); last = s;
        const ind = mkInd(I, ctx, env, s); let w = 0; for (let i = 1; i < pop.length; i++) if (pop[i].o > pop[w].o) w = i;
        if (ind.o < pop[w].o - EPS && !pop.some(x => Math.abs(x.o - ind.o) < 1e-7)) pop[w] = ind;
      },
      get current() { return last || env.bestSol; },
    };
  };

  /* aco: MAX-MIN ant system (Stuetzle & Hoos 2000) with arc pheromones for routing (Bullnheimer, Hartl & Strauss 1999).  One iteration = one ant:
   * probabilistic nearest-neighbour construction (weights tau^alpha * (1/d)^beta over the unrouted feasible customers among the k nearest), then descent.
   * Every `ants` ants the pheromone evaporates and the colony-best (every 5th cycle: the global-best) solution deposits 1/cost; tau is kept in [tmin, tmax]. */
  E.aco = (env, init) => {
    const I = env.I, rand = env.rand, ctx = ctxOf(I, env.cfg), N = I.N, D = I.D, P = Object.assign({ alpha: 1, beta: 3, rho: 0.1, ants: 10, k: 20 }, env.params);
    const tau = new Float32Array(N * N); let glob = { s: copySol(init), o: env.obj(init) };
    let tmax = 1 / (P.rho * glob.o), tmin = tmax / (2 * I.n), colony = [], cycle = 0, last = null; tau.fill(tmax);
    const grp = new Int32Array(I.n), groups = []; for (let d = 0; d < I.t; d++) groups.push([]);
    for (let c = 0; c < I.n; c++) { grp[c] = ctx.depotOrder[c][0]; groups[grp[c]].push(c); }
    const deposit = (sol, amt) => { for (const r of sol.routes) { let a = I.n + r.d; for (const c of r.nodes) { tau[a * N + c] += amt; tau[c * N + a] += amt; a = c; } const e = I.n + r.d; tau[a * N + e] += amt; tau[e * N + a] += amt; } };
    function construct() {
      const un = new Uint8Array(I.n).fill(1), routes = [];
      for (let d = 0; d < I.t; d++) {
        const dn = I.n + d, G = groups[d]; let remaining = G.length;
        while (remaining > 0) {
          const cur = []; let pos = dn, q = 0, dur = 0;
          for (;;) {
            const cand = [], w = []; let tot = 0;
            const scan = c => {
              if (!un[c] || grp[c] !== d) return;
              if (q + I.dem[c] > I.Q[d] + EPS || dur + D[pos * N + c] + I.srv[c] + D[c * N + dn] > I.Dmax[d] + EPS) return;
              const x = Math.pow(tau[pos * N + c], P.alpha) * Math.pow(1 / (D[pos * N + c] + 1e-9), P.beta); cand.push(c); w.push(x); tot += x;
            };
            if (pos !== dn) { const a = ctx.adj[pos], m = Math.min(P.k, a.length); for (let i = 0; i < m; i++) scan(a[i]); }
            if (!cand.length) for (const c of G) scan(c);
            if (!cand.length) break;
            let x = rand() * tot, pi = cand.length - 1; for (let i = 0; i < cand.length; i++) { x -= w[i]; if (x <= 0) { pi = i; break; } }
            const c = cand[pi]; un[c] = 0; remaining--; cur.push(c); q += I.dem[c]; dur += D[pos * N + c] + I.srv[c]; pos = c;
          }
          if (!cur.length) { const c = G.find(x => un[x]); un[c] = 0; remaining--; cur.push(c); }
          routes.push({ d, nodes: cur });
        }
      }
      return repairFleet(I, { routes });
    }
    return {
      one() {
        const s = M.descend(I, ctx, env, construct()), o = env.obj(s); env.offer(s, o); last = s; colony.push({ s, o });
        if (colony.length >= P.ants) {
          let b = colony[0]; for (const x of colony) if (x.o < b.o) b = x;
          if (b.o < glob.o) glob = b;
          cycle++; for (let i = 0; i < tau.length; i++) tau[i] *= 1 - P.rho;
          const dep = (cycle % 5 === 0 ? glob : b); deposit(dep.s, 1 / dep.o);
          tmax = 1 / (P.rho * glob.o); tmin = tmax / (2 * I.n);
          for (let i = 0; i < tau.length; i++) { if (tau[i] > tmax) tau[i] = tmax; else if (tau[i] < tmin) tau[i] = tmin; }
          colony = [];
        }
      },
      get current() { return last || env.bestSol; },
    };
  };

  /* grasppr: GRASP with path relinking and an elite pool (Resende & Ribeiro; Prins, Prodhon & Wolfler Calvo 2006).  One iteration = one randomised
   * construction + descent, then a forward relinking of the local optimum towards a random elite solution on giant tours (positions swapped one by
   * one); the intermediate tours at 25/50/75 % of the path are split optimally, the best one is improved by descent and offered to the elite pool. */
  E.grasppr = (env, init) => {
    const I = env.I, rand = env.rand, ctx = ctxOf(I, env.cfg), P = Object.assign({ alpha: 0.2, elite: 8 }, env.params);
    const elite = [mkInd(I, ctx, env, copySol(init))]; let last = null;
    const add = ind => {
      if (elite.some(x => Math.abs(x.o - ind.o) < 1e-7)) return;
      if (elite.length < P.elite) { elite.push(ind); return; }
      let w = 0; for (let i = 1; i < elite.length; i++) if (elite[i].o > elite[w].o) w = i;
      if (ind.o < elite[w].o - EPS) elite[w] = ind;
    };
    return {
      one() {
        const x = M.descend(I, ctx, env, M.graspConstruct(I, ctx, rand, P.alpha)); env.offer(x); last = x;
        const X = mkInd(I, ctx, env, x), Y = elite[rint(rand, elite.length)];
        const mids = relink(X.tour, Y.tour, [0.25, 0.5, 0.75]);
        let bs = null, bo = INF;
        for (const t of mids) { const s = M.decodeTour(I, ctx, t), o = env.obj(s); if (o < bo) { bo = o; bs = s; } }
        add(X);
        if (bs) { const s = M.descend(I, ctx, env, bs); env.offer(s); last = s; add(mkInd(I, ctx, env, s)); }
      },
      get current() { return last || env.bestSol; },
    };
  };

  /* scatter: scatter search (Glover 1998; Martí, Laguna & Glover 2006).  Diversified pool of random-decode local optima -> reference set of b1 best + b2 most
   * distant (broken-pairs distance) -> every pair is combined by path relinking (midpoint of the path in a random direction) -> descent -> the reference set is rebuilt
   * from the old set plus the children; when it no longer changes, the b2 diverse members are regenerated.  One iteration = one combination or one new pool member. */
  E.scatter = (env, init) => {
    const I = env.I, rand = env.rand, ctx = ctxOf(I, env.cfg), P = Object.assign({ b1: 6, b2: 4, pool: 16 }, env.params);
    let pool = [mkInd(I, ctx, env, copySol(init))], ref = [], queue = [], cands = [], phase = 'init', regen = 0, last = null;
    const select = set => {
      const sorted = set.slice().sort((a, b) => a.o - b.o), out = [];
      for (const x of sorted) { if (out.length >= P.b1) break; if (!out.some(y => Math.abs(y.o - x.o) < 1e-7)) out.push(x); }
      let rest = sorted.filter(x => !out.includes(x));
      while (out.length < P.b1 + P.b2 && rest.length) {
        let bi = 0, bd = -1; rest.forEach((x, i) => { let m = INF; for (const y of out) m = Math.min(m, brokenPairs(x.tour, y.tour)); if (m > bd) { bd = m; bi = i; } });
        out.push(rest[bi]); rest = rest.filter((_, i) => i !== bi);
      }
      return out;
    };
    const makeQueue = () => { queue = []; for (let i = 0; i < ref.length; i++) for (let j = i + 1; j < ref.length; j++) if (ref[i].isNew || ref[j].isNew) queue.push([ref[i], ref[j]]); shuffleQ(queue); };
    const shuffleQ = q => M.shuffle(q, rand);
    return {
      one() {
        if (phase === 'init') {
          const s = randomStart(I, ctx, env); env.offer(s); last = s; pool.push(mkInd(I, ctx, env, s));
          if (pool.length >= P.pool) { ref = select(pool); ref.forEach(x => { x.isNew = true; }); makeQueue(); phase = 'comb'; }
          return;
        }
        if (phase === 'regen') {
          const s = randomStart(I, ctx, env); env.offer(s); last = s; const ind = mkInd(I, ctx, env, s); ind.isNew = true; ref.push(ind);
          if (++regen >= P.b2) { ref = select(ref); makeQueue(); phase = 'comb'; }
          return;
        }
        if (!queue.length) {                                        // reference-set update
          const old = new Set(ref), merged = ref.concat(cands); cands = [];
          const next = select(merged); let changed = false;
          next.forEach(x => { if (!old.has(x)) { x.isNew = true; changed = true; } else x.isNew = false; });
          ref.forEach(x => { if (!next.includes(x)) x.isNew = false; });
          ref = next;
          if (changed) { makeQueue(); } else { ref = ref.slice(0, P.b1); ref.forEach(x => { x.isNew = false; }); regen = 0; phase = 'regen'; }
          if (!queue.length && phase === 'comb') { ref.forEach(x => { x.isNew = true; }); makeQueue(); }
          return;
        }
        const pair = queue.pop(), fwd = rand() < 0.5, A = fwd ? pair[0] : pair[1], B = fwd ? pair[1] : pair[0];
        const mid = relink(A.tour, B.tour, [0.5]);
        const tour = mid.length ? mid[0] : M.orderCrossover(A.tour, B.tour, rand);
        const s = M.descend(I, ctx, env, M.decodeTour(I, ctx, tour)); env.offer(s); last = s; cands.push(mkInd(I, ctx, env, s));
      },
      get current() { return last || env.bestSol; },
    };
  };

  /* ================================================================== random-key methods */
  /* A key vector in [0,1]^n (and a second block of n depot keys for several depots) is decoded: customers sorted by key form a giant tour per depot,
   * split optimally into routes (M.decodeKeys).  All four methods share this decoder; their fitness is the decoded objective, the optional descent
   * (probability pls, default 0.05) only improves the reported solution (Baldwinian use: the keys are not changed). */
  function keyEval(env, ctx, pls) {
    const I = env.I;
    return keys => {
      const s = M.decodeKeys(I, ctx, keys), o = env.obj(s); env.offer(s, o);
      if (pls > 0 && env.rand() < pls) env.offer(M.descend(I, ctx, env, s));
      return o;
    };
  }
  const seedKeys = (I, ctx, sol) => {                           // encode a solution as keys (position in the giant tour / n; depot keys by nearest / second nearest)
    const k = new Float64Array(M.keyLen(I)), t = M.giantTour(I, sol), g = depGenes(I, ctx, sol);
    t.forEach((c, p) => { k[c] = (p + 0.5) / I.n; });
    if (I.t > 1) for (let c = 0; c < I.n; c++) k[I.n + c] = g[c] ? 0.9 : 0.1;
    return k;
  };

  /* brkga: biased random-key GA (Goncalves & Resende 2011): population p, elite fraction pe, mutant fraction pm, each child gene taken from an elite parent with probability rho.
   * One iteration = one decoded individual (the elite is copied for free into the next generation). */
  E.brkga = (env, init) => {
    const I = env.I, rand = env.rand, ctx = ctxOf(I, env.cfg), P = Object.assign({ pop: 30, pe: 0.2, pm: 0.15, rho: 0.7, pls: 0.05 }, env.params);
    const dim = M.keyLen(I), ne = Math.max(1, Math.round(P.pe * P.pop)), nm = Math.round(P.pm * P.pop), ev = keyEval(env, ctx, P.pls);
    let cur = [], nxt = null, last = null;
    const mk = k => ({ keys: k, o: ev(k) }), sortCur = () => cur.sort((a, b) => a.o - b.o);
    return {
      one() {
        if (!nxt) {
          cur.push(mk(cur.length === 0 ? seedKeys(I, ctx, init) : M.randomKeys(I, rand)));
          if (cur.length >= P.pop) { sortCur(); nxt = cur.slice(0, ne); }
          return;
        }
        const idx = nxt.length - ne, nOff = P.pop - ne; let k;
        if (idx >= nOff - nm) k = M.randomKeys(I, rand);
        else { const e = cur[rint(rand, ne)], o = cur[ne + rint(rand, P.pop - ne)]; k = new Float64Array(dim); for (let i = 0; i < dim; i++) k[i] = rand() < P.rho ? e.keys[i] : o.keys[i]; }
        nxt.push(mk(k));
        if (nxt.length >= P.pop) { cur = nxt; sortCur(); nxt = cur.slice(0, ne); }
      },
      get current() { return env.bestSol; },
    };
  };
  /* pso: random-key particle swarm (Eberhart & Kennedy 1995; the coding of Tasgetiren et al. 2007): inertia w from 0.9 to 0.4, c1 = c2 = 1.5, velocity clamped to +-0.5, positions wrapped modulo 1. */
  E.pso = (env, init) => {
    const I = env.I, rand = env.rand, ctx = ctxOf(I, env.cfg), P = Object.assign({ swarm: 20, w0: 0.9, w1: 0.4, c1: 1.5, c2: 1.5, vmax: 0.5, pls: 0.05 }, env.params);
    const dim = M.keyLen(I), ev = keyEval(env, ctx, P.pls), sw = []; let gb = null;
    return {
      one() {
        if (sw.length < P.swarm) {
          const x = sw.length === 0 ? seedKeys(I, ctx, init) : M.randomKeys(I, rand), v = new Float64Array(dim); for (let i = 0; i < dim; i++) v[i] = (rand() - 0.5) * P.vmax;
          const o = ev(x), p = { x, v, pb: x.slice(), po: o }; sw.push(p); if (!gb || o < gb.o) gb = { k: x.slice(), o };
          return;
        }
        const p = sw[(env.it - 1) % P.swarm], w = P.w0 + (P.w1 - P.w0) * Math.min(1, env.it / env.iters);
        for (let i = 0; i < dim; i++) {
          let v = w * p.v[i] + P.c1 * rand() * (p.pb[i] - p.x[i]) + P.c2 * rand() * (gb.k[i] - p.x[i]);
          v = Math.max(-P.vmax, Math.min(P.vmax, v)); p.v[i] = v; const x = p.x[i] + v; p.x[i] = x - Math.floor(x);
        }
        const o = ev(p.x);
        if (o < p.po) { p.po = o; p.pb = p.x.slice(); }
        if (o < gb.o) gb = { k: p.x.slice(), o };
      },
      get current() { return env.bestSol; },
    };
  };
  /* de: differential evolution DE/rand/1/bin (Storn & Price 1997) on the keys, F = 0.5, CR = 0.9, mutant keys wrapped modulo 1; one iteration = one trial vector. */
  E.de = (env, init) => {
    const I = env.I, rand = env.rand, ctx = ctxOf(I, env.cfg), P = Object.assign({ np: 20, F: 0.5, CR: 0.9, pls: 0.05 }, env.params);
    const dim = M.keyLen(I), ev = keyEval(env, ctx, P.pls), pop = []; let tgt = 0;
    return {
      one() {
        if (pop.length < P.np) { const x = pop.length === 0 ? seedKeys(I, ctx, init) : M.randomKeys(I, rand); pop.push({ x, o: ev(x) }); return; }
        const i = tgt; tgt = (tgt + 1) % P.np;
        let a, b, c; do { a = rint(rand, P.np); } while (a === i); do { b = rint(rand, P.np); } while (b === i || b === a); do { c = rint(rand, P.np); } while (c === i || c === a || c === b);
        const jr = rint(rand, dim), t = new Float64Array(dim);
        for (let j = 0; j < dim; j++) {
          if (rand() < P.CR || j === jr) { const v = pop[a].x[j] + P.F * (pop[b].x[j] - pop[c].x[j]); t[j] = v - Math.floor(v); } else t[j] = pop[i].x[j];
        }
        const o = ev(t); if (o <= pop[i].o) pop[i] = { x: t, o };
      },
      get current() { return env.bestSol; },
    };
  };
  /* rkrs: random-key random search - the control baseline of the random-key family: every iteration draws a fresh uniform key vector, decodes it and keeps the best; no evolution, no descent. */
  E.rkrs = (env, init) => {
    const I = env.I, ctx = ctxOf(I, env.cfg), ev = keyEval(env, ctx, 0);
    return { one() { ev(M.randomKeys(I, env.rand)); }, get current() { return env.bestSol; } };
  };

  
  /* ================================================================== upgraded variants (suffix -f), phase 2: population and random-key methods */
  /* savings pairs over the granular neighbourhood (25 nearest customers, same nearest depot) and biased-randomised Clarke-Wright
   * (Juan et al. 2010 in spirit): the list is scanned by decreasing saving, a feasible merge is skipped with probability alpha, further passes complete it */
  const savCache = new WeakMap();
  function savingsData(I, ctx) {
    let S = savCache.get(I); if (S) return S;
    const N = I.N, D = I.D, grp = new Int32Array(I.n), seen = new Set(), pairs = [];
    for (let c = 0; c < I.n; c++) grp[c] = ctx.depotOrder[c][0];
    for (let i = 0; i < I.n; i++) {
      const dn = I.n + grp[i]; let taken = 0;
      for (const j of ctx.adj[i]) {
        if (taken++ >= 25) break;
        const key = i < j ? i * I.n + j : j * I.n + i;
        if (grp[j] !== grp[i] || seen.has(key)) continue;
        seen.add(key); pairs.push({ i, j, s: D[dn * N + i] + D[dn * N + j] - D[i * N + j] });
      }
    }
    pairs.sort((a, b) => b.s - a.s);                               // stable in V8
    S = { grp, pairs }; savCache.set(I, S); return S;
  }
  function savingsRandomised(I, S, alpha, rand) {
    const N = I.N, D = I.D, rid = new Int32Array(I.n), routes = [], load = new Float64Array(I.n), dur = new Float64Array(I.n), dead = new Uint8Array(S.pairs.length);
    for (let c = 0; c < I.n; c++) { rid[c] = c; routes.push([c]); load[c] = I.dem[c]; dur[c] = 2 * D[(I.n + S.grp[c]) * N + c] + I.srv[c]; }
    const valid = p => {
      const ri = rid[p.i], rj = rid[p.j], d = S.grp[p.i], a = routes[ri], b = routes[rj];
      if (ri === rj) return false;
      if ((a[0] !== p.i && a[a.length - 1] !== p.i) || (b[0] !== p.j && b[b.length - 1] !== p.j)) return false;
      if (load[ri] + load[rj] > I.Q[d] + EPS) return false;
      return dur[ri] + dur[rj] - p.s <= I.Dmax[d] + EPS;
    };
    for (let pass = 0; ; pass++) {
      let merged = false;
      for (let k = 0; k < S.pairs.length; k++) {
        if (dead[k]) continue; const p = S.pairs[k];
        if (!valid(p)) { dead[k] = 1; continue; }
        if (pass === 0 && rand() < alpha) continue;
        const ri = rid[p.i], rj = rid[p.j]; let a = routes[ri], b = routes[rj];
        if (a[a.length - 1] !== p.i) a.reverse();
        if (b[0] !== p.j) b.reverse();
        for (const c of b) rid[c] = ri;
        routes[ri] = a.concat(b); routes[rj] = []; load[ri] += load[rj]; dur[ri] += dur[rj] - p.s;
        dead[k] = 1; merged = true;
      }
      if (pass > 0 && !merged) break;
    }
    return repairFleet(I, { routes: routes.filter(r => r.length).map(r => ({ d: S.grp[r[0]], nodes: r })) });
  }
  /* grasppr-f: GRASP with evolutionary path relinking (Resende & Ribeiro 2005; Resende & Werneck 2004): randomised Clarke-Wright + local search,
   * relinking with an elite solution drawn with probability proportional to its distance, in both directions, at 20/40/60/80 % of the path; the best
   * intermediate solution is improved; elite pool with a distance-based replacement; with probability pevo two elite solutions are relinked instead. */
  E['grasppr-f'] = (env, init) => {
    const I = env.I, rand = env.rand, ctx = ctxOf(I, env.cfg), P = Object.assign({ alpha: 0.2, elite: 10, pevo: 0.1 }, env.params);
    const S = savingsData(I, ctx), size = Math.max(2, Math.round(P.elite)), fracs = [0.2, 0.4, 0.6, 0.8];
    const elite = [mkInd(I, ctx, env, copySol(init))]; let last = null;
    const add = x => {
      let nearest = -1, nd = INF, worst = 0;
      for (let i = 0; i < elite.length; i++) {
        const d = brokenPairs(x.tour, elite[i].tour);
        if (d === 0 || Math.abs(elite[i].o - x.o) < 1e-7) return;
        if (elite[i].o >= x.o && d < nd) { nd = d; nearest = i; }
        if (elite[i].o > elite[worst].o) worst = i;
      }
      if (elite.length < size) { elite.push(x); return; }
      if (x.o < elite[worst].o - EPS) elite[nearest >= 0 ? nearest : worst] = x;
    };
    const relinkBoth = (a, b) => {
      let bs = null, bo = INF;
      for (let dir = 0; dir < 2; dir++) for (const t of relink(dir ? b : a, dir ? a : b, fracs)) { const s = M.decodeTour(I, ctx, t), o = env.obj(s); if (o < bo) { bo = o; bs = s; } }
      if (bs) { const s = M.descend(I, ctx, env, bs); env.offer(s); last = s; add(mkInd(I, ctx, env, s)); }
    };
    return {
      one() {
        if (elite.length >= 3 && rand() < P.pevo) {
          const a = rint(rand, elite.length); let b = rint(rand, elite.length - 1); if (b >= a) b++;
          relinkBoth(elite[a].tour, elite[b].tour);
        } else {
          const x = M.descend(I, ctx, env, savingsRandomised(I, S, P.alpha, rand)); env.offer(x); last = x;
          const X = mkInd(I, ctx, env, x), wgt = elite.map(e => 1 + brokenPairs(X.tour, e.tour)); let r = rand() * wgt.reduce((u, w) => u + w, 0), y = elite.length - 1;
          for (let i = 0; i < elite.length; i++) { r -= wgt[i]; if (r <= 0) { y = i; break; } }
          const ty = elite[y].tour; add(X); relinkBoth(X.tour, ty);
        }
      },
      get current() { return last || env.bestSol; },
    };
  };
  /* scatter-f: scatter search with a common-arc combination and dynamic reference-set update (Russell & Chiang 2006; Marti, Laguna & Glover 2006):
   * customers of A without an arc in common with B are removed and reinserted by regret-2, then local search; a child better than the worst member enters
   * the reference set (b solutions) at once and is combined with every member; when no pair is left the bdiv worst members are replaced by the most
   * distant of 2 bdiv new random-start local optima. */
  E['scatter-f'] = (env, init) => {
    const I = env.I, rand = env.rand, ctx = ctxOf(I, env.cfg), P = Object.assign({ b: 10, bdiv: 4 }, env.params), N = I.n + I.t;
    const b = Math.max(3, Math.round(P.b)), bDiv = Math.max(1, Math.min(b - 2, Math.round(P.bdiv)));
    let nextId = 0, ref = [], fresh = [], queue = [], toStart = b - 1, last = null;
    const member = s => ({ ind: mkInd(I, ctx, env, s), id: nextId++ });
    const pairsWith = id => { for (const m of ref) if (m.id !== id) queue.push([id, m.id]); };
    const find = id => ref.find(m => m.id === id) || null;
    const combine = (A, B) => {
      const arcs = new Set(), key = (x, y) => (x < y ? x * N + y : y * N + x);
      for (const r of B.routes) { let a = I.n + r.d; for (const c of r.nodes) { arcs.add(key(a, c)); a = c; } arcs.add(key(a, I.n + r.d)); }
      const Pt = M.mkPart(I, A); let rm = [];
      for (const R of Pt.routes) { const dn = I.n + R.d, L = R.nodes.length; for (let i = 0; i < L; i++) { const c = R.nodes[i], pv = i ? R.nodes[i - 1] : dn, nx = i + 1 < L ? R.nodes[i + 1] : dn; if (!arcs.has(key(pv, c)) && !arcs.has(key(c, nx))) rm.push(c); } }
      if (!rm.length) { const all = []; for (let c = 0; c < I.n; c++) all.push(c); M.shuffle(all, rand); rm = all.slice(0, Math.max(1, Math.floor(I.n / 10))); }
      for (const c of rm) M.removeCust(Pt, c); M.compact(Pt);
      M.REPAIR.regret2(Pt, rm.slice(), rand); M.compact(Pt);
      return M.descend(I, ctx, env, M.partSol(Pt), rm);
    };
    ref.push(member(copySol(init)));
    return {
      one() {
        for (;;) {
          if (toStart > 0) {
            const s = randomStart(I, ctx, env); env.offer(s); last = s; fresh.push(member(s));
            if (--toStart === 0) {
              const want = Math.min(b - ref.length, fresh.length);
              for (let k = 0; k < want; k++) {
                let bi = 0, bd = -1;
                for (let i = 0; i < fresh.length; i++) { let md = INF; for (const m of ref) md = Math.min(md, brokenPairs(fresh[i].ind.tour, m.ind.tour)); if (md > bd) { bd = md; bi = i; } }
                ref.push(fresh[bi]); fresh.splice(bi, 1); pairsWith(ref[ref.length - 1].id);
              }
              fresh = []; M.shuffle(queue, rand);
            }
            return;
          }
          if (!queue.length) { ref.sort((x, y) => x.ind.o - y.ind.o); if (ref.length > b - bDiv) ref.length = b - bDiv; toStart = 2 * bDiv; continue; }
          const pr = queue.pop(); let A = find(pr[0]), B = find(pr[1]);
          if (!A || !B) continue;                                  // a member of the pair has left the set: not an iteration
          if (rand() < 0.5) { const t = A; A = B; B = t; }
          const s = combine(A.ind.sol, B.ind.sol); env.offer(s); last = s;
          const child = member(s); let worst = 0, dup = false;
          for (let i = 0; i < ref.length; i++) { if (Math.abs(ref[i].ind.o - child.ind.o) < 1e-7) dup = true; if (ref[i].ind.o > ref[worst].ind.o) worst = i; }
          if (!dup && child.ind.o < ref[worst].ind.o - EPS) { ref[worst] = child; pairsWith(child.id); }
          return;
        }
      },
      get current() { return last || env.bestSol; },
    };
  };
  /* random-key methods with a local-search decoder: every decoded key vector is improved by local search, the fitness is the cost after it and the
   * improved solution is written back to the keys (chromosome adjustment).
   * brkga-f: multi-parent BRKGA (Andrade et al. 2021): 3 parents (2 elite, 1 non-elite), a gene comes from the parent of rank r with probability
   * proportional to 1 / r; restart (best kept) after `restart` generations without improvement.
   * de-f: DE/rand/1/bin with local search (Teoh, Ponnambalam & Kanagaraj 2015 in spirit), F drawn from [fmin, fmin + fspan] for every trial vector. */
  const keyEvalLS = (env, ctx) => keys => {
    const I = env.I, s = M.descend(I, ctx, env, M.decodeKeys(I, ctx, keys)), o = env.obj(s); env.offer(s, o);
    return { o, keys: seedKeys(I, ctx, s), sol: s };
  };
  E['brkga-f'] = (env, init) => {
    const I = env.I, rand = env.rand, ctx = ctxOf(I, env.cfg), P = Object.assign({ pop: 30, pe: 0.2, pm: 0.15, restart: 30 }, env.params), dim = M.keyLen(I), ev = keyEvalLS(env, ctx);
    const pop = Math.max(6, Math.round(P.pop)), ne = Math.max(2, Math.min(pop - 2, Math.floor(P.pe * pop + 0.5))), nm = Math.max(0, Math.min(pop - ne - 1, Math.floor(P.pm * pop + 0.5))), restartAfter = Math.max(1, Math.round(P.restart));
    let cur = [], nxt = [], evolving = false, genBest = INF, stale = 0, last = null;
    const individual = k => { const r = ev(k); last = r.sol; return { keys: r.keys, o: r.o }; };
    const byO = (a, b) => a.o - b.o;
    return {
      one() {
        if (!evolving) {
          cur.push(individual(cur.length ? M.randomKeys(I, rand) : seedKeys(I, ctx, init)));
          if (cur.length >= pop) { cur.sort(byO); nxt = cur.slice(0, ne); evolving = true; genBest = cur[0].o; }
          return;
        }
        const idx = nxt.length - ne, nOff = pop - ne; let k;
        if (idx >= nOff - nm) k = M.randomKeys(I, rand);
        else {
          const e1 = rint(rand, ne); let e2 = rint(rand, ne - 1); if (e2 >= e1) e2++;
          const par = [e1, e2, ne + rint(rand, pop - ne)].sort((x, y) => x - y);
          k = new Float64Array(dim);
          for (let i = 0; i < dim; i++) { const u = rand() * (11 / 6); k[i] = cur[par[u < 1 ? 0 : u < 1.5 ? 1 : 2]].keys[i]; }
        }
        nxt.push(individual(k));
        if (nxt.length >= pop) {
          cur = nxt; cur.sort(byO);
          if (cur[0].o < genBest - EPS) { genBest = cur[0].o; stale = 0; } else stale++;
          if (stale >= restartAfter) { cur = cur.slice(0, 1); evolving = false; stale = 0; nxt = []; } else nxt = cur.slice(0, ne);
        }
      },
      get current() { return last || env.bestSol; },
    };
  };
  E['de-f'] = (env, init) => {
    const I = env.I, rand = env.rand, ctx = ctxOf(I, env.cfg), P = Object.assign({ np: 20, cr: 0.9, fmin: 0.4, fspan: 0.5 }, env.params), dim = M.keyLen(I), ev = keyEvalLS(env, ctx);
    const np = Math.max(4, Math.round(P.np)), pop = []; let tgt = 0, last = null;
    return {
      one() {
        if (pop.length < np) { const r = ev(pop.length ? M.randomKeys(I, rand) : seedKeys(I, ctx, init)); last = r.sol; pop.push({ keys: r.keys, o: r.o }); return; }
        const i = tgt; tgt = (tgt + 1) % np; let a, b, c;
        do { a = rint(rand, np); } while (a === i);
        do { b = rint(rand, np); } while (b === i || b === a);
        do { c = rint(rand, np); } while (c === i || c === a || c === b);
        const jr = rint(rand, dim), F = P.fmin + P.fspan * rand(), t = new Float64Array(dim);
        for (let j = 0; j < dim; j++) {
          if (rand() < P.cr || j === jr) { const v = pop[a].keys[j] + F * (pop[b].keys[j] - pop[c].keys[j]); t[j] = v - Math.floor(v); } else t[j] = pop[i].keys[j];
        }
        const r = ev(t); last = r.sol;
        if (r.o <= pop[i].o) pop[i] = { keys: r.keys, o: r.o };
      },
      get current() { return last || env.bestSol; },
    };
  };

  /* ================================================================== upgraded variants (suffix -f), phase 3: alns-f */
  /* alns-f: adaptive large neighbourhood search with the operator set of Ropke & Pisinger (2006) / Pisinger & Ropke (2007).
   * Removal: random, worst (p = 3), Shaw (relatedness 9 x distance + 2 x demand difference, normalised, + 3 on different routes; p = 6), cluster
   * (a route split in two by Kruskal's algorithm, one part removed, then a nearby route) and historical node-pair (p = 3).
   * Insertion: greedy, regret-2, regret-3, regret-m, each with or without noise on the insertion cost (eta x largest distance), chosen adaptively.
   * Removed customers uniform in [4, min(qmax, xi n)]; simulated-annealing acceptance (start: w worse accepted with probability 0.5, falls to cool times
   * that); roulette weights updated every seg iterations with reaction react from the scores s1 (new best), s2 (better), s3 (accepted, worse); only
   * solutions not accepted before score. */
  function repairRegretK(P, left, K, noise, rand) {
    M.addSpares(P); const q = left.length; K = Math.max(1, Math.min(K, P.routes.length));
    const calc = (c, R) => { const x = M.bestPos(P, R, c); if (!x) return [INF, -1]; let dl = x.delta; if (noise > 0) dl = Math.max(0, dl + noise * (2 * rand() - 1)); return [dl, x.p]; };
    const ins = left.map(c => P.routes.map(R => calc(c, R))), done = new Uint8Array(q), b = new Float64Array(K);
    for (let remaining = q; remaining > 0; remaining--) {
      let pk = -1, pr = -1, stuck = -1, pv = -INF;
      for (let k = 0; k < q; k++) {
        if (done[k]) continue;
        b.fill(INF); let r1 = -1;
        for (let r = 0; r < ins[k].length; r++) {
          const d = ins[k][r][0]; if (d >= b[K - 1]) continue;
          let j = K - 1; while (j > 0 && b[j - 1] > d) { b[j] = b[j - 1]; j--; }
          b[j] = d; if (j === 0) r1 = r;
        }
        if (r1 < 0) { if (stuck < 0) stuck = k; continue; }
        let val = K === 1 ? -b[0] : -1e-6 * b[0];                   // ties of the regret: cheapest insertion first
        for (let j = 1; j < K; j++) val += (b[j] < INF ? b[j] : 1e9) - b[0];
        if (val > pv) { pv = val; pk = k; pr = r1; }
      }
      if (pk < 0) {                                                // no customer fits anywhere: open a route
        pk = stuck; const R = M.openRoute(P, left[pk]); done[pk] = 1;
        for (let k = 0; k < q; k++) ins[k].push(done[k] ? [INF, -1] : calc(left[k], R));
        continue;
      }
      const R = P.routes[pr], opened = !R.nodes.length; M.insertAt(P, R, ins[pk][pr][1], left[pk]); done[pk] = 1;
      if (opened && P.free === 0) for (let r = 0; r < P.routes.length; r++) if (!P.routes[r].nodes.length) for (let k = 0; k < q; k++) ins[k][r] = [INF, -1];   // no free vehicle is left
      for (let k = 0; k < q; k++) if (!done[k]) ins[k][pr] = calc(left[k], R);
    }
  }
  E['alns-f'] = (env, init) => {
    const I = env.I, rand = env.rand, ctx = ctxOf(I, env.cfg), n = I.n, N = I.n + I.t, D = I.D, NN = I.N;
    const P = Object.assign({ w: 0.05, cool: 0.00193, react: 0.1, eta: 0.025, xi: 0.4, qmax: 100, s1: 33, s2: 9, s3: 13, seg: 100 }, env.params);
    const seg = Math.max(1, Math.round(P.seg));
    let maxD = 0, maxQ = 1e-9; for (let k = 0; k < D.length; k++) if (D[k] > maxD) maxD = D[k]; for (let c = 0; c < n; c++) maxQ = Math.max(maxQ, I.dem[c]);
    const qa = Math.max(1, Math.min(4, n - 1)), qb = Math.max(qa, Math.min(Math.round(P.qmax), Math.floor(P.xi * n)));
    let cur = copySol(init), curO = env.obj(cur);
    const Tstart = -P.w * Math.max(solCost(I, cur), 1e-9) / Math.log(0.5), cool = Math.pow(P.cool, 1 / Math.max(1, env.iters)); let temp = Tstart;
    const useHist = N * N <= 4000000, H = useHist ? new Float32Array(N * N).fill(3.4e38) : null;   // historical node-pair table (left out above 2000 nodes)
    const nodeOf = x => x;                                         // customers 0..n-1, depots n..n+t-1, as in the distance matrix
    const record = (s, o) => { if (!useHist) return; for (const r of s.routes) { let a = n + r.d; for (const c of r.nodes) { if (o < H[a * N + c]) H[a * N + c] = o; a = c; } const e = a * N + n + r.d; if (o < H[e]) H[e] = o; } };
    const mix = x => { x = Math.imul(x ^ (x >>> 16), 0x45d9f3b); x = Math.imul(x ^ (x >>> 16), 0x45d9f3b); return (x ^ (x >>> 16)) >>> 0; };
    const hashOf = s => { let h1 = 0, h2 = 0; for (const r of s.routes) { let a = n + r.d; const arc = (u, v) => { const k = u * N + v; h1 = (h1 + mix(k)) >>> 0; h2 = (h2 + mix(k ^ 0x5bd1e995)) >>> 0; }; for (const c of r.nodes) { arc(a, c); a = c; } arc(a, n + r.d); } return h1 + ':' + h2; };
    const visited = new Set([hashOf(cur)]); record(cur, curO);
    const DESTROY_F = [
      (Pt, q) => M.DESTROY.random(Pt, q, rand),
      (Pt, q) => {                                                 // worst, p = 3
        const cand = []; Pt.routes.forEach(R => R.nodes.forEach((c, i) => cand.push([M.removalGain(Pt, R, i), c]))); cand.sort((a, b2) => b2[0] - a[0]);
        const rm = []; while (rm.length < q && cand.length) { const idx = Math.min(cand.length - 1, Math.floor(Math.pow(rand(), 3) * cand.length)); rm.push(cand[idx][1]); cand.splice(idx, 1); }
        rm.forEach(c => M.removeCust(Pt, c)); return rm;
      },
      (Pt, q) => {                                                 // Shaw, p = 6
        const rm = [rint(rand, n)], gone = new Uint8Array(n); gone[rm[0]] = 1;
        while (rm.length < q) {
          const r = rm[rint(rand, rm.length)], cand = [];
          for (const c of ctx.adj[r]) { if (gone[c]) continue; cand.push([9 * D[r * NN + c] / maxD + 2 * Math.abs(I.dem[r] - I.dem[c]) / maxQ + (Pt.where[c] === Pt.where[r] ? 0 : 3), c]); if (cand.length >= 100) break; }
          if (!cand.length) break; cand.sort((a, b2) => a[0] - b2[0]);
          const c = cand[Math.min(cand.length - 1, Math.floor(Math.pow(rand(), 6) * cand.length))][1]; gone[c] = 1; rm.push(c);
        }
        rm.forEach(c => M.removeCust(Pt, c)); return rm;
      },
      (Pt, q) => {                                                 // cluster
        const rm = [], used = new Uint8Array(Pt.routes.length), gone = new Uint8Array(n); let seed = rint(rand, n);
        while (rm.length < q) {
          let r = used[Pt.where[seed]] ? -1 : Pt.where[seed];
          if (r < 0) for (const c of ctx.adj[seed]) if (!gone[c] && !used[Pt.where[c]]) { r = Pt.where[c]; break; }
          if (r < 0) break;
          used[r] = 1; const nodes = Pt.routes[r].nodes, L = nodes.length; let take;
          if (L <= 2) take = nodes.slice();
          else {
            const es = []; for (let a = 0; a < L; a++) for (let b2 = a + 1; b2 < L; b2++) es.push([D[nodes[a] * NN + nodes[b2]], a, b2]);
            es.sort((x, y) => x[0] - y[0]);
            const comp = Array.from({ length: L }, (_, k) => k), find = x => (comp[x] === x ? x : (comp[x] = find(comp[x])));
            let comps = L; for (const e of es) { if (comps === 2) break; const a = find(e[1]), b2 = find(e[2]); if (a !== b2) { comp[a] = b2; comps--; } }
            const pick = find(rint(rand, L)); take = []; for (let a = 0; a < L; a++) if (find(a) === pick) take.push(nodes[a]);
          }
          for (const c of take) { gone[c] = 1; rm.push(c); }
          seed = take[rint(rand, take.length)];
        }
        rm.forEach(c => M.removeCust(Pt, c)); return rm;
      },
      (Pt, q) => {                                                 // historical node-pair, p = 3
        const cand = [];
        for (const R of Pt.routes) { const dn = n + R.d, L = R.nodes.length; for (let i = 0; i < L; i++) { const c = R.nodes[i], pv = i ? R.nodes[i - 1] : dn, nx = i + 1 < L ? R.nodes[i + 1] : dn; cand.push([H[pv * N + c] + H[c * N + nx], c]); } }
        cand.sort((a, b2) => b2[0] - a[0]);
        const rm = []; while (rm.length < q && cand.length) { const idx = Math.min(cand.length - 1, Math.floor(Math.pow(rand(), 3) * cand.length)); rm.push(cand[idx][1]); cand.splice(idx, 1); }
        rm.forEach(c => M.removeCust(Pt, c)); return rm;
      },
    ];
    const ND = useHist ? 5 : 4, NR = 4, NNS = 2, DN = ['random', 'worst', 'shaw', 'cluster', 'history'], RN = ['greedy', 'regret2', 'regret3', 'regretm'];
    const wd = new Array(ND).fill(1), wr = new Array(NR).fill(1), wn = new Array(NNS).fill(1), scd = new Array(ND).fill(0), scr = new Array(NR).fill(0), scn = new Array(NNS).fill(0), usd = new Array(ND).fill(0), usr = new Array(NR).fill(0), usn = new Array(NNS).fill(0);
    const roulette = ws => { let sum = 0; for (const x of ws) sum += x; let x = rand() * sum; for (let i = 0; i < ws.length; i++) { x -= ws[i]; if (x <= 0) return i; } return ws.length - 1; };
    const adapt = (ws, sc, us) => { for (let i = 0; i < ws.length; i++) { if (us[i] > 0) ws[i] = Math.max(0.01, (1 - P.react) * ws[i] + P.react * sc[i] / us[i]); sc[i] = 0; us[i] = 0; } };
    return {
      one() {
        const di = roulette(wd), ri = roulette(wr), ni = roulette(wn), q = qa + rint(rand, qb - qa + 1);
        const Pt = M.mkPart(I, cur), rm = DESTROY_F[di](Pt, q); M.compact(Pt);
        repairRegretK(Pt, rm, ri === 0 ? 1 : ri === 1 ? 2 : ri === 2 ? 3 : Pt.routes.length, ni === 1 ? P.eta * maxD : 0, rand); M.compact(Pt);
        const cand = M.partSol(Pt), o = env.obj(cand); record(cand, o);
        let score = 0;
        if (o < curO - temp * Math.log(1 - rand())) {
          const h = hashOf(cand), isNew = !visited.has(h); visited.add(h);
          if (o < env.bestO - EPS) { env.offer(cand, o); score = P.s1; } else if (isNew) score = o < curO - EPS ? P.s2 : P.s3;
          cur = cand; curO = o; if (visited.size > 2000000) visited.clear();
        }
        scd[di] += score; scr[ri] += score; scn[ni] += score; usd[di]++; usr[ri]++; usn[ni]++;
        env.stats['removal:' + DN[di]] = (env.stats['removal:' + DN[di]] || 0) + 1; env.stats['insertion:' + RN[ri]] = (env.stats['insertion:' + RN[ri]] || 0) + 1;
        if (env.it % seg === 0) { adapt(wd, scd, usd); adapt(wr, scr, usr); adapt(wn, scn, usn); }
        temp *= cool;
      },
      get current() { return cur; },
    };
  };

  /* ================================================================== upgraded variants (suffix -f), phase 4: tabu-f, ga-f (penalised search) */
  /* tabu-f: granular tabu search (Toth & Vigo 2003) with penalised capacity and duration (Gendreau, Hertz & Laporte 1994).  Only moves that create
   * an arc no longer than theta = beta x z0 / (n + K0) are examined (3 to kmax neighbours per customer); the best admissible move is executed even if
   * it worsens the solution.  An arc removed by a move may not be re-created for tmin + U[0, tspan] iterations unless the move leads below the best
   * cost (aspiration).  Excess load and duration are priced; each penalty is doubled when the last h solutions all violated it and halved when none
   * did.  After divfactor x n iterations without a new best, beta = betadiv for n/2 iterations.  The best move of every customer is cached and
   * recomputed only when a route it involves has changed; all caches are refreshed every h iterations.  One iteration = one executed move. */
  E['tabu-f'] = (env, init) => {
    const I = env.I, rand = env.rand, ctx = ctxOf(I, env.cfg), n = I.n, N = I.N, D = I.D;
    const P = Object.assign({ beta0: 1.5, betadiv: 3, tmin: 5, tspan: 5, h: 10, kmax: 40, divfactor: 2 }, env.params);
    const kMin = 3, kMax = Math.max(kMin, Math.round(P.kmax)), tMin = Math.round(P.tmin), tSpan = Math.max(0, Math.round(P.tspan)), h = Math.max(1, Math.round(P.h));
    const divAfter = Math.max(100, Math.floor(P.divfactor * n)), divLen = Math.max(25, Math.floor(n / 2));
    const ops = new Set(['relocate', 'oropt', 'swap', 'swap2', 'twoopt', 'twooptstar']);
    const ls = new LS(I, init, null); ls.worse = true;
    const K0 = init.routes.filter(r => r.nodes.length).length, arc = Math.max(solCost(I, init), 1e-9) / (n + Math.max(1, K0));
    let totDem = 0; for (let c = 0; c < n; c++) totDem += I.dem[c];
    const penQ0 = arc / Math.max(totDem / n, 1e-9); let penQ = penQ0, penD = 1; ls.setSoft(penQ, penD);
    // granular neighbour lists for a sparsification factor
    const gran = new Array(n), revGran = new Array(n), dirty = new Uint8Array(n);
    const buildGran = beta => {
      const theta = beta * arc; for (let u = 0; u < n; u++) revGran[u] = []; dirty.fill(1);
      for (let u = 0; u < n; u++) {
        const g = [];
        for (const c of ctx.adj[u]) { if (g.length >= kMax || (g.length >= kMin && D[u * N + c] > theta)) break; g.push(c); revGran[c].push(u); }
        gran[u] = g;
      }
    };
    buildGran(P.beta0);
    // arc-based tabu memory (undirected arcs; depots are nodes n .. n+t-1)
    const dense = N * N <= 3e7, tabuD = dense ? new Int32Array(N * N) : null, tabuM = dense ? null : new Map();
    const key = (a, b) => (a < b ? a * N + b : b * N + a);
    const tabuUntil = k => (dense ? tabuD[k] : tabuM.get(k) || 0);
    const setTabu = (k, until) => { if (dense) tabuD[k] = until; else tabuM.set(k, until); };
    const adjacent = (a, b) => {                                   // is the arc {a, b} part of the current solution?
      if (a >= n && b >= n) return true;
      if (a >= n) { const x = a; a = b; b = x; }
      const ri = ls.where[a], R = ls.R[ri];
      if (b >= n) return n + R.d === b && (ls.pos[a] === 0 || ls.pos[a] === R.nodes.length - 1);
      return ls.where[b] === ri && Math.abs(ls.pos[a] - ls.pos[b]) === 1;
    };
    let it = 0, curObj = solCost(I, init), nonImp = 0, divLeft = 0, infQ = 0, infD = 0, feasNow = true;
    const st = { anyNew: false, anyTabu: false };
    const look = (a, b) => { if (adjacent(a, b)) return; st.anyNew = true; if (tabuUntil(key(a, b)) > it) st.anyTabu = true; };
    const scanArcs = (dn, nodes) => { let prev = dn; for (const c of nodes) { look(prev, c); prev = c; } if (prev !== dn) look(prev, dn); };
    ls.admissible = m => {
      st.anyNew = false; st.anyTabu = false;
      scanArcs(n + ls.R[m.ra].d, m.na);
      if (m.kind === 'new') scanArcs(n + m.d, m.nb); else if (m.rb !== null && m.rb !== m.ra) scanArcs(n + ls.R[m.rb].d, m.nb);
      if (!st.anyNew) return false;                                // the move would leave the solution unchanged
      return !st.anyTabu || curObj + m.delta < env.bestO - EPS;    // aspiration
    };
    const arcsOf = (R, add) => { if (!R.nodes.length) return; const dn = n + R.d; let a = dn; for (const c of R.nodes) { add(key(a, c)); a = c; } add(key(a, dn)); };
    const cache = new Array(n).fill(null);
    return {
      one() {
        it++;
        let bu = -1;
        for (let u = 0; u < n; u++) {
          if (dirty[u]) { dirty[u] = 0; cache[u] = ls.bestMove(u, gran[u], ops); }
          if (cache[u] && (bu < 0 || cache[u].delta < cache[bu].delta)) bu = u;
        }
        if (bu >= 0) {
          const mv = cache[bu], before = [], after = new Set();
          arcsOf(ls.R[mv.ra], k => before.push(k)); if (mv.rb !== null && mv.rb !== mv.ra) arcsOf(ls.R[mv.rb], k => before.push(k));
          const touched = ls.apply(mv); let fleetChanged = mv.kind === 'new';
          ls.stats[mv.name] = (ls.stats[mv.name] || 0) + 1;
          for (const ri of touched) {
            const R = ls.R[ri]; if (!R.nodes.length) { fleetChanged = true; continue; }
            arcsOf(R, k => after.add(k));
            for (const c of R.nodes) { dirty[c] = 1; for (const w of revGran[c]) dirty[w] = 1; }
          }
          if (fleetChanged) dirty.fill(1);                         // fleet limits of the new-route moves changed
          for (const k of before) if (!after.has(k)) setTabu(k, it + tMin + rint(rand, tSpan + 1));
        }
        const exQ = ls.excessLoad(), exD = ls.excessDuration(), feasObj = ls.totalCost(), okQ = exQ < 1e-9, okD = exD < 1e-9;
        feasNow = okQ && okD;
        if (feasNow && feasObj < env.bestO - EPS) { env.offer(ls.solution()); nonImp = 0; } else nonImp++;
        infQ += !okQ; infD += !okD;
        if (it % h === 0) {                                        // self-adjusting penalties, periodic refresh of the cached moves
          if (infQ === h) penQ = Math.min(penQ * 2, penQ0 * 1e4); else if (infQ === 0) penQ = Math.max(penQ / 2, penQ0 * 1e-3);
          if (infD === h) penD = Math.min(penD * 2, 1e4); else if (infD === 0) penD = Math.max(penD / 2, 1e-3);
          infQ = infD = 0; ls.setSoft(penQ, penD); dirty.fill(1);
        }
        curObj = feasObj + penQ * exQ + penD * exD;
        if (divLeft > 0) { if (--divLeft === 0) buildGran(P.beta0); }
        else if (nonImp >= divAfter) { buildGran(P.betadiv); divLeft = divLen; nonImp = 0; }
        if (!dense && tabuM.size > 200000) for (const [k, e] of tabuM) if (e <= it) tabuM.delete(k);
      },
      get current() { return feasNow ? ls.solution() : env.bestSol; },
    };
  };

  /* ga-f: hybrid genetic search with adaptive diversity control (Vidal, Crainic, Gendreau, Lahrichi & Rei 2012; Vidal 2022) on the giant tour + depot
   * genes of the compact GA: feasible and infeasible sub-populations; education by local search with penalised excess load and duration, an infeasible
   * offspring repaired with probability `repair` (ten times the penalties); penalties adapted every 100 offspring towards the share `target` of
   * feasible ones (x 1.2 / x 0.85); biased fitness = cost rank + (1 - nelite / size) x diversity rank (mean broken-pairs distance to the nclose
   * closest); binary tournament; survivor selection at mu + lambda (clones first, then the worst biased fitness); after divafter iterations without a
   * new best the best mu/3 of each sub-population are kept and 4 mu new individuals generated.  One iteration = one educated individual. */
  E['ga-f'] = (env, init) => {
    const I = env.I, rand = env.rand, ctx = ctxOf(I, env.cfg), n = I.n, ops = new Set(M.opsFor(I, env.cfg).concat(['swap2']));   // + segment exchange of 1-2 customers (swap length 2 of the C++ education)
    const P = Object.assign({ mu: 25, lambda: 40, nelite: 4, nclose: 5, target: 0.2, repair: 0.5, divafter: 4000 }, env.params);
    const mu = Math.max(4, Math.round(P.mu)), lambda = Math.max(1, Math.round(P.lambda)), nElite = Math.round(P.nelite), nClose = Math.max(1, Math.round(P.nclose));
    const divAfter = Math.round(P.divafter), window = 100;
    const K0 = init.routes.filter(r => r.nodes.length).length, arc = Math.max(solCost(I, init), 1e-9) / (n + Math.max(1, K0));
    let totDem = 0; for (let c = 0; c < n; c++) totDem += I.dem[c];
    const penQ0 = arc / Math.max(totDem / n, 1e-9), penQlo = penQ0 * 1e-2, penQhi = penQ0 * 1e4; let penQ = penQ0, penD = 1;
    const feasible = x => x.exQ < 1e-9 && x.exD < 1e-9;
    const dist = (a, b) => { let d = brokenPairs(a.tour, b.tour); for (let c = 0; c < n; c++) d += a.dep[c] !== b.dep[c]; return d; };
    const mkPop = () => ({ v: [], D: [], stale: true });
    const add = (pp, x) => { const row = pp.v.map(y => dist(x, y)); pp.D.forEach((r, i) => r.push(row[i])); row.push(0); pp.D.push(row); pp.v.push(x); pp.stale = true; };
    const removeAt = (pp, i) => { pp.v.splice(i, 1); pp.D.splice(i, 1); for (const r of pp.D) r.splice(i, 1); pp.stale = true; };
    const closeness = (pp, i) => { const d = []; for (let j = 0; j < pp.v.length; j++) if (j !== i) d.push(pp.D[i][j]); if (!d.length) return 0; d.sort((a, b) => a - b); const k = Math.min(nClose, d.length); let s = 0; for (let j = 0; j < k; j++) s += d[j]; return s / k; };
    const rank = pp => {
      if (!pp.stale) return; pp.stale = false; const Pn = pp.v.length; if (!Pn) return; if (Pn === 1) { pp.v[0].bf = 0; return; }
      const idx = pp.v.map((x, i) => i), cl = idx.map(i => closeness(pp, i));
      const byCost = idx.slice().sort((a, b) => pp.v[a].pc - pp.v[b].pc), byDiv = idx.slice().sort((a, b) => cl[b] - cl[a]);
      const wDiv = Pn > nElite ? 1 - nElite / Pn : 0;
      for (let r = 0; r < Pn; r++) pp.v[byCost[r]].bf = r / (Pn - 1);
      for (let r = 0; r < Pn; r++) pp.v[byDiv[r]].bf += wDiv * r / (Pn - 1);
    };
    const survivors = pp => {
      while (pp.v.length > mu) {
        rank(pp); let worst = -1, worstClone = false;
        for (let i = 0; i < pp.v.length; i++) {
          let clone = false; for (let j = 0; j < pp.v.length && !clone; j++) clone = j !== i && pp.D[i][j] === 0;
          if (worst < 0 || (clone && !worstClone) || (clone === worstClone && pp.v[i].bf > pp.v[worst].bf)) { worst = i; worstClone = clone; }
        }
        removeAt(pp, worst);
      }
    };
    const keepBest = (pp, k) => { while (pp.v.length > k) { let w = 0; for (let i = 1; i < pp.v.length; i++) if (pp.v[i].pc > pp.v[w].pc) w = i; removeAt(pp, w); } };
    const F = mkPop(), X = mkPop();
    let nonImp = 0, okQ = 0, okD = 0, seen = 0, initLeft = 4 * mu, it = 0, last = null;
    const pcOf = x => x.dist + penQ * x.exQ + penD * x.exD;
    const educate = (s, mult) => {
      const ls = new LS(I, s, ctx.nb); ls.setSoft(penQ * mult, penD * mult); if (ops.size) ls.run(ops, rand);
      const sol = ls.solution();
      return { sol, dist: solCost(I, sol), exQ: ls.excessLoad(), exD: ls.excessDuration(), tour: M.giantTour(I, sol), dep: depGenes(I, ctx, sol), pc: 0, bf: 0 };
    };
    const insert = x => {
      x.pc = pcOf(x); const feas = feasible(x), pp = feas ? F : X;
      if (feas) { last = x.sol; if (env.offer(x.sol)) nonImp = 0; }
      add(pp, x); if (pp.v.length >= mu + lambda) survivors(pp);
    };
    const processSol = raw => {
      const x = educate(raw, 1); okQ += x.exQ < 1e-9; okD += x.exD < 1e-9; seen++;
      const feas = feasible(x), keep = x.sol; insert(x);
      if (!feas && rand() < P.repair) { const y = educate(keep, 10); if (feasible(y)) insert(y); }
    };
    const randomIndividual = () => {
      const tour = shuffle(Array.from({ length: n }, (_, i) => i), rand), dep = new Uint8Array(n);
      if (I.t > 1) for (let c = 0; c < n; c++) dep[c] = rand() >= 0.75 ? 1 : 0;
      return decodeChrom(I, ctx, tour, dep);
    };
    const pick = () => { const tot = F.v.length + X.v.length, at = k => (k < F.v.length ? F.v[k] : X.v[k - F.v.length]); const a = at(rint(rand, tot)), b = at(rint(rand, tot)); return a.bf <= b.bf ? a : b; };
    return {
      one() {
        it++; nonImp++;
        if (it === 1) processSol(copySol(init));
        else if (initLeft > 0 || F.v.length + X.v.length < 2) { processSol(randomIndividual()); if (initLeft > 0) initLeft--; }
        else {
          rank(F); rank(X);
          const p1 = pick(); let p2 = pick(); for (let t = 0; t < 5 && p2 === p1; t++) p2 = pick();
          const tour = M.orderCrossover(p1.tour, p2.tour, rand), dep = new Uint8Array(n);
          for (let c = 0; c < n; c++) dep[c] = rand() < 0.5 ? p1.dep[c] : p2.dep[c];
          processSol(decodeChrom(I, ctx, tour, dep));
        }
        if (seen >= window) {                                      // penalty adaptation towards the target share of feasible offspring
          const fq = okQ / seen, fd = okD / seen;
          if (fq < P.target - 0.05) penQ = Math.min(penQ * 1.2, penQhi); else if (fq > P.target + 0.05) penQ = Math.max(penQ * 0.85, penQlo);
          if (fd < P.target - 0.05) penD = Math.min(penD * 1.2, 1e4); else if (fd > P.target + 0.05) penD = Math.max(penD * 0.85, 1e-2);
          okQ = okD = seen = 0; for (const x of X.v) x.pc = pcOf(x); X.stale = true;
        }
        if (nonImp >= divAfter) { keepBest(F, Math.floor(mu / 3)); keepBest(X, Math.floor(mu / 3)); initLeft = 4 * mu; nonImp = 0; }
      },
      get current() { return last || env.bestSol; },
    };
  };

  /* ================================================================== catalogue (used by the Solver and checked by the tests) */
  const G = { A: 'Trajectory methods', B: 'Multi-start', C: 'Destroy & repair', D: 'Population & elite pool', E: 'Random-key search' };
  const META = [
    ['sisr', 'C', 'Ruin & recreate + SA (SISR-style)', 'one ruin-and-recreate step', 'Removes adjacent strings of customers from a few routes (Christiaens & Vanden Berghe), reinserts them with a blink-greedy rule and accepts by simulated annealing.', 'mean removed customers 10, string length up to 10, split depth 0.01, blink rate 0.01, temperature 0.45 -> 0.0045 (x mean edge)', ['christiaens2020']],
    ['ils', 'A', 'Iterated local search', 'one perturbation + local search', 'Perturbs the incumbent by ruin & recreate, repairs it with the local-search operators selected below and keeps it if it is not worse.', 'operators, granular size k', ['lourenco2003']],
    ['ils-f', 'A', 'Iterated local search, ILS-RVND (upgraded)', 'one perturbation + descent, or one new start', 'Upgraded variant of the study: perturbs the incumbent by a few random swap and shift moves and repairs it by a randomised variable neighbourhood descent (RVND); only improvements are kept, and after a run of failures the search restarts from a randomised construction.', 'perturbation 2-48 moves, restart after n + 12.67 x routes failures, restart candidate list 0.0011 (tuned with irace)', ['subramanian2010', 'penna2013']],
    ['sa', 'A', 'Simulated annealing', 'one random move', 'Random relocate / Or-opt / swap / 2-opt / 2-opt* / new-route moves; a worse move is accepted with probability exp(-delta/T), T cooled geometrically in 3 cycles with reheating.', 't0 = 0.1, tf = 0.002 (x mean edge), 3 cycles, reheat 0.5', ['kirkpatrick1983', 'osman1993']],
    ['sa-f', 'A', 'Simulated annealing, Osman cooling (upgraded)', 'one random move', 'Upgraded variant of the study: start and final temperature from the largest and smallest cost change of 5000 sampled moves, cooling T <- T / (1 + beta T) after every move, and a non-monotonic reset of the temperature after a long run of rejections.', 'reset after 7.32 n rejections, final temperature at least 0.0307 x mean edge (tuned with irace)', ['osman1993']],
    ['ta', 'A', 'Threshold accepting', 'one random move', 'Accepts every random move whose cost increase stays below a threshold that shrinks linearly to zero: deterministic, no random acceptance draw.', 'initial threshold 0.589 x mean edge (tuned with irace)', ['dueck1990', 'tarantilis2002']],
    ['rtr', 'A', 'Record-to-record travel', 'one random move', 'Accepts a move if the new cost stays within a band of the best cost found so far (the record); the band shrinks linearly from 2 % to 0.', 'initial deviation 1.06 % (tuned with irace)', ['dueck1993', 'li2005']],
    ['tabu', 'A', 'Tabu search', 'one best-of-30 random move', 'Samples 30 random moves, applies the best one that is not tabu (or that beats the best solution); a customer that left a route may not return to it for 8-16 iterations.', 'candidates 30, tenure 8 + U(0..8)', ['glover1989', 'gendreau1994']],
    ['tabu-f', 'A', 'Granular tabu search (upgraded)', 'one executed move', 'Upgraded variant of the study: granular neighbourhood (short arcs only), best admissible move executed even if worse, arc-based tabu list with aspiration, penalised excess load and duration with self-adjusting penalties, diversification by a wider neighbourhood.', 'beta 0.60 (7.06 while diversifying), tenure 12 + U(0..40), penalties updated every 12 moves, 3-21 neighbours (tuned with irace)', ['toth2003', 'gendreau1994']],
    ['vns', 'A', 'Variable neighbourhood search', 'one shake + local search', 'Shakes the incumbent with 2k random moves (k = 1..5), repairs it with the local search, moves if better and otherwise increases k.', 'kmax = 5', ['mladenovic1997', 'kytojoki2007']],
    ['vns-f', 'A', 'Variable neighbourhood search, CROSS shaking (upgraded)', 'one shake + local search', 'Upgraded variant of the study: shakes by a CROSS exchange of segments of up to k customers between two nearby routes, repairs the two routes by local search and accepts a worse result with a probability that falls to zero over the run.', 'kmax = 6, start temperature 0.5 x mean edge', ['hemmelmayr2009']],
    ['grasp', 'B', 'GRASP', 'one construction + local search', 'Randomised nearest-neighbour construction (restricted candidate list of the best 20 %) followed by the local search, repeated.', 'alpha = 0.056 (tuned with irace)', ['feo1995', 'prins2006']],
    ['msls', 'B', 'Multi-start local search', 'one random decode + local search', 'Local search from solutions decoded from random priority keys (optimal split), repeated.', 'none', ['marti2013', 'prins2004']],
    ['alns', 'C', 'Adaptive large neighbourhood search', 'one destroy + repair', 'Random, worst and related (Shaw) removal with greedy and regret-2 insertion, chosen by roulette wheel; weights adapted every 100 iterations; annealing acceptance.', 'removal 5-20 % of n, segment 100, reaction 0.1, scores 33/9/3', ['ropke2006', 'pisinger2007']],
    ['alns-f', 'C', 'Adaptive large neighbourhood search (upgraded)', 'one destroy + repair', 'Upgraded variant of the study: random, worst, Shaw, cluster and historical node-pair removal with greedy, regret-2, regret-3 and regret-m insertion, each with or without noise, chosen by roulette wheel; simulated-annealing acceptance.', 'removal 4 to min(83, 0.39 n), segment 130, reaction 0.136, scores 23/38/35, noise 0.063 (tuned with irace)', ['ropke2006', 'pisinger2007']],
    ['lns', 'C', 'Large neighbourhood search', 'one destroy + repair', 'The same destroy and repair operators as ALNS chosen uniformly at random; only non-worsening solutions are accepted.', 'removal 5-20 % of n', ['shaw1998']],
    ['ig', 'C', 'Iterated greedy (LNS variant)', 'one destroy + repair', 'A fixed large-neighbourhood search in the iterated-greedy style: removes 10 % random customers, reinserts them greedily (cheapest feasible insertion) and accepts within a small acceptance band.', 'removal 10 %, band 0.2 %', ['shaw1998', 'ruiz2007']],
    ['ig-f', 'C', 'Iterated greedy with local search (upgraded)', 'one destroy + repair + local search', 'Upgraded variant of the study: removes a fraction of random customers, reinserts them by cheapest insertion in random order, improves the result by local search and accepts a worse solution with a constant-temperature rule.', 'removal 11.1 % of n, temperature 0.214 x mean edge (tuned with irace)', ['ruiz2007']],
    ['ga', 'D', 'Memetic genetic algorithm', 'one child', 'Giant-tour chromosomes (+ depot genes), binary tournament, order crossover, optimal split decoding, local search on every child; steady-state replacement of the worst.', 'population 20, mutation 10 %', ['prins2004', 'vidal2012']],
    ['ga-f', 'D', 'HGS-style hybrid genetic search (upgraded)', 'one educated individual', 'Upgraded variant of the study, a browser re-implementation in the style of HGS (not the HGS-CVRP code): feasible and infeasible sub-populations, education by penalised local search with repair, adaptive penalties, biased fitness from cost and diversity contribution, survivor selection and diversification restarts.', 'mu 25, lambda 40, 4 elite, 5 closest, 20 % feasible target, repair 0.5, restart after 4000', ['vidal2012', 'vidal2022']],
    ['aco', 'D', 'Ant colony (MAX-MIN)', 'one ant + local search', 'Ants build routes by probabilistic nearest-neighbour steps weighted by pheromone and 1/distance, then the local search; the colony best (every 5th cycle the global best) reinforces its arcs.', '11 ants, alpha 3.55, beta 6.08, rho 0.268 (tuned with irace)', ['bullnheimer1999', 'stutzle2000']],
    ['grasppr', 'D', 'GRASP + path relinking', 'one GRASP + one relinking', 'Each GRASP local optimum is relinked towards a random elite solution on giant tours; the best intermediate tour is improved and offered to the elite pool.', 'elite 8, relink at 25/50/75 %', ['resende2005', 'prins2006', 'sorensen2013']],
    ['grasppr-f', 'D', 'GRASP + evolutionary path relinking (upgraded)', 'one construction + relinking, or one elite pair', 'Upgraded variant of the study: randomised Clarke-Wright savings + local search; the local optimum is relinked in both directions with an elite solution chosen by distance, the best intermediate tour is improved; a distance-based elite pool; some iterations relink two elite solutions (evolutionary path relinking).', 'savings skip probability 0.240, elite 64, elite-elite relinking 0.487 (tuned with irace)', ['resende2005', 'resende2004']],
    ['scatter', 'D', 'Scatter search', 'one combination', 'Diversified pool -> reference set (6 best + 4 most distant) -> every pair combined by path relinking and improved -> reference set updated; diverse members regenerated when it stalls.', 'b1 = 6, b2 = 4, pool 16', ['glover1998', 'marti2006', 'russell2006']],
    ['scatter-f', 'D', 'Scatter search, common-arc combination (upgraded)', 'one combination or one new start', 'Upgraded variant of the study: two solutions are combined by keeping their common arcs and reinserting the other customers by regret-2 insertion, then local search; a better child enters the reference set at once (dynamic update); when no pair is left the worst members are replaced by distant new local optima.', 'reference set 12, regenerated members 6 (tuned with irace)', ['russell2006', 'marti2006']],
    ['brkga', 'E', 'Biased random-key GA', 'one decoded individual', 'Key vectors decoded to routes; elite 20 %, mutants 15 %, each child gene inherited from an elite parent with probability 0.7.', 'population 30', ['goncalves2011', 'bean1994']],
    ['brkga-f', 'E', 'Multi-parent BRKGA with local search (upgraded)', 'one decoded and improved individual', 'Upgraded variant of the study: each child takes its genes from three parents (two elite) with probabilities by rank; every decoded solution is improved by local search and written back to the keys; restart after a run of generations without improvement.', 'population 7, elite 28 %, mutants 5.7 %, restart after 69 generations (tuned with irace)', ['andrade2021', 'goncalves2011']],
    ['pso', 'E', 'Particle swarm (random keys)', 'one particle move', 'Particles move in key space with inertia 0.9 -> 0.4, c1 = c2 = 1.5, velocity clamp 0.5, positions wrapped modulo 1.', 'swarm 42, inertia 0.743 -> 0.310, c1 1.30, c2 2.10, vmax 0.197 (tuned with irace)', ['kennedy1995', 'ai2009']],
    ['de', 'E', 'Differential evolution (rand/1/bin)', 'one trial vector', 'Mutant = x1 + F (x2 - x3), binomial crossover, greedy one-to-one replacement.', 'NP 20, F 0.5, CR 0.9', ['storn1997', 'teoh2015']],
    ['de-f', 'E', 'Differential evolution with local search (upgraded)', 'one decoded and improved trial vector', 'Upgraded variant of the study: DE/rand/1/bin with a scale factor drawn for every trial vector; every decoded solution is improved by local search and written back to the trial vector.', 'NP 10, CR 0.807, F in [0.025, 0.140] (tuned with irace)', ['storn1997', 'teoh2015']],
    ['rkrs', 'E', 'Random-key random search (control)', 'one random decode', 'Draws a fresh random key vector each iteration and keeps the best decode: the control baseline of the random-key family, not a published method.', 'none', []],
  ];
  META.forEach(m => { V.METHODS[m[0]] = { id: m[0], group: m[1], groupName: G[m[1]], label: m[2], unit: m[3], desc: m[4], params: m[5], refs: m[6] }; });
  V.METHOD_GROUPS = G;
  /* the 19 methods of the accompanying study (main study x1/x2): the upgraded variant where a method has two, plus the methods with one
   * variant; the compact twins of the -f variants and the random-search control (rkrs) are teaching extras of the Solver */
  V.STUDY_METHODS = ['sisr', 'ils-f', 'sa-f', 'ta', 'rtr', 'tabu-f', 'vns-f', 'grasp', 'msls', 'alns-f', 'lns', 'ig-f', 'ga-f', 'aco', 'grasppr-f', 'scatter-f', 'brkga-f', 'pso', 'de-f'];

  /* short citation labels; the full entries (checked against Crossref / the publishers) are in the reference list of learn.html (ids ref-<key>) */
  V.REF_SHORT = {
    christiaens2020: 'Christiaens & Vanden Berghe (2020)', subramanian2010: 'Subramanian et al. (2010)', toth2003: 'Toth & Vigo (2003)', vidal2022: 'Vidal (2022)', penna2013: 'Penna, Subramanian & Ochi (2013)', hemmelmayr2009: 'Hemmelmayr, Doerner & Hartl (2009)', resende2004: 'Resende & Werneck (2004)', andrade2021: 'Andrade et al. (2021)', lourenco2003: 'Lourenço, Martin & Stützle (2003)', kirkpatrick1983: 'Kirkpatrick et al. (1983)', osman1993: 'Osman (1993)',
    dueck1990: 'Dueck & Scheuer (1990)', dueck1993: 'Dueck (1993)', glover1989: 'Glover (1989)', gendreau1994: 'Gendreau, Hertz & Laporte (1994)', mladenovic1997: 'Mladenović & Hansen (1997)',
    kytojoki2007: 'Kytöjoki et al. (2007)', feo1995: 'Feo & Resende (1995)', prins2006: 'Prins, Prodhon & Wolfler Calvo (2006)', marti2013: 'Martí, Resende & Ribeiro (2013)',
    prins2004: 'Prins (2004)', ropke2006: 'Ropke & Pisinger (2006)', pisinger2007: 'Pisinger & Ropke (2007)', shaw1998: 'Shaw (1998)', ruiz2007: 'Ruiz & Stützle (2007)',
    vidal2012: 'Vidal et al. (2012)', bullnheimer1999: 'Bullnheimer, Hartl & Strauss (1999)', stutzle2000: 'Stützle & Hoos (2000)', resende2005: 'Resende & Ribeiro (2005)',
    glover1998: 'Glover (1998)', marti2006: 'Martí, Laguna & Glover (2006)', goncalves2011: 'Gonçalves & Resende (2011)', bean1994: 'Bean (1994)',
    lopezibanez2016: 'López-Ibáñez et al. (2016)', kennedy1995: 'Kennedy & Eberhart (1995)', ai2009: 'Ai & Kachitvichyanukul (2009)', storn1997: 'Storn & Price (1997)', tarantilis2002: 'Tarantilis, Kiranoudis & Vassiliadis (2002)', li2005: 'Li, Golden & Wasil (2005)',
    sorensen2013: 'Sörensen & Schittekat (2013)', russell2006: 'Russell & Chiang (2006)', teoh2015: 'Teoh, Ponnambalam & Kanagaraj (2015)',
  };
  /* the reference-set size etc. are fixed in the code above; the numbers in `params` are the values a run uses: tuned values for the
   * methods whose VRP.STUDY_CONFIG is 'tuned', the values of the cited papers for the others */

  /* iterations that make one run of `id` take about `seconds` of compute on instance I: times a short probe run of the real method (which also
   * covers the start-up cost of population methods).  Used for equal-time budgets; the probe is deterministic in everything but the clock. */
  const initCache = new WeakMap();                                  // the savings start of an instance, shared by the timing runs of all methods
  V.calibrate = function (I, id, seconds, opts) {
    const o = opts || {}, init = initCache.has(I) ? initCache.get(I) : (initCache.set(I, V.savings(I)), initCache.get(I)), probeMs = Math.max(80, Math.min(o.probeMs || 400, seconds * 250));
    const S = V.createSearch(I, init, { mode: id, iters: 1e9, seed: 12345, ops: o.ops, k: o.k, params: o.params, defaults: o.defaults });
    S.stepFor(probeMs * 0.4); const it1 = S.iter, s1 = S.seconds;      // warm-up (JIT, population start-up) is left out of the rate
    S.stepFor(probeMs * 0.6);
    const d = S.iter - it1, per = d >= 5 ? (S.seconds - s1) / d : Math.max(S.seconds, 1e-4) / Math.max(S.iter, 1);
    return Math.max(20, Math.round(seconds / Math.max(per, 1e-7)));
  };
  Object.assign(V.methodsInternals, { relink, brokenPairs, depGenes, decodeChrom });
  /*__METHODS__*/
  return V;
});
