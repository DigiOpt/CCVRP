// Tests of the search engine in cumulative mode (engine/vrp.js, engine/methods.js, engine/ccvrp.js).
// Run: node tests/engine_ccvrp.cjs        (about a minute; exit code 0 = all passed)
'use strict';
const fs = require('fs'), path = require('path'), assert = require('assert');
const C = require('../engine/ccvrp.js'), V = C.V, M = V.methodsInternals, { LS, rCost } = V.internals;
let passed = 0;
const test = (name, fn) => { fn(); passed++; console.log('[ ok ] ' + name); };
const near = (a, b, e = 1e-6) => assert.ok(Math.abs(a - b) <= e * Math.max(1, Math.abs(b)), a + ' vs ' + b);
const P = C.problems(), prob = key => { const r = P.find(p => p.key === key); assert.ok(r, 'no catalogue row ' + key); return r; };
const feasible = (I, sol) => assert.deepStrictEqual(V.violations(I, sol), []);
const randomSol = (I, rand) => M.decodeKeys(I, M.ctxOf(I, {}), M.randomKeys(I, rand));

test('catalogue: 344 rows, 312 problems, every file loads with the catalogue size, capacity and fleet', () => {
  assert.strictEqual(C.catalogue().length, 344); assert.strictEqual(P.length, 312);
  for (const r of P) { const I = C.load(r); assert.strictEqual(I.n, r.n); assert.strictEqual(I.t, r.depots); assert.strictEqual(I.K, r.K); assert.ok(I.cum); assert.ok(I.Dmax.every(x => x === Infinity)); }
});

test('objective: route cost = sum of arrival times without the return leg; distance mode is unchanged', () => {
  const I = C.load(prob('CMT1')), D = (a, b) => I.D[a * I.N + b], dn = I.n;
  near(rCost(I, 0, [3, 7, 9]), D(dn, 3) + (D(dn, 3) + D(3, 7)) + (D(dn, 3) + D(3, 7) + D(7, 9)));
  near(rCost(I, 0, [5]), D(dn, 5)); assert.strictEqual(rCost(I, 0, []), 0);
  const J = C.load(prob('CMT1'), { cumulative: false });
  near(rCost(J, 0, [3, 7, 9]), D(dn, 3) + D(3, 7) + D(7, 9) + D(9, dn));
  const R = C.load(prob('A-n32-k5'));                               // rounded distances for the small sets
  for (let k = 0; k < R.D.length; k++) assert.strictEqual(R.D[k], Math.round(R.D[k]));
});

test('published solutions (Zou et al. 2024): all 232 feasible files give the catalogue value in the engine', () => {
  let n = 0, infeasible = [];
  for (const r of C.catalogue()) {
    if (!r.solution_file) continue;
    const I = C.load(r), sol = C.fromFile(I, fs.readFileSync(path.join(C.ROOT, r.solution_file), 'latin1'));
    if (V.violations(I, sol).length) { infeasible.push(r.instance); assert.strictEqual(r.recomputed, null); continue; }
    near(V.solCost(I, sol), r.recomputed, 1e-7); near(C.objective(I, sol), r.recomputed, 1e-7);
    assert.ok(sol.routes.length <= r.K);
    assert.strictEqual(C.solText(I, sol).trim().replace(/\s+/g, ' '), fs.readFileSync(path.join(C.ROOT, r.solution_file), 'latin1').trim().replace(/\s+/g, ' '));
    n++;
  }
  assert.strictEqual(n, 232); assert.deepStrictEqual(infeasible, ['L3']);
});

test('insertion and removal costs equal the difference of route costs (single and several depots)', () => {
  for (const key of ['CMT1', 'lr13', 'A-n32-k5']) {
    const I = C.load(prob(key)), rand = V.mulberry32(5), Pt = M.mkPart(I, V.commonStart(I, 'savings').sol);
    for (const R of Pt.routes) {
      for (let i = 0; i < R.nodes.length; i++) { const rest = R.nodes.slice(); rest.splice(i, 1); near(M.removalGain(Pt, R, i), R.cost - rCost(I, R.d, rest), 1e-9); }
      for (let q = 0; q < 12; q++) {
        const c = Math.floor(rand() * I.n); if (R.nodes.includes(c)) continue;
        let bd = Infinity; for (let p = 0; p <= R.nodes.length; p++) { const t = R.nodes.slice(); t.splice(p, 0, c); bd = Math.min(bd, rCost(I, R.d, t) - R.cost); }
        const x = M.bestPos(Pt, R, c);
        if (R.load + I.dem[c] > I.Q[R.d]) assert.strictEqual(x, null); else { near(x.delta, bd, 1e-9); const t = R.nodes.slice(); t.splice(x.p, 0, c); near(rCost(I, R.d, t) - R.cost, bd, 1e-9); }
      }
    }
  }
});

test('local search: every operator keeps the books right, never worsens, and the result is feasible', () => {
  for (const key of ['CMT2', 'lr16', 'P-n50-k8', 'p01@original_fleet']) {
    const I = C.load(prob(key)), start = V.commonStart(I, 'savings').sol, nb = V.neighbours(I, 12), c0 = V.solCost(I, start);
    for (const ops of [['relocate'], ['oropt'], ['swap'], ['swap2'], ['twoopt'], ['twooptstar'], ['swapstar'], ['routedepot', 'depotswap'], V.PRESETS.full]) {
      const ls = new LS(I, start, nb); ls.run(new Set(ops), V.mulberry32(3));
      const sol = ls.solution(); feasible(I, sol);
      near(ls.totalCost(), C.objective(I, sol), 1e-9); assert.ok(ls.totalCost() <= c0 + 1e-7, key + ' ' + ops);
    }
  }
});

test('O(1) move evaluation (sub-sequence concatenation): same best move value as rebuilding the routes, for every customer', () => {
  const ops = new Set(V.OPS.concat(['orintra']));
  let moves = 0;
  for (const key of ['A-n32-k5', 'CMT5', 'lr16', 'p01@original_fleet', 'GWKC1']) {
    const I = C.load(prob(key)), Islow = Object.assign({}, I, { slowEval: true }), nb = V.neighbours(I, 15), rand = V.mulberry32(11);
    const end = new LS(I, V.commonStart(I, 'savings').sol, nb).run(ops, V.mulberry32(5)).solution(); feasible(I, end);
    for (const start of [V.commonStart(I, 'savings').sol, end, randomSol(I, rand), randomSol(I, rand)]) {
      for (const mode of ['hard', 'soft', 'worse']) {
        const f = new LS(I, start, nb), s = new LS(Islow, start, nb);
        assert.ok(f.fast && !s.fast);
        if (mode === 'soft') { f.setSoft(3.7, 1); s.setSoft(3.7, 1); }
        if (mode === 'worse') { f.worse = true; s.worse = true; }
        for (let u = 0; u < I.n; u++) {
          const a = f.bestMove(u, nb[u], ops), b = s.bestMove(u, nb[u], ops);
          assert.strictEqual(a === null, b === null, key + ' ' + mode + ' customer ' + u);
          if (!a) continue;
          moves++;
          assert.ok(Math.abs(a.delta - b.delta) <= 1e-7 * Math.max(1, f.totalCost()), key + ' ' + mode + ' ' + u + ': ' + a.delta + ' vs ' + b.delta);
          if (mode !== 'soft') {                                 // the value of the returned move, from the routes it builds
            const A = f.R[a.ra], d2 = a.kind === 'new' ? a.d : (a.rb === null ? 0 : f.R[a.rb].d);
            const real = rCost(I, A.d, a.na) - A.cost + (a.nb ? rCost(I, d2, a.nb) - (a.kind === 'new' ? 0 : f.R[a.rb].cost) : 0);
            assert.ok(Math.abs(real - a.delta) <= 1e-7 * Math.max(1, f.totalCost()), key + ' ' + mode + ' ' + u + ': ' + real + ' vs ' + a.delta);
          }
        }
      }
    }
  }
  assert.ok(moves > 1000);
});

test('SWAP* and route reversal for the cumulative objective: each pass that moves something lowers the cost', () => {
  for (const key of ['CMT1', 'CMT3', 'lr13', 'B-n50-k7']) {
    const I = C.load(prob(key)), nb = V.neighbours(I, 12), rand = V.mulberry32(21);
    for (let s = 0; s < 6; s++) {
      const start = randomSol(I, rand); if (V.violations(I, start).length) continue;
      const ls = new LS(I, start, nb); let c = ls.totalCost(), moved = 0, idle = 0;
      for (let g = 0; g < 400 && idle < 2; g++) {
        const t = g % 2 ? ls.reversePass() : ls.swapStarCum(), c2 = ls.totalCost();
        near(c2, C.objective(I, ls.solution()), 1e-9);
        if (t.length) { assert.ok(c2 < c - 1e-8, 'pass ' + g + ': ' + c + ' -> ' + c2); moved++; idle = 0; } else { near(c2, c, 1e-12); idle++; }
        c = c2;
      }
      assert.ok(moved > 0); feasible(I, ls.solution());
    }
  }
});

test('split with a limited number of routes is optimal (checked by enumeration) and respects the capacity', () => {
  const I = C.load(prob('P-n16-k8')), rand = V.mulberry32(8);
  for (let rep = 0; rep < 40; rep++) {
    const m = 6 + Math.floor(rand() * 5), tour = M.shuffle(Array.from({ length: I.n }, (_, i) => i), rand).slice(0, m), K = 2 + Math.floor(rand() * 4);
    let best = Infinity;
    for (let mask = 0; mask < 1 << (m - 1); mask++) {             // cut points
      const parts = []; let cur = [tour[0]];
      for (let i = 1; i < m; i++) { if (mask >> (i - 1) & 1) { parts.push(cur); cur = []; } cur.push(tour[i]); }
      parts.push(cur);
      if (parts.length > K || parts.some(p => p.reduce((a, c) => a + I.dem[c], 0) > I.Q[0])) continue;
      best = Math.min(best, parts.reduce((a, p) => a + rCost(I, 0, p), 0));
    }
    const routes = M.splitTourK(I, 0, tour, K);
    assert.deepStrictEqual([].concat(...routes.map(r => r.nodes)), tour);
    if (best < Infinity) { assert.ok(routes.length <= K); near(routes.reduce((a, r) => a + rCost(I, 0, r.nodes), 0), best, 1e-9); }
    else assert.ok(routes.length > K);                          // no split into K routes exists: the surplus is left to repairFleet
  }
});

test('fleet: the total K binds over all depots (checker, penalty, local search, repair)', () => {
  const r = prob('lr04'), I = C.load(r), sol = V.commonStart(I, 'savings').sol; feasible(I, sol);
  const many = { routes: Array.from({ length: I.n }, (_, c) => ({ d: V.internals.nearestDepot(I, c), nodes: [c] })) };
  assert.ok(V.violations(I, many).some(v => /total fleet/.test(v))); assert.strictEqual(V.excess(I, many), I.n - I.K);
  const fixed = V.repairFleet(I, V.copySol(many)); assert.ok(fixed.routes.length <= I.K); feasible(I, fixed);
  const ls = new LS(I, sol, V.neighbours(I, 12)); ls.run(new Set(V.PRESETS.full), V.mulberry32(1));
  assert.ok(ls.solution().routes.length <= I.K);
});

const ITERS = { sisr: 3000, ils: 25, sa: 20000, ta: 20000, rtr: 20000, tabu: 1500, vns: 20, grasp: 5, msls: 5, alns: 300, lns: 300, ig: 600, ga: 30, aco: 15, grasppr: 6, scatter: 20, brkga: 100, pso: 100, de: 100, rkrs: 100,
  'ils-f': 12, 'sa-f': 20000, 'vns-f': 30, 'ig-f': 40, 'grasppr-f': 8, 'scatter-f': 30, 'brkga-f': 30, 'de-f': 30, 'alns-f': 300, 'tabu-f': 60, 'ga-f': 30 };
test('all 31 methods run on a single-depot and a multi-depot instance: feasible, at most K routes, never worse than the start', () => {
  assert.deepStrictEqual(Object.keys(V.METHODS).sort(), Object.keys(ITERS).sort());
  for (const key of ['A-n32-k5', 'lr07']) {
    const r = prob(key), I = C.load(r);
    for (const m of Object.keys(ITERS)) {
      const x = C.run(I, m, 0, 7, { iters: ITERS[m] });
      assert.deepStrictEqual(x.violations, [], key + ' ' + m); assert.ok(x.routes <= I.K);
      near(x.cost, x.engineCost, 1e-9); assert.ok(x.cost <= x.startCost + 1e-7, key + ' ' + m);
      assert.ok(x.cost >= r.target - 1e-6 * r.target, key + ' ' + m + ': ' + x.cost + ' is below the proved optimum ' + r.target);
      for (let k = 1; k < x.hist.length; k++) assert.ok(x.hist[k][1] <= x.hist[k - 1][1] + 1e-7);
      const again = C.run(I, m, 0, 7, { iters: ITERS[m] }); assert.strictEqual(again.cost, x.cost, m + ' is not reproducible for a fixed seed');
    }
  }
});

test('reference points: SISR reaches the proved optima of CMT1 and lr04 within 2 % at a fixed budget', () => {
  for (const [key, iters] of [['CMT1', 60000], ['lr04', 20000]]) {
    const r = prob(key); assert.ok(r.optimal);
    const x = C.run(C.load(r), 'sisr', 0, 1, { iters }); assert.deepStrictEqual(x.violations, []);
    assert.ok(x.cost <= r.target * 1.02 && x.cost >= r.target - 1e-3, key + ': ' + x.cost + ' vs ' + r.target);
  }
});

/* ---- mixed fleet: vehicle types with their own capacity, number of vehicles and speed (ccvrp.js loadMixed) ---- */
const small = name => ({ instance: name, file: 'data/ccvrp/small/' + name[0] + '/' + name + '.vrp', rounded: true });
const MIXED = [['P-n23-k8', 'van:25:2:4;truck:60:1:4'], ['A-n32-k5', C.fleetRuleAB1(100, 5)], ['B-n50-k7', 'a:70:3:2;b:100:1.5:3;c:160:1:3'], ['P-n76-k5', C.fleetRuleAB1(280, 5)]];

test('mixed fleet: one type, or identical types, is the CCVRP; the cost of a route is its sum of arrival times divided by the speed', () => {
  const r = prob('P-n23-k8'), H = C.load(r), one = C.loadMixed(small('P-n23-k8'), 'std:40:1:8'), two = C.loadMixed(small('P-n23-k8'), 'a:40:1:4;b:40:1:4'), mix = C.loadMixed(small('P-n23-k8'), 'van:25:2:4;truck:60:1:4');
  const nodes = [3, 7, 9, 1];
  near(rCost(one, 0, nodes), rCost(H, 0, nodes), 1e-12); near(rCost(two, 1, nodes), rCost(H, 0, nodes), 1e-12);
  near(rCost(mix, 0, nodes), rCost(H, 0, nodes) / 2, 1e-12); near(rCost(mix, 1, nodes), rCost(H, 0, nodes), 1e-12);
  assert.strictEqual(mix.K, 8); assert.deepStrictEqual(mix.fleet, [4, 4]); assert.deepStrictEqual(mix.Q, [25, 60]);
  assert.strictEqual(C.fleetRuleAB1(40, 8), 'van:25:2:4;truck:60:1:4');
  const sol = { routes: [{ d: 0, nodes: [0, 1] }, { d: 1, nodes: [2, 3, 4] }] };
  near(C.objective(mix, sol), rCost(mix, 0, [0, 1]) + rCost(mix, 1, [2, 3, 4]), 1e-12);
  assert.strictEqual(C.solText(mix, sol), 'van 0 1 2\ntruck 0 3 4 5\n');
  const bad = { routes: Array.from({ length: mix.n }, (_, c) => ({ d: 0, nodes: [c] })) };
  assert.ok(V.violations(mix, bad).some(v => /fleet/.test(v)));
});

test('mixed fleet: insertion and removal costs, and the O(1) move evaluation, equal the difference of route costs', () => {
  const ops = new Set(V.OPS.concat(['orintra'])); let moves = 0, cross = 0;
  for (const [name, fleet] of MIXED) {
    const I = C.loadMixed(small(name), fleet), Islow = Object.assign({}, I, { slowEval: true }), nb = V.neighbours(I, 15), rand = V.mulberry32(11);
    const start0 = V.commonStart(I, 'savings').sol, Pt = M.mkPart(I, start0);
    for (const R of Pt.routes) {
      for (let i = 0; i < R.nodes.length; i++) { const rest = R.nodes.slice(); rest.splice(i, 1); near(M.removalGain(Pt, R, i), R.cost - rCost(I, R.d, rest), 1e-9); }
      for (let q = 0; q < 12; q++) {
        const c = Math.floor(rand() * I.n); if (R.nodes.includes(c)) continue;
        let bd = Infinity; for (let p = 0; p <= R.nodes.length; p++) { const t = R.nodes.slice(); t.splice(p, 0, c); bd = Math.min(bd, rCost(I, R.d, t) - R.cost); }
        const x = M.bestPos(Pt, R, c);
        if (R.load + I.dem[c] > I.Q[R.d]) assert.strictEqual(x, null); else near(x.delta, bd, 1e-9);
      }
    }
    const end = new LS(I, start0, nb).run(ops, V.mulberry32(5)).solution();
    for (const start of [start0, end, randomSol(I, rand), randomSol(I, rand)]) for (const mode of ['hard', 'soft', 'worse']) {
      const f = new LS(I, start, nb), s = new LS(Islow, start, nb);
      assert.ok(f.fast && !s.fast);
      if (mode === 'soft') { f.setSoft(3.7, 1); s.setSoft(3.7, 1); }
      if (mode === 'worse') { f.worse = true; s.worse = true; }
      for (let u = 0; u < I.n; u++) {
        const a = f.bestMove(u, nb[u], ops), b = s.bestMove(u, nb[u], ops);
        assert.strictEqual(a === null, b === null, name + ' ' + mode + ' customer ' + u);
        if (!a) continue;
        moves++;
        assert.ok(Math.abs(a.delta - b.delta) <= 1e-7 * Math.max(1, f.totalCost()), name + ' ' + mode + ' ' + u + ': ' + a.delta + ' vs ' + b.delta);
        if (mode !== 'soft') {
          const A = f.R[a.ra], d2 = a.kind === 'new' ? a.d : (a.rb === null ? 0 : f.R[a.rb].d);
          const real = rCost(I, A.d, a.na) - A.cost + (a.nb ? rCost(I, d2, a.nb) - (a.kind === 'new' ? 0 : f.R[a.rb].cost) : 0);
          assert.ok(Math.abs(real - a.delta) <= 1e-7 * Math.max(1, f.totalCost()), name + ' ' + mode + ' ' + u + ': ' + real + ' vs ' + a.delta);
          if (a.nb && d2 !== A.d) cross++;
        }
      }
    }
  }
  assert.ok(moves > 500 && cross > 20, moves + ' moves, ' + cross + ' between vehicle types');
});

test('mixed fleet: local-search operators, SWAP* and the change of vehicle type keep the books right and never worsen', () => {
  for (const [name, fleet] of MIXED) {
    const I = C.loadMixed(small(name), fleet), start = V.commonStart(I, 'savings').sol, nb = V.neighbours(I, 12), c0 = V.solCost(I, start);
    feasible(I, start);
    for (const ops of [['relocate'], ['oropt'], ['swap'], ['swap2'], ['twoopt'], ['twooptstar'], ['swapstar'], ['routedepot', 'depotswap'], V.PRESETS.full]) {
      const ls = new LS(I, start, nb); ls.run(new Set(ops), V.mulberry32(3));
      const sol = ls.solution(); feasible(I, sol);
      near(ls.totalCost(), C.objective(I, sol), 1e-9); assert.ok(ls.totalCost() <= c0 + 1e-7, name + ' ' + ops);
    }
    const rand = V.mulberry32(21);
    for (let s = 0; s < 4; s++) {
      const st = randomSol(I, rand); if (V.violations(I, st).length) continue;
      const ls = new LS(I, st, nb); let c = ls.totalCost();
      for (let g = 0; g < 200; g++) {
        const t = g % 3 === 0 ? ls.swapStarCum() : g % 3 === 1 ? ls.reversePass() : ls.depotPass(new Set(['routedepot', 'depotswap'])), c2 = ls.totalCost();
        near(c2, C.objective(I, ls.solution()), 1e-9);
        if (t.length) assert.ok(c2 < c - 1e-8, 'pass ' + g + ': ' + c + ' -> ' + c2); else near(c2, c, 1e-12);
        c = c2;
      }
      feasible(I, ls.solution());
    }
  }
});

test('mixed fleet: all 31 methods give a feasible solution; P-n23-k8 with 4 vans and 4 trucks is not below the proved optimum 433.5', () => {
  for (const [name, fleet, opt] of [['P-n23-k8', 'van:25:2:4;truck:60:1:4', 433.5], ['A-n32-k5', C.fleetRuleAB1(100, 5), null]]) {
    const I = C.loadMixed(small(name), fleet); let best = Infinity;
    for (const m of Object.keys(ITERS)) {
      const x = C.run(I, m, 0, 7, { iters: ITERS[m] });
      assert.deepStrictEqual(x.violations, [], name + ' ' + m); assert.ok(x.routes <= I.K);
      near(x.cost, x.engineCost, 1e-9); assert.ok(x.cost <= x.startCost + 1e-7, name + ' ' + m);
      if (opt !== null) assert.ok(x.cost >= opt - 1e-6, name + ' ' + m + ': ' + x.cost + ' is below the proved optimum');
      best = Math.min(best, x.cost);
    }
    if (opt !== null) near(best, opt, 1e-9);                      // the optimum proved by src/ccvrp_mixed_fleet_bp.py
  }
});

console.log(passed + ' passed');
