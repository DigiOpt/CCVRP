// JavaScript twins of the two checks in cpp/methods_selftest.hpp (see there); loading this file registers them as the
// engine methods '_chrom' and '_soft'.  Used by tests/cpp_methods.cjs and tests/cpp_trace.cjs.
'use strict';
const C = require('../engine/ccvrp.js'), V = C.V, M = V.methodsInternals, { LS, solCost } = V.internals;

V.engines._chrom = (env, init) => {
  const I = env.I, rand = env.rand, ctx = M.ctxOf(I, env.cfg); let prev = M.giantTour(I, init);
  return { one() {
    const s = M.descend(I, ctx, env, M.decodeKeys(I, ctx, M.randomKeys(I, rand))); env.offer(s);
    const t = M.giantTour(I, s), dep = M.depGenes(I, ctx, s);
    env.offer(s, 1e7 + M.brokenPairs(t, prev));
    for (const mid of M.relink(t, prev, [0.25, 0.5, 0.75])) env.offer(M.decodeTour(I, ctx, mid));
    const child = M.orderCrossover(t, prev, rand); env.offer(M.decodeChrom(I, ctx, child, dep));
    prev = t;
  } };
};
V.engines._soft = (env, init) => {
  const I = env.I, rand = env.rand, ctx = M.ctxOf(I, env.cfg), ops = new Set(M.opsFor(I, env.cfg).concat(['swap2']));
  let tot = 0; for (let c = 0; c < I.n; c++) tot += I.dem[c];
  const pen0 = solCost(I, init) / (I.n + init.routes.length) / (tot / I.n), gops = new Set(['relocate', 'oropt', 'swap', 'swap2', 'twoopt', 'twooptstar']);
  return { one() {
    const ls = new LS(I, M.decodeKeys(I, ctx, M.randomKeys(I, rand)), ctx.nb); ls.setSoft(pen0 * (0.05 + 0.2 * rand()), 1); ls.run(ops, rand);
    env.offer(init, 1e7 + ls.totalCost()); env.offer(init, 1e7 + ls.excessLoad());
    ls.worse = true; ls.admissible = m => (m.na.length + (m.nb ? m.nb.length : 0) + (m.kind === 'new' ? 1 : 0)) % 3 !== 0;
    let sum = 0;
    for (let u = 0; u < I.n; u++) { const m = ls.bestMove(u, ctx.adj[u].slice(0, 5), gops); if (m) sum += m.delta; }
    env.offer(init, 1e7 + sum);
    for (let u = 0; u < I.n; u += 7) { const m = ls.bestMove(u, ctx.nb[u], gops); if (m) ls.apply(m); }
    env.offer(init, 1e7 + ls.totalCost()); env.offer(init, 1e7 + ls.excessLoad());
  } };
};
