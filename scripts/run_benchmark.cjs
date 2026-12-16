// Runs search methods on benchmark problems in parallel worker processes and writes one CSV line per run.
//   node scripts/run_benchmark.cjs --plan first --out results/first_run --jobs 5
//   node scripts/run_benchmark.cjs --instances CMT1,lr13 --methods sisr,alns-f --seconds 5 --seeds 2 --out results/x
// --instances accepts problem keys (see `key` in engine/ccvrp.js: CMT1, p01@original_fleet, ...) and set names (CMT, lr, ...).
// --shard i/N runs only the i-th of N interleaved parts of the task list (one part per machine; scripts/merge_runs.py joins them).
// --iters-from <runs.csv> gives every run the number of iterations that an earlier run planned for the same problem and method
//   (column planned_iterations) instead of a time budget, so that the result does not depend on the speed of the machine.
// Output: <out>/runs.csv and <out>/best/<key>.txt (best feasible solution per problem, in the format of data/solutions).
'use strict';
const fs = require('fs'), path = require('path'), cp = require('child_process');
const C = require('../engine/ccvrp.js');

/* mixed fleet: the problems of data/mixed/instances_mixed.csv (scripts/build_mixed_instances.py); key = instance@rule */
function mixedProblems() {
  const num = s => (s === '' || s === undefined ? null : +s);
  return C.parseCsv(fs.readFileSync(path.join(C.ROOT, 'data', 'mixed', 'instances_mixed.csv'), 'utf8')).map(r => ({
    set: r.set, key: r.instance + '@' + r.rule, instance: r.instance, file: r.file, n: +r.n_customers, depots: 1, K: r.fleet, fleet: r.fleet,
    rounded: r.distances === 'euclidean_rounded', target: num(r.reference), optimal: r.reference_status === 'optimal' }));
}
let probCache = null;
const problemsOf = objective => probCache || (probCache = objective === 'mixed' ? mixedProblems() : C.problems());

if (process.argv[2] === '--worker') {
  const cache = new Map();
  process.on('message', t => {
    try {
      const r = problemsOf(t.objective).find(p => p.key === t.key);
      if (!cache.has(t.key)) { cache.clear(); cache.set(t.key, t.objective === 'mixed' ? C.loadMixed(r, r.fleet) : C.load(r, { objective: t.objective })); }
      const I = cache.get(t.key), o = t.iters ? { iters: t.iters } : undefined;
      const cpp = /^(.+)-cpp$/.exec(t.method), own = cpp && (cpp[1] === 'sisr' || cpp[1] === 'alns');     // sisr-cpp, alns-cpp: their own programs of cpp/; <method>-cpp: cpp/ccvrp.cpp
      const x = cpp ? require('../engine/cpp.js').run(I, t.seconds, t.seed, Object.assign(own ? { program: cpp[1] } : { program: 'ccvrp', method: cpp[1] }, o)) : C.run(I, t.method, t.seconds, t.seed, o);
      process.send({ t, ok: true, cost: x.cost, feasible: !x.violations.length, violation: x.violations[0] || '', routes: x.routes, startCost: x.startCost, startFeasible: x.startFeasible,
        startRepaired: x.startRepaired, iters: x.iters, planned: x.planned, seconds: x.seconds, wall: x.wall, timeToBest: x.hist[x.hist.length - 1][2] / 1000, sol: C.solText(I, x.sol) });
    } catch (e) { process.send({ t, ok: false, error: String(e && e.stack || e).split('\n').slice(0, 3).join(' | ') }); }
  });
  return;
}

const arg = (k, d) => { const i = process.argv.indexOf('--' + k); return i < 0 ? d : process.argv[i + 1]; };
const objective = arg('objective', 'ccvrp');                         // ccvrp (default) | cvrp (closed routes, total distance, free fleet) | mixed (vehicle types)
const P = problemsOf(objective).filter(p => objective !== 'cvrp' || p.depots === 1).map(p => {
  if (objective !== 'cvrp') return p;
  const c = C.cvrpTarget(p); return Object.assign({}, p, { target: c ? c.value : null, optimal: !!(c && c.optimal), K: 0 });
}).filter((p, i, a) => objective !== 'cvrp' || a.findIndex(q => q.file === p.file) === i), byKey = new Map(P.map(p => [p.key, p]));
const expand = list => [].concat(...list.split(',').map(s => { const ks = byKey.has(s) ? [s] : P.filter(p => p.set === s).map(p => p.key); if (!ks.length) throw new Error('unknown problem or set: ' + s); return ks; }));
/* the first trial: a spread of every benchmark set that has reference values, each with a budget that grows with the size */
const PLANS = {
  first: [
    ['CMT1,CMT2,CMT3,CMT4,CMT5,CMT11,CMT12', 10],
    ['A-n32-k5,A-n45-k7,A-n60-k9,A-n69-k9,A-n80-k10,B-n31-k5,B-n45-k6,B-n57-k9,B-n68-k9,B-n78-k10,E-n22-k4,E-n51-k5,E-n76-k10,E-n101-k14,M-n101-k10,M-n151-k12,P-n16-k8,P-n40-k5,P-n55-k10,P-n76-k5,P-n101-k4', 3],
    ['lr01,lr04,lr07,lr08,lr10,lr11,lr13,lr14,lr16,lr17,lr18', 3],
    ['p01@original_fleet,p03@original_fleet,p06@original_fleet,p08@original_fleet,p12@original_fleet,p18@original_fleet,pr01@original_fleet,pr03@original_fleet,pr07@original_fleet,p01@K35,pr01@K35', 10],
    ['GWKC1,GWKC9,GWKC13,GWKC17', 20],
    ['L1', 30],
  ],
};
/* every problem that has a reference value, with the budgets of the first trial per set */
{
  const B = { CMT: 10, GWKC: 20, L: 30, lr: 3, p: 10, pr: 10 }, g = new Map();
  for (const p of P) if (p.target !== null) { const s = B[p.set] || 3; if (!g.has(s)) g.set(s, []); g.get(s).push(p.key); }
  if (objective === 'mixed') PLANS.small = [[P.filter(p => ['A', 'B', 'E', 'F', 'M', 'P'].includes(p.set)).map(p => p.key).join(','), 3], [P.filter(p => p.set === 'CMT').map(p => p.key).join(','), 10]];
  if (objective === 'mixed') PLANS.large = [[P.filter(p => p.set === 'GWKC').map(p => p.key).join(','), 20], [P.filter(p => p.set === 'L').map(p => p.key).join(','), 30]];
  if (objective === 'mixed') PLANS.all = PLANS.small.concat(PLANS.large);                // every mixed-fleet instance of the catalogue
  if (objective === 'cvrp') PLANS.small = [[P.filter(p => p.target !== null && ['A', 'B', 'E', 'F', 'M', 'P'].includes(p.set)).map(p => p.key).join(','), 3],
    [P.filter(p => p.target !== null && p.set === 'CMT').map(p => p.key).join(','), 10]];
  PLANS.full = [...g].sort((a, b) => a[0] - b[0]).map(([s, ks]) => [ks.join(','), s]);
}
const methods = (arg('methods') || C.V.STUDY_METHODS.join(',')).split(','), seeds = +arg('seeds', 1), jobs = +arg('jobs', 4), out = path.resolve(arg('out', 'results/run'));
const groups = arg('plan') ? PLANS[arg('plan')] : [[arg('instances'), +arg('seconds', 5)]];
const tasks = [];
for (const [list, seconds] of groups) for (const key of expand(list)) for (const method of methods) for (let seed = 1; seed <= seeds; seed++) tasks.push({ key, method, seed, seconds, objective });
for (const t of tasks) if (!byKey.has(t.key)) throw new Error('unknown problem ' + t.key);
if (arg('iters-from')) {
  const it = new Map(); for (const r of C.parseCsv(fs.readFileSync(arg('iters-from'), 'utf8'))) if (+r.planned_iterations > 0 && !it.has(r.problem + '|' + r.method)) it.set(r.problem + '|' + r.method, +r.planned_iterations);
  for (const t of tasks) { t.iters = it.get(t.key + '|' + t.method); if (!t.iters) throw new Error('--iters-from: no planned_iterations for ' + t.key + ' ' + t.method); }
}
if (arg('shard')) {
  const [i, N] = arg('shard').split('/').map(Number); if (!(i >= 1 && i <= N)) throw new Error('--shard i/N with 1 <= i <= N');
  const all = tasks.splice(0); all.forEach((t, k) => { if (k % N === i - 1) tasks.push(t); });
}
fs.mkdirSync(path.join(out, 'best'), { recursive: true });
const csv = path.join(out, 'runs.csv'), cols = ['set', 'problem', 'n', 'depots', 'K', 'method', 'seed', 'budget_s', 'cost', 'target', 'gap_pct', 'optimal_proved', 'feasible', 'routes', 'start_cost', 'start_feasible', 'start_repaired', 'iterations', 'planned_iterations', 'search_s', 'time_to_best_s', 'wall_s', 'note'];
fs.writeFileSync(csv, cols.join(',') + '\n');
/* a file-sync or antivirus program may hold a result file for a moment (EBUSY, EPERM): try again before giving up */
const patient = f => { for (let k = 0; ; k++) { try { return f(); } catch (e) { if (k >= 50 || !['EBUSY', 'EPERM', 'EACCES'].includes(e.code)) throw e; Atomics.wait(new Int32Array(new SharedArrayBuffer(4)), 0, 0, 200); } } };
const best = new Map(); let next = 0, done = 0, alive = 0; const t0 = Date.now();
console.log(tasks.length + ' runs, ' + jobs + ' workers, about ' + Math.round(tasks.reduce((a, t) => a + t.seconds, 0) / jobs / 60) + ' min of search time');
for (let j = 0; j < Math.min(jobs, tasks.length); j++) {
  const w = cp.fork(__filename, ['--worker']); alive++;
  const give = () => { if (next < tasks.length) w.send(tasks[next++]); else { w.kill(); if (--alive === 0) console.log('done in ' + Math.round((Date.now() - t0) / 1000) + ' s: ' + csv); } };
  w.on('message', m => {
    const r = byKey.get(m.t.key), f = (x, d) => (x === null || x === undefined || !isFinite(x) ? '' : (+x).toFixed(d));
    const gap = m.ok && m.feasible && r.target !== null ? (m.cost / r.target - 1) * 100 : null;
    patient(() => fs.appendFileSync(csv, [r.set, m.t.key, r.n, r.depots, r.K, m.t.method, m.t.seed, m.t.seconds, m.ok ? f(m.cost, 4) : '', f(r.target, 4), f(gap, 4), r.optimal ? 1 : '', m.ok ? +m.feasible : '', m.ok ? m.routes : '',
      m.ok ? f(m.startCost, 4) : '', m.ok ? +m.startFeasible : '', m.ok ? +m.startRepaired : '', m.ok ? m.iters : '', m.ok ? m.planned : '', m.ok ? f(m.seconds, 2) : '', m.ok ? f(m.timeToBest, 2) : '', m.ok ? f(m.wall, 2) : '',
      '"' + (m.ok ? m.violation : m.error).replace(/"/g, "'") + '"'].join(',') + '\n'));
    if (m.ok && m.feasible && (!best.has(m.t.key) || m.cost < best.get(m.t.key))) { best.set(m.t.key, m.cost); patient(() => fs.writeFileSync(path.join(out, 'best', m.t.key.replace('@', '__') + '.txt'), m.sol)); }
    if (++done % 25 === 0 || done === tasks.length) console.log(done + '/' + tasks.length + '  ' + Math.round((Date.now() - t0) / 1000) + ' s');
    give();
  });
  give();
}
