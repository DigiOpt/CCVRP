// Finds the first iteration where a method of cpp/ccvrp.cpp leaves the trajectory of the JavaScript engine.
//   node tests/cpp_trace.cjs <problem> <method> [--seed 1] [--iters 200] [--mixed]
// <problem>: a key of engine/ccvrp.js (CMT1, lr13, p01@original_fleet, ...) or, with --mixed, an instance of data/mixed/instances_mixed.csv.
// Both sides print, after every iteration, the number of random draws so far, the best objective, and the number and the sum
// of the objectives of all env.offer calls so far; the first line that differs is reported with the two lines before it.  A different number of draws = a missed or extra rand(); the same draws
// and another cost = arithmetic, a sort order or a tie.
'use strict';
const fs = require('fs'), os = require('os'), path = require('path'), cp = require('child_process');
const C = require('../engine/ccvrp.js'), V = C.V, X = require('../engine/cpp.js');
require('./cpp_selftest.cjs');
const arg = (k, d) => { const i = process.argv.indexOf('--' + k); return i < 0 ? d : process.argv[i + 1]; };

function loadProblem(key, mixed) {
  if (!mixed) { const r = C.problems().find(p => p.key === key); if (!r) throw new Error('unknown problem ' + key); return C.load(r); }
  const r = C.parseCsv(fs.readFileSync(path.join(C.ROOT, 'data', 'mixed', 'instances_mixed.csv'), 'utf8')).find(x => x.instance + '@' + x.rule === key || x.instance === key);
  if (!r) throw new Error('unknown mixed-fleet problem ' + key);
  return C.loadMixed({ key, instance: r.instance, file: r.file, rounded: r.distances === 'euclidean_rounded' }, r.fleet);
}
/* the JavaScript side: createEngineSearch of vrp.js with a counting random generator */
function traceJs(I, method, seed, iters) {
  const init = V.commonStart(I, 'savings').sol, EPS = 1e-9, rand0 = V.mulberry32(seed || 1), cfg = { mode: method, seed, ops: V.PRESETS.full, k: 12, iters };
  let draws = 0, it = 0, offers = 0, offered = 0, best = V.copySol(init); const obj = s => V.solCost(I, s) + 1e6 * V.excess(I, s); let bestO = obj(best);
  const set = V.STUDY_CONFIG[method] || 'literature';
  const env = { I, rand: () => { draws++; return rand0(); }, cfg, iters, obj, stats: {}, params: Object.assign({}, (set === 'tuned' ? V.TUNED_PARAMS : V.LITERATURE_PARAMS)[method]),
    get it() { return it; }, get bestO() { return bestO; }, get bestSol() { return best; },
    offer(sol, o) { if (o === undefined) o = obj(sol); offers++; offered += o; if (o < bestO - EPS) { best = V.copySol(sol); bestO = o; return true; } return false; } };
  const body = V.engines[method](env, V.copySol(init)), out = [];
  while (it < iters) { it++; body.one(); out.push([it, draws >>> 0, bestO, offers, offered]); }
  return out;
}
function traceCpp(I, method, seed, iters) {
  const tag = path.join(os.tmpdir(), 'ccvrp_trace_' + process.pid);
  X.exportInstance2(I, V.commonStart(I, 'savings').sol, tag + '.bin');
  try {
    const r = cp.spawnSync(X.exeOf('ccvrp'), [tag + '.bin', tag + '.txt', '--method', method, '--seed', String(seed), '--iters', String(iters), '--trace'], { encoding: 'utf8', maxBuffer: 1 << 30 });
    if (r.status !== 0) throw new Error('ccvrp failed: ' + r.stderr.slice(0, 500));
    return r.stderr.trim().split('\n').map(l => l.trim().split(/\s+/).map(Number));
  } finally { for (const e of ['.bin', '.txt']) try { fs.unlinkSync(tag + e); } catch (_) { /* nothing to remove */ } }
}
function compare(I, method, seed, iters) {
  const a = traceJs(I, method, seed, iters), b = traceCpp(I, method, seed, iters);
  for (let k = 0; k < Math.max(a.length, b.length); k++) {
    const x = a[k], y = b[k];
    if (!x || !y || x.some((v, q) => v !== y[q])) return { first: k + 1, js: a.slice(Math.max(0, k - 2), k + 1), cpp: b.slice(Math.max(0, k - 2), k + 1) };
  }
  return { first: 0, last: a[a.length - 1] };
}
module.exports = { loadProblem, traceJs, traceCpp, compare };

if (require.main === module) {
  const key = process.argv[2], method = process.argv[3], seed = +arg('seed', 1), iters = +arg('iters', 200);
  const r = compare(loadProblem(key, process.argv.includes('--mixed')), method, seed, iters);
  if (!r.first) console.log('SAME  ' + key + ' ' + method + ' seed ' + seed + ': ' + iters + ' iterations, ' + r.last[1] + ' draws, best ' + r.last[2]);
  else { console.log('DIFFERS at iteration ' + r.first + '   (iteration, draws, best objective, offers, sum of offered objectives)'); console.log('  js : ' + JSON.stringify(r.js)); console.log('  cpp: ' + JSON.stringify(r.cpp)); process.exitCode = 1; }
}
