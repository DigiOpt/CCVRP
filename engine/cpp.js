// Bridge to the C++ programs in cpp/: writes the engine's view of a problem and a start solution to a binary file
// (format: see the head of cpp/sisr.cpp), runs the program and reads the solution back.
//   node engine/cpp.js CMT1 --seconds 5 [--program alns] [--seed 1] [--iters N] [--objective mixed]     one run, the result as JSON
//   node engine/cpp.js CMT1 --program ccvrp --method ta --iters 20000                                  a method of cpp/ccvrp.cpp
'use strict';
const fs = require('fs'), os = require('os'), path = require('path'), cp = require('child_process');
const C = require('./ccvrp.js'), V = C.V;
const exeOf = name => path.join(C.ROOT, 'cpp', 'build', name + (process.platform === 'win32' ? '.exe' : ''));     // name: sisr | alns | ccvrp

function exportInstance(I, init, file) {
  if (!I.cum) throw new Error('cpp: only the cumulative objective is supported');
  const routes = init.routes.filter(r => r.nodes.length), f64 = a => Buffer.from(Float64Array.from(a).buffer), i32 = a => Buffer.from(Int32Array.from(a).buffer);
  const parts = [i32([I.n, I.t, I.K === undefined || !isFinite(I.K) ? -1 : I.K, routes.length]), f64(I.Q), f64(I.fleet), f64(I.w || new Array(I.t).fill(1)), f64(I.dem),
    Buffer.from(I.D.buffer, I.D.byteOffset, I.D.byteLength)];
  for (const r of routes) parts.push(i32([r.d, r.nodes.length].concat(r.nodes)));
  fs.writeFileSync(file, Buffer.concat(parts));
}

/* format 2, read by cpp/core.hpp (the layout is at its head): format 1 plus a magic number, flags, the coordinates and I.home */
function exportInstance2(I, init, file) {
  if (!I.cum) throw new Error('cpp: only the cumulative objective is supported');
  if (I.Dmax.some(x => isFinite(x)) || Array.from(I.srv).some(x => x !== 0)) throw new Error('cpp: route-duration limits and service times are not supported');
  const routes = init.routes.filter(r => r.nodes.length), f64 = a => Buffer.from(Float64Array.from(a).buffer), i32 = a => Buffer.from(Int32Array.from(a).buffer);
  const flags = (I.w ? 1 : 0) | (I.home ? 2 : 0) | (I.rounded ? 4 : 0);
  const parts = [i32([0x32564343, I.n, I.t, I.K === undefined || !isFinite(I.K) ? -1 : I.K, routes.length, flags]), f64(I.Q), f64(I.fleet), f64(I.w || new Array(I.t).fill(1)), f64(I.dem),
    Buffer.from(I.D.buffer, I.D.byteOffset, I.D.byteLength), f64(I.x), f64(I.y)];
  if (I.home) parts.push(i32([].concat(...I.home.map(h => { if (h.length !== I.t) throw new Error('cpp: I.home must list every vehicle type'); return h; }))));
  for (const r of routes) parts.push(i32([r.d, r.nodes.length].concat(r.nodes)));
  fs.writeFileSync(file, Buffer.concat(parts));
}

/* same interface and result fields as run() of engine/ccvrp.js; opts.program: sisr (default), alns, or ccvrp with opts.method
 * (a method of cpp/ccvrp.cpp: `ccvrp --list`); opts.params {name: value} overrides parameters of a ccvrp method */
function run(I, seconds, seed, opts) {
  const o = opts || {}, t0 = Date.now(), prog = o.program || 'sisr', EXE = exeOf(prog), multi = prog === 'ccvrp';
  if (multi && !o.method) throw new Error('cpp: program ccvrp needs opts.method');
  if (!fs.existsSync(EXE)) throw new Error('cpp: build the program first: g++ -O2 -std=c++17 -o ' + path.relative(C.ROOT, EXE) + ' cpp/' + prog + '.cpp');
  const start = V.commonStart(I, o.construct || 'savings'), tag = path.join(os.tmpdir(), 'ccvrp_' + process.pid + '_' + Math.random().toString(36).slice(2));
  (multi ? exportInstance2 : exportInstance)(I, start.sol, tag + '.bin');
  const extra = multi ? ['--method', o.method].concat(...Object.keys(o.params || {}).map(k => ['--set', k + '=' + o.params[k]])) : [];
  let out;
  try {
    out = JSON.parse(cp.execFileSync(EXE, [tag + '.bin', tag + '.txt', '--seed', String(seed)].concat(extra, o.iters ? ['--iters', String(o.iters)] : ['--seconds', String(seconds)]), { encoding: 'utf8' }));
    var sol = { routes: fs.readFileSync(tag + '.txt', 'utf8').trim().split('\n').filter(Boolean).map(l => { const a = l.trim().split(/\s+/).map(Number); return { d: a[0], nodes: a.slice(1) }; }) };
  } finally { for (const e of ['.bin', '.txt']) try { fs.unlinkSync(tag + e); } catch (_) { /* nothing to remove */ } }
  const viol = V.violations(I, sol);
  return { method: (multi ? o.method : prog) + '-cpp', seed, sol, cost: C.objective(I, sol), engineCost: V.solCost(I, sol), violations: viol, routes: sol.routes.length,
    startCost: C.objective(I, start.sol), startFeasible: V.violations(I, start.sol).length === 0, startRepaired: start.repaired,
    iters: out.iterations, planned: out.planned, seconds: out.seconds, wall: (Date.now() - t0) / 1000, hist: [[0, 0, 0], [0, 0, out.time_to_best * 1000]], stats: {} };
}

module.exports = { exeOf, exportInstance, exportInstance2, run };

if (require.main === module) {
  const arg = (k, d) => { const i = process.argv.indexOf('--' + k); return i < 0 ? d : process.argv[i + 1]; };
  const mixed = arg('objective') === 'mixed', key = process.argv[2];
  let I;
  if (mixed) {
    const r = C.parseCsv(fs.readFileSync(path.join(C.ROOT, 'data', 'mixed', 'instances_mixed.csv'), 'utf8')).find(x => x.instance + '@' + x.rule === key || x.instance === key);
    I = C.loadMixed({ key, instance: r.instance, file: r.file, rounded: r.distances === 'euclidean_rounded' }, r.fleet);
  } else I = C.load(C.problems().find(p => p.key === key));
  const x = run(I, +arg('seconds', 5), +arg('seed', 1), Object.assign({ program: arg('program', 'sisr'), method: arg('method') }, arg('iters') ? { iters: +arg('iters') } : {}));
  console.log(JSON.stringify({ problem: key, cost: x.cost, feasible: !x.violations.length, routes: x.routes, iterations: x.iters, seconds: x.seconds, time_to_best: x.hist[1][2] / 1000 }));
}
