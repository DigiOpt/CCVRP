// Checks that the methods of cpp/ccvrp.cpp follow the trajectory of the JavaScript engine: same start, seed and number of
// iterations -> same final cost, and a feasible solution.
//   node tests/cpp_methods.cjs [--methods ta,lns,...] [--problems CMT1,lr13,mixed:P-n23-k8,...] [--seeds 1,7] [--scale 1]
// Default: the study methods vns-f, brkga-f and de-f (--methods all: every method that `ccvrp --list` reports), on single-depot, multi-depot, one larger and mixed-fleet problems (a few
// minutes).  A problem "mixed:<instance>" comes from data/mixed/instances_mixed.csv; "free:<key>" is <key> without the limit on
// the total fleet (the unlimited split).  Methods whose name starts with "_" are the helper checks of cpp/methods_selftest.hpp:
// they are compared iteration by iteration (tests/cpp_trace.cjs).  On a mismatch the first diverging iteration is printed.
// Build first:  g++ -O2 -std=c++17 -Wall -Wextra -o cpp/build/ccvrp cpp/ccvrp.cpp
'use strict';
const cp = require('child_process');
const C = require('../engine/ccvrp.js'), V = C.V, X = require('../engine/cpp.js'), T = require('./cpp_trace.cjs');
const arg = (k, d) => { const i = process.argv.indexOf('--' + k); return i < 0 ? d : process.argv[i + 1]; };

/* iterations per run on a problem of about 50 customers (a method that is not listed gets 100); larger problems get fewer */
const ITERS = { ta: 50000, rtr: 50000, lns: 4000, grasp: 100, msls: 100, 'ils-f': 150, 'vns-f': 400, 'ig-f': 400, 'brkga-f': 150, 'de-f': 150, _chrom: 40, _soft: 40 };
const PROBLEMS = ['CMT1', 'A-n32-k5', 'lr13', 'p01@original_fleet', 'GWKC1', 'mixed:P-n23-k8', 'mixed:E-n76-k10', 'mixed:CMT1', 'free:CMT1'];

function loadProblem(name) {
  if (name.startsWith('mixed:')) return T.loadProblem(name.slice(6), true);
  if (name.startsWith('free:')) { const I = T.loadProblem(name.slice(5), false); I.K = Infinity; I.name += '+free'; return I; }
  return T.loadProblem(name, false);
}
const registered = cp.execFileSync(X.exeOf('ccvrp'), ['--list'], { encoding: 'utf8' }).trim().split(/\r?\n/).map(l => l.split(' ')[0]);
const methods = arg('methods') === 'all' ? registered : (arg('methods') || 'vns-f,brkga-f,de-f').split(','), problems = (arg('problems') || PROBLEMS.join(',')).split(',');
const seeds = arg('seeds', '1,7').split(',').map(Number), scale = +arg('scale', 1);
for (const m of methods) if (!registered.includes(m)) throw new Error('method ' + m + ' is not registered in cpp/ccvrp.cpp (ccvrp --list)');

let same = 0, bad = 0; const t0 = Date.now(), table = new Map(methods.map(m => [m, []]));
for (const name of problems) {
  const I = loadProblem(name);
  for (const method of methods) {
    let ok = true;
    for (const seed of seeds) {
      const iters = Math.max(5, Math.round((ITERS[method] || 100) * scale * Math.min(1, Math.pow(50 / I.n, 1.5)))), a = Date.now();
      let line, good;
      if (method.startsWith('_')) {                                  // helper check: the whole trace must agree
        const r = T.compare(I, method, seed, iters); good = !r.first;
        line = good ? 'SAME    trace of ' + iters + ' iterations' : 'DIFFERS at iteration ' + r.first + '  js ' + JSON.stringify(r.js[r.js.length - 1]) + '  cpp ' + JSON.stringify(r.cpp[r.cpp.length - 1]);
      } else {
        const js = C.run(I, method, 0, seed, { iters }), tj = Date.now() - a, cpp = X.run(I, 0, seed, { program: 'ccvrp', method, iters });
        const diff = Math.abs(js.cost - cpp.cost), feas = cpp.violations.length === 0; good = diff < 1e-6 && feas && cpp.iters === iters;
        line = (diff < 1e-6 ? 'SAME   ' : 'DIFFERS') + ' js ' + js.cost.toFixed(6) + '  cpp ' + cpp.cost.toFixed(6) + (feas ? '' : '  INFEASIBLE: ' + cpp.violations[0]) + '  ' + iters + ' it  js ' + (js.seconds * 1e6 / iters).toFixed(1) +
          ' us/it, cpp ' + (cpp.seconds * 1e6 / iters).toFixed(1) + ' us/it  (' + tj + ' ms)';
        if (diff >= 1e-6) { const r = T.compare(I, method, seed, iters); line += r.first ? '\n        first difference at iteration ' + r.first + ' (iteration, draws, best, offers, offered)  js ' + JSON.stringify(r.js[r.js.length - 1]) + '  cpp ' + JSON.stringify(r.cpp[r.cpp.length - 1]) : '\n        (the traces agree: the difference is in the driver, not in the method)'; }
      }
      console.log((method + '          ').slice(0, 10) + (name + '                    ').slice(0, 20) + ' seed ' + seed + '  ' + line);
      if (good) same++; else { bad++; ok = false; }
    }
    table.get(method).push(ok ? 'SAME' : 'differs');
  }
}
console.log('\n' + 'method'.padEnd(10) + problems.map(p => p.replace('@original_fleet', '@of').padEnd(17)).join(''));
for (const [m, row] of table) console.log(m.padEnd(10) + row.map(x => x.padEnd(17)).join(''));
console.log('\n' + same + ' same, ' + bad + ' different or infeasible  (' + seeds.length + ' seeds per cell, ' + Math.round((Date.now() - t0) / 1000) + ' s)');
process.exit(bad ? 1 : 0);
