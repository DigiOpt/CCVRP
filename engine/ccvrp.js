/* ccvrp.js - bridge between the benchmark data of this repository and the search engine (vrp.js, methods.js).
 *
 * Reads data/instances.csv and the instance files (CVRPLIB .vrp, Cordeau MDVRP, Lalla-Ruiz & Voss) and builds engine
 * instances with the conventions of the CCVRP literature (see data/README.md):
 *   objective = sum of arrival times, no return leg (I.cum); a fixed total fleet K (I.K), shared by the depots;
 *   capacity Q; route-duration limits and service times ignored; distances real or rounded as the catalogue says.
 * Engine numbering: customers 0..n-1, depots 0..t-1.  File numbering (also used by the solution files): single depot
 * 0 = depot, 1..n = customers; several depots 1..n = customers, n+1..n+t = depots.
 */
'use strict';
const fs = require('fs'), path = require('path');
const V = require('./vrp.js');
require('./methods.js');

const ROOT = path.join(__dirname, '..');

function parseCsv(text) {
  const rows = []; let row = [], cell = '', q = false;
  for (let i = 0; i < text.length; i++) {
    const ch = text[i];
    if (q) { if (ch === '"') { if (text[i + 1] === '"') { cell += '"'; i++; } else q = false; } else cell += ch; }
    else if (ch === '"') q = true;
    else if (ch === ',') { row.push(cell); cell = ''; }
    else if (ch === '\n') { row.push(cell); rows.push(row); row = []; cell = ''; }
    else if (ch !== '\r') cell += ch;
  }
  if (cell.length || row.length) { row.push(cell); rows.push(row); }
  const head = rows.shift();
  return rows.filter(r => r.length === head.length).map(r => Object.fromEntries(head.map((h, i) => [h, r[i]])));
}

/* catalogue rows with numbers parsed; target = the value to beat = min(published BKS, recomputed value of the published solution) */
function catalogue() {
  const num = s => (s === '' || s === undefined ? null : +s);
  return parseCsv(fs.readFileSync(path.join(ROOT, 'data', 'instances.csv'), 'utf8')).map(r => {
    const bks = num(r.bks), rec = num(r.solution_value_recomputed);
    return Object.assign({}, r, {
      n: +r.n_customers, depots: +r.depots, K: +r.vehicles_K, Q: +r.capacity_Q, rounded: r.distances === 'euclidean_rounded',
      bks, recomputed: rec, optimal: r.optimal_proved === '1',
      target: bks === null ? rec : rec === null ? bks : Math.min(bks, rec),
      key: r.instance + (r.variant && r.variant !== 'short_run' ? '@' + r.variant : ''),
    });
  });
}
/* one row per instance and fleet setting (GWKC and L appear twice in the catalogue, once per published solution file) */
function problems() {
  const seen = new Map();
  for (const r of catalogue()) {
    const o = seen.get(r.key);
    if (!o) seen.set(r.key, r);
    else if (r.target !== null && (o.target === null || r.target < o.target)) seen.set(r.key, Object.assign({}, o, { target: r.target }));
  }
  return [...seen.values()];
}

const lines = file => fs.readFileSync(file, 'latin1').split(/\r?\n/).map(l => l.trim()).filter(l => l.length);

function readVrplib(file) {
  const head = {}, sec = {}; let cur = null;
  for (const l of lines(file)) {
    if (l === 'EOF') continue;
    if (/_SECTION$/.test(l)) { cur = l; sec[cur] = []; }
    else if (cur === null || (l.includes(':') && /^[A-Za-z]/.test(l))) { const k = l.indexOf(':'); head[l.slice(0, k).trim().toUpperCase()] = l.slice(k + 1).trim(); cur = null; }
    else sec[cur].push(l.split(/\s+/));
  }
  const dim = +head.DIMENSION, n = dim - 1, ewt = head.EDGE_WEIGHT_TYPE || 'EUC_2D';
  const dep = (sec.DEPOT_SECTION || []).map(r => +r[0]).filter(x => x > 0);
  if (dep.length !== 1 || dep[0] !== 1) throw new Error(file + ': expected the single depot 1');
  const eng = id => (id === 1 ? n : id - 2);                       // file node id -> engine index (customers first, depot last)
  const x = new Float64Array(dim), y = new Float64Array(dim), dem = new Float64Array(n);
  for (const r of sec.NODE_COORD_SECTION || []) { x[eng(+r[0])] = +r[1]; y[eng(+r[0])] = +r[2]; }
  if (sec.DEMAND_SECTION.length !== dim) throw new Error(file + ': demands');
  for (const r of sec.DEMAND_SECTION) { const id = +r[0]; if (id === 1) { if (+r[1] !== 0) throw new Error(file + ': depot demand'); } else dem[id - 2] = +r[1]; }
  let D = null;
  if (ewt === 'EXPLICIT') {
    if (head.EDGE_WEIGHT_FORMAT !== 'LOWER_ROW') throw new Error(file + ': unsupported matrix format');
    const vals = [].concat(...sec.EDGE_WEIGHT_SECTION).map(Number);
    if (vals.length !== dim * (dim - 1) / 2) throw new Error(file + ': matrix size');
    D = new Float64Array(dim * dim); let k = 0;
    for (let i = 2; i <= dim; i++) for (let j = 1; j < i; j++) { const a = eng(i), b = eng(j); D[a * dim + b] = D[b * dim + a] = vals[k++]; }
  } else if (ewt !== 'EUC_2D') throw new Error(file + ': unsupported EDGE_WEIGHT_TYPE ' + ewt);
  else if ((sec.NODE_COORD_SECTION || []).length !== dim) throw new Error(file + ': coordinates');
  return { n, t: 1, x, y, dem, Q: +head.CAPACITY, D };
}
function readCordeau(file) {
  const rows = lines(file).map(l => l.split(/\s+/).map(Number));
  const [typ, , n, t] = rows[0];
  if (typ !== 2) throw new Error(file + ': not an MDVRP file');
  const Q = rows[1][1];
  for (let d = 0; d < t; d++) if (rows[1 + d][1] !== Q) throw new Error(file + ': depots with different capacities');
  const x = new Float64Array(n + t), y = new Float64Array(n + t), dem = new Float64Array(n);
  for (let k = 0; k < n + t; k++) {
    const r = rows[1 + t + k]; if (r[0] !== k + 1) throw new Error(file + ': node ids');
    x[k] = r[1]; y[k] = r[2]; if (k < n) dem[k] = r[4];
  }
  return { n, t, x, y, dem, Q, D: null };
}
function readLr(file) {
  const tok = fs.readFileSync(file, 'latin1').split(/\s+/).filter(s => s.length).map(Number);
  const n = tok[0], t = tok[1], Q = tok[2], tot = n + t;
  if (tok.length !== 3 + 3 * tot) throw new Error(file + ': size');
  const x = new Float64Array(tot), y = new Float64Array(tot), dem = new Float64Array(n);
  for (let k = 0; k < tot; k++) { x[k] = tok[3 + 2 * k]; y[k] = tok[4 + 2 * k]; }
  for (let k = 0; k < n; k++) dem[k] = tok[3 + 2 * tot + k];
  return { n, t, x, y, dem, Q, D: null };
}
const formatOf = file => { const f = file.replace(/\\/g, '/').toLowerCase(); return f.endsWith('.vrp') ? 'vrplib' : f.includes('/lr/') ? 'lr' : 'cordeau'; };

/* engine instance of a catalogue row (or of {file, K, rounded, instance}) */
function load(row, opts) {
  const o = opts || {}, file = path.isAbsolute(row.file) ? row.file : path.join(ROOT, row.file);
  const raw = { vrplib: readVrplib, cordeau: readCordeau, lr: readLr }[formatOf(row.file)](file);
  const cvrp = o.objective === 'cvrp';                               // classic CVRP: closed routes, total distance, free fleet size
  const K = cvrp ? 1e6 : o.K || row.K, t = raw.t;
  const I = V.finish(row.key || row.instance, raw.n, t, raw.x, raw.y, raw.dem, new Float64Array(raw.n), new Array(t).fill(raw.Q),
    new Array(t).fill(Infinity), new Array(t).fill(K), !!row.rounded, { file: row.file }, raw.D || undefined);
  if (cvrp) I.cum = false; else { I.cum = o.cumulative !== false; I.K = K; }
  if (row.Q && row.Q !== raw.Q) throw new Error(row.file + ': capacity ' + raw.Q + ' differs from the catalogue (' + row.Q + ')');
  if (row.n && row.n !== raw.n) throw new Error(row.file + ': ' + raw.n + ' customers, catalogue says ' + row.n);
  return I;
}

/* ---- mixed fleet: vehicle types that differ in capacity and speed (the problem of src/ccvrp_mixed_fleet_bp.py) ----
 * Fleet text 'name:capacity:speed:count;name:capacity:speed:count;...'.  In the engine a vehicle type is a depot at the place of the
 * real depot: capacity I.Q[d], number of vehicles I.fleet[d], and the cost of a route is multiplied by I.w[d] = 1 / speed (vrp.js). */
function parseFleet(text) {
  return String(text).split(';').map(part => {
    const f = part.trim().split(':'); if (f.length !== 4) throw new Error('fleet: expected name:capacity:speed:count, got "' + part + '"');
    const t = { name: f[0], capacity: +f[1], speed: +f[2], count: +f[3] };
    if (!(t.capacity > 0 && t.speed > 0 && t.count >= 1)) throw new Error('fleet: bad vehicle type "' + part + '"');
    return t;
  });
}
/* the fleet of the study, rule "AB1": half of the K vehicles (rounded down) become fast vans with 5/8 of the capacity and speed 2, the
 * others slow trucks with 3/2 of the capacity and speed 1 (the proportions of the P-n23-k8 example in the note of 16 Dec 2026) */
const fleetRuleAB1 = (Q, K) => { const v = Math.floor(K / 2); return (v ? 'van:' + Math.round(0.625 * Q) + ':2:' + v + ';' : '') + 'truck:' + Math.round(1.5 * Q) + ':1:' + (K - v); };
/* row: {instance|key, file, rounded}; a single-depot CVRPLIB file with coordinates */
function loadMixed(row, fleetText) {
  const file = path.isAbsolute(row.file) ? row.file : path.join(ROOT, row.file), raw = readVrplib(file);
  if (raw.D) throw new Error(row.file + ': mixed fleet needs coordinates (EUC_2D)');
  const types = parseFleet(fleetText), T = types.length, n = raw.n, x = new Float64Array(n + T), y = new Float64Array(n + T);
  for (let c = 0; c < n; c++) { x[c] = raw.x[c]; y[c] = raw.y[c]; }
  for (let d = 0; d < T; d++) { x[n + d] = raw.x[n]; y[n + d] = raw.y[n]; }
  const I = V.finish((row.key || row.instance) + '+' + fleetText, n, T, x, y, raw.dem, new Float64Array(n), types.map(t => t.capacity),
    new Array(T).fill(Infinity), types.map(t => t.count), !!row.rounded, { file: row.file, fleet: fleetText });
  I.cum = true; I.K = types.reduce((a, t) => a + t.count, 0); I.types = types; I.w = types.map(t => 1 / t.speed);
  /* I.home: where the engine would ask for the nearest depot, a customer gets the type of its sector around the depot; the sectors
   * share the demand in proportion to the total capacity of each type (a customer too large for its type gets the next type that fits) */
  const ang = c => Math.atan2(y[c] - y[n], x[c] - x[n]), order = Array.from({ length: n }, (_, c) => c).sort((a, b) => ang(a) - ang(b) || a - b);
  const capTot = types.reduce((a, t) => a + t.capacity * t.count, 0), demTot = raw.dem.reduce((a, b) => a + b, 0);
  I.home = new Array(n); let k = 0, acc = 0, lim = demTot * types[0].capacity * types[0].count / capTot;
  for (const c of order) {
    while (k < T - 1 && acc + raw.dem[c] / 2 > lim) { k++; lim += demTot * types[k].capacity * types[k].count / capTot; }
    acc += raw.dem[c];
    const o = []; for (let s = 0; s < T; s++) o.push((k + s) % T);
    const fit = o.filter(d => raw.dem[c] <= types[d].capacity);
    if (!fit.length) throw new Error(row.file + ': a customer fits no vehicle type');
    I.home[c] = fit.concat(o.filter(d => !fit.includes(d)));
  }
  return I;
}

/* solutions: engine <-> file numbering */
/* mixed fleet: a line is the name of the vehicle type, the depot 0 and the customers */
const toFile = (I, sol) => sol.routes.filter(r => r.nodes.length).map(r => (I.types ? [I.types[r.d].name, 0] : [I.t === 1 ? 0 : I.n + 1 + r.d]).concat(r.nodes.map(c => c + 1)));
const solText = (I, sol) => toFile(I, sol).map(r => r.join(' ')).join('\n') + '\n';
function fromFile(I, text) {
  const routes = [];
  for (const l of text.split(/\r?\n/)) {
    const ids = l.trim().split(/\s+/).filter(s => s.length).map(Number); if (!ids.length) continue;
    routes.push({ d: I.t === 1 ? ids[0] : ids[0] - I.n - 1, nodes: ids.slice(1).map(c => c - 1) });
  }
  return { routes };
}
/* the objective straight from the definition (independent of rCost): sum of arrival times, vehicles leave at 0 */
function objective(I, sol) {
  let tot = 0;
  if (!I.cum) {                                                     // classic CVRP: length of the closed routes
    for (const r of sol.routes) { if (!r.nodes.length) continue; let prev = I.n + r.d; for (const c of r.nodes) { tot += I.D[prev * I.N + c]; prev = c; } tot += I.D[prev * I.N + I.n + r.d]; }
    return tot;
  }
  for (const r of sol.routes) { let t = 0, s = 0, prev = I.n + r.d; for (const c of r.nodes) { t += I.D[prev * I.N + c]; s += t; prev = c; } tot += I.types ? s / I.types[r.d].speed : s; }
  return tot;
}

/* one run with a time budget: the iteration budget is calibrated to it (several schedules depend on the number of iterations),
 * and the run also stops when the time is over.  Returns the best solution with its checks. */
function run(I, method, seconds, seed, opts) {
  const o = opts || {}, t0 = Date.now();
  const start = V.commonStart(I, o.construct || 'savings'), init = start.sol;
  const base = { mode: method, seed, ops: o.ops || V.PRESETS.full, k: o.k || 12, params: o.params, defaults: o.defaults };
  let iters = o.iters;
  if (!iters) {
    const P = V.createSearch(I, init, Object.assign({}, base, { iters: 1e9, seed: 12345, chunk: 1 })), probe = Math.max(100, Math.min(1500, seconds * 150));
    P.stepFor(probe * 0.4); const i1 = P.iter, s1 = P.seconds; P.stepFor(probe * 0.6);
    const d = P.iter - i1, per = d >= 5 ? (P.seconds - s1) / d : Math.max(P.seconds, 1e-4) / Math.max(P.iter, 1);
    iters = Math.max(20, Math.round(seconds / Math.max(per, 1e-7)));
    if (per > 0.001) base.chunk = 1;                                 // slow iterations: check the clock after each one
  }
  const S = V.createSearch(I, init, Object.assign({}, base, { iters }));
  const limit = o.iters ? Infinity : seconds * 1250;                 // a quarter more than the budget, then the run is cut
  let done = false; while (!done && S.seconds * 1000 < limit) done = S.stepFor(200);
  const best = V.copySol(S.best), viol = V.violations(I, best);
  return { method, seed, sol: best, cost: objective(I, best), engineCost: V.solCost(I, best), violations: viol, routes: best.routes.length,
    startCost: objective(I, init), startFeasible: V.violations(I, init).length === 0, startRepaired: start.repaired,
    iters: S.iter, planned: iters, seconds: S.seconds, wall: (Date.now() - t0) / 1000, hist: S.hist, stats: S.stats };
}

/* reference value of the classic CVRP, from the COMMENT line of a CVRPLIB file ("Optimal value: 784", "Best value: ..", or a bare number) */
function cvrpTarget(row) {
  if (formatOf(row.file) !== 'vrplib') return null;
  const m = /^COMMENT\s*:\s*(.*)$/mi.exec(fs.readFileSync(path.join(ROOT, row.file), 'latin1')); if (!m) return null;
  const v = /(?:Optimal|Best)\s+value\s*:\s*([0-9.]+)/i.exec(m[1]) || /^\s*([0-9]+(?:\.[0-9]+)?)\s*$/.exec(m[1]);
  if (!v) return null;
  return { value: +v[1], optimal: /Optimal/i.test(m[1]) };
}

module.exports = { V, ROOT, cvrpTarget, parseFleet, fleetRuleAB1, loadMixed, catalogue, problems, load, toFile, solText, fromFile, objective, run, parseCsv };
