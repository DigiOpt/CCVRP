// Reads an experiment description (experiments/*.json) for the GitHub Actions workflow and for local use.
//   node scripts/experiment.cjs args experiments/current.json     -> the arguments of scripts/run_benchmark.cjs
//   node scripts/experiment.cjs matrix experiments/current.json   -> {"name": .., "shards": N, "shard": [1..N]} for the job matrix
// Fields: name (letters, digits, - and _), objective (ccvrp | cvrp), plan or instances, methods, seconds, seeds, shards (1..20),
// iters_from (a runs.csv in the repository: iteration budgets instead of time budgets).
'use strict';
const fs = require('fs');
const [mode, file] = process.argv.slice(2), e = JSON.parse(fs.readFileSync(file, 'utf8'));
const ok = v => typeof v === 'string' ? /^[A-Za-z0-9_.,@\/-]+$/.test(v) : Number.isFinite(v);
for (const k of ['name', 'objective', 'plan', 'instances', 'methods', 'seconds', 'seeds', 'shards', 'iters_from']) if (e[k] !== undefined && !ok(e[k])) throw new Error('experiment: bad value for ' + k);
if (!/^[A-Za-z0-9_-]+$/.test(e.name || '')) throw new Error('experiment: name is required (letters, digits, - and _)');
const shards = Math.max(1, Math.min(20, e.shards || 1));
if (mode === 'matrix') console.log(JSON.stringify({ name: e.name, shards, shard: Array.from({ length: shards }, (_, i) => i + 1) }));
else if (mode === 'args') {
  const a = [];
  if (e.objective) a.push('--objective', e.objective);
  if (e.plan) a.push('--plan', e.plan); else a.push('--instances', e.instances, '--seconds', e.seconds || 5);
  if (e.methods) a.push('--methods', e.methods);
  if (e.seeds) a.push('--seeds', e.seeds);
  if (e.iters_from) a.push('--iters-from', e.iters_from);
  console.log(a.join(' '));
} else throw new Error('usage: experiment.cjs args|matrix <file>');
