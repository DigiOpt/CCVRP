// ccvrp.cpp - the methods of engine/methods.js in C++ (one program, the method is chosen on the command line) for the
// cumulative problems of this repository: CCVRP, MDCCVRP and the mixed-fleet CCVRP.  The engine is cpp/core.hpp; every
// method follows the trajectory of the JavaScript engine for a fixed seed and number of iterations (tests/cpp_methods.cjs).
//
// Usage:  ccvrp <instance.bin> <solution.txt> --method NAME --seed S (--iters N | --seconds T) [--set name=value]... [--k 12] [--trace]
//         ccvrp --list                                   the registered methods with their parameters
// The instance is the binary file written by engine/cpp.js (exportInstance2; format at the head of core.hpp).
// --seconds: the speed is measured first with a probe run (seed 12345), as run() of engine/ccvrp.js does; the run then gets
// the planned number of iterations and is cut at 1.25 x the budget.
// Output: solution.txt with one route per line "d c1 c2 ..." (engine numbering), and one line of JSON on stdout.
// Build:  g++ -O2 -std=c++17 -Wall -Wextra -o cpp/build/ccvrp cpp/ccvrp.cpp
#include "core.hpp"
// ---- the methods: one line per file (see "HOW TO ADD A METHOD" in core.hpp)
#include "methods_basic.hpp"
#include "methods_selftest.hpp"

int main(int argc, char** argv) {
  if (argc >= 2 && std::string(argv[1]) == "--list") {
    for (const MethodDef& m : registry()) { printf("%s", m.name.c_str()); for (const auto& p : m.params) printf(" %s=%g", p.first.c_str(), p.second); printf("\n"); }
    return 0;
  }
  if (argc < 3) { fprintf(stderr, "usage: ccvrp <instance.bin> <solution.txt> --method NAME --seed S (--iters N | --seconds T) [--set name=value] [--k 12] [--trace]\n"); return 2; }
  Inst I; if (!readInstance2(argv[1], I)) { fprintf(stderr, "cannot read %s\n", argv[1]); return 2; }
  if (!symmetric(I)) { fprintf(stderr, "the distances are not symmetric\n"); return 2; }
  std::string method; uint32_t seed = 1; long long iters = 0; double seconds = 0; int k = 12; bool trace = false;
  std::vector<std::pair<std::string, double>> sets;
  for (int a = 3; a < argc; a++) {
    const std::string o = argv[a];
    if (o == "--trace") { trace = true; continue; }
    if (a + 1 >= argc) { fprintf(stderr, "option %s needs a value\n", o.c_str()); return 2; }
    const char* v = argv[++a];
    if (o == "--method") method = v; else if (o == "--seed") seed = (uint32_t)strtoul(v, nullptr, 10); else if (o == "--iters") iters = atoll(v); else if (o == "--seconds") seconds = atof(v);
    else if (o == "--k") k = atoi(v);
    else if (o == "--set") { const char* e = strchr(v, '='); if (!e) { fprintf(stderr, "--set name=value\n"); return 2; } sets.push_back(std::make_pair(std::string(v, e), atof(e + 1))); }
    else { fprintf(stderr, "unknown option %s\n", o.c_str()); return 2; }
  }
  const MethodDef* def = nullptr; for (const MethodDef& m : registry()) if (m.name == method) def = &m;
  if (!def) { fprintf(stderr, "unknown method '%s' (ccvrp --list shows the methods)\n", method.c_str()); return 2; }
  std::map<std::string, double> params; for (const auto& p : def->params) params[p.first] = p.second;
  for (const auto& s : sets) { if (!params.count(s.first)) { fprintf(stderr, "method %s has no parameter %s\n", method.c_str(), s.first.c_str()); return 2; } params[s.first] = s.second; }
  const Ctx ctx = makeCtx(I, k);
  long long planned = iters, chunk = 10;
  if (!iters) {                                                   // time budget: several schedules depend on the number of iterations, so measure the speed first
    if (seconds <= 0) { fprintf(stderr, "give --iters or --seconds\n"); return 2; }
    const double probe = std::max(0.1, std::min(1.5, seconds * 0.15));
    Search P(I, ctx, *def, params, 12345, 1000000000LL);
    P.stepFor(probe * 0.4, 1); const long long i1 = P.env.it; const double s1 = P.env.active; P.stepFor(probe * 0.6, 1);
    const long long d = P.env.it - i1; const double per = d >= 5 ? (P.env.active - s1) / (double)d : std::max(P.env.active, 1e-4) / (double)std::max(P.env.it, 1LL);
    planned = std::max(20LL, (long long)std::floor(seconds / std::max(per, 1e-7) + 0.5));
    if (per > 0.001) chunk = 1;                                    // slow iterations: check the clock after each one
  }
  Search S(I, ctx, *def, params, seed, planned); S.trace = trace;
  if (iters) S.step(iters);
  else { const double limit = seconds * 1.25; while (!S.done() && S.env.active < limit) S.stepFor(std::min(0.2, limit - S.env.active), chunk); }
  const Sol& best = S.env.best;
  FILE* f = fopen(argv[2], "w"); if (!f) { fprintf(stderr, "cannot write %s\n", argv[2]); return 2; }
  int nr = 0;
  for (const Route& r : best) { if (r.nodes.empty()) continue; nr++; fprintf(f, "%d", r.d); for (int c : r.nodes) fprintf(f, " %d", c); fprintf(f, "\n"); }
  fclose(f);
  printf("{\"cost\": %.10f, \"excess\": %.0f, \"routes\": %d, \"iterations\": %lld, \"planned\": %lld, \"seconds\": %.4f, \"time_to_best\": %.4f, \"start_cost\": %.10f}\n",
         solCost(I, best), excess(I, best), nr, S.env.it, planned, S.env.active, S.env.timeToBest, solCost(I, I.start));
  return 0;
}
