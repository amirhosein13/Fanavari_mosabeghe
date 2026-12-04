// logspace.cpp
#include "logspace.hpp"

#include <random>

namespace {

u32 bits_for(u64 x) {
  u32 b = 1;
  while ((1ULL << b) <= x && b < 64) ++b;
  return b;
}

struct Savitch {
  const Graph& g;
  u64 budget, calls = 0;
  u32 depth = 0, max_depth = 0;
  bool aborted = false;
  // walk of length <= len from u to v
  bool reach(u32 u, u32 v, u64 len) {
    if (aborted) return false;
    if (++calls > budget) { aborted = true; return false; }
    if (u == v) return true;
    if (len == 0) return false;
    if (len == 1) return g.has_edge(u, v);
    ++depth;
    max_depth = std::max(max_depth, depth);
    u64 h = len / 2;
    bool ok = false;
    for (u32 w = 0; w < g.n && !ok && !aborted; ++w) ok = reach(u, w, h) && reach(w, v, len - h);
    --depth;
    return ok;
  }
};

}  // namespace

SavitchResult savitch_distance(const Graph& g, u32 s, u32 t, u64 call_budget) {
  if (g.weighted) die("Savitch demo is for unweighted graphs (use --hops)");
  Savitch sv{g, call_budget};
  SavitchResult R;
  u64 n = g.n;
  if (n == 0) return R;
  if (sv.reach(s, t, n - 1)) {
    u64 lo = 0, hi = n - 1;  // smallest L with reach(s, t, L)
    while (lo < hi && !sv.aborted) {
      u64 mid = (lo + hi) / 2;
      if (sv.reach(s, t, mid)) hi = mid;
      else lo = mid + 1;
    }
    R.dist = lo;
  }
  R.aborted = sv.aborted;
  if (R.aborted) R.dist = INF;
  R.calls = sv.calls;
  R.max_depth = sv.max_depth + 1;
  R.state_bits = u64(R.max_depth) * 4 * bits_for(n);
  return R;
}

WalkResult random_walk_connect(const Graph& g, u32 s, u32 t, u64 max_steps, u64 seed) {
  std::mt19937_64 rng(seed);
  WalkResult R;
  u32 v = s;
  R.state_bits = bits_for(g.n) + bits_for(max_steps);
  if (v == t) { R.reached = true; return R; }
  while (R.steps < max_steps) {
    u32 d = g.deg(v);
    if (d == 0) break;
    v = g.adj[g.off[v] + rng() % d];
    ++R.steps;
    if (v == t) { R.reached = true; break; }
  }
  return R;
}
