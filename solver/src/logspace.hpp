// logspace.hpp - small-memory algorithms from the write-up, as working demos:
//   * Savitch: distance with O(log^2 n) bits of state, time n^{O(log n)}
//   * random walk: s-t connectivity with O(log n) bits, expected O(m n) steps,
//     one-sided error (a "no" may be wrong, a "yes" never is)
#pragma once
#include "graph.hpp"

struct SavitchResult {
  u64 dist = INF;
  bool aborted = false;   // call budget exhausted
  u64 calls = 0;
  u32 max_depth = 0;      // recursion frames alive at once
  u64 state_bits = 0;     // max_depth * (u, v, len, w) * ceil(log2 n) bits
};
// Smallest L with REACH(s, t, L), where REACH(u, v, L) = exists w with
// REACH(u, w, L/2) and REACH(w, v, L - L/2); no tables, only the recursion stack.
SavitchResult savitch_distance(const Graph& g, u32 s, u32 t, u64 call_budget);

struct WalkResult {
  bool reached = false;
  u64 steps = 0;
  u64 state_bits = 0;     // current vertex + step counter
};
WalkResult random_walk_connect(const Graph& g, u32 s, u32 t, u64 max_steps, u64 seed);
