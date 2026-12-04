// neartree.hpp - all eccentricities and transmissions of a connected unweighted
// graph in O(f (n + m)) time and O(n + m) memory, f = m - n + 1 the feedback
// edge number (appendix A of our write-up).
//
//   1. peel degree-1 vertices: what is left is the 2-core K; every peeled
//      vertex hangs in a pendant tree T(c) rooted at a core vertex c.
//   2. K = branch vertices (core degree >= 3, at most 2(f-1)) joined by chains
//      of degree-2 vertices (at most 3(f-1) chains).
//   3. one BFS per branch vertex; two BFS per chain (from both ends, with the
//      chain interior removed); inside a chain, distance to the outside is
//      min(i + P_x, l - i + Q_x), resolved for every position at once by
//      sorting the keys P_x - Q_x; the chain interior is a cycle of length
//      l + d(a,b) (or a path for a bridge chain): prefix sums + range maxima.
//   4. pendant trees: rerooting DP, plus h(y) * (n - |T|) + outside of the root.
#pragma once
#include "graph.hpp"

struct NearTreeInfo {
  u64 f = 0;          // feedback edge number m - n + 1
  u32 core = 0;       // 2-core size
  u32 branch = 0;     // branch vertices used as BFS sources
  u32 chains = 0;     // chains with at least one inner vertex
  u64 searches = 0;   // BFS runs: branch + 2 * chains
};

// Structure only (O(n + m)): tells how many searches the algorithm will need.
NearTreeInfo neartree_plan(const Graph& C);
// C must be connected and unweighted. Fills ecc and S (sum of distances).
NearTreeInfo neartree_all(const Graph& C, std::vector<u64>& ecc, std::vector<u64>& S);
