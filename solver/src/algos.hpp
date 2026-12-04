// algos.hpp - algorithms behind questions 1-7, 1-8, 1-9.
#pragma once
#include "sssp.hpp"

// 1-7(a): delta[v] = c(G - v) - c(G). Iterative Tarjan DFS, O(n + m).
std::vector<int> articulation_delta(const Graph& g);

// Messages that need routing: valid labels, s != t, s and t in one component.
std::vector<char> routable(const std::vector<Msg>& msgs, const std::vector<u32>& comp);

// Picks, for every active message, the endpoint a search is started from, so
// that few distinct searches are needed: the smaller of {distinct sources,
// distinct targets, greedy vertex cover of the message graph H = (V, P)}.
struct Assignment {
  std::vector<u32> root;  // per message (NONE if inactive)
  std::vector<std::pair<u32, std::vector<u32>>> groups;  // root -> message indices
  std::string strategy;
  size_t sources = 0, targets = 0, cover = 0;
};
Assignment assign_roots(const std::vector<Msg>& msgs, const std::vector<char>& active);

// 1-7(b): for every v, over messages (s,t) with v not an endpoint:
//   cut[v] = #messages that G - v disconnects,
//   inc[v] = sum of d_{G-v}(s,t) - d_G(s,t) over the others.
// Only vertices on *every* shortest s-t path (dominators of t in the
// shortest-path DAG of s) can change d(s,t); one search from s in G - v
// answers all messages of that root that v dominates.
struct CritResult {
  std::vector<u64> cut, inc;
  u64 searches = 0, candidates = 0;
  std::string strategy;
};
CritResult critical_by_messages(const Graph& g, const std::vector<Msg>& msgs, const std::vector<u32>& comp);

// 1-8: one shortest path per message (vertex sequence s..t).
struct PathResult {
  std::vector<u64> dist;                 // INF if unreachable / invalid
  std::vector<std::vector<u32>> path;    // empty if unreachable
  u64 searches = 0;
  std::string strategy;
};
PathResult shortest_paths(const Graph& g, const std::vector<Msg>& msgs, const std::vector<u32>& comp, bool want_paths);

// 1-9: distances of all messages with a chosen method (for the comparison).
enum class DistMethod { PerSource, Cover, PerMessage, BiBFS, MSBFS, Floyd, CoverPruned };
const char* method_name(DistMethod m);
std::vector<u64> distances_by(const Graph& g, const std::vector<Msg>& msgs, const std::vector<u32>& comp,
                              DistMethod m, u64* searches, size_t* work_bytes);
