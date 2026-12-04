// sssp.hpp - single-source shortest paths (BFS / Dial / heap Dijkstra),
// bidirectional BFS and bit-parallel multi-source BFS.
#pragma once
#include <queue>

#include "graph.hpp"

// Reusable single-source shortest path workspace. Unweighted graphs use BFS;
// weighted graphs use Dial's bucket queue (small integer weights) or a binary heap.
class SSSP {
 public:
  explicit SSSP(const Graph& g);
  // Shortest paths from s that never enter `banned`. With targets, stops as
  // soon as every target is settled (their distances are then final).
  void run(u32 s, u32 banned = NONE, const u32* targets = nullptr, size_t nt = 0, bool parents = false);

  std::vector<u64> dist;   // INF = not reached
  std::vector<u32> par;    // parent on a shortest path tree (if requested)
  std::vector<u32> order;  // settled vertices, nondecreasing distance
  bool complete = false;   // ran until the queue was empty

  // Sum of distances from s to the `reach` vertices of its component, or INF as
  // soon as it provably exceeds `cutoff` (every unsettled vertex is at least at
  // the current distance, so sum_settled + unsettled * current is a lower bound).
  u64 sum_cutoff(u32 s, u64 cutoff, u32 reach);

  u64 ecc() const { return order.empty() ? 0 : dist[order.back()]; }
  u64 sum() const {
    u64 s = 0;
    for (u32 v : order) s += dist[v];
    return s;
  }

 private:
  const Graph& g;
  std::vector<u32> touched;
  std::vector<char> done;
  std::vector<u32> mark;
  u32 stamp = 0;
  std::vector<std::vector<u32>> ring;
  std::vector<std::pair<u64, u32>> heap;
};

// Weighted graphs: drops every edge uv that lies on no shortest path, proven by
// a pivot x with w(u,v) > d(x,u) + d(x,v) (the detour through x is strictly
// shorter). All distances are preserved, and so is every shortest-path DAG
// (DAG edges are tight: w(u,v) = d(u,v)). Distances in G - v are NOT preserved.
// Unweighted graphs are returned unchanged (nothing can be pruned).
Graph prune_heavy(const Graph& g, u32 pivots, u64* removed);

// Bidirectional BFS distance query (unweighted graphs).
class BiBFS {
 public:
  explicit BiBFS(const Graph& g);
  u64 query(u32 s, u32 t, u32 banned = NONE);  // distance avoiding `banned`
  // distance and one shortest path s..t (empty if unreachable)
  u64 query_path(u32 s, u32 t, std::vector<u32>& path);

 private:
  u64 search(u32 s, u32 t, u32 banned, bool parents);
  const Graph& g;
  std::vector<u32> df, db, sf, sb, pf, pb;
  u32 meet_v = NONE, meet_w = NONE;
  bool meet_fwd = true;
  std::vector<u32> qf, qb, nx;
  u32 stamp = 0;
};

// Bit-parallel BFS from up to 64 sources at once (unweighted graphs).
// Each vertex keeps one 64-bit word: bit b = "source b has reached me".
// Switches between top-down and bottom-up per level.
class MSBFS {
 public:
  explicit MSBFS(const Graph& g) : g(g), seen(g.n), front(g.n), next(g.n) {}
  // on_level(level, newly) is called for level 0 (the sources) and for every
  // later level with newly[v] = bits of the sources that reach v at that level.
  template <class F>
  void run(const u32* src, int k, F&& on_level);

 private:
  const Graph& g;
  std::vector<u64> seen, front, next;
};

template <class F>
void MSBFS::run(const u32* src, int k, F&& on_level) {
  const u32 n = g.n;
  std::fill(seen.begin(), seen.end(), 0);
  std::fill(front.begin(), front.end(), 0);
  for (int b = 0; b < k; ++b) {
    seen[src[b]] |= 1ULL << b;
    front[src[b]] |= 1ULL << b;
  }
  on_level(u64(0), front);
  const u64 full = k == 64 ? ~0ULL : ((1ULL << k) - 1);
  const u64 m2 = g.arcs();
  for (u64 level = 1;; ++level) {
    u64 fdeg = 0;
    for (u32 v = 0; v < n; ++v)
      if (front[v]) fdeg += g.deg(v);
    if (fdeg == 0) break;
    bool any = false;
    if (fdeg * 8 < m2) {  // top-down: push frontier bits to neighbours
      std::fill(next.begin(), next.end(), 0);
      for (u32 v = 0; v < n; ++v) {
        u64 f = front[v];
        if (!f) continue;
        for (u64 i = g.off[v]; i < g.off[v + 1]; ++i) next[g.adj[i]] |= f;
      }
      for (u32 v = 0; v < n; ++v) {
        u64 x = next[v] & ~seen[v];
        next[v] = x;
      }
    } else {  // bottom-up: each vertex pulls the bits it is still missing
      for (u32 v = 0; v < n; ++v) {
        u64 miss = full & ~seen[v], acc = 0;
        if (miss)
          for (u64 i = g.off[v]; i < g.off[v + 1]; ++i) {
            acc |= front[g.adj[i]];
            if ((acc & miss) == miss) break;
          }
        next[v] = acc & miss;
      }
    }
    for (u32 v = 0; v < n; ++v)
      if (next[v]) { seen[v] |= next[v]; any = true; }
    if (!any) break;
    on_level(level, next);
    front.swap(next);
  }
}
