// graph.hpp - graph storage (CSR), input parsing, connected components.
#pragma once
#include "common.hpp"

// Undirected graph in compressed sparse row form. Every row is sorted by
// neighbour id and holds no duplicates or self loops.
struct Graph {
  u32 n = 0;
  bool weighted = false;
  u32 maxw = 1;              // largest edge weight (1 when unweighted)
  std::vector<u64> off{0};   // n + 1 row offsets
  std::vector<u32> adj;      // neighbours
  std::vector<u32> wt;       // weights, parallel to adj (empty when unweighted)

  u64 arcs() const { return adj.size(); }
  u64 edges() const { return adj.size() / 2; }
  u32 deg(u32 v) const { return u32(off[v + 1] - off[v]); }
  u32 w(u64 i) const { return weighted ? wt[i] : 1u; }
  bool has_edge(u32 u, u32 v, u32* weight = nullptr) const;
};

enum class WeightMode { Auto, Hops, Weighted };

struct LoadOptions {
  std::string path = "adjacents.txt";
  bool edgelist = false;              // "u v [w]" per line instead of a matrix
  WeightMode wmode = WeightMode::Auto;
  u32 base = 1;                       // label of the first node (LOW in graphconf.h)
  u32 n_hint = 0;                     // node count for edge lists (0 = max label)
};

struct LoadInfo {
  u32 n = 0;
  u64 rows = 0, first_row_tokens = 0;
  u64 entries = 0;       // non-zero off-diagonal values read
  bool triangular = false;
  bool asymmetric = false;
  bool weighted = false;
  u32 maxw = 0;
  double secs = 0;
  std::string describe() const;
};

struct Edge { u32 u, v, w; };

// Builds an undirected graph; parallel edges keep the smallest weight.
Graph build_graph(u32 n, const std::vector<Edge>& edges, bool weighted);
// Two streaming passes over the file (degree count, then fill): memory is the CSR only.
Graph load_graph(const LoadOptions& opt, LoadInfo& info);

struct Components {
  u32 count = 0;
  std::vector<u32> comp;  // vertex -> component id; ids ordered by smallest member
  std::vector<u32> size;
  std::vector<std::vector<u32>> members() const;
  std::vector<u32> by_size() const;  // component ids, largest first
};
// Union-find while parsing: the adjacency is never stored, memory O(n).
Components components_stream(const LoadOptions& opt, LoadInfo& info);
Components components_bfs(const Graph& g);

// Subgraph induced by verts; local vertex i is verts[i].
Graph induced(const Graph& g, const std::vector<u32>& verts);

struct Msg {
  u32 s = 0, t = 0;
  bool valid = false;  // both labels inside [base, base + n)
};
std::vector<Msg> load_messages(const std::string& path, u32 n, u32 base);
