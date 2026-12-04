// metrics.hpp - eccentricity / transmission based metrics of one connected graph:
// radius, diameter, center, median, Wiener index.
#pragma once
#include "sssp.hpp"

struct CompMetrics {
  u32 n = 0;
  u64 m = 0;
  bool have_radius = false, have_diam = false, have_median = false, have_all = false;
  u64 radius = INF, diameter = INF;
  u32 center = NONE;          // one vertex with ecc == radius
  u32 median = NONE;          // one vertex with minimum transmission
  u64 median_S = INF;
  std::vector<u64> ecc, S;    // all eccentricities / transmissions (have_all)
  u64 wiener = 0;             // sum over unordered pairs (have_all)
  u64 sssp_runs = 0;
  double secs = 0;
  std::string method;
};

// Exact ecc and S = sum of distances for every source (parallel;
// bit-parallel 64-source BFS on unweighted graphs). C must be connected.
void exact_batch(const Graph& C, const std::vector<u32>& src, std::vector<u64>& ecc, std::vector<u64>& S);

void metrics_all(const Graph& C, CompMetrics& M);
// Takes & Kosters eccentricity bounding; falls back to exact_batch for the
// still-undecided vertices after `budget` single-source runs.
void metrics_bounding(const Graph& C, bool need_radius, bool need_diam, CompMetrics& M, u32 budget = 32);
// Exact median with lower-bound pruning (degree bound + pivot triangle bounds).
void metrics_median(const Graph& C, CompMetrics& M);

// Near-tree algorithm (unweighted): exact ecc and S of every vertex in O(f (n+m)).
void metrics_neartree(const Graph& C, CompMetrics& M);

// "auto" | "neartree" | "bounding" | "all"  (command line --method)
extern std::string g_method;

// Convenience: everything exact when want_all, otherwise bounding + pruned median.
CompMetrics compute_metrics(const Graph& C, bool want_all, bool need_diam, u32 budget = 32);
