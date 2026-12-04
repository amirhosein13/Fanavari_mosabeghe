// metrics.cpp
#include "metrics.hpp"

#include "neartree.hpp"

#include <mutex>
#include <numeric>

void exact_batch(const Graph& C, const std::vector<u32>& src, std::vector<u64>& ecc, std::vector<u64>& S) {
  const size_t k = src.size();
  ecc.assign(k, 0);
  S.assign(k, 0);
  if (!k) return;
  if (!C.weighted) {
    PerThread<MSBFS> ws;
    size_t batches = (k + 63) / 64;
    parallel_for(batches, [&](size_t bi, unsigned t) {
      MSBFS& ms = ws.get(t, C);
      size_t lo = bi * 64;
      int cnt = int(std::min<size_t>(64, k - lo));
      u64 e[64] = {0}, s[64] = {0};
      ms.run(&src[lo], cnt, [&](u64 level, const std::vector<u64>& newly) {
        if (level == 0) return;
        u64 mask = 0;
        for (u32 v = 0; v < C.n; ++v) {
          u64 x = newly[v];
          if (!x) continue;
          mask |= x;
          while (x) {
            s[__builtin_ctzll(x)] += level;
            x &= x - 1;
          }
        }
        while (mask) {
          e[__builtin_ctzll(mask)] = level;
          mask &= mask - 1;
        }
      });
      for (int b = 0; b < cnt; ++b) { ecc[lo + b] = e[b]; S[lo + b] = s[b]; }
    });
  } else {
    PerThread<SSSP> ws;
    parallel_for(k, [&](size_t i, unsigned t) {
      SSSP& sp = ws.get(t, C);
      sp.run(src[i]);
      ecc[i] = sp.ecc();
      S[i] = sp.sum();
    });
  }
}

void metrics_all(const Graph& C, CompMetrics& M) {
  Timer timer;
  M.n = C.n;
  M.m = C.edges();
  std::vector<u32> all(C.n);
  std::iota(all.begin(), all.end(), 0u);
  exact_batch(C, all, M.ecc, M.S);
  M.sssp_runs += C.n;
  M.radius = INF; M.diameter = 0; M.median_S = INF; M.wiener = 0;
  for (u32 v = 0; v < C.n; ++v) {
    if (M.ecc[v] < M.radius) { M.radius = M.ecc[v]; M.center = v; }
    M.diameter = std::max(M.diameter, M.ecc[v]);
    if (M.S[v] < M.median_S) { M.median_S = M.S[v]; M.median = v; }
    M.wiener += M.S[v];
  }
  M.wiener /= 2;
  M.have_radius = M.have_diam = M.have_median = M.have_all = true;
  M.method = C.weighted ? "exact: Dijkstra(Dial) from every vertex, parallel"
                        : "exact: bit-parallel 64-source BFS from every vertex, parallel";
  M.secs += timer.sec();
}

std::string g_method = "auto";

void metrics_neartree(const Graph& C, CompMetrics& M) {
  Timer timer;
  M.n = C.n;
  M.m = C.edges();
  NearTreeInfo I = neartree_all(C, M.ecc, M.S);
  M.sssp_runs += I.searches;
  M.radius = INF; M.diameter = 0; M.median_S = INF; M.wiener = 0;
  for (u32 v = 0; v < C.n; ++v) {
    if (M.ecc[v] < M.radius) { M.radius = M.ecc[v]; M.center = v; }
    M.diameter = std::max(M.diameter, M.ecc[v]);
    if (M.S[v] < M.median_S) { M.median_S = M.S[v]; M.median = v; }
    M.wiener += M.S[v];
  }
  M.wiener /= 2;
  M.have_radius = M.have_diam = M.have_median = M.have_all = true;
  char b[200];
  std::snprintf(b, sizeof b, "near-tree algorithm: f=%llu, 2-core %u, branch vertices %u, chains %u -> %llu BFS for all n",
                (unsigned long long)I.f, I.core, I.branch, I.chains, (unsigned long long)I.searches);
  M.method = b;
  M.secs += timer.sec();
}

void metrics_bounding(const Graph& C, bool need_r, bool need_d, CompMetrics& M, u32 budget) {
  Timer timer;
  const u32 n = C.n;
  M.n = n;
  M.m = C.edges();
  if (n <= 1) {
    M.radius = M.diameter = 0;
    M.center = 0;
    M.have_radius = M.have_diam = true;
    return;
  }
  std::vector<u64> lo(n, 1), hi(n, INF);
  if (!C.weighted)  // ecc(v) = 1 iff v is adjacent to everything, else >= 2
    for (u32 v = 0; v < n; ++v) lo[v] = C.deg(v) == n - 1 ? 1 : 2;
  std::vector<char> exact(n, 0);
  u64 best_r = INF, best_d = 0;
  u32 cen = NONE;
  auto record = [&](u32 v, u64 e) {
    exact[v] = 1;
    lo[v] = hi[v] = e;
    if (e < best_r) { best_r = e; cen = v; }
    best_d = std::max(best_d, e);
  };
  auto needed = [&](u32 v) {
    return !exact[v] && ((need_r && lo[v] < best_r) || (need_d && hi[v] > best_d));
  };
  std::vector<u32> cand(n);
  std::iota(cand.begin(), cand.end(), 0u);
  SSSP sp(C);
  for (u32 iter = 0;; ++iter) {
    cand.erase(std::remove_if(cand.begin(), cand.end(), [&](u32 v) { return !needed(v); }), cand.end());
    if (cand.empty()) break;
    // ski rental: keep bounding until it has cost as much as finishing in one batch would
    // (batch cost in single-source runs: |cand| / threads, / 64 more with bit-parallel BFS)
    double batch_cost = double(cand.size()) / std::max(1u, g_threads) / (C.weighted ? 1.0 : 16.0);
    if (iter >= budget && iter >= batch_cost) {
      std::vector<u64> e, s;
      exact_batch(C, cand, e, s);
      M.sssp_runs += cand.size();
      for (size_t i = 0; i < cand.size(); ++i) record(cand[i], e[i]);
      break;
    }
    u32 v = cand[0];
    // alternate central picks (small lower bound, among the candidates) and
    // peripheral picks (largest upper bound among ALL undecided vertices):
    // a peripheral source p gives every vertex the strong bound ecc(v) >= d(v, p)
    bool pick_r = need_r && iter % 2 == 1;
    if (iter == 0) {
      for (u32 w : cand)
        if (C.deg(w) > C.deg(v)) v = w;
    } else if (pick_r) {
      for (u32 w : cand)
        if (lo[w] < lo[v] || (lo[w] == lo[v] && C.deg(w) > C.deg(v))) v = w;
    } else {
      for (u32 w = 0; w < n; ++w)
        if (!exact[w] && (exact[v] || hi[w] > hi[v] || (hi[w] == hi[v] && C.deg(w) > C.deg(v)))) v = w;
    }
    sp.run(v);
    ++M.sssp_runs;
    u64 e = sp.ecc();
    record(v, e);
    for (u32 w = 0; w < n; ++w) {
      if (exact[w]) continue;
      u64 d = sp.dist[w];
      lo[w] = std::max({lo[w], d, e > d ? e - d : 0});
      hi[w] = std::min(hi[w], e + d);
      if (lo[w] == hi[w]) record(w, lo[w]);
    }
  }
  if (need_r) { M.radius = best_r; M.center = cen; M.have_radius = true; }
  if (need_d) { M.diameter = best_d; M.have_diam = true; }
  M.method = "Takes-Kosters eccentricity bounds";
  M.secs += timer.sec();
}

namespace {
// Lower bound S(v) >= sum_u |d(x,u) - d(x,v)| for every v, from one full SSSP at x.
void pivot_bound(const Graph& C, const SSSP& sp, std::vector<u64>& lb) {
  const u32 n = C.n;
  u64 total = 0;
  for (u32 v : sp.order) total += sp.dist[v];
  if (!C.weighted) {
    u64 D = sp.ecc();
    std::vector<u64> P0(D + 1, 0), P1(D + 1, 0);
    for (u32 v : sp.order) { P0[sp.dist[v]]++; P1[sp.dist[v]] += sp.dist[v]; }
    for (u64 k = 1; k <= D; ++k) { P0[k] += P0[k - 1]; P1[k] += P1[k - 1]; }
    for (u32 v = 0; v < n; ++v) {
      u64 a = sp.dist[v];
      u64 b = a * P0[a] - P1[a] + (total - P1[a]) - a * (n - P0[a]);
      lb[v] = std::max(lb[v], b);
    }
  } else {
    // sp.order is sorted by distance already
    std::vector<u64> pre(n + 1, 0);
    for (u32 i = 0; i < n; ++i) pre[i + 1] = pre[i] + sp.dist[sp.order[i]];
    // ties: all vertices at the same distance get the same bound, compute per group
    for (u32 i = 0; i < n;) {
      u64 a = sp.dist[sp.order[i]];
      u32 j = i;
      while (j < n && sp.dist[sp.order[j]] == a) ++j;
      u64 k = j;  // number of vertices with dist <= a
      u64 b = a * k - pre[k] + (total - pre[k]) - a * (n - k);
      for (u32 q = i; q < j; ++q) lb[sp.order[q]] = std::max(lb[sp.order[q]], b);
      i = j;
    }
  }
}
}  // namespace

void metrics_median(const Graph& C, CompMetrics& M) {
  Timer timer;
  const u32 n = C.n;
  M.n = n;
  M.m = C.edges();
  if (n <= 1) {
    M.median = 0; M.median_S = 0; M.have_median = true;
    return;
  }
  std::vector<u64> lb(n, n - 1);
  if (!C.weighted)  // neighbours at 1, everybody else at >= 2
    for (u32 v = 0; v < n; ++v) lb[v] = 2ULL * (n - 1) - C.deg(v);
  std::vector<char> exact(n, 0);
  u64 best = INF;
  u32 med = NONE;
  SSSP sp(C);
  // phase 1: a few sequential exact runs, each also used as a pivot
  for (int it = 0; it < 16; ++it) {
    u32 v = NONE;
    for (u32 w = 0; w < n; ++w)
      if (!exact[w] && (v == NONE || lb[w] < lb[v] || (lb[w] == lb[v] && C.deg(w) > C.deg(v)))) v = w;
    if (v == NONE || lb[v] >= best) break;
    sp.run(v);
    ++M.sssp_runs;
    exact[v] = 1;
    u64 s = sp.sum();
    lb[v] = s;
    if (s < best) { best = s; med = v; }
    pivot_bound(C, sp, lb);
  }
  if (true) {
    // phase 2: every candidate, smallest bound first, in parallel;
    // each Dijkstra is abandoned as soon as it cannot beat the best sum so far
    std::vector<u32> cand;
    for (u32 v = 0; v < n; ++v)
      if (!exact[v] && lb[v] <= best) cand.push_back(v);
    std::sort(cand.begin(), cand.end(), [&](u32 a, u32 b) { return lb[a] < lb[b]; });
    std::atomic<u64> best_a(best), runs(0);
    std::mutex mu;
    PerThread<SSSP> ws;
    parallel_for(cand.size(), [&](size_t i, unsigned t) {
      u32 v = cand[i];
      u64 b = best_a.load(std::memory_order_relaxed);
      if (lb[v] > b) return;
      u64 s = ws.get(t, C).sum_cutoff(v, b, n);
      runs.fetch_add(1, std::memory_order_relaxed);
      if (s > b) return;
      std::lock_guard<std::mutex> lk(mu);
      if (s < best || (s == best && v < med)) {
        best = s;
        med = v;
        best_a.store(s);
      }
    });
    M.sssp_runs += runs.load();
    M.median = med;
    M.median_S = best;
    M.have_median = true;
    M.secs += timer.sec();
    return;
  }
  // phase 2: remaining candidates (lb < best) in parallel chunks, smallest bound first
  const size_t chunk = 64 * std::max(1u, g_threads) * 2;
  for (;;) {
    std::vector<u32> cand;
    for (u32 v = 0; v < n; ++v)
      if (!exact[v] && lb[v] < best) cand.push_back(v);
    if (cand.empty()) break;
    std::sort(cand.begin(), cand.end(), [&](u32 a, u32 b) { return lb[a] < lb[b]; });
    if (cand.size() > chunk) cand.resize(chunk);
    std::vector<u64> e, s;
    exact_batch(C, cand, e, s);
    M.sssp_runs += cand.size();
    for (size_t i = 0; i < cand.size(); ++i) {
      exact[cand[i]] = 1;
      lb[cand[i]] = s[i];
      if (s[i] < best) { best = s[i]; med = cand[i]; }
    }
  }
  M.median = med;
  M.median_S = best;
  M.have_median = true;
  M.secs += timer.sec();
}

CompMetrics compute_metrics(const Graph& C0, bool want_all, bool need_diam, u32 budget) {
  CompMetrics M;
  Timer timer;
  u64 removed = 0;
  Graph pruned;
  if (C0.weighted) pruned = prune_heavy(C0, 8, &removed);
  const Graph& C = C0.weighted ? pruned : C0;
  double tp = timer.sec();
  bool nt = false;
  if (!C.weighted && g_method != "bounding" && g_method != "all") {
    if (g_method == "neartree") nt = true;
    else nt = neartree_plan(C).searches <= C.n / 32;  // far fewer searches than all-pairs
  }
  if (g_method == "all") want_all = true;
  if (nt) {
    metrics_neartree(C, M);
  } else if (want_all) {
    metrics_all(C, M);
  } else {
    metrics_bounding(C, true, need_diam, M, budget);
    metrics_median(C, M);
    M.method += " + pruned exact median";
  }
  M.m = C0.edges();
  if (C0.weighted) {
    char b[160];
    std::snprintf(b, sizeof b, "; %llu of %llu edges proven useless and dropped first (%.2f s)",
                  (unsigned long long)removed, (unsigned long long)C0.edges(), tp);
    M.method += b;
    M.secs += tp;
  }
  return M;
}
