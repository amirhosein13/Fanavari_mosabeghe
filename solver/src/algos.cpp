// algos.cpp
#include "algos.hpp"

#include <cmath>
#include <queue>
#include <unordered_set>

std::vector<int> articulation_delta(const Graph& g) {
  const u32 n = g.n;
  std::vector<int> delta(n, 0);
  std::vector<u32> tin(n, 0), low(n, 0), parent(n, NONE), stack;
  std::vector<u64> it(n);
  u32 timer = 0;
  for (u32 r = 0; r < n; ++r) {
    if (tin[r]) continue;
    tin[r] = low[r] = ++timer;
    if (g.deg(r) == 0) { delta[r] = -1; continue; }  // isolated: its component disappears
    int root_children = 0;
    it[r] = g.off[r];
    stack.assign(1, r);
    while (!stack.empty()) {
      u32 v = stack.back();
      if (it[v] < g.off[v + 1]) {
        u32 w = g.adj[it[v]++];
        if (w == parent[v]) continue;  // rows have no parallel edges
        if (tin[w]) {
          low[v] = std::min(low[v], tin[w]);
        } else {
          parent[w] = v;
          tin[w] = low[w] = ++timer;
          it[w] = g.off[w];
          stack.push_back(w);
          if (v == r) ++root_children;
        }
      } else {
        stack.pop_back();
        u32 p = parent[v];
        if (p == NONE) continue;
        low[p] = std::min(low[p], low[v]);
        if (p != r && low[v] >= tin[p]) delta[p]++;  // subtree of v splits off when p goes
      }
    }
    delta[r] = root_children - 1;
  }
  return delta;
}

std::vector<char> routable(const std::vector<Msg>& msgs, const std::vector<u32>& comp) {
  std::vector<char> a(msgs.size(), 0);
  for (size_t i = 0; i < msgs.size(); ++i) {
    const Msg& m = msgs[i];
    a[i] = m.valid && m.s != m.t && comp[m.s] == comp[m.t];
  }
  return a;
}

Assignment assign_roots(const std::vector<Msg>& msgs, const std::vector<char>& active) {
  Assignment A;
  const size_t k = msgs.size();
  A.root.assign(k, NONE);
  std::unordered_set<u32> S, T;
  u32 maxv = 0;
  for (size_t i = 0; i < k; ++i)
    if (active[i]) {
      S.insert(msgs[i].s);
      T.insert(msgs[i].t);
      maxv = std::max({maxv, msgs[i].s, msgs[i].t});
    }
  A.sources = S.size();
  A.targets = T.size();
  // greedy vertex cover of H: repeatedly take the vertex covering most uncovered messages
  std::vector<u32> cover_root(k, NONE);
  {
    std::vector<u32> cnt(size_t(maxv) + 2, 0);
    for (size_t i = 0; i < k; ++i)
      if (active[i]) { cnt[msgs[i].s]++; cnt[msgs[i].t]++; }
    std::vector<u64> start(cnt.size() + 1, 0);
    for (size_t v = 0; v < cnt.size(); ++v) start[v + 1] = start[v] + cnt[v];
    std::vector<u32> inc(start.back());
    std::vector<u64> pos(start.begin(), start.end() - 1);
    for (size_t i = 0; i < k; ++i)
      if (active[i]) { inc[pos[msgs[i].s]++] = u32(i); inc[pos[msgs[i].t]++] = u32(i); }
    std::priority_queue<std::pair<u32, u32>> pq;
    for (u32 v = 0; v < cnt.size(); ++v)
      if (cnt[v]) pq.push({cnt[v], v});
    while (!pq.empty()) {
      auto [c, v] = pq.top();
      pq.pop();
      if (c != cnt[v] || c == 0) continue;
      ++A.cover;
      for (u64 j = start[v]; j < start[v + 1]; ++j) {
        u32 i = inc[j];
        if (cover_root[i] != NONE) continue;
        cover_root[i] = v;
        u32 o = msgs[i].s == v ? msgs[i].t : msgs[i].s;
        if (--cnt[o]) pq.push({cnt[o], o});
      }
      cnt[v] = 0;
    }
  }
  size_t best = std::min({A.sources, A.targets, A.cover});
  for (size_t i = 0; i < k; ++i) {
    if (!active[i]) continue;
    if (best == A.sources) A.root[i] = msgs[i].s;
    else if (best == A.targets) A.root[i] = msgs[i].t;
    else A.root[i] = cover_root[i];
  }
  A.strategy = best == A.sources ? "group by source" : best == A.targets ? "group by target" : "greedy vertex cover of the message graph";
  // groups
  std::vector<std::pair<u32, u32>> rm;
  for (size_t i = 0; i < k; ++i)
    if (A.root[i] != NONE) rm.push_back({A.root[i], u32(i)});
  std::sort(rm.begin(), rm.end());
  for (size_t i = 0; i < rm.size();) {
    size_t j = i;
    std::vector<u32> list;
    while (j < rm.size() && rm[j].first == rm[i].first) list.push_back(rm[j++].second);
    A.groups.push_back({rm[i].first, std::move(list)});
    i = j;
  }
  return A;
}

static inline u32 other_end(const Msg& m, u32 r) { return m.s == r ? m.t : m.s; }

CritResult critical_by_messages(const Graph& g, const std::vector<Msg>& msgs, const std::vector<u32>& comp) {
  const u32 n = g.n;
  Assignment A = assign_roots(msgs, routable(msgs, comp));
  CritResult R;
  R.strategy = A.strategy;
  R.cut.assign(n, 0);
  R.inc.assign(n, 0);
  // first search on the pruned graph (same distances, same shortest-path DAG);
  // searches in G - v on the full graph (pruned edges may be needed there)
  u64 removed = 0;
  Graph gp_store;
  if (g.weighted) gp_store = prune_heavy(g, 8, &removed);
  const Graph& gp = g.weighted ? gp_store : g;
  struct WS {
    SSSP sp1, sp2;
    std::vector<u32> idom, idx, targets;
    std::vector<u64> cut, inc;
    u64 searches = 0, candidates = 0;
    std::vector<std::pair<u32, u32>> pairs;
    std::vector<u32> ist;  // stamp: idom computed for the current root
    u32 stamp = 0;
    struct Frame { u32 y; u64 a; u32 cur; };
    std::vector<Frame> frames;
    std::unique_ptr<BiBFS> bi;  // unweighted: few targets in G - v -> bidirectional search
    WS(const Graph& gp, const Graph& g) : sp1(gp), sp2(g), idom(g.n), idx(g.n), cut(g.n, 0), inc(g.n, 0), ist(g.n, 0) {
      if (!g.weighted) bi = std::make_unique<BiBFS>(g);
    }
  };
  PerThread<WS> ws;
  parallel_for(A.groups.size(), [&](size_t gi, unsigned t) {
    WS& W = ws.get(t, gp, g);
    const u32 r = A.groups[gi].first;
    const auto& list = A.groups[gi].second;
    W.targets.clear();
    for (u32 i : list) W.targets.push_back(other_end(msgs[i], r));
    W.sp1.run(r, NONE, W.targets.data(), W.targets.size());
    ++W.searches;
    // dominator tree of the shortest-path DAG; order is a topological order
    const auto& ord = W.sp1.order;
    const auto& dist = W.sp1.dist;
    for (u32 i = 0; i < ord.size(); ++i) W.idx[ord[i]] = i;  // topological position
    if (++W.stamp == 0) { std::fill(W.ist.begin(), W.ist.end(), 0); W.stamp = 1; }
    W.idom[r] = r;
    W.ist[r] = W.stamp;
    // idom(x) = nearest common dominator of x's DAG parents. Computed lazily,
    // only for message targets and what they need; stops as soon as the
    // meet is the root (nothing can be closer to the root).
    auto ensure_idom = [&](u32 x) {
      if (W.ist[x] == W.stamp) return;
      W.frames.clear();
      W.frames.push_back({x, gp.off[x], NONE});
      while (!W.frames.empty()) {
        size_t fi = W.frames.size() - 1;
        u32 y = W.frames[fi].y;
        if (W.frames[fi].a == gp.off[y]) {  // fresh frame: is r itself a DAG parent?
          u32 wr;
          if (gp.has_edge(y, r, &wr) && wr == dist[y]) {
            W.idom[y] = r;
            W.ist[y] = W.stamp;
            W.frames.pop_back();
            continue;
          }
        }
        bool descended = false;
        while (W.frames[fi].a < gp.off[y + 1]) {
          u64 a = W.frames[fi].a;
          u32 p = gp.adj[a];
          u64 dp = dist[p];
          if (dp == INF || dp + gp.w(a) != dist[y]) { ++W.frames[fi].a; continue; }  // not a DAG parent
          if (W.ist[p] != W.stamp) {
            W.frames.push_back({p, gp.off[p], NONE});
            descended = true;
            break;
          }
          u32 cur = W.frames[fi].cur;
          if (cur == NONE) cur = p;
          else {
            u32 q = p;
            while (cur != q) {
              while (W.idx[cur] > W.idx[q]) cur = W.idom[cur];
              while (W.idx[q] > W.idx[cur]) q = W.idom[q];
            }
          }
          W.frames[fi].cur = cur;
          ++W.frames[fi].a;
          if (cur == r) break;
        }
        if (descended) continue;
        W.idom[y] = W.frames[fi].cur;
        W.ist[y] = W.stamp;
        W.frames.pop_back();
      }
    };
    W.pairs.clear();
    for (u32 i : list) {
      u32 tt = other_end(msgs[i], r);
      ensure_idom(tt);
      for (u32 v = W.idom[tt]; v != r; v = W.idom[v]) W.pairs.push_back({v, i});
    }
    std::sort(W.pairs.begin(), W.pairs.end());
    for (size_t a = 0; a < W.pairs.size();) {
      size_t b = a;
      u32 v = W.pairs[a].first;
      W.targets.clear();
      while (b < W.pairs.size() && W.pairs[b].first == v) W.targets.push_back(other_end(msgs[W.pairs[b++].second], r));
      bool bidir = W.bi && W.targets.size() <= 4;
      if (!bidir) W.sp2.run(r, v, W.targets.data(), W.targets.size());
      W.searches += bidir ? W.targets.size() : 1;
      ++W.candidates;
      for (size_t c = a; c < b; ++c) {
        u32 tt = other_end(msgs[W.pairs[c].second], r);
        u64 d1 = bidir ? W.bi->query(r, tt, v) : W.sp2.dist[tt];
        if (d1 >= INF) W.cut[v]++;
        else W.inc[v] += d1 - dist[tt];
      }
      a = b;
    }
  });
  for (auto& p : ws.slot) {
    if (!p) continue;
    for (u32 v = 0; v < n; ++v) { R.cut[v] += p->cut[v]; R.inc[v] += p->inc[v]; }
    R.searches += p->searches;
    R.candidates += p->candidates;
  }
  return R;
}

PathResult shortest_paths(const Graph& g0, const std::vector<Msg>& msgs, const std::vector<u32>& comp, bool want_paths) {
  const size_t k = msgs.size();
  Graph gp;
  u64 removed = 0;
  if (g0.weighted) gp = prune_heavy(g0, 8, &removed);
  const Graph& g = g0.weighted ? gp : g0;
  PathResult P;
  P.dist.assign(k, INF);
  if (want_paths) P.path.assign(k, {});
  for (size_t i = 0; i < k; ++i)
    if (msgs[i].valid && msgs[i].s == msgs[i].t) {
      P.dist[i] = 0;
      if (want_paths) P.path[i] = {msgs[i].s};
    }
  auto act = routable(msgs, comp);
  // sparse unweighted graphs: a bidirectional BFS per message touches about
  // sqrt of what a full search does; dense graphs: one search per root wins
  if (!g.weighted && g.n > 0 && double(g.arcs()) / g.n < std::sqrt(double(g.n))) {
    P.strategy = "bidirectional BFS per message (sparse graph)";
    PerThread<BiBFS> bws;
    std::vector<u64> cnt(std::max(1u, g_threads), 0);
    parallel_for(k, [&](size_t i, unsigned t) {
      if (!act[i]) return;
      ++cnt[t];
      BiBFS& b = bws.get(t, g);
      if (want_paths) P.dist[i] = b.query_path(msgs[i].s, msgs[i].t, P.path[i]);
      else P.dist[i] = b.query(msgs[i].s, msgs[i].t);
    });
    for (u64 x : cnt) P.searches += x;
    return P;
  }
  Assignment A = assign_roots(msgs, act);
  P.strategy = A.strategy;
  if (g0.weighted) P.strategy += " (" + std::to_string(removed) + " useless heavy edges dropped first)";
  PerThread<SSSP> ws;
  std::vector<u64> searches(std::max(1u, g_threads), 0);
  parallel_for(A.groups.size(), [&](size_t gi, unsigned t) {
    SSSP& sp = ws.get(t, g);
    const u32 r = A.groups[gi].first;
    const auto& list = A.groups[gi].second;
    std::vector<u32> tg;
    for (u32 i : list) tg.push_back(other_end(msgs[i], r));
    sp.run(r, NONE, tg.data(), tg.size(), want_paths);
    ++searches[t];
    for (u32 i : list) {
      u32 x = other_end(msgs[i], r);
      P.dist[i] = sp.dist[x];
      if (!want_paths) continue;
      auto& p = P.path[i];
      for (u32 y = x; y != NONE; y = sp.par[y]) p.push_back(y);  // x ... r
      if (r == msgs[i].s) std::reverse(p.begin(), p.end());   // now s ... t
    }
  });
  for (u64 s : searches) P.searches += s;
  return P;
}

const char* method_name(DistMethod m) {
  switch (m) {
    case DistMethod::PerSource: return "SSSP per distinct source";
    case DistMethod::Cover: return "SSSP per vertex-cover root";
    case DistMethod::PerMessage: return "SSSP per message (early stop)";
    case DistMethod::BiBFS: return "bidirectional BFS per message";
    case DistMethod::MSBFS: return "bit-parallel BFS, 64 roots/pass";
    case DistMethod::Floyd: return "Floyd-Warshall (all pairs)";
    case DistMethod::CoverPruned: return "drop useless edges + cover roots";
  }
  return "?";
}

std::vector<u64> distances_by(const Graph& g, const std::vector<Msg>& msgs, const std::vector<u32>& comp,
                              DistMethod m, u64* searches, size_t* work_bytes) {
  const size_t k = msgs.size();
  std::vector<u64> dist(k, INF);
  std::vector<char> act = routable(msgs, comp);
  for (size_t i = 0; i < k; ++i)
    if (msgs[i].valid && msgs[i].s == msgs[i].t) dist[i] = 0;
  *searches = 0;
  const size_t T = std::max(1u, g_threads);
  const size_t sssp_bytes = size_t(g.n) * (8 + 4 + 4 + 1 + 4);

  if (m == DistMethod::CoverPruned) {
    u64 removed;
    Graph gp = prune_heavy(g, 8, &removed);
    auto d = distances_by(gp, msgs, comp, DistMethod::Cover, searches, work_bytes);
    *searches += 8;
    *work_bytes += size_t(gp.arcs()) * 8 + size_t(g.n) * 8 * 8;
    return d;
  }
  if (m == DistMethod::PerSource || m == DistMethod::Cover) {
    std::vector<char> act2 = act;
    Assignment A;
    if (m == DistMethod::Cover) {
      A = assign_roots(msgs, act2);
    } else {  // group strictly by source
      std::vector<std::pair<u32, u32>> rm;
      for (size_t i = 0; i < k; ++i)
        if (act[i]) rm.push_back({msgs[i].s, u32(i)});
      std::sort(rm.begin(), rm.end());
      for (size_t i = 0; i < rm.size();) {
        size_t j = i;
        std::vector<u32> list;
        while (j < rm.size() && rm[j].first == rm[i].first) list.push_back(rm[j++].second);
        A.groups.push_back({rm[i].first, std::move(list)});
        i = j;
      }
    }
    PerThread<SSSP> ws;
    parallel_for(A.groups.size(), [&](size_t gi, unsigned t) {
      SSSP& sp = ws.get(t, g);
      u32 r = A.groups[gi].first;
      std::vector<u32> tg;
      for (u32 i : A.groups[gi].second) tg.push_back(other_end(msgs[i], r));
      sp.run(r, NONE, tg.data(), tg.size());
      for (u32 i : A.groups[gi].second) dist[i] = sp.dist[other_end(msgs[i], r)];
    });
    *searches = A.groups.size();
    *work_bytes = T * sssp_bytes;
  } else if (m == DistMethod::PerMessage) {
    PerThread<SSSP> ws;
    parallel_for(k, [&](size_t i, unsigned t) {
      if (!act[i]) return;
      SSSP& sp = ws.get(t, g);
      sp.run(msgs[i].s, NONE, &msgs[i].t, 1);
      dist[i] = sp.dist[msgs[i].t];
    });
    for (size_t i = 0; i < k; ++i) *searches += act[i];
    *work_bytes = T * sssp_bytes;
  } else if (m == DistMethod::BiBFS) {
    if (g.weighted) return {};
    PerThread<BiBFS> ws;
    parallel_for(k, [&](size_t i, unsigned t) {
      if (!act[i]) return;
      dist[i] = ws.get(t, g).query(msgs[i].s, msgs[i].t);
    });
    for (size_t i = 0; i < k; ++i) *searches += act[i];
    *work_bytes = T * size_t(g.n) * 16;
  } else if (m == DistMethod::MSBFS) {
    if (g.weighted) return {};
    Assignment A = assign_roots(msgs, act);
    size_t batches = (A.groups.size() + 63) / 64;
    PerThread<MSBFS> ws;
    parallel_for(batches, [&](size_t bi, unsigned t) {
      MSBFS& ms = ws.get(t, g);
      size_t lo = bi * 64;
      int cnt = int(std::min<size_t>(64, A.groups.size() - lo));
      u32 src[64];
      std::vector<std::pair<u32, u32>> want;  // (bit, message)
      for (int b = 0; b < cnt; ++b) {
        src[b] = A.groups[lo + b].first;
        for (u32 i : A.groups[lo + b].second) want.push_back({u32(b), i});
      }
      ms.run(src, cnt, [&](u64 level, const std::vector<u64>& newly) {
        for (auto& [b, i] : want) {
          u32 x = other_end(msgs[i], src[b]);
          if (newly[x] >> b & 1) dist[i] = level;
        }
      });
    });
    *searches = A.groups.size();
    *work_bytes = T * size_t(g.n) * 24;
  } else if (m == DistMethod::Floyd) {
    const u32 n = g.n;
    const u32 BIG = 0x3fffffff;
    std::vector<u32> D(size_t(n) * n, BIG);
    for (u32 v = 0; v < n; ++v) {
      D[size_t(v) * n + v] = 0;
      for (u64 a = g.off[v]; a < g.off[v + 1]; ++a) D[size_t(v) * n + g.adj[a]] = g.w(a);
    }
    for (u32 q = 0; q < n; ++q) {
      const u32* Dq = &D[size_t(q) * n];
      parallel_for(n, [&](size_t i, unsigned) {
        u32* Di = &D[i * n];
        u32 diq = Di[q];
        if (diq >= BIG) return;
        for (u32 j = 0; j < n; ++j) Di[j] = std::min(Di[j], diq + Dq[j]);
      });
    }
    for (size_t i = 0; i < k; ++i)
      if (act[i]) {
        u32 d = D[size_t(msgs[i].s) * n + msgs[i].t];
        dist[i] = d >= BIG ? INF : d;
      }
    *work_bytes = size_t(n) * n * 4;
  }
  return dist;
}
