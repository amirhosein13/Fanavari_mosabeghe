// sssp.cpp
#include "sssp.hpp"

SSSP::SSSP(const Graph& g)
    : dist(g.n, INF), par(g.n, NONE), g(g), done(g.n, 0), mark(g.n, 0) {}

void SSSP::run(u32 s, u32 banned, const u32* tg, size_t nt, bool parents) {
  for (u32 v : order) { dist[v] = INF; done[v] = 0; }
  for (u32 v : touched) { dist[v] = INF; done[v] = 0; }
  order.clear();
  touched.clear();
  complete = false;

  size_t rem = 0;
  if (tg) {
    if (++stamp == 0) { std::fill(mark.begin(), mark.end(), 0); stamp = 1; }
    for (size_t i = 0; i < nt; ++i)
      if (tg[i] != banned && mark[tg[i]] != stamp) { mark[tg[i]] = stamp; ++rem; }
    if (rem == 0) return;
  }
  dist[s] = 0;
  if (parents) par[s] = NONE;

  if (!g.weighted) {  // ---- BFS: distance is final when discovered
    order.push_back(s);
    if (tg && mark[s] == stamp && --rem == 0) return;
    for (size_t head = 0; head < order.size(); ++head) {
      u32 v = order[head];
      u64 dv = dist[v] + 1;
      for (u64 i = g.off[v], e = g.off[v + 1]; i < e; ++i) {
        u32 w = g.adj[i];
        if (dist[w] != INF || w == banned) continue;
        dist[w] = dv;
        if (parents) par[w] = v;
        order.push_back(w);
        if (tg && mark[w] == stamp && --rem == 0) return;
      }
    }
    complete = true;
    return;
  }

  touched.push_back(s);
  const u64 C = u64(g.maxw) + 1;
  if (C <= (1u << 16)) {  // ---- Dial: ring of maxw+1 buckets
    if (ring.size() != C) ring.assign(C, {});
    ring[0].push_back(s);
    size_t pending = 1;
    for (u64 cur = 0; pending; ++cur) {
      auto& b = ring[cur % C];
      while (!b.empty()) {
        u32 v = b.back();
        b.pop_back();
        --pending;
        if (done[v] || dist[v] != cur) continue;
        done[v] = 1;
        order.push_back(v);
        if (tg && mark[v] == stamp && --rem == 0) {
          for (auto& x : ring) x.clear();
          return;
        }
        for (u64 i = g.off[v], e = g.off[v + 1]; i < e; ++i) {
          u32 w = g.adj[i];
          if (w == banned || done[w]) continue;
          u64 nd = cur + g.wt[i];
          if (nd < dist[w]) {
            if (dist[w] == INF) touched.push_back(w);
            dist[w] = nd;
            if (parents) par[w] = v;
            ring[nd % C].push_back(w);
            ++pending;
          }
        }
      }
    }
    complete = true;
    return;
  }

  // ---- binary heap Dijkstra (large weights)
  heap.clear();
  heap.push_back({0, s});
  auto cmp = [](const std::pair<u64, u32>& a, const std::pair<u64, u32>& b) { return a.first > b.first; };
  while (!heap.empty()) {
    std::pop_heap(heap.begin(), heap.end(), cmp);
    auto [d, v] = heap.back();
    heap.pop_back();
    if (done[v] || d != dist[v]) continue;
    done[v] = 1;
    order.push_back(v);
    if (tg && mark[v] == stamp && --rem == 0) return;
    for (u64 i = g.off[v], e = g.off[v + 1]; i < e; ++i) {
      u32 w = g.adj[i];
      if (w == banned || done[w]) continue;
      u64 nd = d + g.wt[i];
      if (nd < dist[w]) {
        if (dist[w] == INF) touched.push_back(w);
        dist[w] = nd;
        if (parents) par[w] = v;
        heap.push_back({nd, w});
        std::push_heap(heap.begin(), heap.end(), cmp);
      }
    }
  }
  complete = true;
}

u64 SSSP::sum_cutoff(u32 s, u64 cutoff, u32 reach) {
  for (u32 v : order) { dist[v] = INF; done[v] = 0; }
  for (u32 v : touched) { dist[v] = INF; done[v] = 0; }
  order.clear();
  touched.clear();
  complete = false;
  u64 sum = 0;
  dist[s] = 0;
  if (!g.weighted) {
    order.push_back(s);
    u64 level = 0;
    for (size_t head = 0; head < order.size(); ++head) {
      u32 v = order[head];
      if (dist[v] != level) {
        // level L starts: order[head..] is exactly level L. Level L+1 holds at most
        // sum(deg - 1) over level L; everything else is at distance >= L + 2.
        level = dist[v];
        u64 tail = order.size(), atL = tail - head, grow = 0;
        for (size_t q = head; q < tail; ++q) grow += g.deg(order[q]) - 1;
        u64 rest = reach - tail;
        u64 c1 = std::min(rest, grow);
        if (sum + atL * level + c1 * (level + 1) + (rest - c1) * (level + 2) > cutoff) return INF;
      }
      sum += dist[v];
      for (u64 i = g.off[v], e = g.off[v + 1]; i < e; ++i) {
        u32 w = g.adj[i];
        if (dist[w] != INF) continue;
        dist[w] = dist[v] + 1;
        order.push_back(w);
      }
    }
    complete = true;
    return sum;
  }
  const u64 C = u64(g.maxw) + 1;
  if (C > (1u << 16)) {  // heap version: no cutoff, plain sum
    run(s);
    return this->sum();
  }
  if (ring.size() != C) ring.assign(C, {});
  touched.push_back(s);
  ring[0].push_back(s);
  size_t pending = 1;
  u64 settled = 0;
  for (u64 cur = 0; pending; ++cur) {
    auto& b = ring[cur % C];
    if (!b.empty() && sum + (reach - settled) * cur > cutoff) {
      for (auto& x : ring) x.clear();
      return INF;
    }
    while (!b.empty()) {
      u32 v = b.back();
      b.pop_back();
      --pending;
      if (done[v] || dist[v] != cur) continue;
      done[v] = 1;
      order.push_back(v);
      ++settled;
      sum += cur;
      for (u64 i = g.off[v], e = g.off[v + 1]; i < e; ++i) {
        u32 w = g.adj[i];
        if (done[w]) continue;
        u64 nd = cur + g.wt[i];
        if (nd < dist[w]) {
          if (dist[w] == INF) touched.push_back(w);
          dist[w] = nd;
          ring[nd % C].push_back(w);
          ++pending;
        }
      }
    }
  }
  complete = true;
  return sum;
}

BiBFS::BiBFS(const Graph& g) : g(g), df(g.n), db(g.n), sf(g.n, 0), sb(g.n, 0), pf(g.n), pb(g.n) {}

u64 BiBFS::query(u32 s, u32 t, u32 banned) { return search(s, t, banned, false); }

u64 BiBFS::query_path(u32 s, u32 t, std::vector<u32>& path) {
  path.clear();
  u64 d = search(s, t, NONE, true);
  if (d >= INF) return d;
  if (s == t) { path.push_back(s); return 0; }
  u32 a = meet_fwd ? meet_v : meet_w;  // forward side vertex of the meeting edge
  u32 b = meet_fwd ? meet_w : meet_v;  // backward side vertex
  for (u32 x = a; x != NONE; x = pf[x]) path.push_back(x);
  std::reverse(path.begin(), path.end());
  for (u32 x = b; x != NONE; x = pb[x]) path.push_back(x);
  return d;
}

// Expands one whole level of the smaller frontier at a time. The visited sets
// are disjoint before every expansion, so the true distance is at least
// lf + lb + 1 and every meeting found in the level is at most that: the
// smallest meeting of the level is the exact distance.
u64 BiBFS::search(u32 s, u32 t, u32 banned, bool parents) {
  if (s == t) return 0;
  if (++stamp == 0) {
    std::fill(sf.begin(), sf.end(), 0);
    std::fill(sb.begin(), sb.end(), 0);
    stamp = 1;
  }
  df[s] = 0; sf[s] = stamp; pf[s] = NONE;
  db[t] = 0; sb[t] = stamp; pb[t] = NONE;
  qf.assign(1, s);
  qb.assign(1, t);
  while (!qf.empty() && !qb.empty()) {
    bool fwd = qf.size() <= qb.size();
    auto& q = fwd ? qf : qb;
    auto& d = fwd ? df : db;
    auto& st = fwd ? sf : sb;
    auto& od = fwd ? db : df;
    auto& os = fwd ? sb : sf;
    auto& pp = fwd ? pf : pb;
    u64 best = INF;
    nx.clear();
    for (u32 v : q)
      for (u64 i = g.off[v]; i < g.off[v + 1]; ++i) {
        u32 w = g.adj[i];
        if (w == banned) continue;
        if (os[w] == stamp && u64(d[v]) + 1 + od[w] < best) {
          best = u64(d[v]) + 1 + od[w];
          meet_v = v; meet_w = w; meet_fwd = fwd;
        }
        if (st[w] != stamp) {
          st[w] = stamp;
          d[w] = d[v] + 1;
          if (parents) pp[w] = v;
          nx.push_back(w);
        }
      }
    if (best != INF) return best;
    q.swap(nx);
  }
  return INF;
}

Graph prune_heavy(const Graph& g, u32 pivots, u64* removed) {
  if (removed) *removed = 0;
  if (!g.weighted || g.n == 0) return g;
  // pivots: highest-degree vertices (central in random graphs)
  std::vector<u32> ids(g.n);
  for (u32 v = 0; v < g.n; ++v) ids[v] = v;
  u32 P = std::min<u32>(pivots, g.n);
  std::partial_sort(ids.begin(), ids.begin() + P, ids.end(), [&](u32 a, u32 b) { return g.deg(a) > g.deg(b); });
  std::vector<std::vector<u64>> d(P);
  PerThread<SSSP> ws;
  parallel_for(P, [&](size_t i, unsigned t) {
    SSSP& sp = ws.get(t, g);
    sp.run(ids[i]);
    d[i] = sp.dist;
  });
  Graph h;
  h.n = g.n;
  h.weighted = true;
  h.off.assign(g.n + 1, 0);
  std::vector<char> keep(g.arcs());
  parallel_for((g.n + 1023) / 1024, [&](size_t blk, unsigned) {
    u32 lo = u32(blk * 1024), hi = std::min<u32>(g.n, lo + 1024);
    for (u32 u = lo; u < hi; ++u) {
      u64 c = 0;
      for (u64 a = g.off[u]; a < g.off[u + 1]; ++a) {
        u32 v = g.adj[a];
        u64 w = g.wt[a];
        bool k = true;
        for (u32 i = 0; i < P && k; ++i) k = !(w > d[i][u] + d[i][v]);  // INF + INF never < w
        keep[a] = k;
        c += k;
      }
      h.off[u + 1] = c;
    }
  });
  for (u32 u = 0; u < g.n; ++u) h.off[u + 1] += h.off[u];
  h.adj.resize(h.off[g.n]);
  h.wt.resize(h.off[g.n]);
  for (u32 u = 0; u < g.n; ++u) {
    u64 p = h.off[u];
    for (u64 a = g.off[u]; a < g.off[u + 1]; ++a)
      if (keep[a]) { h.adj[p] = g.adj[a]; h.wt[p] = g.wt[a]; ++p; }
  }
  h.maxw = 1;
  for (u32 w : h.wt) h.maxw = std::max(h.maxw, w);
  if (removed) *removed = g.edges() - h.edges();
  return h;
}
