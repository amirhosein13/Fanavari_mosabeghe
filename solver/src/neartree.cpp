// neartree.cpp - see neartree.hpp.
#include "neartree.hpp"

namespace {

using i64s = long long;
constexpr i64s NEG = -(1LL << 60);

struct Peel {
  std::vector<u32> parent;   // NONE for core vertices
  std::vector<u32> order;    // peeled vertices, leaves first
  std::vector<char> core;
  std::vector<u32> cdeg;     // degree inside the core
  std::vector<u32> anchor;   // core vertex whose pendant tree holds v
};

Peel peel(const Graph& g) {
  const u32 n = g.n;
  Peel P;
  P.parent.assign(n, NONE);
  P.core.assign(n, 1);
  P.cdeg.resize(n);
  std::vector<u32> q;
  for (u32 v = 0; v < n; ++v) {
    P.cdeg[v] = g.deg(v);
    if (P.cdeg[v] <= 1) q.push_back(v);
  }
  u32 remaining = n;
  for (size_t h = 0; h < q.size(); ++h) {
    u32 v = q[h];
    if (!P.core[v] || P.cdeg[v] > 1) continue;
    if (remaining == 1) break;  // a tree: keep the last vertex as its root
    P.core[v] = 0;
    --remaining;
    P.order.push_back(v);
    for (u64 a = g.off[v]; a < g.off[v + 1]; ++a) {
      u32 w = g.adj[a];
      if (!P.core[w]) continue;
      P.parent[v] = w;
      if (--P.cdeg[w] <= 1) q.push_back(w);
      break;
    }
  }
  P.anchor.resize(n);
  for (u32 v = 0; v < n; ++v)
    if (P.core[v]) P.anchor[v] = v;
  for (size_t k = P.order.size(); k-- > 0;) {
    u32 v = P.order[k];
    P.anchor[v] = P.anchor[P.parent[v]];
  }
  return P;
}

struct Chain {
  u32 a, b;
  std::vector<u32> inner;  // c_1 .. c_{l-1}
};

void find_chains(const Graph& g, const Peel& P, std::vector<u32>& B, std::vector<Chain>& chains) {
  const u32 n = g.n;
  std::vector<char> isB(n, 0);
  B.clear();
  for (u32 v = 0; v < n; ++v)
    if (P.core[v] && P.cdeg[v] >= 3) { B.push_back(v); isB[v] = 1; }
  if (B.empty())
    for (u32 v = 0; v < n; ++v)
      if (P.core[v]) { B.push_back(v); isB[v] = 1; break; }  // single cycle (or single vertex)
  for (u32 b : B)
    for (u64 a = g.off[b]; a < g.off[b + 1]; ++a) {
      u32 w = g.adj[a];
      if (!P.core[w]) continue;
      Chain ch;
      ch.a = b;
      u32 prev = b, cur = w;
      while (!isB[cur]) {
        ch.inner.push_back(cur);
        u32 nx = NONE;
        for (u64 k = g.off[cur]; k < g.off[cur + 1]; ++k) {
          u32 y = g.adj[k];
          if (P.core[y] && y != prev) { nx = y; break; }
        }
        prev = cur;
        cur = nx;
      }
      ch.b = cur;
      if (ch.inner.empty()) continue;
      if (ch.a > ch.b) continue;  // found again from the other end
      if (ch.a == ch.b && ch.inner.front() > ch.inner.back()) continue;
      chains.push_back(std::move(ch));
    }
}

// Range maximum (sparse table) over a fixed array.
struct RMQ {
  std::vector<std::vector<i64s>> t;
  void build(const std::vector<i64s>& a) {
    size_t n = a.size();
    t.assign(1, a);
    for (size_t k = 1; (size_t(1) << k) <= n; ++k) {
      const auto& p = t[k - 1];
      std::vector<i64s> c(n - (size_t(1) << k) + 1);
      for (size_t i = 0; i < c.size(); ++i) c[i] = std::max(p[i], p[i + (size_t(1) << (k - 1))]);
      t.push_back(std::move(c));
    }
  }
  i64s query(i64s l, i64s r) const {  // inclusive; NEG if empty
    if (l > r) return NEG;
    size_t k = 63 - __builtin_clzll(u64(r - l + 1));
    return std::max(t[k][l], t[k][r - (i64s(1) << k) + 1]);
  }
};

struct BFSWS {
  std::vector<u32> dist, q, mark;
  u32 stamp = 0;
  explicit BFSWS(u32 n) : dist(n, NONE), mark(n, 0) {}
  // BFS from s skipping vertices whose anchor is marked with `ban`
  void run(const Graph& g, const std::vector<u32>& anchor, u32 s, u32 ban) {
    for (u32 v : q) dist[v] = NONE;
    q.clear();
    dist[s] = 0;
    q.push_back(s);
    for (size_t h = 0; h < q.size(); ++h) {
      u32 v = q[h];
      for (u64 a = g.off[v]; a < g.off[v + 1]; ++a) {
        u32 w = g.adj[a];
        if (dist[w] != NONE || (ban && mark[anchor[w]] == ban)) continue;
        dist[w] = dist[v] + 1;
        q.push_back(w);
      }
    }
  }
};

}  // namespace

NearTreeInfo neartree_plan(const Graph& C) {
  NearTreeInfo I;
  I.f = C.edges() + 1 - C.n;
  Peel P = peel(C);
  std::vector<u32> B;
  std::vector<Chain> ch;
  find_chains(C, P, B, ch);
  for (u32 v = 0; v < C.n; ++v) I.core += P.core[v];
  if (I.core <= 1) return I;  // tree: no search at all
  I.branch = u32(B.size());
  I.chains = u32(ch.size());
  I.searches = I.branch + 2ULL * I.chains;
  return I;
}

NearTreeInfo neartree_all(const Graph& g, std::vector<u64>& ecc, std::vector<u64>& S) {
  const u32 n = g.n;
  NearTreeInfo I;
  ecc.assign(n, 0);
  S.assign(n, 0);
  if (n == 0) return I;
  I.f = g.edges() + 1 - n;
  Peel P = peel(g);

  // ---- pendant trees: sizes, depth sums, heights (children before parents)
  std::vector<u64> size(n, 1), sdown(n, 0);
  std::vector<u32> down1(n, 0), down2(n, 0), bestc(n, NONE);
  for (u32 v : P.order) {
    u32 p = P.parent[v];
    size[p] += size[v];
    sdown[p] += sdown[v] + size[v];
    u32 h = down1[v] + 1;
    if (h > down1[p]) { down2[p] = down1[p]; down1[p] = h; bestc[p] = v; }
    else if (h > down2[p]) down2[p] = h;
  }
  // rerooting inside each pendant tree (parents before children)
  std::vector<u64> ST(n), depth(n, 0);
  std::vector<u32> up(n, 0), eccT(n);
  for (u32 v = 0; v < n; ++v)
    if (P.core[v]) { ST[v] = sdown[v]; eccT[v] = down1[v]; }
  for (size_t k = P.order.size(); k-- > 0;) {
    u32 v = P.order[k], p = P.parent[v];
    u64 T = size[P.anchor[v]];
    depth[v] = depth[p] + 1;
    ST[v] = ST[p] - size[v] + (T - size[v]);
    u32 other = bestc[p] == v ? down2[p] : down1[p];
    up[v] = 1 + std::max(up[p], other);
    eccT[v] = std::max(down1[v], up[v]);
  }

  // ---- distances from every core vertex to everything outside its own tree
  std::vector<i64s> Ex(n, NEG);  // NEG: nothing outside (the graph is one tree)
  std::vector<u64> Sx(n, 0);
  for (u32 v = 0; v < n; ++v) I.core += P.core[v];
  if (I.core > 1) {
    std::vector<u32> B;
    std::vector<Chain> chains;
    find_chains(g, P, B, chains);
    I.branch = u32(B.size());
    I.chains = u32(chains.size());
    I.searches = I.branch + 2ULL * I.chains;
    PerThread<BFSWS> ws;

    // branch vertices: one full BFS each
    parallel_for(B.size(), [&](size_t k, unsigned t) {
      BFSWS& W = ws.get(t, n);
      u32 b = B[k];
      W.run(g, P.anchor, b, 0);
      i64s e = NEG;
      u64 s = 0;
      for (u32 z : W.q)
        if (P.anchor[z] != b) { e = std::max<i64s>(e, W.dist[z]); s += W.dist[z]; }
      Ex[b] = e;
      Sx[b] = s;
    });

    // chains
    parallel_for(chains.size(), [&](size_t k, unsigned t) {
      BFSWS& W = ws.get(t, n);
      const Chain& ch = chains[k];
      const i64s l = i64s(ch.inner.size()) + 1;
      if (++W.stamp == 0) { std::fill(W.mark.begin(), W.mark.end(), 0); W.stamp = 1; }
      const u32 ban = W.stamp;
      for (u32 c : ch.inner) W.mark[c] = ban;
      // P_x from a, Q_x from b in G minus the chain interior (and its trees)
      W.run(g, P.anchor, ch.a, ban);
      std::vector<u32> X = W.q;  // outside vertices reachable from a
      std::vector<u32> distA(n, NONE);  // sparse use below
      for (u32 z : W.q) distA[z] = W.dist[z];
      W.run(g, P.anchor, ch.b, ban);
      for (u32 z : W.q)
        if (distA[z] == NONE) X.push_back(z);  // only reachable from b (bridge chain)
      const i64s K = i64s(n) + 1, R = 2 * K + 1;
      std::vector<u64> cnt(R, 0), sP(R, 0), sQ(R, 0);
      std::vector<i64s> mP(R, NEG), mQ(R, NEG);
      for (u32 z : X) {
        i64s p = distA[z] == NONE ? i64s(-1) : i64s(distA[z]);
        i64s q = W.dist[z] == NONE ? i64s(-1) : i64s(W.dist[z]);
        i64s key = p < 0 ? K : q < 0 ? -K : p - q;  // unreachable side never chosen
        size_t idx = size_t(key + K);
        cnt[idx]++;
        if (p >= 0) { sP[idx] += u64(p); mP[idx] = std::max(mP[idx], p); }
        if (q >= 0) { sQ[idx] += u64(q); mQ[idx] = std::max(mQ[idx], q); }
      }
      // prefix over keys (a-side group), suffix (b-side group)
      std::vector<u64> pc(R + 1, 0), psP(R + 1, 0), scnt(R + 1, 0), ssQ(R + 1, 0);
      std::vector<i64s> pmP(R + 1, NEG), smQ(R + 1, NEG);
      for (i64s i = 0; i < R; ++i) {
        pc[i + 1] = pc[i] + cnt[i];
        psP[i + 1] = psP[i] + sP[i];
        pmP[i + 1] = std::max(pmP[i], mP[i]);
      }
      for (i64s i = R - 1; i >= 0; --i) {
        scnt[i] = scnt[i + 1] + cnt[i];
        ssQ[i] = ssQ[i + 1] + sQ[i];
        smQ[i] = std::max(smQ[i + 1], mQ[i]);
      }
      const i64s Wab = distA[ch.b] == NONE ? i64s(-1) : i64s(distA[ch.b]);  // d(a,b) outside; -1: bridge
      // inner positions j = 1 .. l-1 with their pendant trees
      const i64s m = l - 1;
      std::vector<i64s> cntj(m + 2, 0), prC(m + 2, 0), prCJ(m + 2, 0), A(m + 1, NEG), Bv(m + 1, NEG);
      u64 SDtot = 0;
      for (i64s j = 1; j <= m; ++j) {
        u32 c = ch.inner[j - 1];
        cntj[j] = i64s(size[c]);
        prC[j] = prC[j - 1] + cntj[j];
        prCJ[j] = prCJ[j - 1] + cntj[j] * j;
        A[j] = i64s(down1[c]) - j;
        Bv[j] = i64s(down1[c]) + j;
        SDtot += sdown[c];
      }
      RMQ rA, rB;
      rA.build(A);
      rB.build(Bv);
      auto sumC = [&](i64s lo, i64s hi) { return lo > hi ? 0 : prC[hi] - prC[lo - 1]; };
      auto sumCJ = [&](i64s lo, i64s hi) { return lo > hi ? 0 : prCJ[hi] - prCJ[lo - 1]; };
      const bool cyc = Wab >= 0;
      const i64s L = cyc ? l + Wab : 0;
      const i64s half = cyc ? L / 2 : (i64s(1) << 40);
      for (i64s i = 1; i <= m; ++i) {
        u32 c = ch.inner[i - 1];
        // outside vertices
        size_t tau = size_t(l - 2 * i + K);  // a-side iff key <= l - 2i
        i64s e = NEG;
        u64 s = 0;
        if (pc[tau + 1]) { e = std::max(e, pmP[tau + 1] + i); s += psP[tau + 1] + u64(i) * pc[tau + 1]; }
        if (scnt[tau + 1]) { e = std::max(e, smQ[tau + 1] + (l - i)); s += ssQ[tau + 1] + u64(l - i) * scnt[tau + 1]; }
        // other inner positions (and their trees), own tree excluded
        i64s lw = std::max<i64s>(1, i - half);       // direct-left range [lw, i-1]
        i64s rw = std::min<i64s>(m, i + half);       // direct-right range [i+1, rw]
        i64s si = 0;
        si += i * sumC(lw, i - 1) - sumCJ(lw, i - 1);
        si += sumCJ(i + 1, rw) - i * sumC(i + 1, rw);
        e = std::max(e, rA.query(lw, i - 1) + i);
        e = std::max(e, rB.query(i + 1, rw) - i);
        if (cyc) {
          si += (L - i) * sumC(1, lw - 1) + sumCJ(1, lw - 1);         // wrap via b..a
          si += (L + i) * sumC(rw + 1, m) - sumCJ(rw + 1, m);
          if (lw > 1) e = std::max(e, rB.query(1, lw - 1) + (L - i));
          if (rw < m) e = std::max(e, rA.query(rw + 1, m) + (L + i));
        }
        Ex[c] = e;
        Sx[c] = s + u64(si) + (SDtot - sdown[c]);
      }
    });
  }

  // ---- combine
  for (u32 y = 0; y < n; ++y) {
    u32 c = P.anchor[y];
    i64s e = eccT[y];
    if (Ex[c] != NEG) e = std::max<i64s>(e, i64s(depth[y]) + Ex[c]);
    ecc[y] = u64(e);
    S[y] = ST[y] + depth[y] * (n - size[c]) + Sx[c];
  }
  return I;
}
