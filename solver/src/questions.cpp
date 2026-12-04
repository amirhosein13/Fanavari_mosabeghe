// questions.cpp - drivers that print the answer of every question and write
// the long lists (components, paths, rankings) into the output directory.
#include "questions.hpp"
#include "logspace.hpp"

#include <numeric>
#include <sys/stat.h>

namespace {

void header(const char* title) { std::printf("\n==================== %s ====================\n", title); }

void footer(const Timer& t) {
  std::printf("time: %.3f s   peak memory (RSS): %ld MB   threads: %u\n", t.sec(), peak_rss_mb(), g_threads);
}

std::string join_labels(const Ctx& c, const std::vector<u32>& v, size_t limit, const std::vector<u32>* map = nullptr) {
  std::string s;
  for (size_t i = 0; i < v.size() && i < limit; ++i) {
    if (i) s += ' ';
    s += c.lab(map ? (*map)[v[i]] : v[i]);
  }
  if (v.size() > limit) s += " ... (+" + std::to_string(v.size() - limit) + ")";
  return s;
}

u32 label_to_vertex(const Ctx& c, long label, u32 n) {
  if (label < long(c.lo.base) || u64(label - c.lo.base) >= n) die("node label %ld is out of range", label);
  return u32(label - c.lo.base);
}

}  // namespace

const Graph& Ctx::graph() {
  if (!g_) {
    g_ = std::make_unique<Graph>(load_graph(lo, info_));
    std::fprintf(stderr, "[load] %s: %s; %.3f s\n", lo.path.c_str(), info_.describe().c_str(), info_.secs);
  }
  return *g_;
}

const Components& Ctx::comps() {
  if (!c_) c_ = std::make_unique<Components>(components_bfs(graph()));
  return *c_;
}

FILE* Ctx::open_out(const std::string& name, std::string* path) {
  mkdir(out.c_str(), 0755);
  std::string p = out + "/" + name;
  FILE* f = std::fopen(p.c_str(), "w");
  if (!f) die("cannot write '%s'", p.c_str());
  if (path) *path = p;
  return f;
}

// ---------------------------------------------------------------- 1-1
void q1(Ctx& c) {
  header("1-1  Is G connected?");
  Timer t;
  LoadInfo info;
  Components comp = components_stream(c.lo, info);
  if (info.n == 0) die("empty graph");
  std::printf("input      : %s\n", info.describe().c_str());
  std::printf("nodes n    : %u\n", info.n);
  std::printf("components : c(G) = %u\n", comp.count);
  std::printf("ANSWER     : G is %s\n", comp.count == 1 ? "CONNECTED" : "NOT connected");
  std::printf("method     : union-find while streaming the matrix once; the adjacency is never stored,\n"
              "             memory O(n) words, time O(n^2 alpha(n)) for a matrix (O(m alpha) for an edge list)\n");
  footer(t);
}

// ---------------------------------------------------------------- 1-2
void q2(Ctx& c) {
  header("1-2  Connected components");
  Timer t;
  LoadInfo info;
  Components comp = components_stream(c.lo, info);
  auto mem = comp.members();
  auto order = comp.by_size();
  std::printf("nodes n = %u, components c(G) = %u, isolated nodes = %u\n", info.n, comp.count,
              u32(std::count(comp.size.begin(), comp.size.end(), 1u)));
  std::string path;
  FILE* f = c.open_out("components.txt", &path);
  std::fprintf(f, "# %u components (largest first): id size : node labels\n", comp.count);
  for (size_t r = 0; r < order.size(); ++r) {
    u32 id = order[r];
    std::fprintf(f, "C%zu %u :", r + 1, comp.size[id]);
    for (u32 v : mem[id]) std::fprintf(f, " %s", c.lab(v).c_str());
    std::fprintf(f, "\n");
  }
  std::fclose(f);
  for (size_t r = 0; r < order.size() && r < c.top; ++r) {
    u32 id = order[r];
    std::printf("  C%zu  size %-8u : %s\n", r + 1, comp.size[id], join_labels(c, mem[id], 25).c_str());
  }
  if (order.size() > c.top) std::printf("  ... %zu more components\n", order.size() - c.top);
  std::printf("full list  : %s\n", path.c_str());
  footer(t);
}

// ---------------------------------------------------------------- 1-4
void q4(Ctx& c) {
  header("1-4  Remove failed messages");
  Timer t;
  LoadInfo info;
  Components comp = components_stream(c.lo, info);
  double t_label = t.sec();
  Timer tf;
  auto msgs = load_messages(c.msgs, info.n, c.lo.base);
  std::string pok, pbad;
  FILE* ok = c.open_out("msglist_ok.txt", &pok);
  FILE* bad = c.open_out("msglist_failed.txt", &pbad);
  size_t nok = 0, nfail = 0, ninvalid = 0, nself = 0;
  for (auto& m : msgs) {
    if (!m.valid) { ++ninvalid; std::fprintf(bad, "# invalid label\n"); continue; }
    bool good = comp.comp[m.s] == comp.comp[m.t];
    nself += m.s == m.t;
    std::fprintf(good ? ok : bad, "%s %s\n", c.lab(m.s).c_str(), c.lab(m.t).c_str());
    (good ? nok : nfail)++;
  }
  std::fclose(ok);
  std::fclose(bad);
  std::printf("messages   : %zu   kept: %zu   removed (s, t in different components): %zu   invalid labels: %zu\n",
              msgs.size(), nok, nfail, ninvalid);
  if (nself) std::printf("             (%zu messages have s == t: kept, distance 0)\n", nself);
  std::printf("kept list  : %s\nremoved    : %s\n", pok.c_str(), pbad.c_str());
  std::printf("method     : component labels by streaming union-find (%.3f s), then O(1) test per message (%.3f s)\n",
              t_label, tf.sec());
  std::printf("             total Theta(n^2 + k) for a matrix; label memory n words\n");
  footer(t);
}

// ---------------------------------------------------------------- shared by 1-3 / 1-6
namespace {

struct Side {
  Graph H;
  std::vector<u32> glob;  // local -> vertex of its source graph
  std::string name;
  CompMetrics M;
};

std::unique_ptr<Graph> g2_holder;

bool pick_pair(Ctx& c, Side& A, Side& B) {
  const Graph& G = c.graph();
  const Components& C = c.comps();
  auto choose = [&](const Graph& g, const Components& cc, long label, long avoid_comp) -> u32 {
    if (label >= 0) return cc.comp[label_to_vertex(c, label, g.n)];
    for (u32 id : cc.by_size())
      if (long(id) != avoid_comp) return id;
    return NONE;
  };
  u32 a = choose(G, C, c.comp1, -1);
  auto mem = C.members();
  A.glob = mem[a];
  A.H = induced(G, A.glob);
  A.name = "component of node " + c.lab(A.glob[0]) + " in " + c.lo.path;
  if (!c.adj2.empty()) {
    LoadOptions lo2 = c.lo;
    lo2.path = c.adj2;
    LoadInfo inf2;
    g2_holder = std::make_unique<Graph>(load_graph(lo2, inf2));
    Components C2 = components_bfs(*g2_holder);
    u32 b = choose(*g2_holder, C2, c.comp2, -1);
    B.glob = C2.members()[b];
    B.H = induced(*g2_holder, B.glob);
    B.name = "component of node " + c.lab(B.glob[0]) + " in " + c.adj2;
    return true;
  }
  if (C.count < 2) {
    std::printf("G has a single component: there is nothing to join.\n"
                "Give a second graph with --adj2 FILE (H2 = its largest component),\n"
                "or choose components with --comp1 LABEL --comp2 LABEL.\n");
    return false;
  }
  u32 b = choose(G, C, c.comp2, long(a));
  if (b == a) die("--comp1 and --comp2 are in the same component");
  B.glob = mem[b];
  B.H = induced(G, B.glob);
  B.name = "component of node " + c.lab(B.glob[0]) + " in " + c.lo.path;
  return true;
}

void describe_side(Ctx& c, const char* tag, Side& s) {
  const CompMetrics& M = s.M;
  std::printf("%s: %s\n", tag, s.name.c_str());
  std::printf("    n=%u m=%llu radius=%s diameter=%s centre=%s median=%s (S=%s) Wiener=%s\n", M.n,
              (unsigned long long)M.m, fmt_dist(M.radius).c_str(), fmt_dist(M.diameter).c_str(),
              c.lab(s.glob[M.center]).c_str(), c.lab(s.glob[M.median]).c_str(), fmt_dist(M.median_S).c_str(),
              M.have_all ? std::to_string(M.wiener).c_str() : "(not computed: use --wiener)");
  std::printf("    [%s; %llu single-source runs; %.3f s]\n", M.method.c_str(), (unsigned long long)M.sssp_runs, M.secs);
}

void compute_side(Ctx& c, Side& s, bool force_all) {
  bool all = force_all || c.all_ecc || c.wiener || s.H.n <= c.small;
  s.M = compute_metrics(s.H, all, true, c.budget);
}

// brute force: every pair (u,v), build H1 + H2 + uv, all-pairs distances
bool brute_join(const Graph& A, const Graph& B, u32 w, u64& bestD, u64& bestW, u64& cntD) {
  const u32 n1 = A.n, n2 = B.n, N = n1 + n2;
  double cost = double(n1) * n2 * N * double(N + A.edges() + B.edges() + 1);
  if (cost > 3e9) return false;
  std::vector<Edge> base;
  for (u32 v = 0; v < n1; ++v)
    for (u64 i = A.off[v]; i < A.off[v + 1]; ++i)
      if (v < A.adj[i]) base.push_back({v, A.adj[i], A.w(i)});
  for (u32 v = 0; v < n2; ++v)
    for (u64 i = B.off[v]; i < B.off[v + 1]; ++i)
      if (v < B.adj[i]) base.push_back({n1 + v, n1 + B.adj[i], B.w(i)});
  bool weighted = A.weighted || B.weighted || w != 1;
  bestD = bestW = INF;
  cntD = 0;
  for (u32 u = 0; u < n1; ++u)
    for (u32 v = 0; v < n2; ++v) {
      auto e = base;
      e.push_back({u, n1 + v, w});
      Graph J = build_graph(N, e, weighted);
      SSSP sp(J);
      u64 D = 0, W = 0;
      for (u32 x = 0; x < N; ++x) { sp.run(x); D = std::max(D, sp.ecc()); W += sp.sum(); }
      W /= 2;
      if (D < bestD) { bestD = D; cntD = 0; }
      if (D == bestD) ++cntD;
      bestW = std::min(bestW, W);
    }
  return true;
}

struct JoinCounts {
  u64 total = 0, centre_pairs = 0;
  u32 ex_u = NONE, ex_v = NONE;  // optimal pair with a non-centre endpoint
};

JoinCounts count_optimal(const CompMetrics& A, const CompMetrics& B, u64 w, u64 Dstar) {
  JoinCounts J;
  std::vector<u64> e2 = B.ecc;
  std::sort(e2.begin(), e2.end());
  u64 c1 = std::count(A.ecc.begin(), A.ecc.end(), A.radius);
  u64 c2 = std::count(B.ecc.begin(), B.ecc.end(), B.radius);
  J.centre_pairs = c1 * c2;
  u32 v_noncentre = NONE;  // non-centre of B with smallest ecc
  for (u32 v = 0; v < B.n; ++v)
    if (B.ecc[v] != B.radius && (v_noncentre == NONE || B.ecc[v] < B.ecc[v_noncentre])) v_noncentre = v;
  for (u32 u = 0; u < A.n; ++u) {
    if (A.ecc[u] + w > Dstar) continue;
    u64 lim = Dstar - w - A.ecc[u];
    u64 k = std::upper_bound(e2.begin(), e2.end(), lim) - e2.begin();
    J.total += k;
    if (J.ex_u != NONE || k == 0) continue;
    if (A.ecc[u] != A.radius) {
      J.ex_u = u;
      J.ex_v = B.center;
    } else if (v_noncentre != NONE && B.ecc[v_noncentre] <= lim) {
      J.ex_u = u;
      J.ex_v = v_noncentre;
    }
  }
  return J;
}

void report_join(Ctx& c, Side& A, Side& B, bool necessity) {
  const CompMetrics &M1 = A.M, &M2 = B.M;
  const u64 w = c.bridge_w;
  const u64 R = M1.radius + w + M2.radius;
  const u64 M = std::max(M1.diameter, M2.diameter);
  const u64 Dstar = std::max(M, R);
  const u64 n1 = M1.n, n2 = M2.n;
  if (!necessity) {
    std::printf("\n(a) minimum diameter -> connect the two CENTRES:  u = %s , v = %s\n",
                c.lab(A.glob[M1.center]).c_str(), c.lab(B.glob[M2.center]).c_str());
    std::printf("    diam(G + uv) = max(D1, D2, ecc1(u) + w + ecc2(v)) = max(%llu, %llu, %llu) = %llu\n",
                (unsigned long long)M1.diameter, (unsigned long long)M2.diameter, (unsigned long long)R,
                (unsigned long long)Dstar);
    if (M1.have_all && M2.have_all) {
      JoinCounts J = count_optimal(M1, M2, w, Dstar);
      std::printf("    optimal pairs: %llu of %llu (centre x centre: %llu)\n", (unsigned long long)J.total,
                  (unsigned long long)(n1 * n2), (unsigned long long)J.centre_pairs);
    }
    std::printf("\n(b) minimum Wiener index -> connect the two MEDIANS:  u = %s , v = %s\n",
                c.lab(A.glob[M1.median]).c_str(), c.lab(B.glob[M2.median]).c_str());
    u64 dW = n2 * M1.median_S + n1 * M2.median_S + n1 * n2 * w;
    if (M1.have_all && M2.have_all)
      std::printf("    W(G + uv) = W1 + W2 + n2*S1(u) + n1*S2(v) + n1*n2*w = %llu + %llu + %llu = %llu\n",
                  (unsigned long long)M1.wiener, (unsigned long long)M2.wiener, (unsigned long long)dW,
                  (unsigned long long)(M1.wiener + M2.wiener + dW));
    else
      std::printf("    W(G + uv) = W1 + W2 + %llu   (W1, W2 do not depend on the choice)\n", (unsigned long long)dW);
  } else {
    if (!M1.have_all || !M2.have_all) die("1-6 needs all eccentricities");
    JoinCounts J = count_optimal(M1, M2, w, Dstar);
    u64 other = J.total - J.centre_pairs;
    std::printf("\nM = max(D1, D2) = %llu,  R = r1 + w + r2 = %llu,  D* = max(M, R) = %llu\n",
                (unsigned long long)M, (unsigned long long)R, (unsigned long long)Dstar);
    std::printf("every centre-centre pair reaches D*          : yes (%llu such pairs)\n",
                (unsigned long long)J.centre_pairs);
    std::printf("optimal pairs with a non-centre endpoint     : %llu  (of %llu optimal pairs)\n",
                (unsigned long long)other, (unsigned long long)J.total);
    if (other == 0) {
      std::printf("ANSWER (this instance): linking the centres IS NECESSARY - only centre pairs are optimal.\n");
    } else {
      std::printf("ANSWER (this instance): linking the centres is NOT necessary, e.g. u = %s (ecc %llu, centre: %s),"
                  " v = %s (ecc %llu, centre: %s) also gives diameter %llu.\n",
                  c.lab(A.glob[J.ex_u]).c_str(), (unsigned long long)M1.ecc[J.ex_u],
                  M1.ecc[J.ex_u] == M1.radius ? "yes" : "no", c.lab(B.glob[J.ex_v]).c_str(),
                  (unsigned long long)M2.ecc[J.ex_v], M2.ecc[J.ex_v] == M2.radius ? "yes" : "no",
                  (unsigned long long)Dstar);
    }
    if (!A.H.weighted && !B.H.weighted && w == 1)
      std::printf("theorem check: r1 + r2 + 1 >= max(D1, D2) is %s -> predicts %s\n", R >= M ? "true" : "false",
                  R >= M ? "necessary (unless a component is self-centred)" : "not necessary");
    u64 Dmed = std::max(M, M1.ecc[M1.median] + w + M2.ecc[M2.median]);
    std::printf("if 'middle' meant MEDIAN: joining the medians gives diameter %llu (optimum %llu)\n",
                (unsigned long long)Dmed, (unsigned long long)Dstar);
  }
  if (c.verify) {
    u64 bD, bW, cnt;
    Timer tv;
    if (brute_join(A.H, B.H, u32(w), bD, bW, cnt)) {
      bool okD = bD == Dstar;
      std::printf("[verify] brute force over all %llu pairs: best diameter %llu (%s), %llu optimal pairs",
                  (unsigned long long)(n1 * n2), (unsigned long long)bD, okD ? "OK" : "MISMATCH",
                  (unsigned long long)cnt);
      if (M1.have_all && M2.have_all) {
        u64 W = M1.wiener + M2.wiener + n2 * M1.median_S + n1 * M2.median_S + n1 * n2 * w;
        std::printf(", best Wiener %llu (%s)", (unsigned long long)bW, bW == W ? "OK" : "MISMATCH");
      }
      std::printf("  [%.2f s]\n", tv.sec());
    } else {
      std::printf("[verify] skipped: components too large for brute force\n");
    }
  }
}

Graph path_graph(u32 n, std::vector<Edge>* extra = nullptr) {
  std::vector<Edge> e;
  for (u32 i = 0; i + 1 < n; ++i) e.push_back({i, i + 1, 1});
  if (extra) e.insert(e.end(), extra->begin(), extra->end());
  u32 N = n;
  for (auto& x : e) N = std::max({N, x.u + 1, x.v + 1});
  return build_graph(N, e, false);
}

}  // namespace

// ---------------------------------------------------------------- 1-3
void q3(Ctx& c) {
  header("1-3  Best edge uv joining two components");
  Timer t;
  Side A, B;
  if (!pick_pair(c, A, B)) return;
  compute_side(c, A, false);
  compute_side(c, B, false);
  describe_side(c, "H1", A);
  describe_side(c, "H2", B);
  std::printf("    (added edge weight w = %u)\n", c.bridge_w);
  report_join(c, A, B, false);
  footer(t);
}

// ---------------------------------------------------------------- 1-6
void q6(Ctx& c) {
  header("1-6  Must the middle nodes be linked?");
  Timer t;
  if (c.demo) {
    Ctx& d = c;
    std::printf("--- counter-example from the write-up: P11 and P3 ---\n");
    Side A, B;
    A.H = path_graph(11);
    B.H = path_graph(3);
    A.glob.resize(11);
    std::iota(A.glob.begin(), A.glob.end(), 0u);
    B.glob.resize(3);
    std::iota(B.glob.begin(), B.glob.end(), 0u);
    A.name = "path P11 (labels 1..11)";
    B.name = "path P3 (labels 1..3)";
    metrics_all(A.H, A.M);
    metrics_all(B.H, B.M);
    describe_side(d, "H1", A);
    describe_side(d, "H2", B);
    report_join(d, A, B, true);
    std::printf("\n--- broom: path v0..v10 with 20 leaves on v0 (two copies) ---\n");
    std::vector<Edge> leaves;
    for (u32 i = 0; i < 20; ++i) leaves.push_back({0, 11 + i, 1});
    Side X, Y;
    X.H = Y.H = path_graph(11, &leaves);
    X.glob.resize(31);
    std::iota(X.glob.begin(), X.glob.end(), 0u);
    Y.glob = X.glob;
    X.name = Y.name = "broom (label 1 = v0, 2..11 = v1..v10, 12..31 leaves)";
    metrics_all(X.H, X.M);
    metrics_all(Y.H, Y.M);
    describe_side(d, "H1", X);
    describe_side(d, "H2", Y);
    report_join(d, X, Y, true);
    footer(t);
    return;
  }
  Side A, B;
  if (!pick_pair(c, A, B)) return;
  for (Side* s : {&A, &B})
    if (s->H.n > 20000) {
      if (c.quick) {
        std::printf("skipped in 'all': 1-6 needs every eccentricity of a %u-node component; run q6 alone\n", s->H.n);
        return;
      }
      std::fprintf(stderr, "note: all eccentricities of %u nodes, this can take a while\n", s->H.n);
    }
  compute_side(c, A, true);
  compute_side(c, B, true);
  describe_side(c, "H1", A);
  describe_side(c, "H2", B);
  report_join(c, A, B, true);
  footer(t);
}

// ---------------------------------------------------------------- 1-5
void q5(Ctx& c) {
  header("1-5  Centre and median");
  Timer t;
  const Graph& G = c.graph();
  const Components& C = c.comps();
  auto mem = C.members();
  std::vector<u32> ids;
  if (c.comp >= 0) ids.push_back(C.comp[label_to_vertex(c, c.comp, G.n)]);
  else
    for (u32 id : C.by_size())
      if (C.size[id] >= 2 && ids.size() < c.top) ids.push_back(id);
  if (ids.empty()) ids.push_back(C.by_size()[0]);
  std::printf("graph: n=%u m=%llu %s, %u component(s)%s\n", G.n, (unsigned long long)G.edges(),
              G.weighted ? "weighted" : "unweighted", C.count,
              C.count > 1 ? " - centre/median are reported per component" : "");
  std::string path;
  FILE* f = c.open_out("centre_median.txt", &path);
  for (u32 id : ids) {
    Graph H = induced(G, mem[id]);
    bool all = c.all_ecc || H.n <= c.small;
    CompMetrics M = compute_metrics(H, all, c.diam || all, c.budget);
    auto L = [&](u32 v) { return c.lab(mem[id][v]); };
    std::printf("\ncomponent of node %s: n=%u m=%llu\n", L(0).c_str(), M.n, (unsigned long long)M.m);
    std::printf("  (a) CENTRE : node %s  ecc = radius = %s", L(M.center).c_str(), fmt_dist(M.radius).c_str());
    if (M.have_diam) std::printf("   (diameter %s)", fmt_dist(M.diameter).c_str());
    std::printf("\n  (b) MEDIAN : node %s  sum of distances = %s\n", L(M.median).c_str(), fmt_dist(M.median_S).c_str());
    std::fprintf(f, "component of node %s n=%u\ncentre %s radius %s\nmedian %s S %s\n", L(0).c_str(), M.n,
                 L(M.center).c_str(), fmt_dist(M.radius).c_str(), L(M.median).c_str(), fmt_dist(M.median_S).c_str());
    if (M.have_all) {
      std::vector<u32> cs, ms;
      for (u32 v = 0; v < M.n; ++v) {
        if (M.ecc[v] == M.radius) cs.push_back(v);
        if (M.S[v] == M.median_S) ms.push_back(v);
      }
      std::printf("  all centres (%zu): %s\n  all medians (%zu): %s\n  Wiener index: %llu\n", cs.size(),
                  join_labels(c, cs, 20, &mem[id]).c_str(), ms.size(), join_labels(c, ms, 20, &mem[id]).c_str(),
                  (unsigned long long)M.wiener);
      std::fprintf(f, "all centres: %s\nall medians: %s\n", join_labels(c, cs, ~size_t(0), &mem[id]).c_str(),
                   join_labels(c, ms, ~size_t(0), &mem[id]).c_str());
    }
    std::printf("  method: %s; %llu single-source runs; %.3f s\n", M.method.c_str(), (unsigned long long)M.sssp_runs,
                M.secs);
  }
  std::fclose(f);
  if (C.count > ids.size()) std::printf("\n(%zu other components not shown; --comp LABEL selects one)\n", C.count - ids.size());
  footer(t);
}

// ---------------------------------------------------------------- 1-7(a)
void q7a(Ctx& c) {
  header("1-7(a)  Critical node: max increase of c(G - v) - c(G)");
  Timer t;
  const Graph& G = c.graph();
  const Components& C = c.comps();
  std::vector<int> d = articulation_delta(G);
  int best = *std::max_element(d.begin(), d.end());
  std::vector<u32> arg, art;
  for (u32 v = 0; v < G.n; ++v) {
    if (d[v] == best) arg.push_back(v);
    if (d[v] > 0) art.push_back(v);
  }
  std::sort(art.begin(), art.end(), [&](u32 a, u32 b) { return d[a] != d[b] ? d[a] > d[b] : a < b; });
  std::printf("c(G) = %u, articulation points = %zu\n", C.count, art.size());
  std::printf("ANSWER: max increase = %d  (c(G - v) = %lld) for node(s): %s\n", best, (long long)C.count + best,
              join_labels(c, arg, 30).c_str());
  if (best == 0) std::printf("        no single node splits a component (no articulation point)\n");
  for (size_t i = 0; i < art.size() && i < c.top; ++i)
    std::printf("  #%zu node %s : +%d components\n", i + 1, c.lab(art[i]).c_str(), d[art[i]]);
  std::string path;
  FILE* f = c.open_out("articulation.txt", &path);
  std::fprintf(f, "# node  c(G-v)-c(G)   (articulation points, largest first)\n");
  for (u32 v : art) std::fprintf(f, "%s %d\n", c.lab(v).c_str(), d[v]);
  std::fclose(f);
  std::printf("list: %s\nmethod: iterative Tarjan DFS (low-link), O(n + m) time, O(n) memory\n", path.c_str());
  footer(t);
}

// ---------------------------------------------------------------- 1-7(b)
void q7b(Ctx& c) {
  header("1-7(b)  Critical node: max increase of message hops");
  Timer t;
  const Graph& G = c.graph();
  const Components& C = c.comps();
  auto msgs = load_messages(c.msgs, G.n, c.lo.base);
  auto act = routable(msgs, C.comp);
  size_t nact = std::count(act.begin(), act.end(), 1);
  CritResult R = critical_by_messages(G, msgs, C.comp);
  std::vector<u32> vs;
  for (u32 v = 0; v < G.n; ++v)
    if (R.cut[v] || R.inc[v]) vs.push_back(v);
  std::printf("messages: %zu, routed (valid, s != t, same component): %zu\n", msgs.size(), nact);
  std::printf("convention: messages whose own endpoint is v are ignored; a message that G - v disconnects\n"
              "            is counted in 'cut' (infinite increase), the finite increases are summed in 'extra'.\n");
  auto lex = vs;
  std::sort(lex.begin(), lex.end(), [&](u32 a, u32 b) {
    return R.cut[a] != R.cut[b] ? R.cut[a] > R.cut[b] : R.inc[a] != R.inc[b] ? R.inc[a] > R.inc[b] : a < b;
  });
  auto fin = vs;
  std::sort(fin.begin(), fin.end(), [&](u32 a, u32 b) { return R.inc[a] != R.inc[b] ? R.inc[a] > R.inc[b] : a < b; });
  if (vs.empty()) {
    std::printf("ANSWER: removing any single node changes no message distance (every v: increase 0)\n");
  } else {
    u32 b = lex[0];
    std::printf("ANSWER (cut first, then extra): node %s  cut=%llu extra=%llu %s\n", c.lab(b).c_str(),
                (unsigned long long)R.cut[b], (unsigned long long)R.inc[b], G.weighted ? "(weight units)" : "hops");
    std::printf("ANSWER (finite extra only)    : node %s  extra=%llu (cut=%llu)\n", c.lab(fin[0]).c_str(),
                (unsigned long long)R.inc[fin[0]], (unsigned long long)R.cut[fin[0]]);
    std::printf("  rank  node        cut      extra\n");
    for (size_t i = 0; i < lex.size() && i < c.top; ++i)
      std::printf("  %4zu  %-10s %5llu %10llu\n", i + 1, c.lab(lex[i]).c_str(), (unsigned long long)R.cut[lex[i]],
                  (unsigned long long)R.inc[lex[i]]);
  }
  std::string path;
  FILE* f = c.open_out("critical_by_messages.txt", &path);
  std::fprintf(f, "# node cut extra   (nodes with any effect, cut first)\n");
  for (u32 v : lex) std::fprintf(f, "%s %llu %llu\n", c.lab(v).c_str(), (unsigned long long)R.cut[v], (unsigned long long)R.inc[v]);
  std::fclose(f);
  std::printf("list: %s\n", path.c_str());
  std::printf("method: roots by %s; dominator tree of each root's shortest-path DAG gives the only\n"
              "        candidates; one search in G - v per (root, candidate): %llu searches, %llu candidates\n",
              R.strategy.c_str(), (unsigned long long)R.searches, (unsigned long long)R.candidates);
  footer(t);
}

// ---------------------------------------------------------------- 1-8
void q8(Ctx& c) {
  header("1-8  A shortest path for every message");
  Timer t;
  const Graph& G = c.graph();
  const Components& C = c.comps();
  auto msgs = load_messages(c.msgs, G.n, c.lo.base);
  PathResult P = shortest_paths(G, msgs, C.comp, true);
  std::string path;
  FILE* f = c.open_out("paths.txt", &path);
  std::fprintf(f, "# s t distance hops : path (node labels)\n");
  u64 L = 0, hops = 0, unreach = 0, invalid = 0;
  for (size_t i = 0; i < msgs.size(); ++i) {
    const Msg& m = msgs[i];
    if (!m.valid) { ++invalid; std::fprintf(f, "# invalid labels\n"); continue; }
    std::fprintf(f, "%s %s ", c.lab(m.s).c_str(), c.lab(m.t).c_str());
    if (P.dist[i] >= INF) { ++unreach; std::fprintf(f, "INF : unreachable\n"); continue; }
    const auto& p = P.path[i];
    L += P.dist[i];
    hops += p.size() - 1;
    std::fprintf(f, "%llu %zu :", (unsigned long long)P.dist[i], p.size() - 1);
    for (u32 v : p) std::fprintf(f, " %s", c.lab(v).c_str());
    std::fprintf(f, "\n");
  }
  std::fclose(f);
  for (size_t i = 0, shown = 0; i < msgs.size() && shown < c.top; ++i) {
    if (!msgs[i].valid || P.dist[i] >= INF) continue;
    ++shown;
    std::printf("  %s -> %s  d=%llu : %s\n", c.lab(msgs[i].s).c_str(), c.lab(msgs[i].t).c_str(),
                (unsigned long long)P.dist[i], join_labels(c, P.path[i], 20).c_str());
  }
  std::printf("messages %zu: routed %zu, unreachable %llu, invalid %llu; total length %llu, total hops %llu\n",
              msgs.size(), msgs.size() - unreach - invalid, (unsigned long long)unreach, (unsigned long long)invalid,
              (unsigned long long)L, (unsigned long long)hops);
  std::printf("all paths: %s\n", path.c_str());
  if (P.strategy.rfind("bidirectional", 0) == 0)
    std::printf("method: %s with parent arrays: %llu searches\n", P.strategy.c_str(), (unsigned long long)P.searches);
  else
    std::printf("method: roots by %s; %s from each root with parent array and early stop: %llu searches\n",
                P.strategy.c_str(), G.weighted ? "Dijkstra (Dial buckets)" : "BFS", (unsigned long long)P.searches);
  if (c.verify) {
    u64 bad = 0;
    for (size_t i = 0; i < msgs.size(); ++i) {
      if (P.dist[i] >= INF || P.path[i].empty()) continue;
      const auto& p = P.path[i];
      u64 len = 0;
      bool ok = p.front() == msgs[i].s && p.back() == msgs[i].t;
      for (size_t j = 0; ok && j + 1 < p.size(); ++j) {
        u32 w;
        ok = G.has_edge(p[j], p[j + 1], &w);
        len += w;
      }
      if (!ok || len != P.dist[i]) ++bad;
    }
    u64 s2;
    size_t wb;
    auto ref = distances_by(G, msgs, C.comp, DistMethod::PerMessage, &s2, &wb);
    for (size_t i = 0; i < msgs.size(); ++i)
      if (ref[i] != P.dist[i]) ++bad;
    std::printf("[verify] every path walks real edges, has the reported length, and matches an independent\n"
                "         per-message search: %s (%llu problems)\n", bad ? "FAILED" : "OK", (unsigned long long)bad);
  }
  footer(t);
}

// ---------------------------------------------------------------- 1-9
void q9(Ctx& c) {
  header("1-9  Comparing shortest-path algorithms for the message list");
  const Graph& G = c.graph();
  const Components& C = c.comps();
  auto msgs = load_messages(c.msgs, G.n, c.lo.base);
  unsigned saved = g_threads;
  if (c.serial) g_threads = 1;
  std::printf("graph n=%u m=%llu %s; %zu messages; %u thread(s) for every method%s\n", G.n,
              (unsigned long long)G.edges(), G.weighted ? "weighted" : "unweighted", msgs.size(), g_threads,
              c.serial ? "" : " (--serial: one thread)");
  Assignment A = assign_roots(msgs, routable(msgs, C.comp));
  std::printf("distinct sources %zu, distinct targets %zu, greedy vertex cover %zu\n", A.sources, A.targets, A.cover);
  std::printf("\n  %-36s %10s %10s %12s  %s\n", "method", "time ms", "searches", "work MB", "result");
  std::vector<u64> ref;
  std::vector<DistMethod> ms;
  if (G.weighted) ms = {DistMethod::CoverPruned, DistMethod::Cover, DistMethod::PerSource, DistMethod::PerMessage};
  else ms = {DistMethod::MSBFS, DistMethod::Cover, DistMethod::PerSource, DistMethod::PerMessage, DistMethod::BiBFS};
  if (G.n <= c.fw_limit) ms.push_back(DistMethod::Floyd);
  double ref_ms = 0;
  for (DistMethod m : ms) {
    // in `all`, skip searches over the full weighted graph when they would take very long
    if (c.quick && G.weighted && m != DistMethod::CoverPruned && m != DistMethod::Floyd) {
      double roots = m == DistMethod::Cover ? A.cover : m == DistMethod::PerSource ? A.sources : double(msgs.size());
      double est = double(G.arcs()) * roots / g_threads / 2e8;
      if (est > 20) {
        std::printf("  %-36s %10s %10.0f %12s  skipped in 'all' (~%.0f s estimated; run q9 alone)\n", method_name(m),
                    "-", roots, "-", est);
        continue;
      }
    }
    Timer t;
    u64 searches = 0;
    size_t bytes = 0;
    auto d = distances_by(G, msgs, C.comp, m, &searches, &bytes);
    double ms_ = t.ms();
    std::string res = "reference";
    if (ref.empty()) { ref = d; ref_ms = ms_; }
    else {
      char b[64];
      std::snprintf(b, sizeof b, "%s, %.1fx reference time", d == ref ? "same distances" : "MISMATCH", ms_ / std::max(ref_ms, 1e-3));
      res = b;
    }
    std::printf("  %-36s %10.2f %10llu %12.2f  %s\n", method_name(m), ms_, (unsigned long long)searches,
                bytes / 1048576.0, res.c_str());
  }
  if (G.n > c.fw_limit) std::printf("  %-36s  skipped (n > %u, O(n^3) time, O(n^2) memory)\n", method_name(DistMethod::Floyd), c.fw_limit);
  if (G.weighted) std::printf("  (bidirectional BFS and bit-parallel BFS apply to unweighted graphs only)\n");
  g_threads = saved;
  std::printf("\ntheory: per-root search O(|roots| (n+m)) time, O(n+m) memory; Floyd-Warshall O(n^3) time, O(n^2)\n"
              "memory; bidirectional BFS O(k n^{1/2+eps}) expected on random graphs; Savitch O(log^2 n) bits.\n");
}

// ---------------------------------------------------------------- info
void info_cmd(Ctx& c) {
  header("graph information");
  Timer t;
  const Graph& G = c.graph();
  const Components& C = c.comps();
  u32 dmin = NONE, dmax = 0;
  for (u32 v = 0; v < G.n; ++v) { dmin = std::min(dmin, G.deg(v)); dmax = std::max(dmax, G.deg(v)); }
  std::printf("%s\n", c.info().describe().c_str());
  std::printf("n=%u m=%llu degree min/avg/max = %u / %.2f / %u, components %u (largest %u)\n", G.n,
              (unsigned long long)G.edges(), dmin, G.n ? 2.0 * G.edges() / G.n : 0.0, dmax, C.count,
              C.count ? C.size[C.by_size()[0]] : 0);
  footer(t);
}

// ---------------------------------------------------------------- small-memory demos
// Savitch (O(log^2 n) bits) and random walk (O(log n) bits) on the first --top
// messages, checked against BFS. Hop distances (arrangement 1).
void logspace_cmd(Ctx& c) {
  header("small-memory algorithms: Savitch and random walk (vs BFS)");
  Timer t;
  Graph H = c.graph();
  if (H.weighted) {
    std::printf("graph is weighted: using hop distances (arrangement 1)\n");
    H.weighted = false;
    H.wt.clear();
    H.maxw = 1;
  }
  auto msgs = load_messages(c.msgs, H.n, c.lo.base);
  size_t k = std::min<size_t>(c.top, msgs.size());
  u64 m = H.edges();
  double nm = 4.0 * double(m) * double(std::max<u32>(1, H.n - 1)) * 10;  // 10 chunks of 4m(n-1): miss <= 2^-10
  u64 walk_max = u64(std::min(nm, 2e8));
  std::printf("n=%u m=%llu, %zu messages; Savitch budget %llu calls; walk limit %llu steps%s\n", H.n,
              (unsigned long long)m, k, (unsigned long long)c.savitch_calls, (unsigned long long)walk_max,
              walk_max < nm ? " (capped)" : "");
  std::printf("BFS state: %.1f KB (dist array + queue)\n\n", (H.n * 12.0) / 1024);
  std::printf("  %8s %8s %6s | %8s %12s %6s %9s | %8s %12s %6s\n", "src", "dst", "BFS", "Savitch", "calls",
              "depth", "bits", "walk", "steps", "bits");
  SSSP sp(H);
  u64 bad = 0;
  for (size_t i = 0; i < k; ++i) {
    const Msg& q = msgs[i];
    if (!q.valid) continue;
    sp.run(q.s, NONE, &q.t, 1);
    u64 d = sp.dist[q.t];
    Timer ts;
    SavitchResult S = savitch_distance(H, q.s, q.t, c.savitch_calls);
    WalkResult W = random_walk_connect(H, q.s, q.t, walk_max, 12345 + i);
    std::string sd = S.aborted ? "budget" : fmt_dist(S.dist);
    if (!S.aborted && S.dist != d) ++bad;
    if (W.reached && d == INF) ++bad;  // a walk can only find real connections
    std::printf("  %8s %8s %6s | %8s %12llu %6u %9llu | %8s %12llu %6llu\n", c.lab(q.s).c_str(), c.lab(q.t).c_str(),
                fmt_dist(d).c_str(), sd.c_str(), (unsigned long long)S.calls, S.max_depth,
                (unsigned long long)S.state_bits, W.reached ? "linked" : (d == INF ? "no (ok)" : "no (miss)"),
                (unsigned long long)W.steps, (unsigned long long)W.state_bits);
  }
  std::printf("\n%s\n", bad ? "MISMATCH with BFS!" : "every finished Savitch run equals BFS; every walk answer is consistent");
  std::printf("Savitch: time n^{O(log n)} - finishes only on tiny graphs or when a path is found early;\n"
              "         unreachable pairs exhaust the budget. Memory = recursion depth * 4 * log n bits.\n"
              "random walk: one-sided error - 'linked' is always right, 'no' is wrong with probability <= 2^-10\n"
              "(within the uncapped limit); memory = current vertex + step counter.\n");
  footer(t);
}
