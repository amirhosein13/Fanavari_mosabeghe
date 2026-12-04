// main.cpp - command line front end, test-graph generator and self test.
#include <cmath>
#include <cstring>
#include <unistd.h>
#include <random>

#include "logspace.hpp"
#include "neartree.hpp"
#include "questions.hpp"

unsigned g_threads = std::max(1u, std::thread::hardware_concurrency());

namespace {

void usage() {
  std::printf(
      "graphchamp - solver for the ITRC network-connectivity challenge, arrangement 1 (and 2)\n\n"
      "usage: graphchamp COMMAND [options]\n\n"
      "commands:\n"
      "  q1   1-1 is G connected?                 q2   1-2 components and their nodes\n"
      "  q3   1-3 best edge joining 2 components  q4   1-4 remove failed messages\n"
      "  q5   1-5 centre and median               q6   1-6 must the centres be linked?\n"
      "  q7a  1-7(a) node raising c(G) most       q7b  1-7(b) node raising message hops most\n"
      "  q7   both parts of 1-7                   q8   1-8 shortest path of every message\n"
      "  q9   1-9 benchmark of shortest-path algorithms\n"
      "  all  every question in turn              info graph statistics\n"
      "  gen  write a random test graph           selftest  compare all algorithms with brute force\n"
      "  logspace  Savitch + random-walk small-memory demos on the first --top messages, vs BFS\n\n"
      "options:\n"
      "  -a FILE        adjacency matrix (default adjacents.txt), upper-triangular or full\n"
      "  -m FILE        message list (default msglist.txt)\n"
      "  -o DIR         directory for long outputs (default results)\n"
      "  --edges        -a is an edge list 'u v [w]' instead of a matrix\n"
      "  --hops         ignore weights: unweighted graph (arrangement 1)\n"
      "  --weighted     use weights as costs (arrangement 2); default: weighted iff some value > 1\n"
      "  --base N       label of the first node (LOW in graphconf.h, default 1)\n"
      "  -t N           threads (default: all cores)\n"
      "  --adj2 FILE    1-3/1-6: second graph, H2 = its largest component\n"
      "  --comp1 L --comp2 L   1-3/1-6: components containing node labels L\n"
      "  --comp L       1-5: only the component of node L\n"
      "  --bridge-w W   1-3/1-6: weight of the new edge (default 1)\n"
      "  --all-ecc      compute every eccentricity/transmission exactly\n"
      "  --wiener       1-3: also compute Wiener indices (needs all distances)\n"
      "  --diam         1-5: also report the diameter\n"
      "  --small N      components up to N nodes get all-pairs metrics (default 3000)\n"
      "  --verify       cross-check answers by brute force where feasible\n"
      "  --demo         1-6: run the counter-examples (P11 + P3, broom)\n"
      "  --serial       1-9: run every method on one thread\n"
      "  --top K        rows to print in rankings (default 10)\n"
      "  --method M     centre/median engine: auto (default), neartree, bounding, all\n"
      "  --savitch-calls N  logspace: Savitch call budget per message (default 5e7)\n\n"
      "gen options: --n N --p P | --deg D  [--maxw W] [--format tri|full|edges] [--k MSGS] [--seed S]\n"
      "             [--blocks B] (B separate random blocks) [--tree-extra F] (random tree + F edges)\n"
      "             writes -a FILE and -m FILE\n");
}

// ------------------------------------------------------------------ gen
struct GenOpt {
  u64 n = 100;
  double p = -1, deg = -1;
  u32 maxw = 1, blocks = 1;
  std::string format = "tri";
  u64 k = 1000, seed = 1;
  long tree_extra = -1;  // >= 0: random tree plus this many extra edges
};

void gen(const Ctx& c, const GenOpt& o) {
  std::mt19937_64 rng(o.seed);
  const u64 n = o.n;
  double p = o.p >= 0 ? o.p : (o.deg >= 0 ? o.deg / double(std::max<u64>(1, n - 1)) : 0.5);
  std::vector<u32> block(n);
  for (u64 i = 0; i < n; ++i) block[i] = u32(i * o.blocks / n);
  std::uniform_int_distribution<u32> W(1, std::max(1u, o.maxw));
  std::vector<Edge> e;
  if (o.tree_extra >= 0) {  // random recursive tree plus F random extra edges
    p = 0;
    std::uniform_int_distribution<u64> V(0, n - 1);
    for (u64 i = 1; i < n; ++i) e.push_back({u32(std::uniform_int_distribution<u64>(0, i - 1)(rng)), u32(i), W(rng)});
    for (long k = 0; k < o.tree_extra; ++k) {
      u32 a = u32(V(rng)), b = u32(V(rng));
      if (a != b) e.push_back({std::min(a, b), std::max(a, b), W(rng)});
    }
  }
  // geometric skipping: O(n + m) even for sparse graphs
  if (p > 0) {
    std::uniform_real_distribution<double> U(0, 1);
    double lq = std::log1p(-std::min(p, 0.999999999));
    for (u64 i = 0; i < n; ++i) {
      u64 j = i;
      for (;;) {
        u64 skip = p >= 0.999999999 ? 0 : u64(std::floor(std::log(1 - U(rng)) / lq));
        j += skip + 1;
        if (j >= n) break;
        if (block[i] == block[j]) e.push_back({u32(i), u32(j), W(rng)});
      }
    }
  }
  FILE* f = std::fopen(c.lo.path.c_str(), "w");
  if (!f) die("cannot write %s", c.lo.path.c_str());
  if (o.format == "edges") {
    for (auto& x : e)
      if (o.maxw > 1) std::fprintf(f, "%llu %llu %u\n", (unsigned long long)x.u + c.lo.base, (unsigned long long)x.v + c.lo.base, x.w);
      else std::fprintf(f, "%llu %llu\n", (unsigned long long)x.u + c.lo.base, (unsigned long long)x.v + c.lo.base);
    // make sure the last node exists
    std::fprintf(f, "# n = %llu\n", (unsigned long long)n);
  } else {
    if (n > 20000) die("matrix format needs n^2 cells; use --format edges for n > 20000");
    std::vector<u32> row(n);
    size_t ei = 0;
    std::sort(e.begin(), e.end(), [](const Edge& a, const Edge& b) { return a.u != b.u ? a.u < b.u : a.v < b.v; });
    std::vector<std::vector<std::pair<u32, u32>>> lower;
    if (o.format == "full") {
      lower.resize(n);
      for (auto& x : e) lower[x.v].push_back({x.u, x.w});
    }
    for (u64 i = 0; i < n; ++i) {
      std::fill(row.begin(), row.end(), 0);
      while (ei < e.size() && e[ei].u == i) { row[e[ei].v] = e[ei].w; ++ei; }
      if (o.format == "full") {
        for (auto& [j, w] : lower[i]) row[j] = w;
        for (u64 j = 0; j < n; ++j) std::fprintf(f, "%3u ", j == i ? 0 : row[j]);
      } else {
        for (u64 j = 0; j < n; ++j) {
          if (j < i) std::fprintf(f, "%3s ", " ");
          else if (j == i) std::fprintf(f, "%3s ", "X");
          else std::fprintf(f, "%3u ", row[j]);
        }
      }
      std::fprintf(f, "\n");
    }
  }
  std::fclose(f);
  FILE* m = std::fopen(c.msgs.c_str(), "w");
  if (!m) die("cannot write %s", c.msgs.c_str());
  std::uniform_int_distribution<u64> V(0, n - 1);
  for (u64 i = 0; i < o.k; ++i)
    std::fprintf(m, "%3llu %3llu\n", (unsigned long long)(V(rng) + c.lo.base), (unsigned long long)(V(rng) + c.lo.base));
  std::fclose(m);
  std::printf("wrote %s (n=%llu, m=%zu, format %s) and %s (%llu messages)\n", c.lo.path.c_str(),
              (unsigned long long)n, e.size(), o.format.c_str(), c.msgs.c_str(), (unsigned long long)o.k);
}

// ------------------------------------------------------------------ selftest
int failures = 0;
void check(bool ok, const char* what, u64 seed) {
  if (!ok) { ++failures; std::printf("  FAIL: %s (seed %llu)\n", what, (unsigned long long)seed); }
}

std::vector<std::vector<u64>> floyd(const Graph& g, u32 banned = NONE) {
  const u32 n = g.n;
  std::vector<std::vector<u64>> D(n, std::vector<u64>(n, INF));
  for (u32 v = 0; v < n; ++v) {
    if (v == banned) continue;
    D[v][v] = 0;
    for (u64 i = g.off[v]; i < g.off[v + 1]; ++i)
      if (g.adj[i] != banned) D[v][g.adj[i]] = std::min<u64>(D[v][g.adj[i]], g.w(i));
  }
  for (u32 k = 0; k < n; ++k)
    for (u32 i = 0; i < n; ++i)
      if (D[i][k] < INF)
        for (u32 j = 0; j < n; ++j)
          if (D[k][j] < INF) D[i][j] = std::min(D[i][j], D[i][k] + D[k][j]);
  return D;
}

u32 count_comps(const std::vector<std::vector<u64>>& D, u32 banned) {
  u32 n = u32(D.size()), c = 0;
  std::vector<char> seen(n, 0);
  for (u32 v = 0; v < n; ++v) {
    if (v == banned || seen[v]) continue;
    ++c;
    for (u32 w = 0; w < n; ++w)
      if (D[v][w] < INF) seen[w] = 1;
  }
  return c;
}

Graph random_graph(std::mt19937_64& rng, u32 n, double p, u32 maxw, std::vector<Edge>* out = nullptr) {
  std::uniform_real_distribution<double> U(0, 1);
  std::uniform_int_distribution<u32> W(1, maxw);
  std::vector<Edge> e;
  for (u32 i = 0; i < n; ++i)
    for (u32 j = i + 1; j < n; ++j)
      if (U(rng) < p) e.push_back({i, j, W(rng)});
  if (out) *out = e;
  return build_graph(n, e, maxw > 1);
}

bool same_graph(const Graph& a, const Graph& b) {
  return a.n == b.n && a.off == b.off && a.adj == b.adj && a.weighted == b.weighted && (!a.weighted || a.wt == b.wt);
}

void selftest(int rounds) {
  std::printf("selftest: %d random graphs, every fast algorithm against Floyd-Warshall brute force\n", rounds);
  Timer t;
  for (int r = 0; r < rounds; ++r) {
    u64 seed = 1000 + r;
    std::mt19937_64 rng(seed);
    u32 n = 1 + rng() % 40;
    double p = std::vector<double>{0.03, 0.06, 0.1, 0.2, 0.5, 0.9}[rng() % 6];
    u32 maxw = (rng() % 2) ? 1 : 1 + rng() % 9;
    std::vector<Edge> edges;
    Graph g = random_graph(rng, n, p, maxw, &edges);
    auto D = floyd(g);

    // parser round trip: upper-triangular and full matrix files
    for (int fmt = 0; fmt < 3; ++fmt) {
      std::string path = "/tmp/graphchamp_selftest_" + std::to_string(getpid()) + ".txt";
      FILE* f = std::fopen(path.c_str(), "w");
      std::vector<std::vector<u32>> M(n, std::vector<u32>(n, 0));
      for (auto& e : edges) M[e.u][e.v] = M[e.v][e.u] = e.w;
      for (u32 i = 0; i < n; ++i) {
        for (u32 j = 0; j < n; ++j) {
          if (fmt == 0) {
            if (j < i) std::fprintf(f, "%3s ", " ");
            else if (j == i) std::fprintf(f, "%3s ", "X");
            else std::fprintf(f, "%3u ", M[i][j]);
          } else if (fmt == 1) {
            std::fprintf(f, "%3u ", j == i ? 7 : M[i][j]);
          }
        }
        if (fmt == 2) {
          for (u32 j = i + 1; j < n; ++j)
            if (M[i][j]) std::fprintf(f, "%u %u %u\n", i + 1, j + 1, M[i][j]);
        } else {
          std::fprintf(f, "\n");
        }
      }
      std::fclose(f);
      LoadOptions lo;
      lo.path = path;
      lo.edgelist = fmt == 2;
      lo.n_hint = n;
      lo.wmode = maxw > 1 ? WeightMode::Weighted : WeightMode::Hops;
      LoadInfo li;
      Graph h = load_graph(lo, li);
      check(same_graph(g, h), "matrix/edge-list parser round trip", seed);
      check(!li.asymmetric, "symmetric matrix reported asymmetric", seed);
      LoadInfo li2;
      Components cs = components_stream(lo, li2);
      Components cb = components_bfs(g);
      check(cs.count == cb.count && cs.comp == cb.comp, "streaming union-find components", seed);
      std::remove(path.c_str());
    }

    Components C = components_bfs(g);
    check(C.count == count_comps(D, NONE), "BFS components", seed);
    {
      u64 rem;
      Graph gp = prune_heavy(g, 1 + rng() % 4, &rem);
      check(floyd(gp) == D, "heavy-edge pruning keeps all distances", seed);
    }

    // per component metrics
    auto mem = C.members();
    for (u32 id = 0; id < C.count; ++id) {
      Graph H = induced(g, mem[id]);
      auto DH = floyd(H);
      u64 r = INF, dm = 0, bs = INF;
      std::vector<u64> e(H.n, 0), s(H.n, 0);
      for (u32 v = 0; v < H.n; ++v) {
        for (u32 w = 0; w < H.n; ++w) { e[v] = std::max(e[v], DH[v][w]); s[v] += DH[v][w]; }
        r = std::min(r, e[v]); dm = std::max(dm, e[v]); bs = std::min(bs, s[v]);
      }
      CompMetrics A;
      metrics_all(H, A);
      check(A.ecc == e && A.S == s, "all eccentricities / transmissions (bit-parallel BFS / Dijkstra)", seed);
      for (u32 budget : {0u, 2u, 1000u}) {
        CompMetrics B;
        metrics_bounding(H, true, true, B, budget);
        check(B.radius == r && B.diameter == dm && e[B.center] == r, "Takes-Kosters radius/diameter/centre", seed);
        CompMetrics Bc;
        metrics_bounding(H, true, false, Bc, budget);
        check(Bc.radius == r && e[Bc.center] == r, "Takes-Kosters centre only", seed);
      }
      CompMetrics Md;
      metrics_median(H, Md);
      check(Md.median_S == bs && s[Md.median] == bs, "pruned median", seed);
    }

    // near-tree algorithm on every component and on a random near-tree graph
    {
      auto nt_check = [&](const Graph& H) {
        std::vector<u64> e, s;
        neartree_all(H, e, s);
        CompMetrics A;
        metrics_all(H, A);
        check(e == A.ecc && s == A.S, "near-tree algorithm (all ecc and transmissions)", seed);
      };
      if (!g.weighted)
        for (u32 id = 0; id < C.count; ++id) nt_check(induced(g, mem[id]));
      u32 nn = 1 + rng() % 60, extra = rng() % 6;
      std::vector<Edge> te;
      for (u32 i = 1; i < nn; ++i) te.push_back({u32(rng() % i), i, 1});
      if (rng() % 4 == 0 && nn >= 3) te.push_back({0, nn - 1, 1});  // long cycle
      for (u32 k = 0; k < extra; ++k) {
        u32 a = rng() % nn, b = rng() % nn;
        if (a != b) te.push_back({a, b, 1});
      }
      nt_check(build_graph(nn, te, false));
      if (nn >= 3) {  // pure cycle with pendant paths
        std::vector<Edge> ce;
        u32 cl = 3 + rng() % (nn - 2 > 0 ? nn - 2 : 1);
        cl = std::min(cl, nn);
        for (u32 i = 0; i < cl; ++i) ce.push_back({i, (i + 1) % cl, 1});
        for (u32 i = cl; i < nn; ++i) ce.push_back({u32(rng() % i), i, 1});
        nt_check(build_graph(nn, ce, false));
      }
    }

    // 1-3 formulas against brute force on two components of different graphs
    {
      u32 n2 = 1 + rng() % 9;
      Graph g2 = random_graph(rng, n2, 0.5, maxw);
      Components C2 = components_bfs(g2);
      Graph H1 = induced(g, mem[C.by_size()[0]]);
      Graph H2 = induced(g2, C2.members()[C2.by_size()[0]]);
      if (u64(H1.n) * H2.n <= 120) {
        u32 w = maxw > 1 ? 1 + rng() % 5 : 1;
        CompMetrics A, B;
        metrics_all(H1, A);
        metrics_all(H2, B);
        u64 Dstar = std::max({A.diameter, B.diameter, A.radius + w + B.radius});
        u64 Wstar = A.wiener + B.wiener + u64(H2.n) * A.median_S + u64(H1.n) * B.median_S + u64(H1.n) * H2.n * w;
        // brute force
        u64 bD = INF, bW = INF, cnt = 0;
        std::vector<Edge> base;
        for (u32 v = 0; v < H1.n; ++v)
          for (u64 i = H1.off[v]; i < H1.off[v + 1]; ++i)
            if (v < H1.adj[i]) base.push_back({v, H1.adj[i], H1.w(i)});
        for (u32 v = 0; v < H2.n; ++v)
          for (u64 i = H2.off[v]; i < H2.off[v + 1]; ++i)
            if (v < H2.adj[i]) base.push_back({H1.n + v, H1.n + H2.adj[i], H2.w(i)});
        u64 formula_cnt = 0;
        for (u32 u = 0; u < H1.n; ++u)
          for (u32 v = 0; v < H2.n; ++v) {
            auto e = base;
            e.push_back({u, H1.n + v, w});
            Graph J = build_graph(H1.n + H2.n, e, true);
            auto DJ = floyd(J);
            u64 dd = 0, ww = 0;
            for (auto& row : DJ)
              for (u64 x : row) { dd = std::max(dd, x); ww += x; }
            ww /= 2;
            if (dd < bD) { bD = dd; cnt = 0; }
            if (dd == bD) ++cnt;
            bW = std::min(bW, ww);
            formula_cnt += std::max({A.diameter, B.diameter, A.ecc[u] + w + B.ecc[v]}) == Dstar;
          }
        check(bD == Dstar, "1-3(a) diameter formula", seed);
        check(bW == Wstar, "1-3(b) Wiener formula", seed);
        check(cnt == formula_cnt, "1-6 optimal pair characterisation", seed);
      }
    }

    // 1-7(a)
    {
      auto d = articulation_delta(g);
      u32 c0 = C.count;
      for (u32 v = 0; v < n; ++v) {
        auto Dv = floyd(g, v);
        check(int(count_comps(Dv, v)) - int(c0) == d[v], "articulation delta", seed);
      }
    }

    // messages
    std::vector<Msg> msgs;
    u32 k = 1 + rng() % 60;
    for (u32 i = 0; i < k; ++i) {
      Msg m;
      m.s = rng() % n;
      m.t = (rng() % 4 == 0) ? m.s : rng() % n;
      m.valid = true;
      if (rng() % 3 == 0 && !msgs.empty()) m = msgs[rng() % msgs.size()];  // repeats / shared sources
      msgs.push_back(m);
    }

    // 1-7(b)
    {
      CritResult R = critical_by_messages(g, msgs, C.comp);
      for (u32 v = 0; v < n; ++v) {
        auto Dv = floyd(g, v);
        u64 cut = 0, inc = 0;
        for (auto& m : msgs) {
          if (m.s == m.t || m.s == v || m.t == v || D[m.s][m.t] >= INF) continue;
          if (Dv[m.s][m.t] >= INF) ++cut;
          else inc += Dv[m.s][m.t] - D[m.s][m.t];
        }
        check(R.cut[v] == cut && R.inc[v] == inc, "1-7(b) message-hop increase", seed);
      }
    }

    // 1-8 / 1-9
    {
      PathResult P = shortest_paths(g, msgs, C.comp, true);
      for (size_t i = 0; i < msgs.size(); ++i) {
        u64 d = D[msgs[i].s][msgs[i].t];
        check(P.dist[i] == d, "1-8 distance", seed);
        if (d >= INF) continue;
        const auto& p = P.path[i];
        bool ok = !p.empty() && p.front() == msgs[i].s && p.back() == msgs[i].t;
        u64 len = 0;
        for (size_t j = 0; ok && j + 1 < p.size(); ++j) {
          u32 w;
          ok = g.has_edge(p[j], p[j + 1], &w);
          len += w;
        }
        check(ok && len == d, "1-8 path is a real shortest path", seed);
      }
      for (DistMethod m : {DistMethod::PerSource, DistMethod::Cover, DistMethod::PerMessage, DistMethod::BiBFS,
                           DistMethod::MSBFS, DistMethod::Floyd, DistMethod::CoverPruned}) {
        if (g.weighted && (m == DistMethod::BiBFS || m == DistMethod::MSBFS)) continue;
        u64 s;
        size_t b;
        auto d = distances_by(g, msgs, C.comp, m, &s, &b);
        bool ok = true;
        for (size_t i = 0; i < msgs.size(); ++i) ok &= d[i] == D[msgs[i].s][msgs[i].t];
        check(ok, method_name(m), seed);
      }
    }
    // small-memory demos on tiny graphs (hop distances)
    if (n <= 10) {
      Graph h = g;
      h.weighted = false;
      h.wt.clear();
      h.maxw = 1;
      auto Dh = floyd(h);
      for (u32 s = 0; s < n; s += 3)
        for (u32 t2 = 0; t2 < n; t2 += 2) {
          SavitchResult S = savitch_distance(h, s, t2, ~0ULL);
          check(!S.aborted && S.dist == Dh[s][t2], "Savitch distance", seed);
          WalkResult W = random_walk_connect(h, s, t2, 4000000, seed + s * 31 + t2);
          check(W.reached == (Dh[s][t2] != INF), "random-walk connectivity", seed);
        }
    }
  }
  std::printf("selftest: %s (%d failures) in %.2f s\n", failures ? "FAILED" : "all checks passed", failures, t.sec());
}

}  // namespace

int main(int argc, char** argv) {
  if (argc < 2 || !std::strcmp(argv[1], "-h") || !std::strcmp(argv[1], "--help")) { usage(); return argc < 2; }
  std::string cmd = argv[1];
  Ctx c;
  GenOpt go;
  int rounds = 300;
  for (int i = 2; i < argc; ++i) {
    std::string a = argv[i];
    auto val = [&]() -> std::string {
      if (i + 1 >= argc) die("option %s needs a value", a.c_str());
      return argv[++i];
    };
    if (a == "-a") c.lo.path = val();
    else if (a == "-m") c.msgs = val();
    else if (a == "-o") c.out = val();
    else if (a == "--edges") c.lo.edgelist = true;
    else if (a == "--hops") c.lo.wmode = WeightMode::Hops;
    else if (a == "--weighted") c.lo.wmode = WeightMode::Weighted;
    else if (a == "--base") c.lo.base = u32(std::stoul(val()));
    else if (a == "-t") g_threads = std::max(1u, u32(std::stoul(val())));
    else if (a == "--adj2") c.adj2 = val();
    else if (a == "--comp1") c.comp1 = std::stol(val());
    else if (a == "--comp2") c.comp2 = std::stol(val());
    else if (a == "--comp") c.comp = std::stol(val());
    else if (a == "--bridge-w") c.bridge_w = u32(std::stoul(val()));
    else if (a == "--all-ecc") c.all_ecc = true;
    else if (a == "--wiener") c.wiener = true;
    else if (a == "--diam") c.diam = true;
    else if (a == "--small") c.small = u32(std::stoul(val()));
    else if (a == "--verify") c.verify = true;
    else if (a == "--demo") c.demo = true;
    else if (a == "--serial") c.serial = true;
    else if (a == "--top") c.top = u32(std::stoul(val()));
    else if (a == "--budget") c.budget = u32(std::stoul(val()));
    else if (a == "--fw-limit") c.fw_limit = u32(std::stoul(val()));
    else if (a == "--n") go.n = std::stoull(val());
    else if (a == "--p") go.p = std::stod(val());
    else if (a == "--deg") go.deg = std::stod(val());
    else if (a == "--maxw") go.maxw = u32(std::stoul(val()));
    else if (a == "--format") go.format = val();
    else if (a == "--k") go.k = std::stoull(val());
    else if (a == "--seed") go.seed = std::stoull(val());
    else if (a == "--blocks") go.blocks = std::max(1u, u32(std::stoul(val())));
    else if (a == "--savitch-calls") c.savitch_calls = std::stoull(val());
    else if (a == "--rounds") rounds = std::stoi(val());
    else if (a == "--method") {
      g_method = val();
      if (g_method != "auto" && g_method != "neartree" && g_method != "bounding" && g_method != "all")
        die("--method must be auto, neartree, bounding or all");
    }
    else if (a == "--tree-extra") go.tree_extra = std::stol(val());
    else die("unknown option '%s' (see graphchamp --help)", a.c_str());
  }
  if (c.bridge_w == 0) die("--bridge-w must be positive");

  if (cmd == "q1") q1(c);
  else if (cmd == "q2") q2(c);
  else if (cmd == "q3") q3(c);
  else if (cmd == "q4") q4(c);
  else if (cmd == "q5") q5(c);
  else if (cmd == "q6") q6(c);
  else if (cmd == "q7a") q7a(c);
  else if (cmd == "q7b") q7b(c);
  else if (cmd == "q7") { q7a(c); q7b(c); }
  else if (cmd == "q8") q8(c);
  else if (cmd == "q9") q9(c);
  else if (cmd == "info") info_cmd(c);
  else if (cmd == "logspace") logspace_cmd(c);
  else if (cmd == "gen") gen(c, go);
  else if (cmd == "selftest") { g_threads = std::min(g_threads, 4u); selftest(rounds); return failures != 0; }
  else if (cmd == "all") {
    Timer t;
    c.quick = true;
    q1(c); q2(c); q4(c);
    q3(c); q5(c);
    if (c.comps().count >= 2 || !c.adj2.empty()) q6(c);
    q7a(c); q7b(c); q8(c); q9(c);
    std::printf("\nall questions done in %.2f s; long outputs in %s/\n", t.sec(), c.out.c_str());
  } else {
    die("unknown command '%s' (see graphchamp --help)", cmd.c_str());
  }
  return 0;
}
