// graph.cpp - parsing of the generator's files, CSR construction, components.
#include "graph.hpp"

#include <numeric>

namespace {

struct ScanStats {
  u64 rows = 0, first_row_tokens = 0, maxcol = 0, entries = 0;
  u32 maxlabel = 0;
  bool any_vertex = false;
  bool triangular = false;
  u32 maxw = 0;
};

constexpr size_t BUF = 1 << 22;

FILE* open_or_die(const std::string& path) {
  FILE* f = std::fopen(path.c_str(), "rb");
  if (!f) die("cannot open '%s'", path.c_str());
  return f;
}

// Adjacency matrix as written by adjacents.c. Accepts both layouts:
//   * upper triangle: row i is blanks, "X" on the diagonal, then columns i+1..n-1
//   * full matrix:    n numbers per row (diagonal ignored)
// A token "X" sits in column `row`; every token advances the column by one.
// cb(i, j, w) is called for every non-zero off-diagonal value.
template <class CB>
void scan_matrix(const std::string& path, CB&& cb, ScanStats& st) {
  FILE* f = open_or_die(path);
  std::vector<char> buf(BUF);
  u64 row = 0, col = 0, val = 0;
  bool innum = false, any = false, first = true;
  auto flush = [&] {
    if (!innum) return;
    if (col > st.maxcol) st.maxcol = col;
    if (val && row != col) {
      u32 w = val > 0xffffffffULL ? 0xffffffffu : u32(val);
      if (w > st.maxw) st.maxw = w;
      ++st.entries;
      cb(u32(row), u32(col), w);
    }
    ++col;
    innum = false;
    val = 0;
    any = true;
  };
  size_t r;
  while ((r = std::fread(buf.data(), 1, BUF, f)) > 0) {
    for (size_t k = 0; k < r; ++k) {
      char c = buf[k];
      if (c >= '0' && c <= '9') {
        val = val * 10 + u64(c - '0');
        innum = true;
        continue;
      }
      flush();
      if (c == 'X' || c == 'x') {
        col = row;
        if (col > st.maxcol) st.maxcol = col;
        ++col;
        any = true;
        st.triangular = true;
      } else if (c == '\n') {
        if (any) {
          if (first) { st.first_row_tokens = col; first = false; }
          ++row;
        }
        col = 0;
        any = false;
      } else if (c == '-') {
        die("negative value in '%s' (row %llu)", path.c_str(), (unsigned long long)row + 1);
      }
    }
  }
  flush();
  if (any) {
    if (first) st.first_row_tokens = col;
    ++row;
  }
  std::fclose(f);
  st.rows = row;
}

// Edge list: one edge per line, "u v" or "u v w"; lines starting with '#' or '%' are comments.
template <class CB>
void scan_edgelist(const std::string& path, u32 base, CB&& cb, ScanStats& st) {
  FILE* f = open_or_die(path);
  std::vector<char> buf(BUF);
  u64 num[3];
  int cnt = 0;
  u64 val = 0;
  bool innum = false, comment = false, linestart = true;
  u64 line = 1;
  auto endline = [&] {
    if (cnt >= 2) {
      if (num[0] < base || num[1] < base) die("label below base %u on line %llu", base, (unsigned long long)line);
      u32 u = u32(num[0] - base), v = u32(num[1] - base);
      u32 w = cnt >= 3 ? u32(std::min<u64>(num[2], 0xffffffffULL)) : 1u;
      st.maxlabel = std::max({st.maxlabel, u, v});
      st.any_vertex = true;
      if (w && u != v) {
        if (w > st.maxw) st.maxw = w;
        ++st.entries;
        cb(u, v, w);
      }
    }
    cnt = 0;
  };
  size_t r;
  while ((r = std::fread(buf.data(), 1, BUF, f)) > 0) {
    for (size_t k = 0; k < r; ++k) {
      char c = buf[k];
      if (c == '\n') {
        if (innum && cnt < 3) num[cnt++] = val;
        innum = false; val = 0;
        if (!comment) endline();
        comment = false; linestart = true; cnt = 0; ++line;
        continue;
      }
      if (comment) continue;
      if (linestart && (c == '#' || c == '%')) { comment = true; continue; }
      linestart = false;
      if (c >= '0' && c <= '9') { val = val * 10 + u64(c - '0'); innum = true; continue; }
      if (innum && cnt < 3) num[cnt++] = val;
      innum = false; val = 0;
    }
  }
  if (innum && cnt < 3) num[cnt++] = val;
  if (!comment) endline();
  std::fclose(f);
}

template <class CB>
void scan_input(const LoadOptions& opt, CB&& cb, ScanStats& st) {
  if (opt.edgelist) scan_edgelist(opt.path, opt.base, cb, st);
  else scan_matrix(opt.path, cb, st);
}

u32 node_count(const LoadOptions& opt, const ScanStats& st) {
  u64 n;
  if (opt.edgelist) n = std::max<u64>(opt.n_hint, st.any_vertex ? u64(st.maxlabel) + 1 : 0);
  else n = std::max<u64>(st.rows, st.rows ? st.maxcol + 1 : 0);
  if (n >= NONE) die("too many nodes");
  return u32(n);
}

void fill_info(const LoadOptions& opt, const ScanStats& st, LoadInfo& info) {
  info.n = node_count(opt, st);
  info.rows = st.rows;
  info.first_row_tokens = st.first_row_tokens;
  info.entries = st.entries;
  info.triangular = st.triangular;
  info.maxw = st.maxw;
  if (!opt.edgelist && st.rows && st.first_row_tokens != st.rows)
    std::fprintf(stderr, "warning: matrix has %llu rows but %llu columns in its first row\n",
                 (unsigned long long)st.rows, (unsigned long long)st.first_row_tokens);
}

// Sorts each row, merges duplicate neighbours (min weight) and compacts.
// When `pairs_expected`, every neighbour must appear exactly twice with equal
// weights (full matrix that is symmetric); otherwise *asym is set.
void finalize(Graph& g, bool pairs_expected, bool* asym) {
  std::vector<u64> keys;
  u64 wp = 0;
  u64 b = g.off[0];
  for (u32 v = 0; v < g.n; ++v) {
    u64 e = g.off[v + 1];
    g.off[v] = wp;
    if (g.weighted) {
      keys.resize(e - b);
      for (u64 i = b; i < e; ++i) keys[i - b] = (u64(g.adj[i]) << 32) | g.wt[i];
      std::sort(keys.begin(), keys.end());
      for (size_t i = 0; i < keys.size();) {
        u32 nb = u32(keys[i] >> 32), w = u32(keys[i]);
        size_t j = i;
        bool same = true;
        while (j < keys.size() && u32(keys[j] >> 32) == nb) { same &= u32(keys[j]) == w; ++j; }
        if (pairs_expected && (j - i != 2 || !same)) *asym = true;
        g.adj[wp] = nb;
        g.wt[wp] = w;
        ++wp;
        i = j;
      }
    } else {
      std::sort(g.adj.begin() + b, g.adj.begin() + e);
      for (u64 i = b; i < e;) {
        u32 nb = g.adj[i];
        u64 j = i;
        while (j < e && g.adj[j] == nb) ++j;
        if (pairs_expected && j - i != 2) *asym = true;
        g.adj[wp++] = nb;
        i = j;
      }
    }
    b = e;
  }
  g.off[g.n] = wp;
  g.adj.resize(wp);
  g.adj.shrink_to_fit();
  if (g.weighted) { g.wt.resize(wp); g.wt.shrink_to_fit(); }
  g.maxw = 1;
  if (g.weighted)
    for (u32 w : g.wt) g.maxw = std::max(g.maxw, w);
}

struct DSU {
  std::vector<u32> p, sz;
  void ensure(size_t n) {
    size_t old = p.size();
    if (n <= old) return;
    size_t cap = std::max(n, old * 2);
    p.resize(cap);
    sz.resize(cap, 1);
    std::iota(p.begin() + old, p.end(), u32(old));
  }
  u32 find(u32 x) {
    while (p[x] != x) { p[x] = p[p[x]]; x = p[x]; }
    return x;
  }
  void unite(u32 a, u32 b) {
    a = find(a); b = find(b);
    if (a == b) return;
    if (sz[a] < sz[b]) std::swap(a, b);
    p[b] = a;
    sz[a] += sz[b];
  }
};

}  // namespace

std::string LoadInfo::describe() const {
  char b[256];
  std::snprintf(b, sizeof b, "%s, n=%u, non-zero entries=%llu, %s (max weight %u)%s",
                triangular ? "upper-triangular matrix" : "full matrix / edge list", n,
                (unsigned long long)entries, weighted ? "weighted" : "unweighted (hops)", maxw,
                asymmetric ? ", ASYMMETRIC: symmetrised (edge if either direction, min weight)" : "");
  return b;
}

bool Graph::has_edge(u32 u, u32 v, u32* weight) const {
  auto b = adj.begin() + off[u], e = adj.begin() + off[u + 1];
  auto it = std::lower_bound(b, e, v);
  if (it == e || *it != v) return false;
  if (weight) *weight = w(u64(it - adj.begin()));
  return true;
}

Graph build_graph(u32 n, const std::vector<Edge>& edges, bool weighted) {
  Graph g;
  g.n = n;
  g.weighted = weighted;
  g.off.assign(n + 1, 0);
  for (auto& e : edges)
    if (e.u != e.v) { g.off[e.u + 1]++; g.off[e.v + 1]++; }
  for (u32 v = 0; v < n; ++v) g.off[v + 1] += g.off[v];
  g.adj.resize(g.off[n]);
  if (weighted) g.wt.resize(g.off[n]);
  std::vector<u64> pos(g.off.begin(), g.off.end() - 1);
  for (auto& e : edges) {
    if (e.u == e.v) continue;
    u64 a = pos[e.u]++, b = pos[e.v]++;
    g.adj[a] = e.v;
    g.adj[b] = e.u;
    if (weighted) { g.wt[a] = e.w; g.wt[b] = e.w; }
  }
  finalize(g, false, nullptr);
  return g;
}

Graph load_graph(const LoadOptions& opt, LoadInfo& info) {
  Timer timer;
  ScanStats st;
  std::vector<u64> deg;
  scan_input(opt, [&](u32 i, u32 j, u32) {
    u32 hi = std::max(i, j);
    if (hi >= deg.size()) deg.resize(std::max<size_t>(size_t(hi) + 1, deg.size() * 2), 0);
    deg[i]++;
    deg[j]++;
  }, st);
  fill_info(opt, st, info);
  Graph g;
  g.n = info.n;
  g.weighted = opt.wmode == WeightMode::Weighted || (opt.wmode == WeightMode::Auto && st.maxw > 1);
  info.weighted = g.weighted;
  deg.resize(g.n, 0);
  g.off.assign(g.n + 1, 0);
  for (u32 v = 0; v < g.n; ++v) g.off[v + 1] = g.off[v] + deg[v];
  std::vector<u64>().swap(deg);
  g.adj.resize(g.off[g.n]);
  if (g.weighted) g.wt.resize(g.off[g.n]);
  std::vector<u64> pos(g.off.begin(), g.off.end() - 1);
  ScanStats st2;
  scan_input(opt, [&](u32 i, u32 j, u32 w) {
    u64 a = pos[i]++, b = pos[j]++;
    g.adj[a] = j;
    g.adj[b] = i;
    if (g.weighted) { g.wt[a] = w; g.wt[b] = w; }
  }, st2);
  if (st2.entries != st.entries) die("input file changed between the two passes");
  bool full_matrix = !opt.edgelist && !st.triangular;
  bool asym = false;
  finalize(g, full_matrix, &asym);
  info.asymmetric = asym;
  info.secs = timer.sec();
  return g;
}

std::vector<std::vector<u32>> Components::members() const {
  std::vector<std::vector<u32>> m(count);
  for (u32 c = 0; c < count; ++c) m[c].reserve(size[c]);
  for (u32 v = 0; v < comp.size(); ++v) m[comp[v]].push_back(v);
  return m;
}

std::vector<u32> Components::by_size() const {
  std::vector<u32> ids(count);
  std::iota(ids.begin(), ids.end(), 0u);
  std::stable_sort(ids.begin(), ids.end(), [&](u32 a, u32 b) { return size[a] > size[b]; });
  return ids;
}

Components components_stream(const LoadOptions& opt, LoadInfo& info) {
  Timer timer;
  ScanStats st;
  DSU d;
  scan_input(opt, [&](u32 i, u32 j, u32) {
    d.ensure(size_t(std::max(i, j)) + 1);
    d.unite(i, j);
  }, st);
  fill_info(opt, st, info);
  info.weighted = opt.wmode == WeightMode::Weighted || (opt.wmode == WeightMode::Auto && st.maxw > 1);
  d.ensure(info.n);
  Components c;
  c.comp.assign(info.n, NONE);
  std::vector<u32> id_of_root(d.p.size(), NONE);
  for (u32 v = 0; v < info.n; ++v) {
    u32 r = d.find(v);
    if (id_of_root[r] == NONE) { id_of_root[r] = c.count++; c.size.push_back(0); }
    c.comp[v] = id_of_root[r];
    c.size[c.comp[v]]++;
  }
  info.secs = timer.sec();
  return c;
}

Components components_bfs(const Graph& g) {
  Components c;
  c.comp.assign(g.n, NONE);
  std::vector<u32> q;
  q.reserve(g.n);
  for (u32 s = 0; s < g.n; ++s) {
    if (c.comp[s] != NONE) continue;
    u32 id = c.count++;
    q.clear();
    q.push_back(s);
    c.comp[s] = id;
    for (size_t h = 0; h < q.size(); ++h) {
      u32 v = q[h];
      for (u64 i = g.off[v]; i < g.off[v + 1]; ++i) {
        u32 w = g.adj[i];
        if (c.comp[w] == NONE) { c.comp[w] = id; q.push_back(w); }
      }
    }
    c.size.push_back(u32(q.size()));
  }
  return c;
}

Graph induced(const Graph& g, const std::vector<u32>& verts) {
  std::vector<u32> loc(g.n, NONE);
  for (u32 i = 0; i < verts.size(); ++i) loc[verts[i]] = i;
  Graph h;
  h.n = u32(verts.size());
  h.weighted = g.weighted;
  h.off.assign(h.n + 1, 0);
  for (u32 i = 0; i < h.n; ++i) {
    u32 v = verts[i];
    u64 c = 0;
    for (u64 k = g.off[v]; k < g.off[v + 1]; ++k) c += loc[g.adj[k]] != NONE;
    h.off[i + 1] = h.off[i] + c;
  }
  h.adj.resize(h.off[h.n]);
  if (h.weighted) h.wt.resize(h.off[h.n]);
  for (u32 i = 0; i < h.n; ++i) {
    u32 v = verts[i];
    u64 p = h.off[i];
    for (u64 k = g.off[v]; k < g.off[v + 1]; ++k) {
      u32 l = loc[g.adj[k]];
      if (l == NONE) continue;
      h.adj[p] = l;
      if (h.weighted) h.wt[p] = g.wt[k];
      ++p;
    }
    // keep rows sorted (verts may be in any order)
    if (h.weighted) {
      std::vector<std::pair<u32, u32>> tmp;
      for (u64 k = h.off[i]; k < p; ++k) tmp.push_back({h.adj[k], h.wt[k]});
      std::sort(tmp.begin(), tmp.end());
      for (u64 k = h.off[i]; k < p; ++k) { h.adj[k] = tmp[k - h.off[i]].first; h.wt[k] = tmp[k - h.off[i]].second; }
    } else {
      std::sort(h.adj.begin() + h.off[i], h.adj.begin() + p);
    }
  }
  h.maxw = 1;
  for (u32 w : h.wt) h.maxw = std::max(h.maxw, w);
  return h;
}

std::vector<Msg> load_messages(const std::string& path, u32 n, u32 base) {
  FILE* f = open_or_die(path);
  std::vector<Msg> out;
  std::vector<char> buf(BUF);
  u64 val = 0, first = 0;
  bool innum = false, have_first = false;
  auto push = [&](u64 x) {
    if (!have_first) { first = x; have_first = true; return; }
    Msg m;
    m.valid = first >= base && x >= base && first - base < n && x - base < n;
    m.s = m.valid ? u32(first - base) : 0;
    m.t = m.valid ? u32(x - base) : 0;
    out.push_back(m);
    have_first = false;
  };
  size_t r;
  while ((r = std::fread(buf.data(), 1, BUF, f)) > 0)
    for (size_t k = 0; k < r; ++k) {
      char c = buf[k];
      if (c >= '0' && c <= '9') { val = val * 10 + u64(c - '0'); innum = true; }
      else if (innum) { push(val); val = 0; innum = false; }
    }
  if (innum) push(val);
  std::fclose(f);
  return out;
}
