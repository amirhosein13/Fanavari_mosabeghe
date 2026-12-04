// common.hpp - shared types and small utilities.
#pragma once
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdarg>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <string>
#include <thread>
#include <vector>
#include <sys/resource.h>

using u32 = std::uint32_t;
using u64 = std::uint64_t;
using i64 = std::int64_t;

constexpr u64 INF = ~0ULL >> 2;  // "no path"
constexpr u32 NONE = ~0u;        // "no vertex"

struct Timer {
  std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
  double sec() const {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  }
  double ms() const { return sec() * 1000.0; }
  void reset() { t0 = std::chrono::steady_clock::now(); }
};

inline long peak_rss_mb() {
  struct rusage r;
  getrusage(RUSAGE_SELF, &r);
  return r.ru_maxrss / 1024;
}

extern unsigned g_threads;  // worker threads used by parallel_for

[[noreturn]] inline void die(const char* fmt, ...) {
  va_list ap;
  va_start(ap, fmt);
  std::fprintf(stderr, "error: ");
  std::vfprintf(stderr, fmt, ap);
  std::fprintf(stderr, "\n");
  va_end(ap);
  std::exit(1);
}

// Runs f(i, thread_id) for i in [0, count) with dynamic scheduling.
template <class F>
void parallel_for(size_t count, F&& f) {
  size_t T = std::min<size_t>(g_threads ? g_threads : 1, count);
  if (T <= 1) {
    for (size_t i = 0; i < count; ++i) f(i, 0u);
    return;
  }
  std::atomic<size_t> next{0};
  std::vector<std::thread> pool;
  for (size_t t = 0; t < T; ++t)
    pool.emplace_back([&, t] {
      for (size_t i; (i = next.fetch_add(1)) < count;) f(i, unsigned(t));
    });
  for (auto& th : pool) th.join();
}

// One lazily-created object per worker thread.
template <class T>
struct PerThread {
  std::vector<std::unique_ptr<T>> slot;
  PerThread() : slot(std::max(1u, g_threads)) {}
  template <class... A>
  T& get(unsigned t, A&&... args) {
    if (!slot[t]) slot[t] = std::make_unique<T>(std::forward<A>(args)...);
    return *slot[t];
  }
};

inline std::string fmt_dist(u64 d) { return d >= INF ? std::string("INF") : std::to_string(d); }
