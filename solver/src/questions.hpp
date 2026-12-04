// questions.hpp - one driver per question of chapter 1 (and chapter 2 via weights).
#pragma once
#include "algos.hpp"
#include "metrics.hpp"

struct Ctx {
  LoadOptions lo;
  std::string msgs = "msglist.txt";
  std::string out = "results";
  std::string adj2;            // second graph for 1-3 / 1-6
  long comp1 = -1, comp2 = -1; // node labels choosing components for 1-3 / 1-6
  long comp = -1;              // node label choosing the component for 1-5
  u32 bridge_w = 1;            // weight of the added edge uv (chapter 2)
  bool verify = false, wiener = false, all_ecc = false, diam = false, demo = false, serial = false;
  bool quick = false;          // set by `all`: skip very slow benchmark rows
  u32 top = 10;
  u32 small = 3000;            // components up to this size get exact all-pairs metrics
  u32 fw_limit = 1500;         // Floyd-Warshall only up to this n in 1-9
  u32 budget = 32;             // Takes-Kosters single-source runs before batching
  u64 savitch_calls = 50000000; // logspace: Savitch call budget per message

  std::string lab(u32 v) const { return std::to_string(u64(v) + lo.base); }
  const Graph& graph();
  const Components& comps();
  const LoadInfo& info() { graph(); return info_; }
  FILE* open_out(const std::string& name, std::string* path = nullptr);

 private:
  std::unique_ptr<Graph> g_;
  std::unique_ptr<Components> c_;
  LoadInfo info_;
};

void q1(Ctx&);
void q2(Ctx&);
void q3(Ctx&);
void q4(Ctx&);
void q5(Ctx&);
void q6(Ctx&);
void q7a(Ctx&);
void q7b(Ctx&);
void q8(Ctx&);
void q9(Ctx&);
void info_cmd(Ctx&);
void logspace_cmd(Ctx&);
