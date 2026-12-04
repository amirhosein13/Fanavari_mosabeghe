#!/usr/bin/env bash
# run_tests.sh - run the solver on inputs of several sizes in one go.
#
#   ./run_tests.sh                     # q1 on generator graphs n = 10 100 1000 5000
#   ./run_tests.sh all                 # every question instead of q1
#   ./run_tests.sh q5 "10 1000 10000"  # chosen question and sizes
#   EXTRA="--hops" ./run_tests.sh all  # extra solver options (here: arrangement 1)
#
# Part 1: the official generator (GraphConnChampion) with NODECOUNT = each size.
#         It is untouched: a copy is built in a work folder.
# Part 2: large sparse and disconnected graphs (graphchamp gen, edge lists),
#         which the dense 50% generator cannot produce: n = 100k and 1M,
#         several components, a near-tree graph.
set -euo pipefail
Q=${1:-q1}
SIZES=${2:-"10 100 1000 5000"}
BIG=${BIG-"100000 1000000"}   # BIG="" skips part 2
EXTRA=${EXTRA:-}
ROOT=$(cd "$(dirname "$0")" && pwd)
SOLVER=$ROOT/solver/graphchamp
WORK=${WORK:-$ROOT/test_runs}

make -s -C "$ROOT/solver"
mkdir -p "$WORK"

run() {  # run <title> <solver args...>
  local title=$1; shift
  echo
  echo "################ $title"
  local t0=$SECONDS
  "$SOLVER" "$Q" "$@" $EXTRA
  echo "[wall time incl. loading: $((SECONDS - t0)) s]"
}

echo "=== Part 1: official generator ==="
for N in $SIZES; do
  D=$WORK/gen_$N
  rm -rf "$D"; mkdir -p "$D"
  cp "$ROOT"/GraphConnChampion/{Makefile,graphconf.h,adjacents.c,msglist.c} "$D"/
  sed -i "s/define NODECOUNT [0-9]*/define NODECOUNT $N/" "$D/graphconf.h"
  echo; echo "generating n=$N ..."
  ( cd "$D" && make -s >/dev/null 2>&1 )
  ls -lh "$D/adjacents.txt" | awk '{print "adjacents.txt: " $5}'
  ( cd "$D" && run "generator n=$N" )
done

echo; echo "=== Part 2: large sparse / disconnected graphs ==="
for N in $BIG; do
  D=$WORK/sparse_$N
  mkdir -p "$D"
  "$SOLVER" gen --n "$N" --deg 3 --format edges --k 1000 --seed 7 -a "$D/g.txt" -m "$D/m.txt" >/dev/null
  ( cd "$D" && run "sparse n=$N, average degree 3 (many components)" -a g.txt -m m.txt --edges --hops )
  "$SOLVER" gen --n "$N" --deg 32 --blocks 4 --format edges --k 1000 --seed 8 -a "$D/b.txt" -m "$D/mb.txt" >/dev/null
  ( cd "$D" && run "n=$N, 4 separate blocks (G not connected)" -a b.txt -m mb.txt --edges --hops )
  "$SOLVER" gen --n "$N" --tree-extra 50 --format edges --k 1000 --seed 9 -a "$D/t.txt" -m "$D/mt.txt" >/dev/null
  ( cd "$D" && run "n=$N, tree + 50 edges (near-tree)" -a t.txt -m mt.txt --edges --hops )
done
echo; echo "done; inputs and results/ folders are in $WORK"
