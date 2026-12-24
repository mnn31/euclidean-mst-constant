#!/bin/sh
# Reproduce the bound.  usage: sh run.sh [quick|full|eriksson|simulate]
#   eriksson : replay Eriksson's five-move search at his 64 nodes (about 2 s)
#   quick    : replay the new search at 3 of the 128 nodes (about 3 to 4 min on one core, little memory)
#   full     : all 128 nodes and the final bound (about 15 to 20 min on one core, 4 min on 4 cores; 3.5 GB RAM)
#   simulate : simulate the frozen search at r = 0.75, 1, 1.25 (needs numpy; about 1 min)
set -e
MODE=${1:-quick}
CXX=${CXX:-c++}
TH=$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo 1)
python3 checksums.py
if [ ! -x replay ]; then
  $CXX -O2 -std=c++11 -fopenmp -o replay replay.cpp 2>/dev/null || $CXX -O2 -std=c++11 -o replay replay.cpp
fi
[ -f search.txt ] || gunzip -c search.txt.gz > search.txt
[ -f search_eriksson.txt ] || gunzip -c search_eriksson.txt.gz > search_eriksson.txt
python3 checksums.py search.txt search_eriksson.txt
mkdir -p out
case "$MODE" in
  eriksson)
    python3 nodes.py 256 64 out/nodes64.txt
    ./replay ERI search_eriksson.txt out/nodes64.txt out/replay_eriksson.txt "$TH"
    cmp out/replay_eriksson.txt expected/replay_eriksson.txt && echo "eriksson: output identical to expected/replay_eriksson.txt" ;;
  quick)
    python3 nodes.py 1024 128 out/nodes_quick.txt 24,32,40
    ./replay NEW search.txt out/nodes_quick.txt out/replay_quick.txt "$TH"
    grep -E '^(24|32|40) |^#' expected/replay_full.txt > out/expected_quick.txt
    cmp out/replay_quick.txt out/expected_quick.txt && echo "quick: the 3 nodes are identical to the full run in expected/replay_full.txt" ;;
  full)
    python3 nodes.py 1024 128 out/nodes128.txt
    ./replay NEW search.txt out/nodes128.txt out/replay_full.txt "$TH"
    cmp out/replay_full.txt expected/replay_full.txt && echo "full: output identical to expected/replay_full.txt"
    python3 bound.py out/replay_full.txt 8 32 | tee out/bound.txt
    cmp out/bound.txt expected/bound.txt && echo "bound: identical to expected/bound.txt" ;;
  simulate)
    python3 simulate.py search.txt 24,32,40 20000
    echo "certified W at these nodes (expected/replay_full.txt, column 2 / 2^62): 0.95413 0.85037 0.65479" ;;
  *) echo "unknown mode $MODE"; exit 1 ;;
esac
