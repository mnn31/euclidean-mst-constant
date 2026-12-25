#!/bin/sh
# Reproduce the bound.  usage: sh run.sh [quick|full|check2|gen]
#   quick  : first program at 3 of the 128 nodes (r = 0.75, 1, 1.25), compared with expected/replay_b0.txt
#   full   : first program at all 128 nodes in 8 batches of 16, then the bound (about 6 GB of memory)
#   check2 : second program at all 128 nodes, then its bound (about 4 GB of memory)
#   gen    : rebuild the search file with gen.cpp and compare its SHA-256 with search.txt.sha256
set -e
MODE=${1:-quick}
CXX=${CXX:-c++}
TH=$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo 1)
python3 checksums.py
mkdir -p out
[ -f search.txt ] || gunzip -c search.txt.gz > search.txt
python3 checksums.py search.txt
case "$MODE" in
  quick|full)
    [ -x replay ] || $CXX -O2 -std=c++11 -fopenmp -o replay replay_m.cpp 2>/dev/null || $CXX -O2 -std=c++11 -o replay replay_m.cpp
    python3 nodes.py 1024 128 out/nodes128.txt ;;
esac
case "$MODE" in
  quick)
    awk '$1==24||$1==32||$1==40' out/nodes128.txt > out/nodes_quick.txt
    ./replay NEW search.txt out/nodes_quick.txt out/replay_quick.txt "$TH"
    grep -E '^(24|32|40) ' expected/replay_b0.txt > out/expected_quick.txt
    grep -v '^#' out/replay_quick.txt | cmp - out/expected_quick.txt && echo "quick: the 3 nodes are identical to expected/replay_b0.txt" ;;
  full)
    for b in 0 1 2 3 4 5 6 7; do
      awk -v b=$b '($1%8)==b' out/nodes128.txt > out/nodes_b$b.txt
      [ -f out/replay_b$b.txt ] || ./replay NEW search.txt out/nodes_b$b.txt out/replay_b$b.txt "$TH"
      if [ -f expected/replay_b$b.txt ]; then
        cmp out/replay_b$b.txt expected/replay_b$b.txt && echo "batch $b: identical to expected/replay_b$b.txt"
      fi
    done
    python3 merge.py out/replay_full.txt out/replay_b?.txt
    python3 bound_m.py out/replay_full.txt 8 32 48 288 | tee out/bound.txt
    if [ -f expected/bound.txt ]; then
      cmp out/bound.txt expected/bound.txt && echo "bound: identical to expected/bound.txt"
    fi ;;
  check2)
    mkdir -p out/check2
    $CXX -O3 -march=native -fopenmp -o check2/check2 check2/check2.cpp
    python3 check2/nodes2.py 48 6 128 > out/check2/consts48.txt
    OMP_NUM_THREADS=$TH ./check2/check2 search.txt out/check2/consts48.txt 1 128 > out/check2/n48.log 2>&1
    python3 check2/bound2.py out/check2/n48.log | tee out/check2/bound2.txt ;;
  gen)
    [ -x gen ] || $CXX -O2 -fopenmp -o gen gen.cpp
    ./gen 48 6 96 8 1 out/search_rebuilt.txt "$TH"
    python3 -c "import hashlib,sys; h=hashlib.sha256(open('out/search_rebuilt.txt','rb').read()).hexdigest(); w=open('search.txt.sha256').read().split()[0]; print('gen: rebuilt search file', 'IDENTICAL' if h==w else 'DIFFERENT', h); sys.exit(h!=w)" ;;
  *) echo "unknown mode $MODE"; exit 1 ;;
esac
