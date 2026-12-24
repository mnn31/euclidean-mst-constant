#!/bin/sh
# Second replay program. usage: sh checker2/run.sh [quick|full]   (after run.sh, or it unpacks search.txt itself)
#   quick: 3 of the 128 nodes (under a minute); full: all nodes and the final bound (a few minutes on 4 cores)
set -e
cd "$(dirname "$0")"; MODE=${1:-quick}; CXX=${CXX:-c++}
[ -f ../search.txt ] || gunzip -c ../search.txt.gz > ../search.txt
if [ ! -x chk ]; then $CXX -O2 -std=c++17 -fopenmp -o chk chk.cpp 2>/dev/null || $CXX -O2 -std=c++17 -o chk chk.cpp; fi
python3 nodes.py > /dev/null; rm -f out_w.txt
if [ "$MODE" = quick ]; then
  grep -E '^(24|32|40) ' nodes.txt > nodes_quick.txt; grep -E '^(24|32|40) ' expected_w.txt > expected_quick.txt
  ./chk ../search.txt nodes_quick.txt 3 out_w.txt 2> log.txt
  cmp out_w.txt expected_quick.txt && echo "checker2 quick: the 3 nodes are identical to expected_w.txt"
else
  ./chk ../search.txt nodes.txt 32 out_w.txt 2> log.txt
  cmp out_w.txt expected_w.txt && echo "checker2 full: all 128 nodes are identical to expected_w.txt"
fi
python3 final_sum.py expected_w.txt
python3 compare.py
