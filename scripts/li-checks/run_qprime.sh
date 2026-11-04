#!/bin/bash
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Jacob Sussman
# Q' (s,s,s,c in S) rigorous upper bound, by the first AI checking agent, uniform tau in [149/2000, 5/67], chunks in x1.
# At most 2 processes at a time. Run from scripts/li-checks/ (it calls bbcheck.py there).
W=${1:-1/4096}
chunks="1/8:7/50 7/50:3/20 3/20:31/200 31/200:4/25 4/25:33/200 33/200:17/100 17/100:7/40 7/40:9/50 9/50:3/10"
run() { a=${1%%:*}; b=${1##*:}; python3 bbcheck.py measure 4 149/2000 5/67 $W sssc $a $b > q_${W//\//_}_${a//\//_}.log 2>&1; }
set -- $chunks
while [ $# -gt 0 ]; do
  run $1 & p1=$!
  if [ $# -gt 1 ]; then run $2 & p2=$!; wait $p2; fi
  wait $p1
  shift; [ $# -gt 0 ] && shift
done
echo DONE > done_${W//\//_}.txt
