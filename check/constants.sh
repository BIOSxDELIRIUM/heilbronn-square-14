#!/bin/bash
# The constants used in the search, proved by the same search and the same checker. No word may be left in any run.
# usage: bash check/constants.sh      (from the package root, after build.sh)
set -u; mkdir -p work/constants; D=work/constants; fail=0
# a triangle with k points inside has doubled area at least 7.4, 8, 14, 17.4, 20.5, 22.5 (k=2..7); each run uses only the entries for smaller k
for x in "5 74 2" "6 80 3" "7 140 4" "8 174 5" "9 205 6" "10 225 7"; do set -- $x
  ./build/search_stream $1 3 2>$D/s$1 | ./build/verify_stream tree $1 3 ${2}00 ${2}00 0 0 1 0 $3 >$D/w$1 2>$D/c$1; r="${PIPESTATUS[*]}"; n=$(wc -l <$D/w$1); [ "$r" = "0 0" ] && [ $n = 0 ] || fail=1
  echo "triangle, k=$3 inside, bound $2/10: codes $r, words left $n :: $(cat $D/c$1)"
done
# 11 points in convex position need more than 34.5, 12 points more than 43.6, 13 points more than 46.0
for x in "11 345" "12 436" "13 460"; do set -- $x
  ./build/search_stream $1 $1 convex-position 2>$D/sv$1 | ./build/verify_stream tree $1 $1 ${2}00 ${2}00 0 0 1 0 >$D/wv$1 2>$D/cv$1; r="${PIPESTATUS[*]}"; n=$(wc -l <$D/wv$1); [ "$r" = "0 0" ] && [ $n = 0 ] || fail=1
  echo "convex position, $1 points, bound $2/10: codes $r, words left $n :: $(cat $D/cv$1)"
done
[ $fail = 0 ] && echo "CONSTANTS PROVED" || { echo "FAILED"; exit 1; }
