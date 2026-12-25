#!/bin/bash
# spoil the proofs and expect a refusal every time; run from the package root after build.sh and (for the later parts) after replay.sh has filled work/enum and work/placements
# usage: bash tests/run_all.sh COPIES SEED
C=${1:-8}; S=${2:-1}; mkdir -p tests/logs
for a in "4 382 57 4000 7" "5 382 777 3000 2" "6 382 3 3000 0" "6 382 1470 3000 0" "7 382 301 1000 0" "8 382 21 60 0"; do echo "== hull, cap (tenths), part, parts, level: $a"; python3 tests/corrupt_stream.py $a $C $S 2>&1; done | tee tests/logs/corrupt_stream.log
if [ -s work/enum/joined13 ]; then { for a in "8 39146" "10 38146"; do set -- $a; echo "== words of 12 points, hull $1"; python3 tests/corrupt_words.py work/enum/joined12 12 $1 s14c12 $2 20573 26452506 $C $S 2>&1; done
for a in "9 40146" "11 39146"; do set -- $a; echo "== words of 13 points, hull $1"; python3 tests/corrupt_words.py work/enum/joined13 13 $1 s14c13 $2 20573 26452506 $C $S 2>&1; done
for a in "8 41146" "10 41146"; do set -- $a; echo "== words of 14 points, hull $1"; python3 tests/corrupt_words.py work/enum/joined14 14 $1 square14 $2 20573 26452506 $C $S 2>&1; done; } | tee tests/logs/corrupt_words.log; fi
if [ -s work/placements/okna ]; then { for h in 7 9 11; do grep "^$h " work/list14 | sed -n "${S}p" > work/word$h; echo "== placements, hull $h"; python3 tests/corrupt_placements.py work/word$h work/placements $C $S 2>&1; done; echo "8 $(cat work/placements/rekord)" > work/word8; echo "== placements, the word of the arrangement"; python3 tests/corrupt_placements.py work/word8 work/placements $C $S 2>&1; } | tee tests/logs/corrupt_placements.log; fi
