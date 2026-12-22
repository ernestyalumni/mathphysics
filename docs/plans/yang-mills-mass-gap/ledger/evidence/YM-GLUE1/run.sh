#!/bin/sh
# usage: run.sh BINARY OUTDIR   (two processes at a time, nice 19). Parameters fixed before the run.
B=$1; O=$2; b=2.3898
{
for P in 2 3 4; do for L in 8 12 16; do echo "slab $P $L $b 400 1000 2 $((100*P+L+1))"; done; done
for P in 5 6; do for L in 8 12 16; do echo "slab $P $L $b 1000 2000 3 $((100*P+L+1))"; done; done
for P in 5 6; do echo "slab $P 20 $b 800 1000 3 $((100*P+21))"; done
for n in 2 3 4 6; do for pin in flat haar; do for s in 1 2 3; do
  case $n in 2) m=40000;; 3) m=20000;; 4) m=8000;; 6) m=2500;; esac
  echo "box $n $pin $b 400 $m $s"; done; done; done
} | nice -n 19 xargs -P 2 -L 1 sh -c 'f=$(echo "$*" | tr " " "_"); "$0" "$@" > '"$O"'/"$f.txt"' "$B"
