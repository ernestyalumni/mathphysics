#!/bin/sh
# usage: run.sh BINARY OUTDIR [group ...]   groups: controls linear main low deconfined slab depth window (default: all but window)
# One process at a time on the device chosen by CUDA_VISIBLE_DEVICES, nice 19. Parameters fixed before the run.
# Resume after an interruption: remove the incomplete cell from table.tsv (column 2 to 4), or restart it with first=<exteriors done>.
B=$1; O=$2; shift 2; [ $# = 0 ] && set -- controls linear main low deconfined slab depth
# the first occurrence of a key counts, so the arguments of a cell precede the defaults
avg() { nice -n 19 "$B" avg out="$O/table.tsv" "$@" histories=4 endpoints=64 depth=16 windows=8,16 2>&1 | tee -a "$O/log.txt" | grep summary; }
for g in "$@"; do case $g in
controls)
  { nice -n 19 "$B" transport; nice -n 19 "$B" response; } > "$O/selftest.txt" 2>&1
  for n in 2 3 4 6; do nice -n 19 "$B" run tag=gauss beta=1e8 n=$n pins=flat exteriors=30 tangential=64 crossing=64 sweeps=80 every=20 finish=300 inner=5 seed=$((200+n)) out=/dev/null; done 2>&1 | grep -E '^#|summary' > "$O/gauss.txt"
  avg tag=zero beta=0 n=4 sides=8,8,8,8 therm=10 between=2 exteriors=2 tangential=16 crossing=16 depth=8 windows=4,8 seed=210 ;;
linear)
  avg tag=strong beta=0.02 n=4 sides=8,8,8,8 therm=20 between=5 exteriors=4 tangential=32 crossing=32 depth=8 windows=4,8 histories=8 endpoints=16 seed=211
  avg tag=flat beta=2.3898 n=2 pins=flat inner=100 exteriors=2 tangential=32 crossing=32 depth=12 windows=6,12 histories=2 endpoints=600 seed=212
  avg tag=flat beta=2.3898 n=3 pins=flat inner=100 exteriors=10 tangential=32 crossing=32 histories=2 endpoints=200 seed=213 ;;
main)
  s=300
  for b in 2.2991 2.3898 2.5115; do for n in 4 6 8 12; do s=$((s+1))
    case $n in 4) x="exteriors=16 tangential=32 crossing=32";; 6) x="exteriors=16 tangential=16 crossing=16";; 8) x="exteriors=12 tangential=16 crossing=16";; 12) x="exteriors=8 tangential=16 crossing=16";; esac
    avg tag=main beta=$b n=$n $x seed=$s; done; done
  avg tag=main beta=2.5115 n=16 sides=20,20,20,20 exteriors=4 tangential=16 crossing=16 windows=16 seed=340 ;;
low)
  s=400
  for n in 4 6 8 12; do s=$((s+1)); case $n in 12) x=4;; *) x=8;; esac
    avg tag=low beta=1.8735 n=$n exteriors=$x tangential=16 crossing=16 seed=$s; done ;;
deconfined)
  s=500
  for n in 4 6 8 12; do s=$((s+1)); case $n in 12) x=3;; *) x=8;; esac
    avg tag=deconfined beta=10 n=$n exteriors=$x tangential=16 crossing=16 seed=$s; done ;;
slab)
  avg tag=slab4 beta=2.3898 n=6 sides=4,16,16,16 inner=300 exteriors=8 tangential=16 crossing=16 seed=601
  avg tag=slab4 beta=2.3898 n=8 sides=4,16,16,16 inner=300 exteriors=8 tangential=16 crossing=16 seed=602
  avg tag=slab2 beta=2.3898 n=6 sides=2,16,16,16 inner=300 exteriors=8 tangential=16 crossing=16 seed=603
  avg tag=slab16 beta=2.3898 n=6 inner=300 exteriors=8 tangential=16 crossing=16 seed=604 ;;
depth)
  avg tag=depth beta=2.5115 n=8 exteriors=4 tangential=16 crossing=16 depth=40 windows=16,40 seed=701 ;;
window) # addendum A
  for n in 4 6 8 12; do nice -n 19 "$B" run tag=gauss400 beta=1e8 n=$n pins=flat exteriors=4 tangential=32 crossing=32 sweeps=400 every=100 finish=400 inner=5 means=0 seed=$((800+n)) out=/dev/null; done 2>&1 | grep -E '^#|summary|against' > "$O/gauss400.txt"
  avg tag=window beta=10 n=4 exteriors=8 tangential=16 crossing=16 depth=96 windows=16,48,96 histories=2 endpoints=16 seed=811
  avg tag=window beta=10 n=8 exteriors=6 tangential=16 crossing=16 depth=96 windows=16,48,96 histories=2 endpoints=16 seed=812
  avg tag=window beta=10 n=12 exteriors=3 tangential=8 crossing=8 depth=96 windows=16,48,96 histories=2 endpoints=16 seed=813
  avg tag=window beta=2.5115 n=12 exteriors=2 tangential=8 crossing=8 depth=48 windows=16,48 histories=4 endpoints=32 seed=814
  avg tag=window beta=2.3898 n=12 exteriors=2 tangential=8 crossing=8 depth=48 windows=16,48 histories=4 endpoints=32 seed=815 ;;
esac; done
nice -n 19 "$B" reduce "$O/table.tsv" > "$O/reduction.txt"
