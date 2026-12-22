#!/usr/bin/env bash
# YM-N27Sfix: run the 11 supplement pools through one pair of reducers.
#
#   STREAMS=<dir with the stream files> BIN=<dir with the built reducers> OUT=<output dir> \
#     run.sh baseline|replay [pool ...]
#
# STREAMS holds the 15 new streams as n27d-927000000N-disp.tsv, n27e-...-disp.tsv and the 7 original N27 streams as
# orig-n27d-...-disp.tsv, orig-n27e-...-disp.tsv. The reducers are `dispersion_fit_<orig|exact>` (producer) and
# `reduce_independent_<orig|exact>` (second). baseline = the unmodified sources, replay = the exact-centered copies.
# Outputs: $OUT/<mode>/producer/<pool>.txt and $OUT/<mode>/second/<pool>.txt (standard output) and *.err (standard
# error and the resource line). One core, nice 19, address space capped at 524288 KiB. Nothing here prints a path.
set -u
mode=${1:?mode baseline|replay}
shift
: "${STREAMS:?}" "${BIN:?}" "${OUT:?}"
case "$mode" in baseline) suffix=orig ;; replay) suffix=exact ;; *) echo "mode" >&2; exit 2 ;; esac

new_d="5 14 15 21 22 23 24"
new_e="6 7 16 17 25 26 27 28"
old_d="1 11"
old_e="2 3 4 12 13"

# list <point> <seeds...> -> colon-joined file names; a seed of the form o<N> is an original stream
list() {
  local point=$1 s out=""
  shift
  for s in "$@"; do
    if [ "${s#o}" != "$s" ]; then f="$STREAMS/orig-n27${point}-$((9270000000 + ${s#o}))-disp.tsv"
    else f="$STREAMS/n27${point}-$((9270000000 + s))-disp.tsv"; fi
    out="${out:+$out:}$f"
  done
  printf '%s' "$out"
}
ofy() { local r=""; for s in $1; do r="$r o$s"; done; printf '%s' "$r"; }
# order of the files of the pooled S2 reductions (the archived invocation is not recorded; floating-point sums depend on
# it, the exact replay does not): orig-first, new-first (default: it reproduces the archive byte for byte), or ascending seed
s2_files() {
  local old new
  old=$(ofy "$1"); new=$2
  case "${S2_ORDER:-new-first}" in
    orig-first) printf '%s %s' "$old" "$new" ;;
    new-first) printf '%s %s' "$new" "$old" ;;
    seed) local k s; for k in $(seq 1 28); do for s in $old $new; do [ "${s#o}" = "$k" ] && printf ' %s' "$s"; done; done ;;
  esac
}

# pool name | point letter | n | t* list, G3 bound and t0 | seeds (o<N> original)
pools() {
  echo "S1-d d 9 2,3|0|8/3 $new_d"
  echo "S1-e e 10 2,3|0| $new_e"
  echo "S1-e-t2345 e 10 2,3,4,5|0|10/3 $new_e"
  echo "S2-d d 9 2,3|0|8/3 $(s2_files "$old_d" "$new_d")"
  echo "S2-e-t2345 e 10 2,3,4,5|0|10/3 $(s2_files "$old_e" "$new_e")"
  echo "S3-d-desktop d 9 2,3|0|8/3 5"
  echo "S3-d-laptop d 9 2,3|0|8/3 14 15"
  echo "S3-d-macmini d 9 2,3|0|8/3 21 22 23 24"
  echo "S3-e-desktop e 10 2,3,4,5|0|10/3 6 7"
  echo "S3-e-laptop e 10 2,3,4,5|0|10/3 16 17"
  echo "S3-e-macmini e 10 2,3,4,5|0|10/3 25 26 27 28"
}

mkdir -p "$OUT/$mode/producer" "$OUT/$mode/second"
want=("$@")
pools | while read -r name point n args seeds; do
  if [ ${#want[@]} -gt 0 ]; then
    keep=0; for w in "${want[@]}"; do [ "$w" = "$name" ] && keep=1; done
    [ $keep = 1 ] || continue
  fi
  files=$(list "$point" $seeds)
  tstars=${args%%|*}; rest=${args#*|}; g3=${rest%%|*}; t0=${rest#*|}
  extra=("$tstars" "$g3"); [ -n "$t0" ] && extra+=("$t0")
  for who in producer second; do
    if [ $who = producer ]; then exe="$BIN/dispersion_fit_$suffix"; cmd=("$exe" kappa "$n" 8 "$files" "${extra[@]}")
    else exe="$BIN/reduce_independent_$suffix"; cmd=("$exe" "$n" 8 "$files" "${extra[@]}"); fi
    echo "$(date -u '+%H:%M:%S') $mode $who $name start"
    ( ulimit -v 524288; nice -n 19 /usr/bin/time -f 'resource: %e s wall, %U s user, %M KiB peak resident' \
        "${cmd[@]}" > "$OUT/$mode/$who/$name.txt" 2> "$OUT/$mode/$who/$name.err" )
    echo "$(date -u '+%H:%M:%S') $mode $who $name exit $? $(tail -1 "$OUT/$mode/$who/$name.err")"
  done
done
