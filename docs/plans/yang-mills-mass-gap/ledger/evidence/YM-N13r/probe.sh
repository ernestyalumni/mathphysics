#!/usr/bin/env bash
# Synthetic data only. All files and binaries are supplied or created under a private build directory.
set -euo pipefail
: "${1:?usage: probe.sh BUILD_DIR STAGE1_AUDIT_RECEIPT}" "${2:?missing receipt}"
binary=$1/target/release/examples/twist_three
scratch=$(mktemp -d "$1/probe.XXXXXX")
for p in 1 2 3; do
    case $p in 1) axes=0 ;; 2) axes=01 ;; 3) axes=012 ;; esac
    # Each chain has eight rows, no run header, a premature marker and repeated block indices.
    # Means 0.001 p^2, alternating offsets +/- 0.001 p.
    awk -v p="$p" 'BEGIN {
        print "# done"
        for (i=0;i<8;i++) printf "0\t%.6f\t%.6f\n", .001*p*(p+(-1)^i), .001*p*(p+(-1)^i)
    }' > "$scratch/template-$p"
    for j in {0..23}; do
        for r in {0..3}; do
            if [[ $p == 3 && $j == 0 && $r == 2 ]]; then continue; fi
            ln "$scratch/template-$p" "$scratch/H6-a$axes-k$j-r$r.tsv"
        done
    done
done
"$binary" report "$scratch" > "$scratch/partial.txt"
grep -F 'H6-a012: partial; no decision' "$scratch/partial.txt"
grep -F 'three ratios: not all three labels are complete; no decision' "$scratch/partial.txt"
ln "$scratch/template-3" "$scratch/H6-a012-k0-r9.tsv"
"$binary" report "$scratch" > "$scratch/substitution.txt"
grep -F 'three ratios: U = ' "$scratch/substitution.txt"
# Analytic means and errors of these eight-row series, with a numerical derivative for s_U.
awk '
function flux(a,b,c) { return (1+3*exp(2*a)+3*exp(2*b)+exp(2*c))/8 }
FNR==NR { if($1=="node" && $2~/^[0-9]+$/) w2+=$4^2; next }
/three ratios: U = / {
    beta=2.2841; step=1e-6
    for (p=1;p<=3;p++) log_r[p]=-2*beta*.001*p^2
    u=flux(log_r[1],log_r[2],log_r[3])
    for(p=1;p<=3;p++) {
        log_r[p]+=step; plus=flux(log_r[1],log_r[2],log_r[3])
        log_r[p]-=2*step; minus=flux(log_r[1],log_r[2],log_r[3])
        log_r[p]+=step
        e=beta*.001*p*sqrt(w2/31)
        var+=((plus-minus)*e/(2*step))^2
    }
    se=sqrt(var); lo=u-1.96*se; hi=u+1.96*se; cut=exp(-1/45)
    decision=(lo>=cut ? "SATISFIES" : (hi<cut ? "VIOLATES" : "UNDECIDED"))
    printf "synthetic reference U %.10f se %.10f interval [%.10f, %.10f] %s\n",u,se,lo,hi,decision
    expected=sprintf("= %.5f +- %.5f; interval [%.5f, %.5f]; three-ratio condition %s",u,se,lo,hi,decision)
    if(!index($0,expected)) exit 1
    found=1
}
END { if(!found) exit 1 }
' "$2" "$scratch/substitution.txt"
