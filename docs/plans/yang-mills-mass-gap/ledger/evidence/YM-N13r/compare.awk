# Compare the independent receipt (first file) to the archived stage-1 report.
# Absolute and relative discrepancies use the precision of the independent receipt.
function check(key, value, printed,   d,rel,ulp,parts) {
    if (!(key in count)) labels[++groups]=key
    count[key]++
    if (value=="" || printed=="") { print "missing value", key; failed=1; return }
    d=value-printed
    if (d<0) d=-d
    rel=printed==0 ? d : d/(printed<0 ? -printed : printed)
    if (d>absmax[key]) absmax[key]=d
    if (rel>relmax[key]) relmax[key]=rel
    split(printed,parts,/\./)
    ulp=10^(-length(parts[2]))
    if (d>0.500001*ulp || (ulp==1 && d!=0)) {
        print "beyond rounding", key, value, printed
        failed=1
    }
}
function numbers(s,a,   f,n,i,m) {
    gsub(/[^0-9.+-]+/," ",s)
    n=split(s,f,/[[:space:]]+/)
    for(i=1;i<=n;i++) if(f[i]~/[0-9]/) a[++m]=f[i]
    return m
}
BEGIN {
    split("j z weight runs blocks plain.mean plain.se plain.tau integrated.mean integrated.se integrated.tau",nodekey," ")
    split("log_r log_se r deficit deficit_se",sumkey," ")
    split("first first_se second second_se difference_z",splitkey," ")
}
FNR==NR {
    if ($1=="node" && $2~/^[0-9]+$/) for(i=1;i<=11;i++) node[$2,i]=$(i+1)
    if ($1=="pair" && $2!="z") { for(i=1;i<=3;i++) pair[np,i]=$(i+1); np++ }
    if ($1=="summary" && $2!="estimator") {
        for(i=1;i<=3;i++) summary[$2,i]=$(i+2)
        summary[$2,4]=$7; summary[$2,5]=$8
    }
    if ($1=="decision") { lower=$3; upper=$4; verdict=$5 }
    if ($1=="split" && $2!="group") { for(i=1;i<=5;i++) diag[nd,i]=$(i+2); nd++ }
    if ($1=="threshold") { algebraic=$5; ucut=$7 }
    if ($1=="scalar") { model[1]=$2; model[2]=$3; model[3]=$4; model[4]=$6 }
    next
}
$1~/^[0-9]+$/ && NF==11 {
    for(i=1;i<=11;i++) check("node." nodekey[i],node[$1,i],$i)
    nn++; next
}
$1~/^z=/ {
    sub(/^z=/,"",$1); sub(/:$/,"",$1)
    check("pair.z",pair[nq,1],$1); check("pair.sum",pair[nq,2],$2)
    check("pair.se",pair[nq,3],$4); nq++; next
}
$1=="plain:" || $1=="integrated:" {
    label=$1; sub(/:$/,"",label)
    s=$0; sub(/^.*log r = /,"",s); sub(/1 - r = /,"",s)
    if(numbers(s,vals)!=5) failed=1
    for(i=1;i<=5;i++) check("summary." sumkey[i],summary[label,i],vals[i])
    ns++; next
}
$1=="diagnostic," {
    s=$0; sub(/^.*log r = /,"",s)
    if(numbers(s,vals)!=5) failed=1
    for(i=1;i<=5;i++) check("split." splitkey[i],diag[ndref,i],vals[i])
    ndref++; next
}
$1=="H6-a0:" && /interval/ {
    s=$0; sub(/^.*1 - r = /,"",s)
    if(numbers(s,vals)!=4) failed=1
    check("decision.deficit",summary["integrated",4],vals[1])
    check("decision.se",summary["integrated",5],vals[2])
    check("decision.lower",lower,vals[3]); check("decision.upper",upper,vals[4])
    if ($NF!=verdict) failed=1
    nv++; next
}
/^scalar model/ {
    s=$0; sub(/^.*1 - r = /,"",s)
    if(numbers(s,vals)!=4) failed=1
    for(i=1;i<=4;i++) check("model." (i==4 ? "U" : "deficit" i),model[i],vals[i])
    nm++; next
}
/^necessary for/ {
    s=$0; sub(/^.*1 - r <= /,"",s); sub(/ for every.*/,"",s)
    check("threshold.one",algebraic,s); check("threshold.three",ucut,$NF); nt++
}
END {
    if(nn!=24 || nq!=12 || ns!=2 || ndref!=3 || nv!=1 || nm!=1 || nt!=1) failed=1
    print "column count max_abs_difference max_relative_difference"
    for(i=1;i<=groups;i++) {
        k=labels[i]; printf "%-25s %2d %.9g %.9g\n",k,count[k],absmax[k],relmax[k]
    }
    if(failed) exit 1
    print "All compared values match at the archived precision."
}
