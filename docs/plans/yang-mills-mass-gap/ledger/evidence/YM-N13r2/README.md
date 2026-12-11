# YM-N13r2 reduction evidence

The preregistered measurement is YM-N13 at `fee722d`. The independent stage-2 specification was committed at `6b7ab5d1`. The blind numerical receipt and audit note were committed together at `8907ace2`. [Audit note](../../../notes/YM-N13r2-codex-stage2-audit.md)

## Replay

Run the following Bash function from the repository root. Supply the combined run directory, the job list for replicas 0–1, the job list for replicas 2–3, and an existing private output directory as absolute paths. The output directory must be separate from the inputs. The reduction used Linux, rustc 1.97.1, the Rust standard library and the system math library. The independent arithmetic check uses Python 3.10 or later with its standard library. Set `AUDIT_CPU` if the first allowed CPU is different from zero.

```bash
replay_stage2() (
    set -euo pipefail
    export LC_ALL=C
    local input=$1 jobs01=$2 jobs23=$3 out=$4
    local ev=docs/plans/yang-mills-mass-gap/ledger/evidence/YM-N13r2
    local -a one=(nice -n 19 taskset -c "${AUDIT_CPU:-0}")

    "${one[@]}" rustc --edition 2021 -O -C codegen-units=1 "$ev/audit.rs" -o "$out/audit"
    "${one[@]}" "$out/audit" "$input" "$jobs01" "$jobs23" > "$out/numbers.txt" 2> "$out/validation.err"
    test ! -s "$out/validation.err"
    cmp "$ev/numbers.txt" "$out/numbers.txt"
    "${one[@]}" python3 "$ev/check.py" "$out/numbers.txt" "$ev/../YM-N13r/stage1.txt" "$input"

    local label
    for label in H6-a0 H6-a01 H6-a012; do
        (cd "$input" && "${one[@]}" sha256sum "$label"-k*-r*.tsv) > "$out/$label.sha256"
    done
    (cd "$out" && "${one[@]}" sha256sum H6-a0.sha256 H6-a01.sha256 H6-a012.sha256 numbers.txt)
)
replay_stage2 "$input_dir" "$jobs_01" "$jobs_23" "$private_output"
```

The manifest lines are GNU `sha256sum` output on bare filenames expanded in bytewise order. The first digest matches the frozen stage-1 bytewise digest. The latter two identify the additional stage-2 inputs seen by the auditor. Each manifest and the binary remain private.

| File | SHA-256 |
|---|---|
| H6-a0.sha256 | `6c46bdd04d4b9456f7e1da2d779a997cb1221bd46f5f45f26d6a14e81c2fcf5f` |
| H6-a01.sha256 | `c1ba7b34c421c9391a9a51ee9e0bdaf318b95cf73fed60fff536757d9ac3fe7b` |
| H6-a012.sha256 | `70407c44f8da1f4928098928e106ea78166b3812e5b3f91a7b8192e45b4fb834` |
| numbers.txt | `95024ceda839bcfc06cf970502e016bd8d1958d2fea2316f34542ba42d886b92` |

The independent check sums every block with Python's compensated `fsum`, averages each run, pairs opposite nodes and applies tabulated Gauss–Legendre weights. It checks both node means, log ratios and $U$ values against the receipt, assembles log errors from the reported node errors and checks both $U$ errors by central finite differences. For stage 1 it compares the node columns, both summary rows and three integrated split rows at the archived decimal precision.

## Reading the numerical receipt

Each line in `numbers.txt` contains a unique key, an equals sign and one value. Floating-point values have 18 significant digits. Node indices follow increasing $z$ from 00 through 23. Mirror index 00 pairs nodes 11 and 12. The primary prefix is `integrated`.

| Example key | Quantity |
|---|---|
| `grid.00.weight` | Registered quadrature weight reconstructed by the auditor |
| `integrated.H6-a01.node.00.mean.se` | Autocorrelation-adjusted standard error of a pooled node mean |
| `plain.H6-a012.log_r` | Three-plane plain log ratio |
| `integrated.H6-a012.deficit.hi` | Upper endpoint for the three-plane deficit |
| `integrated.H6-a012.decision.algebraic` | Verdict at the unrounded algebraic cutoff |
| `integrated.H6-a01.split.machine.pull` | Difference of machine-subset log ratios divided by its combined error |
| `integrated.H6-a01.half.node00.rep0.pull` | First minus second half for a single chain, in combined standard errors |
| `integrated.H6-a01.mirror.00.sum` | Sum of the integrand estimates at the innermost positive and negative nodes |
| `integrated.H6-a01.trapezoid.difference.se` | Correlated error for changing the quadrature on the same data |
| `integrated.U.jackknife_se` | Nonlinear stratified batch jackknife error |
| `integrated.U.p_below` | One-sided probability in the specified unconstrained normal model |

## Input-rejection control

After replay, run this Bash function with the same arguments. It creates a fresh private directory. The original run files are only read. One two-plane slot is replaced by an unregistered replica, one copy loses its last block, a third contains a nonfinite observation, a fourth repeats another run's seed, and a fifth has data after its completion record. The six rejected registered slots include both files carrying the duplicate seed.

```bash
check_rejection() (
    set -euo pipefail
    local input=$1 jobs01=$2 jobs23=$3 out=$4
    local -a one=(nice -n 19 taskset -c "${AUDIT_CPU:-0}")
    local view path name rc=0
    view=$(mktemp -d "$out/rejection.XXXXXX")
    for path in "$input"/H6-a*-k*-r*.tsv; do
        name=${path##*/}
        case "$name" in
            H6-a01-k0-r0.tsv) ln -s "$path" "$view/H6-a01-k0-r9.tsv" ;;
            H6-a01-k1-r0.tsv) "${one[@]}" awk 'NR != 8752' "$path" > "$view/$name" ;;
            H6-a01-k2-r0.tsv) "${one[@]}" awk 'NR == 3 {$2="NaN"} {print}' "$path" > "$view/$name" ;;
            H6-a01-k3-r0.tsv) "${one[@]}" sed '1s/seed=150020300 /seed=150020301 /' "$path" > "$view/$name" ;;
            H6-a01-k4-r0.tsv) "${one[@]}" awk '{print} END {print "8750 0 0"}' "$path" > "$view/$name" ;;
            *) ln -s "$path" "$view/$name" ;;
        esac
    done
    "${one[@]}" "$out/audit" "$view" "$jobs01" "$jobs23" > "$out/rejection.txt" 2> "$out/rejection.err" || rc=$?
    test "$rc" -eq 2
    for key in validation.H6-a0.status=complete validation.H6-a01.status=incomplete \
               validation.H6-a012.status=complete validation.valid_files=282 decision.stage2=incomplete; do
        grep -Fx "$key" "$out/rejection.txt"
    done
    for token in H6-a01-k0-r9.tsv H6-a01-k0-r0.tsv H6-a01-k1-r0.tsv H6-a01-k2-r0.tsv \
                 H6-a01-k3-r0.tsv H6-a01-k3-r1.tsv H6-a01-k4-r0.tsv; do
        grep -F "$token" "$out/rejection.err" > /dev/null
    done
    if grep -Eq '^(integrated|plain)\.U=' "$out/rejection.txt"; then return 1; fi
)
check_rejection "$input_dir" "$jobs_01" "$jobs_23" "$private_output"
```
