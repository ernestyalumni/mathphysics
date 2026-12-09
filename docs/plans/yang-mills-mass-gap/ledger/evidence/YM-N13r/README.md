# YM-N13r reduction evidence

`pre-data.md` at `acf3fd2` specifies the estimator before inspection of the samples. `audit.rs` at `d898c84` is the independent replay before inspection of the registered reduction code. Its final version also prints the quadrature, jackknife, replica and probability calculations. It uses Rust's standard library and the system math library for the complementary error function.

## Stage-1 replay

In Bash at the repository root, define the function below. Invoke it with the stage-1 data folder, the list for replicas 0–1, the list for replicas 2–3, and an existing private output directory. Supply absolute paths for these four arguments. Only the first 48 entries of either job list enter the reduction. The input folder must contain exactly the 96 one-plane filenames. CPU 0 was used for this audit. Set `AUDIT_CPU` to another allowed CPU to reproduce it there.

```bash
replay_stage1() (
    set -euo pipefail
    local data=$1 jobs01=$2 jobs23=$3 out=$4
    local plan=docs/plans/yang-mills-mass-gap
    local ev=$plan/ledger/evidence/YM-N13r
    local archived=$plan/ledger/evidence/YM-N13/report-stage1.txt
    local -a one=(nice -n 19 taskset -c "${AUDIT_CPU:-0}")

    "${one[@]}" rustc --edition 2021 -O -C codegen-units=1 "$ev/audit.rs" -o "$out/audit"
    "${one[@]}" "$out/audit" "$data" "$jobs01" "$jobs23" > "$out/stage1.txt"
    "${one[@]}" awk -f "$ev/compare.awk" "$out/stage1.txt" "$archived" > "$out/comparison.txt"
    diff -u "$ev/stage1.txt" "$out/stage1.txt"
    diff -u "$ev/comparison.txt" "$out/comparison.txt"

    # Sort the manifest in the collation that reproduces the archived digest.
    (cd "$data" && "${one[@]}" sha256sum H6-a0-k*-r*.tsv) > "$out/manifest.txt"
    LC_ALL=en_US.utf8 sort -k2 "$out/manifest.txt" | sha256sum
    LC_ALL=C sort -k2 "$out/manifest.txt" | sha256sum

    CARGO_TARGET_DIR="$out/target" "${one[@]}" cargo build --release --offline -j 1 \
        --manifest-path Rust/lattice-gauge/Cargo.toml --example twist_three
    local view name j r
    view=$(mktemp -d "$out/replay.XXXXXX")
    for j in {0..23}; do
        for r in {0..3}; do
            name=H6-a0-k$j-r$r.tsv
            ln -s "$data/$name" "$view/$name"
        done
    done
    "${one[@]}" "$out/target/release/examples/twist_three" report "$view" > "$out/production.txt"
    sed '1,2d' "$archived" | diff -u - "$out/production.txt"
    "${one[@]}" bash "$ev/probe.sh" "$out" "$out/stage1.txt" > "$out/probe.txt"
    diff -u "$ev/probe.txt" "$out/probe.txt"
)
replay_stage1 "$stage1_folder" "$jobs_01" "$jobs_23" "$private_output"
```

The two manifest digests in command order are
`4157a277dd23fc32bb0d7edfd22054fb3cea1b07697c7cb0dcbad62f27bd3106` (archived) and
`6c46bdd04d4b9456f7e1da2d779a997cb1221bd46f5f45f26d6a14e81c2fcf5f` (bytewise collation). Both identify the same 96 file hashes.

`comparison.txt` gives the maximum absolute and relative differences from the printed reference in each column. The check uses the high-precision decimal values in `stage1.txt`, with the printed reference as the relative denominator. The production report body also matches byte for byte. Its first two archival lines are provenance supplied with the reading.

`probe.sh` generates short deterministic series in a fresh private directory to test the production acceptance gate. It checks the partial-label behavior, substitutes an unregistered replica, and compares the resulting three-ratio arithmetic with an analytic mean and a numerical derivative. The values in `probe.txt` describe synthetic inputs only.
