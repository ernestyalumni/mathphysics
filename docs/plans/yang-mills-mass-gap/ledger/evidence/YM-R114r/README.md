# YM-R114r evidence

The original five sources and their reference outputs are in the sibling directory `YM-R114/` at `b0b31e2`. The pre-comparison paper derivation is in `independent-derivation.md`. The new test `exact_models.rs` uses only the Rust standard library. It compares products of integers with base-$2^{32}$ limbs. Integer powers replace logarithms throughout.

## Reproduction

Run in Bash from the repository root. Set `OUT` to the private build and output directory. CPU 0 belonged to the allowed affinity set for this run. The processes ran sequentially at nice level 19, bound to one logical CPU, with one code-generation unit and the BFD linker. The compiler was rustc 1.97.1 (8bab26f4f), LLVM 22.1.6.

```sh
set -eu
: "${OUT:?set OUT to the private output directory}"
mkdir -p "$OUT"
export TMPDIR="$OUT"
P=docs/plans/yang-mills-mass-gap
for name in area_extend transverse november_gate november_lemma upper_gap; do
    nice -n 19 taskset -c 0 rustc -O -C codegen-units=1 -C link-arg=-fuse-ld=bfd \
        "$P/ledger/evidence/YM-R114/$name.rs" -o "$OUT/$name"
    nice -n 19 taskset -c 0 "$OUT/$name" > "$OUT/$name.txt"
    cmp "$OUT/$name.txt" "$P/ledger/evidence/YM-R114/$name.txt"
done
nice -n 19 taskset -c 0 rustc -O -C codegen-units=1 -C link-arg=-fuse-ld=bfd \
    "$P/ledger/evidence/YM-R114r/exact_models.rs" -o "$OUT/exact_models"
nice -n 19 taskset -c 0 "$OUT/exact_models" > "$OUT/exact_models.txt"

for name in area_extend transverse november_gate november_lemma upper_gap exact_models; do
    source="$P/ledger/evidence/YM-R114/$name.rs"
    if test "$name" = exact_models; then source="$P/ledger/evidence/YM-R114r/$name.rs"; fi
    nice -n 19 taskset -c 0 rustc -O -C overflow-checks=yes -C codegen-units=1 \
        -C link-arg=-fuse-ld=bfd "$source" -o "$OUT/$name-checked"
    nice -n 19 taskset -c 0 "$OUT/$name-checked" > "$OUT/$name-checked.txt"
    cmp "$OUT/$name.txt" "$OUT/$name-checked.txt"
done
```

All eleven byte comparisons succeeded. The five archived outputs end with `ALL CHECKS PASSED`. The six rows identify the freshly computed stdout streams.

| Program | Bytes | SHA-256 |
|---|---:|---|
| `area_extend` | 1308 | `56bc45566b06c21c96582f4dd229a3e6813777e3ee3d776a89574e2fab5fca33` |
| `transverse` | 1027 | `caf44b494e075c9012664e24afdad29d33220df10dec5ceafb8e1ade69bfa0df` |
| `november_gate` | 773 | `6490bf7f805a6490af0f1b392f5db6dd4b45cfa8b55760545e1fc77909494f0f` |
| `november_lemma` | 3162 | `1521681b85605b694336f04f52ff02185f155a3c39ba275e78899c6c8409b8a9` |
| `upper_gap` | 599 | `5e6187e8b129b85cf4a71229e29cfd2e58655c39a9dfd1157f7c05c45874398f` |
| `exact_models` | 518 | `aa037363502561fe9c1b2050aa59a953f459833912db8e4cb75217ec0acf3069` |

The independent stdout was

```text
two-dimensional Z2: 20 oriented boxes, 20 exchange checks, 20 sharp equalities
three interacting lines: 20 oriented boxes, 20 exchange checks, 0 sharp equalities
unequal sector spectra: 20 oriented boxes, 20 exchange checks, 0 sharp equalities
slice multiplicities: 20 oriented boxes, 20 exchange checks, 0 sharp equalities
integer surface (R=2,D=3): strict transverse decrease
slice sum n=2, d=4: 2*p(3) > 3*p(2)
slice sum n=4, d=8: 2*p(3) > 3*p(2)
fractional constant: both seed comparisons hold, U(5,11) < 13 log 2
```

The body of the review gives the spectral constructions, the conditions checked at the seed and the integer comparisons. It also derives the unbounded-factor transverse obstruction as a family. A finite program run alone establishes only the individual cases tested.

## Source versions

The tube declaration and its existing receipt are in `YM-R107/TwoDirectionAt.lean` and `YM-R107/TwoDirectionAt.check.txt`. The four-dimensional frozen-width declarations are in `YM-R112/SeedAllWidths.lean`. The two transfer thresholds are in `formal/YMFormal/ShortSide.lean` and `formal/YMFormal/CollisionSeed.lean` relative to the plan. Source and existing receipts were read without building Lean.

The wide-torus input was read as a Git object from the assigned worktree. The second command retrieves the exact text used if the source branch advances.

```sh
git show ym/YM-R118-claude-wide-tori:docs/plans/yang-mills-mass-gap/notes/YM-R118-wide-tori-area-law.md
git show 452c13a2cb5bb1ce682f70e905781e75953629fd
```
