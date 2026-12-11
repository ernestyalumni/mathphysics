# Exact replay receipt for YM-R120r and YM-R114br

## Archived controls

From the repository root, the following is a portable equivalent of the serial replay. Set `out` to an existing scratch output directory. The six original, three corrected and twelve off-grid controls each returned zero and produced a byte-for-byte match. The Rust programs include exact arithmetic and, in a few of the original controls, finite floating-point checks.

```sh
set -eu
base=docs/plans/yang-mills-mass-gap/ledger/evidence
for family in YM-R114b YM-R120 YM-R114; do
  for src in "$base/$family"/*.rs; do
    name=$(basename "$src" .rs)
    nice -n 19 rustc -O "$src" -o "$out/$family-$name"
    nice -n 19 "$out/$family-$name" > "$out/$family-$name.out"
    cmp "$out/$family-$name.out" "${src%.rs}.txt"
  done
done
```

| Packet | Control | Bytes | SHA-256 of reproduced stdout |
|---|---|---:|---|
| YM-R114b | fractional_seed | 267 | `2e47ecf7fc58ac4e0934b1bfbaac64904f495083c73243d645a467dba2f70736` |
| YM-R114b | sign_fixed | 386 | `d6bba4600cd5de1576c64cfa0680406974accd8e4e8cec102af368cc3d4c733f` |
| YM-R114b | trace_class | 2040 | `0f30ba3265edc9db685bf7b35a38e6b9f70aa10ae9cdd017403eb15f9bc9b43d` |
| YM-R120 | dominant_mult | 838 | `1c2e89a593b2da2e68dc5ca5241a6988fdaa1b2dd1f98f9ea1ed87826a87f4cc` |
| YM-R120 | offgrid_period | 416 | `c58ad59189e6c04067c25fa869f48445e5f032a3b1c63962ac697a30ea88f1b3` |
| YM-R120 | plane_coeff | 2264 | `f5dcea76a7e388c9029733073a06dc6fb0ba191aeaf900a5ec338e5d64173429` |
| YM-R120 | positive_traces | 5664 | `4a7765f0085e8e0f3f7f0fb3674498a33287588e237af286055d8da3188eb1fc` |
| YM-R120 | pure_factor_counter | 1382 | `2f8d600b93642988e1d7e260ce4b2095814644cebc044dd60a91f5d94f571a58` |
| YM-R120 | pure_factor_family | 3852 | `24595f8d97fd365b855acb4f6d3aa21389ed94e8f94c1184db8e8a17ee1a19f2` |
| YM-R120 | pure_factor_pairs | 3715 | `ec904a6bc3d22632aa27fac3c22e138f85fb7d3aa1420cdf9d70ff3e37ac70f3` |
| YM-R120 | pure_factor_singles | 1451 | `dde33cad64d6caccb06522129329d71a9277f48bab8612e7479eb73ae4296608` |
| YM-R120 | pure_factor_sumexp | 1229 | `950ab7c4cff6ad5ccf0842057dff3bf6ee00423f4e4aca206dc98357a21ccc36` |
| YM-R120 | pure_factor_sym | 1494 | `9340124aeb0d3bcf5ea11af6c9da7ad865551a1d275b264ed9299d78fbb7977f` |
| YM-R120 | pure_factor_triples | 2787 | `5aabaf9e8590fe33f98f4f0f1bee968b541742605fc9e47c0b28a7b545b6614a` |
| YM-R120 | seed_monotone | 225 | `b92de98c6bbc75b1f7dc4c983cefdc2121226c7f564b11e4abf544d7481772a1` |
| YM-R114 | area_extend | 1308 | `56bc45566b06c21c96582f4dd229a3e6813777e3ee3d776a89574e2fab5fca33` |
| YM-R114 | november_gate | 773 | `6490bf7f805a6490af0f1b392f5db6dd4b45cfa8b55760545e1fc77909494f0f` |
| YM-R114 | november_lemma | 3162 | `1521681b85605b694336f04f52ff02185f155a3c39ba275e78899c6c8409b8a9` |
| YM-R114 | transverse | 1027 | `caf44b494e075c9012664e24afdad29d33220df10dec5ceafb8e1ade69bfa0df` |
| YM-R114 | upper_gap | 599 | `5e6187e8b129b85cf4a71229e29cfd2e58655c39a9dfd1157f7c05c45874398f` |
| YM-R114 | weight_gap | 505 | `9a76086008e16182a499274bd2e2b999269ed9be633abe95d44c1692de18ea19` |

## Subsequent width construction

The independent paper reconstruction preceded inspection of the Rust implementation. In the checkout containing YM-R128, the source SHA-256 of `Rust/exact-transfer/examples/ym_r128_width.rs` was `345711545c89ec7b1eda13667f1fc3e85e357a8699d012cea4aa2b227038eceb`. The precomputation design `ledger/evidence/YM-R128/design.md` had SHA-256 `00fa4bbb6b3b9a82039e47d31383cf6b61ed9f0710e9c0bda1b245b99212675d`. The registered predictions were present before the run. The program returned zero. With an external Cargo target directory, the command from `Rust/exact-transfer` was

```sh
nice -n 19 env CARGO_BUILD_JOBS=1 CARGO_TARGET_DIR="$out/target" cargo run --offline --example ym_r128_width
```

Its four lines of stdout had SHA-256 `2c028d0ff22db069d3c4a7270372ebffddd67590f9857ca96b399cb6c9d8ab82`.

```text
seed: four equal costs; exact sufficient upper-bound slack positive
permutation checks: 24
width 3: positive exact difference; pair witness 1209 bits, denominator 1379 bits; full ratio equals pair ratio to power 8
width 4: positive exact difference; pair witness 1634 bits, denominator 1857 bits; full ratio equals pair ratio to power 8
```

## Independent checks registered by this review

The rational recurrence and its predictions were committed in `a50e0c64`. In the repository root run

```sh
nice -n 19 python3 -B docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R120r/width_controls.py
```

It returned zero, with stdout SHA-256 `6b9ad8b1d194828e98ed9641f3126bbe43e97df2721dfdc035d12df35ff1cbb2`.

```text
rational trace recurrence: 4 short-axis ratios and 24 distinct tuples agree
width 3: strict, full/pair relation exact, numerator difference 1209 bits
width 4: strict, full/pair relation exact, numerator difference 1634 bits
width 5: strict, full/pair relation exact, numerator difference 2105 bits
width 6: strict, full/pair relation exact, numerator difference 2113 bits
gas: 8L u^2 exceeds 9/160 on the registered box
sum-of-sides example (3,2,1): cost exceeds 1/80
weight 3/2: seed floor and four exact oriented comparisons agree
```
