# Evidence for YM-R112r

The commands below run from the repository root at base `884a0b6` with the review files present. Set `YM_REVIEW_OUTPUT` to the existing private output directory. Each calculation ran on one CPU at nice level 19. The Rust compiler was 1.97.1. Python was 3.10.12 with the existing mpmath installation. Both independent tests require only the standard library. The Gaussian test compares integers and rational numbers before computing any logarithms for display.

```sh
plan=docs/plans/yang-mills-mass-gap
out=${YM_REVIEW_OUTPUT:?set the private output directory}
nice -n 19 taskset -c 0 env TMPDIR="$out" rustc -O -C codegen-units=1 -C link-arg=-Wl,--threads=1 "$plan/ledger/evidence/YM-R112/cost_growth.rs" -o "$out/cost_growth"
nice -n 19 taskset -c 0 "$out/cost_growth" > "$out/cost_growth.replay.txt"
cmp "$plan/ledger/evidence/YM-R112/cost_growth.txt" "$out/cost_growth.replay.txt"
nice -n 19 taskset -c 0 python3 -B "$plan/ledger/evidence/YM-R107/seed_constants_interval.py" > "$out/seed_constants_interval.txt"
cmp "$plan/ledger/evidence/YM-R107/seed_constants_interval.report.txt" "$out/seed_constants_interval.txt"
nice -n 19 taskset -c 0 python3 -B "$plan/ledger/evidence/YM-R112r/gaussian_box.py" > "$out/gaussian_box.txt"
nice -n 19 taskset -c 0 python3 -B "$plan/ledger/evidence/YM-R112r/scale_bounds.py" > "$out/scale_bounds.txt"
sha256sum "$out/cost_growth.replay.txt" "$out/seed_constants_interval.txt" "$out/gaussian_box.txt" "$out/scale_bounds.txt"
```

| Output | SHA-256 | Observation |
|---|---|---|
| Rust replay | `f9c46454e75607cbbf7c0fe6f84a8fe3182cd5225b3f642219d287240fc7939e` | Byte-identical. The largest scaled residual was 6.939e-16. |
| Tube constants | `a123bf05cd0ef7b632a2e68e30367cf551e115ac9297d311b41a5f2fc1cb6bfc` | Byte-identical. The enclosure of the endpoint starts with 3.5724492794491597. |
| Gaussian field | `cb92f462eb6eb1ac12e51f619d903ced945c5ec3448b8b8971de8a1c10b95100` | All 28 grid comparisons and the additional elongated box passed. Eight Fourier determinants also matched real-space elimination. |
| Scale arithmetic | `cf18b29b0091792bf8d7d98e07af6bc33d825536747e2cc7ebbfeaaff5845c83` | All four recurrence coefficients closed in rational arithmetic. Of 3,250 width/cap/seed choices, 1,276 fit the original ceiling scale. All satisfied the estimates using fixed sides. |

For the extra length-16 boxes, real-space elimination gives the cost at time one. A second evaluation uses the polynomial for the determinant of a cycle in the long direction. For each transverse eigenvalue plus the squared mass, denoted by λ, put h₀ = 2, h₁ = 2 + λ and hⱼ₊₁ = (2 + λ)hⱼ − hⱼ₋₁. The periodic determinant in this mode is h₁₆ − 2, by the product over the sixteenth roots of unity. Both time-one determinants match elimination. The same polynomial evaluates the time-two example in the review.

An independent decimal computation of the endpoint and both area coefficients used

```sh
nice -n 19 taskset -c 0 python3 -B - <<'PY' > "$out/endpoint.txt"
from decimal import Decimal as D, getcontext
getcontext().prec = 65
k = 1/D(19)
y = k.exp()-1
c = (2/y).ln()-(1+y*y).ln()-17*k/25
for name, value in (("c", c), ("c/2", c/2), ("(c-k)/2", (c-k)/2)):
    print(name, value)
PY
```

The first independent derivation was recorded before opening the YM-R112 proof or task. The private scratch record has SHA-256 `4bdb41f45671fc1960c853f7c00a4b5c818e8d1ef2339c66c7f57ac03c95a4f8`. Its recurrence and a spectral proof are transcribed in the review. The review cites the Lean declarations by file and line. They were inspected as source.
