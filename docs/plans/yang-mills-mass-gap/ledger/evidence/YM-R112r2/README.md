# YM-R112r2 review evidence

Run from the repository root with the review files present. Set `YM_REVIEW_OUTPUT` to an existing private output directory. The recorded computations used Python 3.10.12, rustc 1.97.1 and CPU 0 at nice level 19. The two review programs use the Python standard library. The earlier interval program uses the existing mpmath installation.

## Model tests, scale tests and replays

```sh
set -e
out=${YM_REVIEW_OUTPUT:?set the existing private output directory}
plan=docs/plans/yang-mills-mass-gap
nice -n 19 taskset -c 0 python3 -B "$plan/ledger/evidence/YM-R112r2/thin_widths.py" > "$out/thin_widths.txt"
nice -n 19 taskset -c 0 python3 -B "$plan/ledger/evidence/YM-R112r2/scale_checks.py" > "$out/scale_checks.txt"
nice -n 19 taskset -c 0 env TMPDIR="$out" rustc -O -C codegen-units=1 -C llvm-args=-threads=1 -C link-arg=-Wl,--threads=1 "$plan/ledger/evidence/YM-R112/cost_growth.rs" -o "$out/cost_growth"
nice -n 19 taskset -c 0 "$out/cost_growth" > "$out/cost_growth.replay.txt"
cmp "$out/cost_growth.replay.txt" "$plan/ledger/evidence/YM-R112/cost_growth.txt"
nice -n 19 taskset -c 0 python3 -B "$plan/ledger/evidence/YM-R107/seed_constants_interval.py" > "$out/seed_constants_interval.txt"
cmp "$out/seed_constants_interval.txt" "$plan/ledger/evidence/YM-R107/seed_constants_interval.report.txt"
```

`thin_widths.py` computes each ordered row using the natural logarithm of a rational times a rational multiplier. With $h=(v-1)/(v+1)$ it encloses $\log v$ between rational sums for $2\operatorname{atanh}(h)$. The calculation rounds $h$ outward to a grid with spacing $10^{-100}$. Summing through degree 23 leaves a tail of at most $2h^{25}/[25(1-h^2)]$ at the upper endpoint. Each cost enclosure has relative width below $10^{-12}$. The right sides use both directed endpoints of the **actual** seed. The program certifies strict inequalities by comparing disjoint intervals and seed equalities by identical exact expressions. The reviewed table reports every ordered case in the output.

`scale_checks.py` measures widths in units of $t$. It finds the least dyadic $s$ in (b) and (c) by the rational comparisons $A\theta^s\le1$ and $A^2\theta^s\le1$. It checks both width branches, all three relations to each threshold ($A\theta=1$ and $A^2\theta=1$), and the single-log majorant by squaring its two positive sides. The mathematical proof for arbitrary real caps and seeds is in the review.

## Checks on the Gaussian determinants

The first review's independent determinant implementation is in its evidence folder as `gaussian_box.py`. Read its Git blob by content ID. The comparison includes every ordered tuple of sides in $\{1,2,4,8\}^4$ and additional checks of the elongated boxes by a strip recurrence and fraction-free elimination.

```sh
git cat-file blob 819adbaaf4f9d4389882cd595c3f94c2823f8b6c > "$out/gaussian_box_v1.py"
nice -n 19 taskset -c 0 env PYTHONPATH="$out:$plan/ledger/evidence/YM-R112r2" python3 -B - <<'PY' > "$out/determinants.txt"
from itertools import product
from gaussian_box_v1 import determinant, strip_determinant, position_determinant
from thin_widths import gaussian_det
count = 0
for box in product((1, 2, 4, 8), repeat=4):
    assert gaussian_det(box, 2048) == determinant(box, 2048)
    count += 1
for n in (1, 2):
    for a in (n, 2*n):
        short = (a, 2*n, 2)
        box = (*short, 16)
        assert gaussian_det(box, 2048) == strip_determinant(short, 16, 2048)
        if n == 1:
            assert gaussian_det(box, 2048) == position_determinant(box, 2048)
print(count, "four-axis Fourier determinants, four strip determinants and two position determinants matched.")
PY
```

## Source and transcript comparison

The source pins, printed declaration names, reported axioms and compilation marker are checked by the following command. The archived transcripts supply the evidence for kernel acceptance.

```sh
nice -n 19 taskset -c 0 python3 -B - <<'PY' > "$out/lean_receipt.txt"
from hashlib import sha256
from pathlib import Path
from subprocess import check_output
direc = Path("docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R112")
for name in ("SeedAllWidths", "CostGrowth"):
    path = direc / (name + ".lean")
    source = path.read_bytes()
    assert source == check_output(["git", "show", "f36ea6f:" + str(path)])
    digest = sha256(source).hexdigest()
    log = (direc / (name + ".check.txt")).read_text().splitlines()
    assert log[1].split()[0] == digest
    assert log[-1] == "COMPILED " + path.name
    declarations = [s.split()[-1] for s in source.decode().splitlines()
                    if s.startswith("#print axioms ")]
    axioms = "[propext, Classical.choice, Quot.sound]"
    assert log[2:-1] == [f"'{d}' depends on axioms: {axioms}" for d in declarations]
    print(path.name, digest, len(declarations), "named axiom reports match")
PY
sha256sum "$out/thin_widths.txt" "$out/scale_checks.txt" "$out/determinants.txt" "$out/lean_receipt.txt" "$out/cost_growth.replay.txt" "$out/seed_constants_interval.txt"
```

| Output | SHA-256 | Result |
|---|---|---|
| `thin_widths.txt` | `e335562b959615955f7446e0b1c9a882984f4847c7079c8bd809cf56f8194a8d` | 58 comparisons in 29 ordered cases, including nine seed equalities |
| `scale_checks.txt` | `3b59f3e1a350291072f7013e1dc58340ea62d0a7b02c3ee92f93af52c305db75` | (a) 6,604 comparisons on its sufficient condition, (b) and (c) 1,022 each |
| `determinants.txt` | `544b38432b03b4ecd831eef2d9e29354f1b2b96d84dd29932028f70c0731374a` | All 262 cross-checks passed |
| `lean_receipt.txt` | `9c355a23d128d76a076c7ed3a23567aac2fe82b641727f9556b2fa01cd21ce90` | Both file digests and all six printed axiom lists matched |
| `cost_growth.replay.txt` | `f9c46454e75607cbbf7c0fe6f84a8fe3182cd5225b3f642219d287240fc7939e` | Byte-identical to the author's Lemma 1 output |
| `seed_constants_interval.txt` | `a123bf05cd0ef7b632a2e68e30367cf551e115ac9297d311b41a5f2fc1cb6bfc` | Byte-identical to the YM-R107b interval report |
