# YM-R117r evidence

Run from the repository root with `OUT` set to the existing private build
and output directory. The replay used Rust 1.97.1, one logical CPU, one
code-generation unit and niceness 19. The linker was GNU BFD. The auxiliary
interval replay used the installed Python interpreter and mpmath.

```sh
set -eu
: "${OUT:?Set OUT to the private output directory}"
plan=docs/plans/yang-mills-mass-gap
original="$plan/ledger/evidence/YM-R117"
review="$plan/ledger/evidence/YM-R117r"

nice -n 19 taskset -c 0 rustc -O -C codegen-units=1 -C link-arg=-fuse-ld=bfd "$original/zn_tube.rs" -o "$OUT/zn_tube"
nice -n 19 taskset -c 0 "$OUT/zn_tube" > "$OUT/zn_tube.txt"
cmp "$original/zn_tube.txt" "$OUT/zn_tube.txt"
wc -c < "$OUT/zn_tube.txt"
sha256sum "$original/zn_tube.txt" "$OUT/zn_tube.txt"

prior="$plan/ledger/evidence/YM-R107"
nice -n 19 taskset -c 0 python3 -B "$prior/seed_constants_interval.py" > "$OUT/seed_constants_interval.txt"
cmp "$prior/seed_constants_interval.report.txt" "$OUT/seed_constants_interval.txt"
sha256sum "$OUT/seed_constants_interval.txt"

for test in heisenberg_torus wide_step; do
    nice -n 19 taskset -c 0 rustc -O -C codegen-units=1 -C overflow-checks=yes -C link-arg=-fuse-ld=bfd "$review/$test.rs" -o "$OUT/$test"
    nice -n 19 taskset -c 0 "$OUT/$test" > "$OUT/$test.txt"
    cat "$OUT/$test.txt"
    sha256sum "$OUT/$test.txt"
done
```

| Standard output | SHA-256 | Result |
|---|---|---|
| `zn_tube.txt` | `43140b9c390ca9d65443d4c30341b78220fc9d8c1bbf7ef25b10690f2f82e2ba` | `cmp` exited 0, 12,152 bytes |
| `seed_constants_interval.txt` | `a123bf05cd0ef7b632a2e68e30367cf551e115ac9297d311b41a5f2fc1cb6bfc` | `cmp` exited 0, including $c(1/19)>3.57$ and $c(1/45)>4.47$ |
| `heisenberg_torus.txt` | `5499c10306e673476f0ce9097a5273935dd14b11026a2cc3cd7bcc5613a22e74` | All assertions passed, including a strictly positive vacuum cost and both loop inequalities |
| `wide_step.txt` | `297b6711754dc568762a9ae4b394ccec26e7db8bf208d9c4c58101e7ac5631b6` | The mean logarithmic deficit after the two transverse extensions is at most $22.492006\,r^4$ |

## Independent finite gauge theory

`heisenberg_torus.rs` uses normalized Haar sums on the Heisenberg group
over $\mathbb F_3$. For each of the three possible central twists it
evaluates the handle integral by explicit group multiplication after
convolving the plaquette density. It compares its inverse Fourier sectors
with the independent character formula for all areas 1 through 16. A full
link sum at area 2 also checks the reduction to a handle. A positive vacuum
cost makes the charged fourth-power test sensitive to a missing loss.

| Quantity | Exact result |
|---|---|
| All three twists on $1\times2$, full sum over $27^4$ assignments | $(1634,1631,1631)$ |
| Sector weights at area $V$ | $(40^V+8\cdot2^V,1,1)$ |
| $e^\kappa$ and $e^{\kappa^{(0)}}$ at $1\times2$ | $2669956/2560130$ and $2663424/2560128$ |
| $\rho_1(2,4)/\rho_1(1,2)^4$ | $7093827403776/6553600002048>1$ |
| Normalized fundamental-type loop $\langle W(1\times1)\rangle$ on $2\times2$ | $2522227734/100782077580$ |
| Conjugate winding-pair expectation $C_P$ on the same square | $265113/1866334770$ |

For the last two entries use the degree-three irreducible with central
charge one. Its normalized character vanishes off the center and takes the
values $1,\omega,\omega^2$ there. For the one-plaquette loop, retain the
marked face in the handle integral. The numerator is the integral of
$w(v)\operatorname{Re}\chi(v)/3$ times
$w^{*3}(v^{-1}[g,h])$ over $g,h,v$. For the winding pair, the two
lines bound two cylinders of area 2. With boundary holonomies $u,v$ a
cylinder kernel is $\int w^{*2}(u g v^{-1}g^{-1})\,dg$ by link integration.
Both boundary characters vanish unless $u,v$ are central, so the integral
for each cylinder reduces to $w^{*2}(uv^{-1})$. Writing $f=w^{*2}$ gives
$Z C_P=3(f(1)^2-f(z)^2)/27^2$. The program tests
$\langle W\rangle^2\le9 C_P$ and $C_P\le h(1+h)S$ by integer cross
multiplication.

## Wide-torus constants and source identification

`wide_step.rs` checks the rational comparisons in the mean and maximum
estimates at the largest admissible $r=1/300$. After dividing by the
indicated powers of $r$, the upper estimates in the proof are increasing
in $r$. Thus the comparisons cover every smaller induction step. The test
does not assume any finite-group spectrum.

The following commands identify the source files inspected. The last
digest identifies the version of YM-R118 containing the induction over
all widths of its grid. The historical Lean receipt is
`ledger/evidence/YM-R107/TwoDirectionAt.check.txt` relative to the program
directory.

```sh
sha256sum "$original/zn_tube.rs" "$plan/ledger/evidence/YM-R107/TwoDirectionAt.lean"
git cat-file blob 452c13a2cb5bb1ce682f70e905781e75953629fd | sha256sum
```

| Source | SHA-256 |
|---|---|
| `zn_tube.rs` | `b7b88389c778d69b7aefeca93250d58487e4b6ec3631c338aea391fd8fd7a90e` |
| `TwoDirectionAt.lean` | `5d012cf6d92e0e6e51edb2ab880fcfffa75f77d1a0ae743f90a505fe43b9fdf4` |
| YM-R118, second version | `9da4327c809ad9b6f512897602613255085c9959d8c560e6324d534eee003086` |
