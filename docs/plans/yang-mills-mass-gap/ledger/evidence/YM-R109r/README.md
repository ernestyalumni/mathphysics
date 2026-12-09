# YM-R109r independent checks

This directory contains a finite-graph integration oracle and a determinant calculation. The inputs, normalization, and comparison table are in `notes/YM-R109r-codex-review.md` relative to the plan. The program uses Haar probability at every site, exactly one factor $\exp(\kappa S_i^T O_{ij} S_j)$ per bond, and the normalized fundamental character $a_0=\operatorname{Tr}/2$.

## Reproduction

From the repository root, set `REVIEW_OUT` to an existing external scratch directory on the mounted data drive. These commands use the locked, cached dependencies, one CPU and nice level 19. The original runner sends its build report to stderr. Its stdout is the object of the diff.

```sh
set -eu
: "${REVIEW_OUT:?set REVIEW_OUT to the external output directory}"
plan=docs/plans/yang-mills-mass-gap
review=$plan/ledger/evidence/YM-R109r
original=$plan/ledger/evidence/YM-R109
export CARGO_TARGET_DIR="$REVIEW_OUT/target"
nice -n 19 taskset -c 0 cargo build --manifest-path "$review/Cargo.toml" --release --offline --locked -j 1
nice -n 19 taskset -c 0 "$CARGO_TARGET_DIR/release/layer-review" > "$REVIEW_OUT/independent.txt"
nice -n 19 taskset -c 0 bash "$original/run.sh" > "$REVIEW_OUT/replay.txt"
diff -u "$original/output.txt" "$REVIEW_OUT/replay.txt"
nice -n 19 taskset -c 0 python3 "$review/compare.py" "$REVIEW_OUT/independent.txt" "$REVIEW_OUT/replay.txt"
wc -l "$REVIEW_OUT/replay.txt"
sha256sum "$REVIEW_OUT/independent.txt" "$REVIEW_OUT/replay.txt"
```

With Rust and Cargo 1.97.1, the diff was empty across 98 lines. The separate comparison matched all 107 twelve-place values (three control values and thirteen per two-plaquette row). It also checked both ladder coefficients. SHA-256 digests in command order were `1797070a956af274cf5d62b7258b5eb586b907781037511cc1c230d382c83703` and `edae16e739833a797406f6267db5dea72d4f4caa924e50d248c0713e4bea199b`.

## Direct integration on the sphere

Replace each bond exponential by its degree-$D$ Taylor polynomial $P$. For any unit vectors $a,b$ and uniform $s\in S^3$, let $m+n=2r$. The coefficient of $(a\cdot b)^l$ in $\mathbb E[(a\cdot s)^m(b\cdot s)^n]$ is

$$
\frac{\binom m l\binom n l l!\,(m-l-1)!!(n-l-1)!!}{2^r(r+1)!}
$$

when $m-l,n-l$ are even and nonnegative. Other coefficients vanish. This follows by writing a standard four-dimensional Gaussian as its independent radius times $s$, pairing the Gaussian legs, and dividing by the radial moment. Applying the formula successively integrates the internal spins of a two- or three-bond path. Write $K_l$ for the resulting path polynomial.

For the two plaquettes let $A,B$ denote the endpoint spins, $x=A\cdot B$ and $y=A\cdot OB$. The remaining weight is $P(x)K_3(x)K_3(y)$. The cycle instead has $K_2(x)K_2(y)$. Integrate the two remaining spins in the product Haar reference measure. The following moments give the partition integral and both insertions directly. Put $F_r=(2r-1)!!/[2^r(r+1)!]$. Odd total degrees vanish throughout.

| Field | $\mathbb E[x^m y^n]$, $m+n=2r$ |
|---|---|
| Flat | $F_r$ |
| Center twist on one bond | $(-1)^nF_r$ |
| $O=\operatorname{diag}(1,1,-1,-1)$ | $F_r(2r+1)/[(m+1)(n+1)]$ for even $m,n$, zero otherwise |
| One-sided quaternion quarter turn | $(m-1)!!(n-1)!!/[2^r(r+1)!]$ for even $m,n$, zero otherwise |

Indeed, given $A$, set $c=A\cdot O^T A$. The generating function of $(x,y)$ conditional on $A$ has homogeneous term

$$
\frac{(u^2+2cuv+v^2)^r}{4^r r!(r+1)!}
$$

in the variables $u,v$ coupled to $x,y$. The quarter turn has $c=0$. For the diagonal field, the squared projection of $A$ into its first two coordinates is uniform on $[0,1]$, so $c$ is uniform on $[-1,1]$. Integration in $c$ and coefficient extraction give the last two rows. This procedure uses monomials and integer contractions throughout.

For $D\ge 2\kappa$ the absolute one-bond Taylor error is at most $\delta=2\kappa^{D+1}/(D+1)!$. Set $B=3^{\lceil\kappa\rceil}+1$. The code chooses $D$ with $7\delta B^6<10^{-28}$, so both the exact and polynomial factors have modulus at most $B$. Telescoping the product gives $7\delta B^6$ as a common absolute error for each unnormalized integral, including the insertions of modulus at most one. All arithmetic through interval division and rounding is rational. Each reported decimal requires the two enclosure endpoints to round identically. The sampled degrees are 26, 30, 40, 48, 56, 70, 86 and 114.

## Gaussian variances

`src/ladder.rs` builds the signed bond energies on ten vertices, then adds a unit spring between the two observed sites. The determinant ratio of the augmented and original Hessians minus one equals the variance of the endpoint difference. The unsigned network is grounded at the last bottom vertex. The three signed networks are nonsingular. Integer fraction-free elimination checks each division. The review note derives the conversion from these variances to correlations.

## Source anchors

DF is B. Durhuus and J. Fröhlich, *Communications in Mathematical Physics* **75** (1980), 103–151. The supplied 49-page scan has SHA-256 `4d3a4086525c2c5117ed3171eaf798b5ab384af79e8f25ea6cf411f76b3e14d0`. The journal folio is 102 plus the file page. To inspect a formula visually, set `DF_PDF` to the scan and run, for example,

```sh
nice -n 19 pdftotext -layout "$DF_PDF" "$REVIEW_OUT/df.txt"
nice -n 19 pdftoppm -singlefile -gray -scale-to 1250 -f 25 -l 25 -png "$DF_PDF" "$REVIEW_OUT/page-127"
```

N1 is *Exponential decay in two-dimensional classical O(n) models*, source revision `3344da599`. The control report can be read without switching branches.

```sh
git show 0240ceb:$plan/ledger/evidence/YM-R108/cycle_diamagnetic.report.txt
```
