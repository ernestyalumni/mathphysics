# YM-R134L | One-unit growth and the native Wilson transfer

## Result

Let \(Z\) be the periodic four-dimensional Wilson partition at one fixed nonnegative isotropic coupling.
Write \(K_m=2\log Z(m,2m,2m,2m)-\log Z(2m,2m,2m,2m)\).
For either row below, \(m\ge M,\ K_m\le D\) imply \(C K_n\le(C K_m)^{n/m}\) for every integer \(n\ge m\).
With a positive upper bound \(K_m\le d\le D\), put \(q=Cd\) and \(z=q^{n/m}\).
Then \(\exp(K_n)-1\le A z\), and the normalized positive semidefinite transfer samples at spatial side \(2n\) eventually satisfy the margin and tail inequalities in (12) of YM-R134.
The second row admits the endpoint \(1/17\) because \(q\le1699/1700<1\).

| Case | \(M\) | \(D\) | \(C\) | \(A\) |
|---|---:|---:|---:|---:|
| Original | 128 | \(1/18\) | \(17\) | \(18/289\) |
| Wider | 512 | \(1/17\) | \(1699/100\) | \(425/6796\) |

## Labels

**kernel-checked** for `YMR134.wilson_growth`, `YMR134.wilson_ratio`, `YMR134.wilson_margin`, `YMR134.wilson_graph_margin` and the four declarations with the suffix `_wide`. The first inequality includes \(K_m=0\). The bounds involving \(q\) use \(d>0\). Independent statement review and replay are pending.

## Evidence

Paths in this section are relative to `docs/plans/yang-mills-mass-gap`. The evidence folder is `ledger/evidence/YM-R134L`. The task is `tasks/YM-R134L.md`. The two extensions were specified in `extension.md` and `wider-design.md` under the evidence folder. The first row formalizes (1), (11) and (12) in `notes/YM-R134-one-unit-growth.md`. The second row uses the same argument with different constants.

### What is quantified

The group is an arbitrary closed subgroup in a fixed finite-dimensional unitary representation as in `OpenAI-YM-20261028@3456e5e75cf8d4cd558955a5c7638fba2d68f464:YM/Gauge/MatrixGroup.lean:19–26,111–112,186–191`. For each positive rectangle, `Realization.lean:20–32` evaluates `realBox` on its actual side lengths. Each link has independent probability Haar measure in the reference integral. The density is \(\exp(-\beta\sum_p(1-\operatorname{ReTr}(U_p)/\dim))\), with one orientation per plaquette. These claims can be checked by unfolding the following sources under `ledger/evidence`.

- `YM-R54/GraphTorus.lean:10–19` and `YM-R54/GraphTrace.lean:11,82–96` define the torus plaquettes, link law and common positive matrix quadrature.
- `YM-R55/AxisCut.lean:73–79` and `YM-R55/AxisEnergy.lean:65–70` give the product law and identification of the partition with the transfer integral.
- `YM-R56/WilsonRecursion.lean:10–44` and `YM-R57/IsotropicBox.lean:71–85` give positivity, the real axis formula and permutation invariance.

`Realization.lean:34–81` uses those identities for all positive transverse dimensions. In `Matrix.lean:39–50`, a sample sequence has one positive semidefinite matrix at each resolution for **every** positive time length on its fixed transverse box. Its dimension may vary with the resolution. The sequence can change when the geometry changes. The two growth and two ratio statements in `Realization.lean:85–97,120–132` have no transfer or limit premise. The two margin statements quantify over any such sequence for the specified Wilson box. Their graph specializations at lines 111–116 and 146–151 supply the actual sequence.

For fixed \(m,n,\beta,d\) as above and each sufficiently large sample index, `Native.lean:19–25` exhibits a positive scale \(L\), a unitary diagonalization of the sampled matrix divided by \(L\), eigenvalues \(0\le w_i\le1\) and an index \(o\) with \(w_o=1\). The same diagonalization satisfies
\[
             w_i^m\le q\quad(i\ne o),\qquad
             \sum_{i\ne o} w_i^{2n} < 9z^2/16.
\]
The resolution threshold can depend on all the fixed data. There is no simultaneous assertion over unbounded \(n\).

### Proof checks

1. **Normalize the spectrum.** `Matrix.lean:24–37` diagonalizes a positive semidefinite matrix. `Raw.lean:42–101` removes just one maximal eigenvalue and any zero entries. If the remaining positive normalized powers are \(x_i=(\lambda_i/\lambda_{\max})^m\), set \(s=\sum x_i,\ t=\sum x_i^2,\ P=2\log(1+s)-\log(1+t)\). A repeated maximal value is initially allowed. An empty remainder has zero cost.

2. **Bound the short-direction derivative directly.** In place of the inverse function in (4), `Calibration.lean:35–98` uses \(t\le\min(s,s^2)\) and
   \[
   \frac{2s}{1+s+s^2}\le P\le \frac{2s}{1+s}+\frac{s^2-t}{1+t}.
   \]
   The lower bound together with \(P\ge\log(1+s)\) gives \(s<a\) if \(P<2a/(1+a+a^2)\) for the radii below. For \(s\le a\), the upper bound gives
   \[
   2\left(\frac1{1+t}-\frac1{1+s}\right)-P\,\frac{1-s}{1+s^2}
   \ \ge\ \frac{(s^2-t)(1+s)}{(1+t)(1+s^2)}\ \ge0.
   \]
   Substituting \(x_i^v\) for \(x_i\) preserves the radius bound for \(v\ge1\). The nonnegative derivative weights in `Derivative.lean:58–94` allow replacing \(-\log(x_i^v)\) by the smaller \(-\log s_v\). For a nonempty remainder this yields \(v(\log P(v))'\le\log P(v)-\log 2+E\). The quotient \((\log P(v)-\log 2+E)/v\) is decreasing in the weak sense. `Good.profile_contract` treats the empty remainder separately.

3. **Exchange the axes.** At \(h=1/m\), let \(f_b(t)=\log Z(t,b,c,d)\) and \(e_b=(1+h)f_b(2m)-f_b(2m+2)\) with \(c,d\) fixed. Write \(p_b=2f_b(m)-f_b(2m)\). The identity in `Boxes.lean:46–54` is
   \[
                p_{2m+2}=(1+h)p_{2m}-2e_m+e_{2m}.
   \]
   The last term has a **plus sign**. Its bound \(e_{2m}\le h\eta p_{2m}\) follows from `Spectrum.lean:97–125` and `Calibration.lean:100–137` via \(x^2-x^{2+2h}\le2hx^2(-\log x)\). Nonnegativity permits discarding \(-2e_m\). `Boxes.lean:57–108` cycles the axes after each of three applications and proves strict smallness on every mixed rectangle. `Limits.lean:28–65` passes the one-axis rules to common moment limits before the box argument. These steps use no change of the fixed coupling.

4. **Combine and iterate.** `GrowthBase.lean:15–138` bounds \(\log z\) for \(z\ge1\) between \(2(z-1)/(z+1)\) and \((z^2-1)/(2z)\). Applying this at \(17/16\) with Mathlib's two bounds on \(\log 2\) gives \(3.5263<\log34<3.53\). Both rows satisfy
   \[
   (1+(1+\eta)/M)^3D < \frac{2a}{1+a+a^2},\qquad
   E+3(1+\eta)(1+1/(2M))\le\log(2C).
   \]
   The first triple \((a,\eta,E)\) is \((1/34,1/8,138/1000)\), the second \((2/65,253/2000,57/400)\). The latter uses \(-\log(2/65)<3.482\) and \(\log(2C)>3.5263-1/1699\). The rational upper bound for the logarithm also controls the transverse factor in `factor_log`. `endpoint` absorbs all three factors and the short-axis loss into \(C\). `iterate` keeps the hypotheses valid by \(CD\le1\) and telescopes the real exponents.

5. **Pass to the native slice.** `Native.lean:33–97` uses \(A=1/((1-D)C)<3/4\) and \(K_n\le z/C\) to bound the ratio. Since \(z>0\), there is strict slack for the common samples. For a normalized sample the ratio minus one dominates \(\sum_{i\ne o}w_i^n\). Squaring that sum bounds the tail at \(2n\), as shown at lines 114–150. The proof at lines 158–232 supplies the unitary basis and passes the strict threshold to all sufficiently fine samples.

### Reproduction

Use the pinned October source checkout as `PIN` and an empty external working directory as `RUN`. From the plan folder the following commands reproduce the fresh run, with the two host paths supplied by the reviewer. Reserve one CPU under the program's resource rules before running Docker.

```sh
set -eu
E="$PWD/ledger/evidence/YM-R134L"
test "$(git -C "$PIN" rev-parse HEAD)" = 3456e5e75cf8d4cd558955a5c7638fba2d68f464
mkdir "$RUN/check"
python3 "$E/stage.py" "$PIN" "$RUN/check/stage-wilson-2" > "$RUN/stage-wilson-2.sha256"
cp "$E/check.sh" "$RUN/check/replay.sh"
ym-mon -1
docker run --rm --pull never --network none --read-only --cap-drop ALL \
  --security-opt no-new-privileges --cpus 1 --memory 6g --memory-swap 6g \
  --tmpfs /tmp:size=512m,mode=1777 \
  --mount "type=bind,src=$E,dst=/src,readonly" \
  --mount "type=bind,src=$RUN/check,dst=/check,readonly" \
  --entrypoint sh claw-work/lean-agent:lean4.35.0-mathlib \
  /check/replay.sh /src /check/stage-wilson-2 > "$RUN/replay-wilson-2.txt" 2>&1
cmp "$E/lean-audit.txt" "$RUN/replay-wilson-2.txt"
```

`stage.py` rejects a changed input digest. It builds 16 dependency modules from 10 October files and 8 local evidence files. No other unmerged branch is needed. Staging takes the needed portions of the sources, renames imports, adjusts namespace openings and raises the elaboration allowance. It replaces the old measurability syntax, uses `congr!` for a product-instance equality and applies `Subtype.ext` to a positive side. The staged statements and their dependencies are elaborated afresh in Lean 4.35.0. This check is limited to that extraction.

`lean-audit.txt` records the Lean version, all 26 compiled module digests, selected axiom reports and final acceptance. Its SHA-256 is `b5b9242e9001e225e33e1c786ef717d452b8e3448f9ff031a5ee196baa770317`. The eight target declarations use only `propext`, `Classical.choice` and `Quot.sound`. The script rejects proof placeholders, extra axiom declarations and warnings in the ten new Lean modules. Output for staged imports omits unrelated warnings.

## Not done / not checked

**GAP:** The physical trajectory still needs a bound on \(K_m\) in the required order of limits. The finite theorem assumes that bound at a single box and fixed coupling. An individual observed box cannot supply a frequently occurring physical seed. The subject of this check ends at the native matrix estimates. No source-row limit, continuum identification, nontriviality, uniqueness, or mass-gap conclusion is derived here. The full October and November developments have not been replayed.

## Resume here

Review the staged physical definitions and all quantifier orders, then replay the transcript independently. For a source-row application, intersect the eventual sample margin with the observable convergence conditions on **the same** sample sequence at each fixed geometry. Check separately the order in which the strip width, the time separation and the physical mesh vary.
