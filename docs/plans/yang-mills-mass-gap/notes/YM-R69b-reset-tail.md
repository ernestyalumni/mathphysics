# YM-R69b. Removing large supports from the difference of selected bare couplings

## Result

For the November period companion, the correction at every live RG step is the diagonal flat-field Hessian of regular activities summed at the origin. The native budget bounds the part with large support on both volumes. Summing these errors over every step through an arbitrary UV cutoff gives a bound of order \(P^{-3}\) for a smaller physical period \(P\). The tail bound holds for all admissible periods. Above a clock-dependent \(P_0\), the remaining signed sums use activities that fit inside a common coordinate chart and have at most \(m+\lceil\log P\rceil-1\) covering balls at level \(m\). Their coefficients still require comparison.

## Labels

**Kernel-checked** for the exact decomposition `YM.R69b.split_delta`, the one-step bound `YM.R69b.native_reset_tail` and its component proofs `YM.R69b.local_reset_tail` and `YM.R69b.forecast_le`, against the compiled November imports. **Source-claims** for the identification with the selected history. **Conjectured** under the program's paper-proof standard for the telescope over all steps, the common chart and the dyadic summability conclusion. **Inconclusive** for convergence of the retained sums and the mass-gap program's volume-independence question.

## Evidence

Use the selected witness and the signed residual identity in `YM-R69b-selected-tuning.md`. All source paths below are relative to `OpenAI-YM-20261104@c1bb5a5566b2bad9d593980d470439f815895317:lean/YM/`. Write `V` for `AnalyticBridge/VERIFIED_RESET_STEP/` and `R` for `PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/`.

**Identifying the correction.** For \(m<N\), `R/Graces/Eagles.lean:19–20,29–31` gives a `Spring`, parameter \(x\), and exact equality of its input/output to the two reps of the retained history. `R/Mallow/Pediment.lean:49–62` and `V/Payment.lean:53–57` make the correction
\[
 r^i_m=h^i_m-h^i_{m+1}-\alpha_{N,m}
       =\operatorname{Averaging.delta}(X.\mathrm{read}(v)).
\]
Here \(X=H.X'\) and \(v=H.V'(x)\) are the actual listing and log sources. `V/Trays.lean:25–40` states `Listing.read` and the native local bound supplied by `Spring.core`. In `V/Isotropy.lean:19–35,74–78,103–111`, the scalar is an absolutely summable series over regular labels anchored at 0, in the same plaquette direction \((0,1)\) on both Hessian slots. For label \(a\) let its summand be \(c_a\), and let \(k_a\) be the native covering number of its original support. At other anchors put \(c_a=0\). The projector sets the coefficient to zero when the support enlarged by a two-site halo wraps. The coefficient on an admitted support is a deterministic second derivative at the flat field, evaluated in the prescribed affine flux direction. See `V/Projection.lean:27–35,50–59,87–96,103–108` and `RG/Activities.lean:28–35`. This identifies an exact scalar germ of the retained construction and requires no Gibbs covariance representation.

**One-step estimate.** Set \(\theta\) equal to the native threshold and \(s=\text{supportExponent}+3\). The source provides nonnegative costs \(u_a\) with \(\theta^2 |c_a|\le u_a\) at the origin (`projection_diag`) and
\[
 \sum_{a\,\mathrm{at}\,0} e^{s k_a}u_a\le H_m,\qquad H_m=\mathrm{forecastE}(m).
\]
The latter is `Local.cheap`, `V/Quotes.lean:20–24` and `Push/ABSOLUTE_SUMS/Footprint.lean:26–30`. Consequently \(\sum_{k_a\ge K}|c_a|\le (H_m/\theta^2)e^{-sK}\). The source definitions give
\[
 H_m/\theta^2=\mathrm{credit}(m)\,g_m^{1/5}/M_m^2\le 1/64,
\]
since \(g_m=1/\sqrt{\widehat\beta_m}<1\), \(M_m=\exp((\log\log\widehat\beta_m)^2)\ge1\), and \(\mathrm{credit}\le1/64\). See `V/Opening.lean:67–69`, `V/Tables.lean:32–46` and `RG/History.lean:70–76,98,132–145`. One may also use the stepwise minimum with the previous absolute drift and width bounds for the *full* scalar.

**All steps and both periods.** For an integer \(L\ge0\) put \(K_m=L+m\), and denote by \(r^{i,<K_m}_m\) the sum over \(k_a<K_m\). With no matching of labels between periods, the exact coarsest-value identity and the triangle inequality give
\[
 \left|(b_i-b_j)-\sum_{m<N}\big(r^{j,<K_m}_m-r^{i,<K_m}_m\big)\right|
 \le \frac{1}{32}\sum_{m<N} e^{-3(L+m)}
 \le \frac{e^{-3 L}}{32(1-e^{-3})}.
\]
This bound is uniform in the UV cutoff, both periods, and the choice of the admitted `Spring` witnesses. The retained sum can involve infinitely many labels of bounded covering number. Absolute convergence allows regrouping. There is no finite label-count assumption.

**Geometry.** Set \(P=\min(P_i,P_j)\), \(L=\lceil \log P\rceil\). The cover uses the minimum number of native balls with connected union. For a retained label, the enlarged support radius about its anchor is at most \((4B_m+2)(L+m)\), by `Lattice/Support.lean:49–78` and `V/Geometry.lean:24–35`. Write \(d_m\) for the mesh denominator. Both sides have at least \(Pd_m\) sites per direction, \(d_m\ge3^m\), and \(B_m=\lceil(\log(\bar\beta+c\log d_m))^2\rceil\) with \(c=G.\mathrm{slopeConstant}>0\). See `Lattice/Scale.lean:21–34,60,92,108` and `RG/History.lean:70–75,132–137`. For constants depending only on the selected clock, \(4B_m+2\le C\sqrt{d_m}\) since the quotient is bounded for \(d_m\ge1\) and tends to zero at infinity. Thus ten times the retained radius divided by the lattice side is bounded by
\[
 (10C/P)\left(L+\sup_{m\ge0} m\,3^{-m/2}\right).
\]
This is less than one for all sufficiently large \(P\), simultaneously for every \(m,N,i,j\). The strict anchored nonwrapping condition therefore holds, and the small supports on either torus can be represented in the same infinite-lattice coordinates. The discarded *scalar* error is at most \(P^{-3}/[32(1-e^{-3})]\), summable on a dyadic chain.

**Where the comparison stops.** `R/Mallow/Pediment.lean:33–54` supplies `Spring.core` for one period and one chosen input. `R/Rain/Innings.lean:43–49` builds its actual `opening` and `paint` using that input and its chosen ordinal. The preceding bound disposes of large covering numbers, including their summation in the bare tuning. The first additional estimate needed here compares the two *signed* origin Hessian sums of the admitted `paint` at their selected inputs. Even after transporting the coordinate charts, `Local.cheap` bounds each sum separately. Equal supports do not equate the Hessians. A dyadically summable bound on the discrepancy summed over \(m<N\) is enough for the scalar retuning, without matching individual labels or proving uniqueness of a root, a phase, or an entire RG trajectory. The existing `V/Comparison.lean:18–35,74–85` compares two inputs with a single lattice side and listing, assuming a bound on their deviation. The two retained boxes have different sides and listings. `Integration/FVA1Physical/Wilson/ResetPrice.lean:19–36,47–55` bounds the full signed correction relative to its predictor at one period. It charges the absolute cost of every step in that history.

The short sum is intrinsic to the selected history only up to its discarded tail. The individual coefficients can depend on the left endpoint's guide, the ordinal and the chosen guides of the step. See `R/Mallow/Pediment.lean:42–45`, `R/Roof/Moment.lean:29–42`, and `FullVolume/Gables/Pillar.lean:26–31`. The tuning identity makes the signed short-sum comparison equivalent to comparing the two bare roots, up to the uniform tail. Equal chart geometry alone yields no gain on it. Indeed \(h^i_{m+1}-h^j_{m+1}=\sum_{k\le m}(r^j_k-r^i_k)\), so even the incoming couplings of the two steps differ by a partial sum of the unknowns. A possible proof would need stability in the incoming data, uniform over the chosen guides or using a coherent pairing, together with a recursion that closes over levels.

**Kernel check.** The statement in `ledger/evidence/YM-R69b/NativeResetTail.lean` is quantified over the native budget, listing and local source. The decomposition uses the original `Averaging.delta` and the strict cutoff on covering number. The weighted estimate bounds the exponential weight times the sum of the absolute discarded coefficients by \(1/64\). The check used the November objects from the complete YM-O10 replay and the Mathlib toolchain recorded there. With `NOVEMBER_LIB` pointing to the replay's `lib` directory, `YM_LEAN_WORK` pointing to the existing build with the matching Mathlib packages, and `YM_REPOS` pointing to the repositories directory, run from this repository:

```sh
plan=docs/plans/yang-mills-mass-gap
YM_LEAN_TTY="-i --read-only --cpus=0.7 --memory=2500m --memory-swap=2500m -v ${NOVEMBER_LIB}:/nov:ro" \
  "$plan/bin/ym-lean" offline lake env sh -c 'export LEAN_PATH=/nov:$LEAN_PATH; exec nice -n 15 lean -j1 --stdin' \
  < "$plan/ledger/evidence/YM-R69b/NativeResetTail.lean"
```

The four axiom reports in `ledger/evidence/YM-R69b/lean-audit.txt` list `propext`, `Classical.choice`, and `Quot.sound`.

## Not done / not checked

Multiplication by a cutoff-dependent susceptibility can consume the scalar tail bound. A volume comparison of native moments also needs that susceptibility, the same-coupling box difference and control of the terminal insertion maps. No estimate of these quantities or of the retained signed Hessian discrepancy is claimed.

## Resume here

Choose the smallest nontrivial local quadratic activity in `Rain.paint`. Compare its flat-field Hessian on a doubled periodic box at the same incoming local data, then track the dependence on the actual incoming history. A result for an individual term is diagnostic. The target for the proof is the whole signed sum at the origin.
