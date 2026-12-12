# YM-R148 | Controlling the two increments on the long torus

## Result

The marked data can all be taken on the same cube of side \(2n\). Small tails of the squared mark there and two opposite one-sided comparisons at arbitrarily late pairs of neighboring delays suffice, conditional on a frequent unmarked Wilson seed. The conclusion concerns supplied measures in specified time units. The two unmarked partition functions still use different periods. A bound on just the long second moment fails as a general positive-transfer criterion.

## Labels

**kernel-checked** for the named YMR148 declarations below. **reproduced** for the shared transcript portions. **conjectured** for the paper identification with the usual tail test and the separate abstract example in YM-R148b. **source-claims** for the independent readings. The filenames do not assert any identification with physical continuum fields.

## Evidence

### The long test

Write \(Z(t,s)\) for the Wilson integral on \(t,s,s,s\) with product probability Haar. Fix an integer \(L>0\), take \(m=LM\to\infty\) and \(n/m\to\infty\) on a regulator filter. At a frequent set of regulators require **jointly**
\[
  \beta\ge0,\qquad 50 Z(m,2m)^2\le53 Z(2m,2m).
\]
Use the same regulator and coupling in both integrals and in the observations. This is RawSeed. Its graph version is seed_iff. No limit of the individual partition functions occurs. The common spatial length in the seed is \(2m\), and in the observations it is \(2n\).

At each regulator fix one continuous complex spatial function \(f\) for all delays. On the normalized cube of side \(2n\) put
\[
 C_f(t)=\operatorname{Re}\mathbf E_{2n}\overline{f(X_1)}f(X_{t+1}),\qquad
 J_j=C_f(2jm)-C_f(2(j+1)m).
\]
These are atLag and increment of YM-R147. The needed delays fit eventually for each fixed \(j\). In meanOn the denominator is the untwisted graph integral on exactly the marked box. For positive sizes meanOn_one proves normalization. The multiplier \(M\) counts lattice steps per chosen unit. The three lags have time coordinates \(2Lj,2L(j+1),2L(j+2)\).

Define \(c_A(x)=A x/\max(A,|x|)\) for \(A>0\). SmallTails means that for each \(\epsilon>0\) there is \(A>0\) such that eventually
\[
    C_f(0)-C_{c_A\circ f}(0)\le\epsilon .
\]
The height can depend on the accuracy and the word. At positive sizes the difference is the integral of \(\ell_A(x)=(|x|^2-A^2)_+\). The relation with ordinary square tails follows on paper from
\[
 \ell_A(x)\le |x|^2 1_{\{|x|>A\}}\le(4/3)\ell_{A/2}(x).
\]
This is an eventual filter condition. It makes no demand on an arbitrary discarded set of regulators. No indicator integrals occur in the Lean definition.

Let \(\mu\) be a finite Borel measure positive on nonempty open sets of an index space. Supply finite positive measures \(\sigma_i\) on nonnegative energies. For each integer \(j\ge0\) require continuity and integrability in \(i\) of
\[
 D_j(i)=\int e^{-2LjE}(1-e^{-2LE})\,d\sigma_i(E),\qquad X_j=\int D_j\,d\mu.
\]
For unboundedly many \(j\), require for **every** \(\epsilon>0\) that eventually
\[
 J_j\le X_j+\epsilon,\qquad X_{j+1}-\epsilon\le J_{j+1}.             \tag{1}
\]
The two estimates are simultaneous at the selected index. They can be supplied by two ordinary limits via bracket_limits. Separate frequent choices need not meet. With SmallTails, long_band then gives for **every** \(i\)
\[
 \sigma_i((0,b])=0\qquad
 (b\ge0,\ (99/100)^2<e^{-2Lb}).
\]
Thus \(b<\log(100/99)/L\). There is no conclusion at zero or at the upper threshold. The unaveraged form one_measure uses \(D_j\) directly without the index law. Continuity really matters for the averaged inference. Changing a zero family to a low positive atom at a single point of the Lebesgue unit interval keeps every average zero, so the zero mark still satisfies (1) while that point violates exclusion. The modified differences are discontinuous there.

### Why no clipping rate is needed

In Clamp, product_loss gives
\[
  2|\bar x y-\overline{c_A(x)}c_A(y)|\le\ell_A(x)+\ell_A(y).
\]
The phases are unchanged and the needed scalar inequality is contraction of the difference of radii under the map \(u\mapsto\min(u,A)\). For the sampled transfer \(K\) and period \(N=2n\), the joint weights are formed from \(K^t_{il}K^{N-t}_{li}\) divided by the trace of \(K^N\). Both marginals equal the normalized diagonal of \(K^N\). JointMass adapts the trace argument of YM-R134B/ProbabilityPairs. In TraceTail, finite_cut and the fixed-size quadrature limit haar_cut give the same bound on each lag error by the single zero-lag loss, including at lag zero.

Set \(q=99/100\). For fixed \(j\) choose \(\epsilon\), then \(A\), then one seed regulator satisfying the eventual bounds and all three fit tests. In BoundedStep the three YM-R139 tests have width one, offset two, and use integer parameters \(M'=1,P'=2n\) with stride \(m\) and lag parameters \(jm,(j+1)m,(j+2)m\). This only rewrites the integer delays. The seed mesh is still \(m=LM\). The capped fourth quantities are at most \(A^4\) by YM-R134B/fourth_bound. The vanishing margin term \(9(q^{n/m})^2/16\) can be made at most \(\epsilon^2/A^4\) with this height already fixed. At that regulator bounded_step gives
\[
 J_{j+1}^{\mathrm{cap}}\le q^2 J_j^{\mathrm{cap}}+4\epsilon .
\]
Three lag errors and (1) yield \(X_{j+1}\le q^2X_j+10\epsilon\) by perturb. In remove_cut a putative excess divided by eleven supplies a contradiction. Log convexity then propagates the ratio from arbitrarily late indices to all indices, as used in sparse_upper. Full support and continuity give the pointwise exclusion via the earlier YM-R139 argument.

### Other interfaces

* Under eventual nonnegative coupling and positive \(n\), approx_iff_small identifies SmallTails with approximation, at each prescribed tolerance, by continuous \(g\) with a common height bound and eventually small \(C_{f-g}(0)\). The approximant may depend on the regulator. Clipping bounds the squared residual by the loss. Conversely \(|g|\le A\) gives \(\ell_{2A}(f)\le4|f-g|^2\). Theorems small_of_growth and small_of_limits give sufficient tests by a dominating square with bounded mean or by recovery of an upper moment bound through capped means.
* Theorem long_words takes \(M,P\to\infty\), eventually \(2n=PM\) and \(\beta\ge0\). It uses a fixed family per word, approximation as above, a possibly different full-support law per word on the common index space and actual adjacent limits at unboundedly many \(j\) per word.
* Theorem from_integrals_bracket in MeanTail is a **separate supplement to YM-R147**. There an eventual bound on the normalized second moment at time **period \(n\)** on the same spatial side \(2n\) suffices with the single comparison \(X_j\le J_j+\epsilon\) at arbitrarily late indices. That shorter period is absent from the marked hypotheses of long_band and long_words. We have not proved either moment assumption for a prescribed physical word.

### Reproduction and independent readings

Design 24c562bb, Lean source d3962279. From ledger/evidence use the October project at 3456e5e75cf8d4cd558955a5c7638fba2d68f464 and an absent directory STAGED. Use YM-R134B at 0700e9b8 and YM-R147 at 6163b2b0 from their respective branches if separate. The shell check runs only in the prescribed offline image. The paths are symbolic.

```sh
python3 -B YM-R134S/stage.py OCTOBER STAGED
python3 -I -B YM-R148/add.py YM-R134B STAGED
sh YM-R148/check.sh EVIDENCE STAGED
python3 -I -B YM-R148/verify.py EVIDENCE STAGED YM-R148/lean-audit.txt YM-R147/lean-audit.txt YM-R134B/lean-audit.txt
```

The clean run checked 85 sources and 265 axiom reports. The 72 shared sources and 212 reports agreed with YM-R147, and the three further sources and 15 reports agreed with YM-R134B. The remaining 38 reports include an explicit check of YMR147.closed_eval. The only listed axioms are drawn from propext, Classical.choice and Quot.sound. Transcript SHA-256 1e054548b6f5565b2feb7c4b283ec9b9df2e00c4eaeab63a3d000efa9696ed29. A fresh stage made with the two commands above matched the build inputs byte for byte.

Opus 5.5 report cd44e04be6dea959244905f7cf6b462bd0e8d57b9d26ab1c57c707e683d5f3a0 accepted the conditional comparison and requested separation of the short supplement and explicit normalization. The seed sizes here follow RawWilson. Kimi K3.1 report 4375ab3dafcb7d97e2cbce649557f49e1878b58c897f82974958e7a11157af8a requested changes to the interpretation. In particular, bounded long second moments alone do not supply SmallTails. The null-point warning above adapts its example. The positive-transfer obstruction is detailed in YM-R148b, including its own review. A fresh Kimi K3.1 reading of the revised statement at 5ed4bf36, response 9f562cebf78a77d479ad0d1382cffcecdd9141a1434526ec9a5110a28e834414, accepted the distinctions, comparison, strict band and example. These source readings did not rerun the kernel.

## Not done / not checked

GAP: no proof of the returning seed, physical calibration, long approximation for a nontrivial physical family, continuum identification of the supplied measures, totality or vacuum uniqueness. The target may be the zero family. The abstract rare-state example makes no assertion about the Wilson kernel. An independent replay by a different family remains open.

## Resume here

Separate existence of positive-time energy measures along a selected regulator limit from equality with any independently specified physical theory. Check whether positive-time variance survives the removal of coincident times.
