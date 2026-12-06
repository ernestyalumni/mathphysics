# YM-R69b. Exact cancellation of terminal retuning in the shape of the connected action correlator

## Result

For any simple gauge group, any one selected November run, any cutoff \(N\ge R.t(4)\) and any two period indices \(p,q\), the relative terminal matrix sends the original quadratic action to a nonzero real multiple of itself plus a real multiple of the unit. At fixed \(q,\beta_{N,q}\), changing from \(q\)'s insertion prescription to \(p\)'s therefore multiplies **every** connected action–action smear by the same strictly positive number. The normalized shape at two separations can be evaluated on every period with the common bare action stencil, without any terminal map. Division requires a nonzero reference smear. The division-free identity holds for every pair of test weights, including a zero denominator. The change of box and the change of bare coupling still require estimates.

## Labels

**Kernel-checked** for the named action, its nonzero scalar multiplier on the unit quotient, the corresponding identity for the common bare action stencil, and the division-free shape identity on the actual selected run's finite Wilson law. **Source-claims** for the identification of this run with the period companion in the program. **Conjectured** under the program's paper-proof standard for the finite-volume susceptibility formula and its use as a next comparison test. **Inconclusive** for estimates uniform in the cutoff or for uniqueness of continuum correlation functions.

## Evidence

All November paths below are relative to `OpenAI-YM-20261104@c1bb5a5566b2bad9d593980d470439f815895317:lean/YM/`. For the run in `FullVolume/Cross.lean:30–53`, write \(F\) for its grade-four frame, \(y=F.\mathrm{coords}(\mathrm{Trace.square4}\,G)\), \(T_s=(R.\mathrm{stories}\,4\,N\,s).\mathrm{terminal}\), and \(z=T_qT_p^{-1}y\). The period companion uses exactly one such selected run. See `ledger/evidence/YM-O10/ExistencePeriods.lean:30–49`. In this frame `TraceExtension/Foundation/Dilate.lean:66` defines the action as one quarter of the sum of the curvature pairings over oriented indices. The native action is real, invariant under signed orthogonal permutations and has strictly positive nonunit coefficient size. Its bidegree is \((4,2)\). See `Integration/WilsonMeasuredPublicEntranceActionPremium.lean:13–36,47–57`. The positive coefficient size establishes that the chosen reference vector is nonunit. A lower bound on any interacting connected moment is a separate question.

**Why only one real scalar survives.** The real, signed-invariant part of the original grade-four coefficient space is spanned by \(e_0\) and \(y\), by `Integration/WilsonMeasuredPublicEntranceActionInvariant.lean:10–32,34–45`. The actual terminal maps and their inverses preserve reality and the signed action by `Source/Insertion.lean:111–114`. For the relative map, \(T_qT_p^{-1} e_0=e_0\) since both terminal maps send the very same bare physical unit to the very same reference unit. The span classification gives
\[
 T_qT_p^{-1}y=b_{N,p,q}e_0+a_{N,p,q}y,\qquad a_{N,p,q},b_{N,p,q}\in\mathbb R .
\]
If \(a=0\), invertibility and invariance of the unit line would put \(y\) on that line, contradicting its positive nonunit coefficient size. The coefficients are unique since \(e_0,y\) are independent. No sign assumption on \(a\) enters the result.

**Exactly what cancels.** On the larger box \(q\), write \(\widetilde O_q(v,x)=O_q(v,x)-\langle O_q(v,x)\rangle_{N,q}\) using its native Wilson probability at \(\beta_{N,q}\). For any complex array \(h(x,x')\), set
\[
 C^q_h(v)=\sum_{x,x'}h(x,x')\,\big\langle\widetilde O_q(v,x)\widetilde O_q(v,x')\big\rangle_{N,q}.
\]
The two factors are multiplied without complex conjugation. Real separated product tests \(h=a_N^8 f(a_N x)\,g(a_N x')\) are included. On \(q\), \(O_q(z)\) evaluates the common bare stencil on \(T_p^{-1}y\) and therefore implements \(p\)'s insertion normalization. Centering removes the term in \(e_0\) exactly. By linearity, `smear_scale` and `smear_shape` give
\[
 C^q_h(z)=a_{N,p,q}^{\,2}C^q_h(y),\qquad
 C^q_h(z)\,C^q_g(y)=C^q_h(y)\,C^q_g(z).
\]
There are no assumptions on the two arrays or on the sizes of the periods. In particular, for \(C^q_g(y)\ne0\), the action correlation measured at two physical separations has an exact ratio independent of the two terminal prescriptions on this common box. The same formula at successive cutoffs incurs no error. The absolute connected two-point function retains the multiplier \(a^2\), and uncentered observables also retain the additive coefficient \(b\). This conclusion applies to the specific action channel of one simple gauge group.

**One bare observable for every period.** Write \(\iota_N^q(y,x)\) for `Source.initial` at the fixed bare vector \(y\), with the selected run's common local section, \(a_N^{-4}\) and its period-independent threshold; see `Source/Insertion.lean:77–87`. This cylinder has no terminal matrix in its definition. In fact, writing \(\theta_N\) for the native threshold, `bare_placement` gives \(\iota_N^q(y,x)=a_N^{-4}\theta_N^{-2}\,(R.\mathrm{family.localSection}(4)).\mathrm{places}(y,x)\). The bidegree \((4,2)\) makes the threshold scaling scalar by `Labels/Reference.lean:71–76`. The same fixed local polynomial is placed on every torus, and the extra scalar cancels from its two-test shape. The theorem identifies that prescribed polynomial. Identifying it with a particular single-plaquette measurement would require separate evidence. Define \(D^q_h(y)\) by the preceding smear formula with \(\iota_N^q(y)\) and its native Wilson mean in place of \(O_q(y)\) and its mean. The declaration `bareSmear` implements this literal expression. Because \(\iota_N^q(y)=O_q(T_q y)\), the same real-invariant classification applies to \(T_q y\). The map \(T_q\) is invertible and sends the bare unit line onto the reference unit line, with its normalization fixed by `Based.unit_coord`. Hence, for each \(N,q\), `bare_scale` gives a real \(\gamma_{N,q}\ne0\) such that \(D^q_h(y)=\gamma_{N,q}^2 C^q_h(y)\) simultaneously for every test \(h\). The theorem `bare_shape` proves
\[
 D^q_h(y) C^q_g(y)=C^q_h(y)D^q_g(y).
\]
Thus both sides of an actual cross-volume comparison of the normalized action shape can be evaluated using the very same bare prescription. The actual integrals in those two boxes still differ in their Wilson laws and domains. The vanishing of a reference smear is equivalent in the two prescriptions at a given cutoff.

**Next two-volume comparison.** Fix two product-test pairs supported on separated slabs and hold the bare cylinder prescription fixed during a coupling interpolation on the larger box. For each pair let \(X,Y\) be its smeared bare cylinders, \(C_h(t)=\operatorname{Cov}_t(X,Y)\), \(S\) the Wilson energy in the density \(e^{-tS}\), and \(K_h(t)=\langle(X-\langle X\rangle_t)(Y-\langle Y\rangle_t)(S-\langle S\rangle_t)\rangle_t\). Finite-volume differentiation gives \(C'_h=-K_h\). Thus, on intervals where \(C_g(t)\ne0\),
\[
  (C_h/C_g)'(t)=[C_h(t)K_g(t)-C_g(t)K_h(t)]/C_g(t)^2 .
\]
This follows by differentiating the two moments defining the covariance. All fields and the Wilson price are bounded at fixed cutoff and volume, which justifies the derivative. No theory of the terminal matrices at intermediate couplings is needed. A task on a dyadic pair \(P_k,2P_k\) can test the signed integral of this single expression from the smaller to the larger box's selected bare coupling. A summable bound after taking \(\limsup_{N\to\infty}\), together with a same-tuning box comparison for this ratio and a nonvanishing denominator where division is used, would compare one normalized shape. There is a stronger test when a reference correlation could vanish between the endpoints. For \(t_0,t_1\) the two bare couplings on the common larger box, integration of each covariance separately gives
\[
 C_h(t_0)C_g(t_1)-C_g(t_0)C_h(t_1)
 =\int_{t_0}^{t_1}\!\big[C_g(t_0)K_h(t)-C_h(t_0)K_g(t)\big]\,dt .
\]
All normalizing factors on the right are evaluated at one endpoint. This identity allows arbitrary intermediate zeros. To infer closeness of ratios from the cleared difference, the relevant denominator is the product of the two endpoint reference correlations.

**Replay.** The two cited action-classification modules are individually pinned and built from source in this replay. The prior November library supplies their imports. Set `NOVEMBER_SRC` to the pinned checkout's `lean` directory, `NOVEMBER_LIB` to the previous November replay library, and `YM_REPOS` and `YM_LEAN_WORK` as in the terminal transport note. From the root of this worktree, run

```sh
plan=docs/plans/yang-mills-mass-gap
evidence="$PWD/$plan/ledger/evidence/YM-R69b"
YM_LEAN_TTY="--read-only --cpus=0.7 --memory=4500m --memory-swap=4500m --tmpfs /r69cache:rw,mode=1777,size=32m -v ${NOVEMBER_SRC}:/pin:ro -v ${NOVEMBER_LIB}:/nov:ro -v $evidence:/evidence:ro" \
  "$plan/bin/ym-lean" offline lake env sh /evidence/action-replay.sh
```

The captured verification is in `ledger/evidence/YM-R69b/action-audit.txt`. The two public inputs are pinned by SHA-256 in the replay. The full derivation uses the finite Wilson normalization, its actual calibrated terminal readout and the same reference action on both periods.

## Not done / not checked

No bound on the absolute action normalization or the bare-coupling susceptibility has been proved. The result does not show that either separated two-point function has a nonzero limit, that the shape is independent of physical volume, or that it detects the bottom of the spectrum. Other spin or degree channels can have several nonunit coefficients. The mass gap and identification of entire continuum hierarchies remain open.
