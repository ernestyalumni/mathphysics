# YM-R180r | Audit of the Gaussian cuts, posterior variance and multiplicity

## Result

The Gaussian interpolation in YM-R180 gives an exact finite-box information identity. Its endpoint limit uses the unconditioned augmented law. The posterior variance test of YM-R181 implies Six at the same size. The cost of using only the ordinary observation variance in YM-R182 is a separate likelihood estimate. The controls in YM-R184 exhibit the need to pay for many channels. YM-R187 uses a spectral count that explicitly charges their multiplicities. None of these readings supplies the missing estimates on a physical trajectory.

## Labels

**conjectured**. Seven paper readings. Codex checked the disagreements in the responses against the author notes. The algebra replay for the bounded test is reported separately in YM-R185r. That replay does not certify the Gaussian law, gradients, end limits, comparison to the Wilson integral or the hypotheses tested here.

## Evidence

### 1. Which posterior is averaged?

At a single step of YM-R180 the parameter \(s\) increases toward the **old** cut \(X\). In the common temporal frame the Gaussian likelihood with old and new amplitudes \(A=\sqrt t\,e^s,\ B=\sqrt t\,e^{-s}\) cancels the physical pair interaction because \(AB=t\). There are \(6V\) link pairs, not \(6V\) independent paths. The lift is local to each of the two arms. It leaves the physical endpoint weights unchanged, with simultaneous site rotations of old and new links on each arm. Independent rotations of those two ends do not preserve the unprojected Gaussian channel.

An initial Kimi response questioned the finite-\(s\) identity at the new end. The follow-up reading and the Opus calculation agree after specifying the law. For fixed \(u\) and almost every \(y\),
\[
      \int h_s(u,z)\,P_s(dz\mid Y=y)
       =\int\frac{p_s(u\mid z,y)}{p_U(u)}\,P_s(dz\mid Y=y)
       =h_Y(u,y) .
\]
The first equality is \(U\perp Y\mid Z\) under the augmented law, and the second is disintegration. Weighting by \(P_s(dz\mid Y=y,U=u)\) instead could invalidate the formula. This is an average at finite \(s\). To pass to the likelihood limit also bound \(I(U;Z\mid Y)\) by the conditional comparison with \(N(BY,I)\), which costs at most \(A^2(6V)/2\). It vanishes for \(s\to-\infty\) at fixed volume and coupling. Posterior Pinsker and the bounded likelihood range there suffice. The other endpoint follows by observing \(Z/A\) as \(A\to\infty\).

The sign of the Gaussian transport identity is positive in the \(s\) direction. For \(\Phi(x)=x\log x\) the coefficient of the Fisher information is one, since the squared amplitude has derivative twice itself and the Gaussian information derivative includes a half. This fixes the sign and normalization of the telescoping budgets in the three applications. A zero or small energy by itself gives no upper bound on the information still present.

### 2. Bounded label under the mixture

With \(h=h_u,\ g=(h-1)/(h+1)\), the variance in YM-R181 is evaluated against \((1+h)d\mu/2\), then averaged over the source. The energy density against \(d\mu\) is \(2|\nabla h|^2/(1+h)^3\), and the entropy derivative has \(4|\nabla h|^2/(1+h)^3\). Thus \(H'=2E\). The factor of two is important. At \(K_m\ge\log(53/50)\), the opposite-slice affinity and data processing imply \(H\ge3/212>1/72\) at each cut. On the tested subset the derivative of \(\log(H-1/144)\) is at least \(20/m\). Elsewhere it is nonnegative. Counting times Lebesgue measure at least \(m/4\) gives a total increase of at least 5 in the inward direction, and the terminal outward value is at most \(1/144+e^{-5}<1/72\). This is the contradiction.

One summary row in the Grok response reversed the implication. Its own calculation and the separate Kimi check give **(4) implies Six**. The converse uses \(4800m_0\) and a common bare coupling. The multiplier precedes the frequency statement. Neither direction proves the physical premise. Rewriting the energy as an unmixed integral does not change the measure in the variance. For the translated spike in Section 4 the ordinary variance tends to zero while the mixture variance tends to \(d/(2-d)\).

### 3. Ordinary observation variance and controls

The Kimi reading covered both YM-R182 and YM-R184. In the first test of YM-R182, under the failing-strip hypothesis the affinity deficit \(D\) is at least \(3/212\). With \(f_R=\min(\sqrt h,\sqrt R)\), its averaged variance under the ordinary observation is at least \(D-P(h>R)\). This uses the **joint** law in the subtracted probability. A fixed \(R\) must apply throughout the telescoping budget. The two cut estimates on the common set give variance at least \(3/424\) and integrated reciprocal coefficient at least \(150(1+\log R)/4\), beyond the available budget. In the separate defective version \(R=4\) means clipping \(\sqrt h\) at 2. Its reverse application after a length change says nothing about an ordinary Poincaré inequality on all invariant functions.

For the grouped compact model the temporal kernel against the new slice measure is equivalent to multiplication on the two ends by the square roots of the slice density in the Haar convention. Conditioning on exact group alignment separates one normalized sum and independent noise contrasts. The smooth approximation is taken at each fixed box and the additional locking parameter may depend on the mesh. For the observation variance stability argument one can take compactly supported approximants before integration by parts, then center, normalize and pass by cutoff in the form domain. It suffices to work with the finite list of selected indices and compact parameter window at that box. The axis-permutation variant has independent species. A spatial species contributes a factor of the form \(q^h\) at time length \(h\), with \(q\) allowed to depend on spatial geometry and coupling but common to both time lengths in the cost. These factors cancel. The examples challenge a dimension-free inference for ordinary variance alone. They preserve neither the Wilson plaquettes nor all their local gauge constraints.

### 4. Invariant singular-value count

Both readers of YM-R187 recovered the Gram determinant argument. Choose the trial vectors using the final singular system, omitting zero singular values. The initial Gram is at most the identity. On the retained space the final Gram is positive definite and monotonicity keeps the intermediate logarithms well defined. At almost every parameter orthonormalization within this space gives the derivative bound \(2\sum_{i\le k}\lambda_i(n,s)\) for the log determinant. Integrate by absolute continuity on finite intervals, then take the endpoints. This yields the ordered partial sums in (5). Integration of their positive parts against \(e^c\,dc\) bounds the full squared Hilbert–Schmidt norm. No individual eigenfunction has to follow a changing spectral basis.

The Gaussian pullback preserves norm and total invariance, with energy controlled in the direction needed for min-max. The trace on the total-invariant product is a group average of two twisted traces. The scalar heat kernel on the compact pair space is nonnegative, hence the corresponding twisted trace is nonnegative. Bounding the Gaussian factor by its entire heat trace then leaves precisely the invariant pair trace. Forcing invariance separately on each factor at the outset could discard paired representations. Subtract the constant after the trace bound.

For \(k\ge m/4\) the two heat times are at least \(m/(4t)\) and \(m/8\). With \(m\ge512\) the Gaussian factor is below \(1.001\), so (1) gives
\[
      \chi^2_{\rm last}\le1.001(1+1/50)-1<1/40.
\]
YM-R180 (5) and \(I\le\log(1+\chi^2)\) suffice to get \(K_m<\log(53/50)\). The action bound (10) of YM-R187 cuts off a tail of size \(1/100\). It does not bound the low part (11) at the same scale. The condition in (12) is sufficient once the multiplier satisfies both inequalities there and the meshes meet the hypotheses at that multiplier. It need not be necessary for (1). The candidate heat estimate in the Opus response that invokes extra curvature and regularization is outside this verdict.

### 5. Reading record

The following are SHA-256 identifiers of the mathematical inputs and responses. R181a revisits the R180 objection and the direction of the R181 conclusion. Explanatory corrections are reported above. The readings certify no general input about physical-scale relaxation.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R180 | Kimi K3.1 Pro | c15579692649ef21cb62155046cd3840a34d47847256020e935ffdce9df8f36a | 2691e223cc74dea0d24800f5b3326995527ae723455a1038ea122086fb0d92e1 |
| R180 | Opus 5.5 | c15579692649ef21cb62155046cd3840a34d47847256020e935ffdce9df8f36a | a2cfc805cf4ebb0585abfee2613e2e62d7df71b6afe0a1b693d3b865f4fd5b4c |
| R181 | Grok 4.7 | c7bffc76a49cee376382373696d5873b26759370f20a635b18e7f7e318f376ae | b61c41049c6409f74a53c10e34b66942670f254188ea536078f6881db3bea1bd |
| R181a | Kimi K3.1 Pro | 1dc648a791d8a6cb9cfde22ba828fb5da60b78b515838f875ea30c8a284ea9b9 | 2401ba266e473e585974166676e7f6786bd5dfc8d98c3b6a55fd267654ee9734 |
| R182 | Kimi K3.1 Pro | 5ec4c0aaf43d884cb43768e0be0a961f22592f528125fff878e832988695438d | 5f6134057157727fe2d2cb15ba426b15bffc5eaf50fa1e0d1e377305ddf0dfb5 |
| R187 | Kimi K3.1 Pro | 48b846df69674af556cd6e5a7b97f94414e9fe6310cad9002d3a1600a3ff03a4 | ffe1bf75164ed7a608dd5db2971afcfd5529b4a52ff99bcf43585ac7ec1373cf |
| R187 | Opus 5.5 | 516a63c641bf3a2be3d8534c2bfac17437ae75e54b732090ecc76a679013728d | ca07366e84f5151f2ddb55784ec464d92a93a44465a033a7425b116f75b7078f |

## Not done / not checked

GAP: an estimate is needed on the actual mixture, on the ordinary variance with a likelihood price, or on the effective spectral count. None of the three tests is established at physical running. There is no unconditional seed, continuum construction or mass-gap theorem.

## Resume here

Compare averages over the true screened law with entropy estimates restricted to bounded densities. Keep the total information or full thermal trace as the criterion.
