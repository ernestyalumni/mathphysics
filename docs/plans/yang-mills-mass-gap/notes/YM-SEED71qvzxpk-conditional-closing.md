# YM-SEED71qvzxpk. An unbiased thermal ratio from short rings and its rare outcomes

## Result

Let \(t=\beta\to\infty,\ \log m\asymp t,\ V=(2m)^3\), m even. Use the same Wilson transfer, spatial lattice and coupling as PI, \(Z_0=Z_m^2,\ Z_1=Z_{2m},\ H=Z_1/Z_0\). Start with two independent ordinary m-rings. Retain their trajectory in a common conditional particle system and form the ratio \(R=\widehat Z_1/\widehat Z_0\) of the two particle estimates. For every population size S,
\[
                        E R=H,\qquad E\min(1,R)\le H.             \tag{1}
\]
The second score is bounded with no precision requirement on the two normalizing constants in the derivation. Implementing the score still requires computing the ratio of the empirical sums.

For the raw last layer of PI §6, if \(\log S\le(3-\delta)V\log t\) for fixed \(\delta>0\), the bounded score has mean at most \(Ce^{-c_\delta V}\). For the spatial-tree proposal of PI §9 the same conclusion holds for \(\log S\le cV\) with some absolute \(c>0\). In particular **even the unbiased ratio** tends to zero in probability on these ranges. At H bounded away from zero, rare events then carry almost its entire mean. On the other side, an arbitrarily accurate bounded lower mean is available with \(\log S\le 3V\log t+O(V)\) and \(\log S\le O(V)\), respectively, at fixed accuracy. This locates the particle cost of one specific test in probability, including the improved order after changing the terminal proposal. It does not establish a favorable true H.

**Conjectured** paper derivation. The conditional particle construction is standard. See [Andrieu, Doucet and Holenstein, Particle Markov chain Monte Carlo methods](https://doi.org/10.1111/j.1467-9868.2009.00736.x) and [Andrieu, Lee and Vihola, Uniform ergodicity of the iterated conditional SMC and geometric ergodicity of particle Gibbs samplers](https://arxiv.org/abs/1312.6432). We give the needed change of measure explicitly. The additional Wilson inputs are **Source-claims** PC (1) and OS (1) for the lower costs, and PE and PI for the sufficiency. No numerical run.

**Evidence.**

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only 9df2701fd "$N" | grep -E 'SEED71qvzx(os|pa|pc|pe|pi|pj)-'
~~~

## 1. Conditional particle construction

Let \(\mathcal P\) denote the ordinary, unconditioned particle algorithm. Use sequential independent proposals given the parent prefix, multinomial resampling proportional to the last positive incremental weights, and a final group with two possible positive weights \(w_n^{(0)},w_n^{(1)}\). All earlier proposals and incremental weights are common. Include any deterministic factors in the estimates. Each unnormalized path law i is the product of the proposal kernels and the incremental weights for i, including its constant. Its mass is \(Z_i\), its probability law is \(P_i\). In PI, the two orientations can be represented on the same proposal space. For the raw last layer include any frame restoration in the final independent group. In the guided case, the term \(J(t)^{2(V-1)}\) is common. In both cases the resulting physical path is a pair of short rings under \(P_0\), and a joined ring under \(P_1\). A marked path with the auxiliary frames can be generated from the corresponding ordinary arrays. Tree-fix each spatial array, then for raw closure sample the independent extra endpoint rotations and absorb their inverses into the assigned closing links for that orientation. This implements the change of variables of PI §6. Its pushforward is the stated path law by conditional Haar invariance.

For each i define an experiment \(\mathcal P_i\).

* Draw one complete path of law \(P_i\). Independently choose one uniform slot among S at each group.
* Place that path at those slots, with the indicated previous slot as parent at every step. Generate every other slot by the ordinary rule, including all parents of those slots.
* Erase the marks. Keep all the arrays and the two final averages before any terminal selection.

Then on the resulting unmarked system
\[
                 \frac{d\mathcal P_i}{d\mathcal P}
                               =\widehat Z_i/Z_i.                  \tag{2}
\]
For proof, fix a list of slots. The density ratio before the sum over lists includes the indicators that the prescribed parent links are present. The proposal factors cancel. For every nonterminal slot on the path the path weight cancels the numerator of the specified parent probability, leaving the sum of the S weights at that step. The final weight is left intact. Multiply by \(S^{-n}\) and the deterministic constant divided by \(Z_i\). For each terminal slot there is exactly one compatible ancestral list. Summing over the terminal index yields precisely (2). This also proves the claim when other paths descend from parts of the retained one. The final ratio can be computed without the earlier normalizers.

All expectations in (1) are under \(\mathcal P_0\). Since \(H\,d\mathcal P_1=R\,d\mathcal P_0\), the two statements in (1) follow and
\[
     D_S=E_{\mathcal P_0}\min(1,R)
          =\int\min(d\mathcal P_0,H\,d\mathcal P_1)
          =Z_0^{-1}E_{\mathcal P}\min(\widehat Z_0,\widehat Z_1).   \tag{3}
\]
Only \(\mathcal P_0\) is needed for the score. An event E on the **unmarked** system gives
\(D_S\le\mathcal P_0(E^c)+H\mathcal P_1(E)\).
The following tests do not inspect which particle was retained.

## 2. Finding a short record

For every terminal particle, reconstruct its candidate path through the ancestors and compare its first and last spatial slices in cylinder one by the test of PC at lag one. A short path has the near classification except with probability \(Ce^{-cV}\). In a joined path these same two labeled slices are at shortest lag \(m-1\), so the near classification has probability at most \(Ce^{-cV}\). The test is invariant under spatial frame changes.

Require one additional property of the terminal variables, called the terminal test below. Suppose it fails on the retained short path with probability at most u and passes for **each** nonretained final draw under \(\mathcal P_1\) with probability at most v, uniformly conditional on its open input. The event E that **some** terminal record is near and passes this test gives
\[
                           D_S\le Ce^{-cV}+u+(S-1)v.              \tag{4}
\]
In the first experiment inspect the retained record to bound the failure of E. In the second experiment use the far test for the retained record and the terminal test for all others. The decision rule is unmarked even though the two estimates on its errors use the hidden marks. All earlier history, including the number of descendants of a retained particle, is unrestricted in this argument.

For the raw Haar layer choose the \(k=2(V-1)\) final electric faces over the common spatial trees in the **short** orientation. Require their summed price times t to be at most \(A V\). On the true short rings, OS (1) gives \(u\le e^{-cV}\) for sufficiently large fixed A. On an ordinary terminal draw conditioned on arbitrary input spatial links the integral of the product of these \(e^{-t c}\) weights is exactly \(J(t)^k\). Integrate the leaves of each temporal tree, using left and right Haar translations by the fixed spatial bonds. Hence
\[
                v\le e^{A V}J(t)^k
                     =\exp[-3(V-1)\log t+O(V)] .                 \tag{5}
\]
This proves the first claimed range. This argument is for a conditional particle system. The different unconditioned experiment in PI needed an analysis of random ratios, since the change of law (2) is absent there.

## 3. A test surviving the tree proposal

Now all spatial tree links are fixed at identity in each slice, with common tree and orientation-independent guided temporal variables. Test cylinder one only. At least \(V/2\) vertices have spatial tree degree at most two. Indeed the degree sum is \(2V-2\), every vertex has degree at least one, and a vertex of degree at least three uses at least two above this minimum. Take a deterministic independent subset I of at least \(V/14\) of the low-degree vertices in the full spatial graph by greedy removal of closed neighborhoods. Write \(M=|I|\).

Condition on the spatial arrays and all terminal rungs outside I, as well as the second cylinder. In the short orientation write the six closing electric prices incident at x in I as
\[
                  6-b_x\cdot T_x,\qquad |b_x|\le6 .
\]
No incident face is counted twice. The vector \(b_x\) is known under this conditioning. At \(b_x=0\) set its direction arbitrarily. Under the true short path, the selected rungs are conditionally independent on the unit sphere with respective densities proportional to \(e^{t b_x\cdot T_x}\). This holds after spatial tree fixing because only site frame translations of the temporal Haar factors were made. Under the guided terminal proposal for an unmarked slot the rungs in I are also conditionally independent, with densities proportional to \(e^{t d_x\cdot T_x}\) where \(|d_x|\le2\), since only the tree bonds occur. In particular this second assertion is uniform over every possible open record. The parent selection is made before the terminal draw.

Call x good when \(|b_x|\ge5\). Under the true short law the probability of fewer than \(M/2\) good vertices is at most \(e^{-ctV}\) for large t. Each bad one forces a summed price greater than one on its incident faces, regardless of its own rung. Apply OS (1) at half tilt to the \(6M\) distinct faces.

At a good x record
\[
                 1_{\{t(1-T_x\cdot b_x/|b_x|)\le1\}}.
\]
For a unit vector with probability density proportional to \(e^{k t v\cdot T}\), the probability of this cap around v increases in k by scalar exponential tilting. At any other center it is no larger, since level sets of the density are concentric caps and their intersection with a cap of fixed area is maximized at the same center. For fixed \(k>0\) the centered cap probability tends to
\[
         p_k=\frac{\int_0^1 x^{1/2}e^{-kx}\,dx}
                        {\int_0^\infty x^{1/2}e^{-kx}\,dx}.
\]
Indeed \(x=t(1-v\cdot T)\) has density proportional to
\(x^{1/2}(2-x/t)_+^{1/2} e^{-kx}\) on the positive half line. In particular \(p_5>p_2\), by strict stochastic ordering. The short cap probabilities at good sites are at least \(p_5-o(1)\), and those for any guided terminal draw are at most \(p_2+o(1)\).

Require at least \(M/2\) good sites and a fraction at least \((p_5+p_2)/2\) of cap successes among them. The good set is known before the independent selected rungs are drawn. Conditional Hoeffding bounds followed by the ordinary estimate for bad sites give
\[
                            u+v\le C e^{-cV}.                     \tag{6}
\]
This proves (4) for \(S\le e^{c' V}\) with sufficiently small \(c'>0\). In particular the common change of variables that improves the upper estimate leaves an exponential cost in V for this bounded mean. This statement uses the specific last tree proposal. A draw already using the other incident electric faces need not satisfy the cap upper bound.

## 4. Precision and rare outcomes

Put \(v_i=\operatorname{Var}_{\mathcal P}(\widehat Z_i/Z_i)\) under the **unconditioned** population. The unbiasedness in that population and (2) give
\[
      H-D_S\le E_{\mathcal P_0}|R-H|
       = H E_{\mathcal P}\left|\widehat Z_1/Z_1-\widehat Z_0/Z_0\right|
       \le H(\sqrt{v_0}+\sqrt{v_1}).                              \tag{7}
\]
For the first inequality use \(H\le1\). This estimate does not require negative moments of an empirical denominator. PI (8) and (17) imply the stated upper costs. In detail use \(n=mV+1\) and the corresponding per-hit upper D from PI. For \(S\ge C n D/\epsilon^2\), both standard deviations are at most \(\epsilon/2\). With independent short starts and all other randomness independent across repetitions, the clipped statistic then gives a two-sided test up to that bias by the ordinary bounded-mean inequality. For example, with failure probability at most \(\alpha\), the empirical clipped mean minus \(\sqrt{\log(2/\alpha)/(2s)}\) from s repetitions is a lower bound on H, valid at **every** S. At the indicated larger S the empirical mean plus that sampling allowance plus \(\epsilon\) is an upper bound. Approximate starts in joint total variation \(\xi\) increase the failure probability by at most \(\xi\). They need not preserve the exact unbiasedness of the unbounded ratio.

Conversely at either smaller population range, for any \(0<z\le1\),
\[
  \mathcal P_0(R\ge z)\le D_S/z,\qquad
  E_{\mathcal P_0}[R\,1_{\{R\le1\}}]\le D_S,\qquad
  E_{\mathcal P_0} R^2\ge (H-D_S)^2/D_S .
\]
The last bound follows from Cauchy on \(R>1\). When H is bounded below, even the average of \(e^{o(V)}\) independent unbounded ratios tends to zero in probability by the first bound and a union bound. This is stronger for this experiment than a lower bound on a variance. It remains compatible with exact unbiasedness. None of the estimates imply that the true H is small.

## 5. The best possible clipped score after hiding more variables

For any common observation W of the unmarked system, the new density ratio is \(R_W=E_{\mathcal P_0}[R\mid W]\). This identity follows from (2), including when W is generated with additional randomness by the same channel under both laws. Then
\[
      E_{\mathcal P_0}\min(1,R_W)
        =\inf_{E\in\sigma(W)}
              \{\mathcal P_0(E^c)+H\mathcal P_1(E)\}.              \tag{8}
\]
Take the event \(R_W\le1\) for equality. The score improves on \(D_S\) by conditional concavity, but (4) continues to hold unchanged if the test above is readable from W. In particular forgetting ancestry alone leaves (4) in force when the output includes the unordered collection of complete final records.

There is a useful intermediate case. Let W be the entire particle history **through final parent selection**, excluding the terminal rungs. Let \(w_{ij}\) denote the terminal weight of child j under orientation i. Use constants common to both orientations. Then the projected ratio is exactly
\[
                    R_W=
             \frac{\sum_j E_{\mathcal P}[w_{1j}\mid W]}
                  {\sum_j E_{\mathcal P}[w_{0j}\mid W]}.           \tag{9}
\]
Indeed the open empirical normalizer and the averaging factor cancel from the conditional densities in (2). Each conditional integral is a full spatial temporal-link integral, with the magnetic endpoints held fixed. When tree coordinates are used, it is divided by the same \(J(t)^k\) for both orientations. Absorbing the spatial frames into each integral separately gives the identical ratio for the raw and guided closing rules at the same parents. This identity addresses both terminal proposals at once. Its evaluation and the overlap of the remaining projected histories are separate problems. The terminal tests (5)–(6) no longer apply after this projection. Constant W would give the unknown H itself and would be circular as a computation.

## 6. Relative form and the branch update

The PI pointed out that the same detector also bounds the **relative** error event even when H is small. With the exact positive H used only for analysis, put
\[
                   d_S=E_{\mathcal P_0}\min(1,R/H).
\]
Equation (3) with both measures normalized gives
\(d_S=\int\min(d\mathcal P_0,d\mathcal P_1)\). The right side of (4) was obtained using \(H\le1\), so exactly the same upper bound applies to \(d_S\). Consequently all the rare-outcome conclusions of §4 hold for \(R/H\) with mean one and \(D_S\) replaced by \(d_S\). In particular in the indicated low-population ranges, a fixed relative accuracy below one has exponentially small probability. At large S, (7) divided by H proves the converse accuracy statement.

There is a positive semidefinite update on a path and its orientation. Conditional on the current path, generate the remaining system as in §1. Given the unmarked result, choose orientation one with probability \(R/(1+R)\) and select one final particle with probability proportional to its final weight in the chosen orientation. Read its trajectory. To check the rule, put prior masses \(1,H\) on the two path laws without normalizing. The system densities with respect to \(\mathcal P\) are proportional to \(\widehat Z_0,\widehat Z_1\) by (2). The same slot calculation gives the weighted terminal selection conditional on the orientation and unmarked array. Hence the update consists of two conditional draws in one joint law. Its quadratic form is a squared conditional expectation, so it satisfies PJ §3. The short-to-joined probability is \(E_{\mathcal P_0} R/(1+R)\le D_S\). PJ's clipped-odds correction is at most twice this bound for one such update. On an initial short path, the probability of any transition to joined during n steps is at most \(nD_S\) by domination by the invariant law of masses \(1,H\). Thus in the small-population regimes the natural branch update also fails to change the orientation on any subexponential number of steps.

This obstruction needs the information present in the unmarked particle system. It does not apply as stated to (9), to a general block sampler that integrates the entire last electric layer, or to arbitrary changes of the stationary law during a proposal.
