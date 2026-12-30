# YM-SEED71qvzxpf. A lower bound for the Wilson particle estimate and a finite-bit upper bound

## Result

Take the ordinary SU(2) Wilson rings and the exact group order and multinomial particle sampler in PE, \(h=m,2m\), \(V=(2m)^3\), \(n=hV\), \(\log m\asymp t\to\infty\). The second moment of this particular estimate of either \(Z_h\) has an exponential lower bound. For some \(c,c'>0\), eventually
\[
     S\le e^{cV}\quad\Longrightarrow\quad
           E\widehat Z_h^2/Z_h^2\ge e^{c' V}.                     \tag{1}
\]
Consequently the log particle count for bounded relative second moment is \(\Theta(V)\) by PE. The proof includes small particle numbers. It does not bound the complexity of a correlated estimate of \(Z_{2m}/Z_m^2\), a different choice of proposals, a clipped estimator, or a high-probability task based on typical outputs alone. Section 4 gives a finite-bit version of the PE upper test for the two partition values.

**Conjectured** paper proof. Uses PC §§1–4 and PE §§1–3 including the **Source-claim** R552ch (1). The PI and author independently proposed distinguishing a closed prefix from an open cylinder. The PI proposed the exact comparison law for every set of particle coincidences. The conditional entropy test below handles the small-S range.

**Evidence.**

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only d54c27716 "$N" | grep -E 'R552ch-wilson|SEED71qvzx(o[s]|p[c-e])-'
~~~

## 1. A probability law for each term of the second moment

Use the notation of PE. Let P be the full periodic probability law (in the common tree gauge) on the n groups. Write \(w=\prod_i w_i,\ Z=Z_h\). For \(I=\{i_1<\cdots<i_k\}\) let \(A_I\) denote the conditional contribution to \(E\widehat Z_h^2/Z^2\) in PE (3) with precisely these diagonal substitutions. Thus \(A_\varnothing=1\).

For nonempty I define a second law \(Q_I\) as follows.

* Draw the prefix through \(i_1-1\) from product Haar weighted by the potentials ending on that prefix, normalized on the prefix.
* At each \(i_j\) draw that group from its unweighted Haar reference independent of the prefix. Then draw groups \(i_j+1,\ldots,i_{j+1}-1\) jointly, given the current prefix, with just the product of the corresponding potentials and their own conditional normalizer. Use \(i_{k+1}=n+1\). Empty blocks cost one.

This law is used only in the proof. Write \(Z_{<i_1}\) for the first prefix normalizer and \(B_j(x_{\le i_j})\) for the integral of the weights on the block strictly after \(i_j\) up to the next coincidence, excluding the latter. Then
\[
     L_I=Z_{<i_1}\prod_j w_{i_j}(x_{\le i_j}) B_j(x_{\le i_j}),
     \qquad
     \frac{dQ_I}{d\nu}=\frac w{L_I},\quad
     A_I=E_P[L_I/Z]=\int (dP/dQ_I)^2\,dQ_I.                     \tag{2}
\]
Indeed at each coincidence the entire current second prefix is replaced by the first **before** the current weight is taken. Integrating all second-array variables for fixed first array gives \(L_I\), including the first prefix integral and one conditional integral per independent intervening block. This proves (2) by PE (3). In particular \(\log A_I\ge D(P\|Q_I)\) by Jensen. These are exact quantities for the normalized Wilson law before any use of deletion bounds.

## 2. Many early substitutions

On each time level mark a spatial vertex if it has an earlier spatial neighbor in the common tree. At least \((V-1)/6\) vertices are marked because every tree bond has a later end and degrees are at most six. Let G be the set of marked group indices over all times. For each such i choose one earlier neighbor. The price \(Y_i\) of the electric plaquette over that tree edge is \(1-\operatorname{ReTr}(U_i U_{\rm earlier}^{-1})/2\) for the corresponding outgoing temporal links. The spatial tree is the same on all slices, including across the wrap.

When \(i\in I\cap G\), its conditional law in \(Q_I\) given all previous groups is fresh Haar. At fixed previous groups the exponential moment of \(-tY_i\) against it is \(J(t)\). The variational lower bound on conditional entropy with this test, followed by the chain rule and (2), gives
\[
           \log A_I\ge
              \sum_{i\in I\cap G}[-E_P tY_i-\log J(t)] .
\]
By OS (1), \(E_P tY_i\le3\log2\), and \(J(t)\le C t^{-3/2}\). Consequently binomial averaging, with independent inclusion probability \(1/S\), yields
\[
               E\widehat Z_h^2/Z^2
                      \ge(1+(c t^{3/2}-1)/S)^{|G|}.              \tag{3}
\]
For every fixed \(C_0\) and \(S\le C_0 h\) the log of (3) exceeds a positive constant times V eventually, since \(|G|\ge c hV\) and \(t^{3/2}/h\to0\). This covers \(S=1\) as well.

## 3. One late substitution

Take \(i=(h-1)V+1\), the first group of the final time slice, and \(I=\{i\}\). Up to terms independent of the past spatial links, the prefix in \(Q_I\) is an open cylinder on the \(h-1\) slices \(0,\ldots,h-2\). It contains every magnetic factor there, all electric factors between consecutive retained slices, and just the tree electric factors on the outgoing step at \(h-2\). Those last factors involve the extra outgoing temporal links alone, and their integral is \(J(t)^{V-1}\) by successive leaf integrations. Non-tree outgoing factors use the unprocessed upper spatial chords. No temporal wrap factor has finished. Thus on spatial gauge-invariant readings the prefix has the free-end law with **full** magnetic weights on both ends. In particular no pinned spatial frame is imposed on the true open cylinder by this description.

We check that some event E on its two end slices satisfies
\[
                         P(E)\ge1-e^{-cV},\qquad
                        Q_I(E)\le e^{-cV} .                      \tag{4}
\]
Use PC with near lag two on P and a sufficiently large **fixed** spatial patch radius R. The tested slices are 0 and \(h-2\). E reports close separation in a majority of the locations. The near estimate in PC gives the first inequality, absorbing fixed factors in c. Two adjustments for the free ends are detailed next.

### 3.1. Paying the pins

Represent the open cylinder instead on the periodic torus with time period \(h-1\), deleting only non-tree electric faces on its wrap. Its unused wrap temporal links with the retained tree factors again integrate to a constant, giving the same spatial invariant law. For any set \(\mathcal B\) of ordinary, nonwrap faces,
\[
       E_{\rm open}\exp[(t/4)\sum_{f\in\mathcal B}c(U_f)]
                          \le \exp(C V+C|\mathcal B|).            \tag{5}
\]
Indeed the deleted wrap integral is at least the original periodic integral since the original unnormalized face weights are bounded by one. For the numerator apply PE (6)–(10) with just one deleted layer of non-tree temporal faces. The witnesses are all retained. Use coefficients \(t/4\) instead of \(t/2\) on witnesses in \(\mathcal B\), and \(3t/4\) on other members of \(\mathcal B\). Inequality PE (9) pays the restoration by the same reduction \(t/2\) on each witness. The extra constant fees on \(\mathcal B\) cost \(O(|\mathcal B|)\) in the log by (5) of PE. This proves (5) here. R552ch permits the odd period \(h-1\).

At each spatial location of PC take a time half-box going inward from each free end, of depth R, with the same spatial radius R. For large m they are disjoint. Condition on the exterior, the lateral edges on the walls and the inward end of each box, **leaving the physical end free** away from those walls. The conditional interiors factor. For \(J_*\asymp V/R^3\) locations the union of boxes has at most \(C J_* R^4\) faces. The comparison (5) and \(V\le C J_* R^4\) give exponentially small probability of \(J_*/16\) bad locations at a sufficiently large absolute pin budget K as in PC §4. Choose this K before choosing the constants in the PC tests.

### 3.2. Conditional fluctuation at a free end

The actual raw open cylinder may be used after integrating the extra temporal links. In each half-box pin exactly the graph of the lateral walls and the inward end, using no condition on spatial edges in the relative interior of the free end. Every face involving a free edge is in the box. The pinned graph is connected with diameter \(O(R)\). Extend its tree to free vertices by temporal paths to the inward end. This gives exactly the tree-loop bound and the normalization comparison of PC §1. In particular at this large fixed R and then large t the affine Gaussian on each good half-box approximates the free variables with the errors in PC (3).

The test of PC (6) at the free end has the same uniform lower bound on conditional linear variance. The variation \(rD_1^* w\) in the second edge direction can take height one at the free end, falling linearly to zero at inward distance r. Its curl has bounded squared norm and the pairing is bounded below exactly as in PC §3, since there is no face beyond the free end. No harmonic gradient estimate at this boundary is needed. Independence between the two conditional half-boxes and the uniform bound on the radial Gaussian density therefore give the far estimate of PC §4. This proves the second half of (4), with no cost for a change of gauge.

Now use Cauchy in (2) on E. We get \(A_{\{i\}}\ge P(E)^2/Q_I(E)\ge e^{c_1 V}\) for some \(c_1>0\). The single term contributes at least
\[
             S^{-1}(1-1/S)^{n-1}e^{c_1 V}
                         \ge S^{-1}\exp(c_1 V-2n/S)
                         \quad(S\ge2).
\]
Choose \(C_0>8/c_1\) in §2. The last bound covers \(C_0 h\le S\le\exp(c_1 V/4)\), proving (1) with (3). This lower bound identifies a specific difficulty for this ordering. At the last time level the resampling population must represent a near-lag pair of fields under a prefix law that has not incorporated their periodic connection.

## 4. Finite-bit confidence intervals for the continuum of group values

Here “continuum of group values” refers to Haar integration on a fixed lattice. Take rational t and a rational target \(0<\eta\le1/4\). Let \(L_f=6hV\) be the face count. Use \(d=\eta/(8L_f)\). Replace each Haar variable by three independent uniform midpoint grid labels of M bins each, where M is a power of two. Use the map from independent uniforms \(u,v,w\) to
\[
  (\sqrt u\cos(2\pi v),\sqrt u\sin(2\pi v),
              \sqrt{1-u}\cos(2\pi w),\sqrt{1-u}\sin(2\pi w)).
\]
This gives probability Haar by the volume element of the three-sphere. The image diameter of one cell is at most \(C/\sqrt M\) by the square-root modulus and the angular Lipschitz bound. Since group multiplication is isometric in each factor on unit quaternions, choose \(M\ge(C' t/d)^2\) so the variation of every log weight within its cell is at most \(d/2\). For example \(C'=200\) suffices by summing the four link errors. This includes inverse links and fixed tree links.

At a grid point replace each face weight by a positive rational with binary denominator, at most one and within \(d/2\) in logarithm. The true value lies in \([e^{-2t},1]\). Approximating to absolute error below \((d/8)2^{-\lceil 3t\rceil}\), then clipping above at one, suffices. For example use bisection for roots and convergent Taylor series for sine, cosine and the exponential with interval remainders. The angles are bounded and the exponential argument has absolute value at most \(2t\). Taylor truncation after \(C(1+t+\log(1/d))\) terms with sufficiently large C suffices by the factorial remainder bound, at polynomial bit precision. One can enclose \(\pi\) by the arctangent series at \(1/5\) and \(1/239\) in Machin's formula. All faces can share a denominator with \(O(1+t+\log(1/d))\) bits. Polynomial dependence on t here is on its magnitude.

For the full and every deleted integral the discrete partition value differs from the continuous one by a factor between \(e^{-L_f d}\) and \(e^{L_f d}\), by pointwise comparison on cells and integration. Thus the second-moment proof of PE (3)–(4) works on the finite grid using \(D'=2D\), since for each nonempty I the ratio of deleted to full values grows by at most \(e^{2L_f d}\le2\). Use the exact ratio one at the empty set. This avoids any assumption that the grid itself has exact gauge invariance. One can use the explicit F and (2) of PE with a directed lower enclosure of J, or the deterministic list prices of PE §4 with directed upper enclosures. Even the elementary \(J(u)\) bounds suffice for a finite schedule. For example integrate the Haar density \((2/\pi)\sqrt{c(2-c)}\) on \(0\le c\le(1+u)^{-1}\) for a lower bound and use its square-root upper bound for \(u\ge1\), giving
\[
             (1+u)^{-3/2}/10\le J(u)\le 4(1+u)^{-3/2}.
\]
Rounding the resulting per-stage product upward by a bounded factor in each face fee preserves the order in PE (1).

With exact rational weights the multinomial parent selection is an integer draw by clearing denominators. Draw a uniform binary integer below the next power of two and reject values outside the desired range. Each trial succeeds with probability at least one half. On a budget of \(B_*\) total selections, allowing \(\lceil\log_2(B_*/\xi)\rceil+1\) trials for each selection makes the probability of any exhaustion at most \(\xi\). On exhaustion return an inconclusive result. Integer sizes for the running partition product grow at most linearly in the total of the per-stage denominator bit lengths and the bit lengths of the sums of S weights. With exact sums or cumulative tables this costs a polynomial in \(S,h,V,t,1/\eta,\log(1/\xi)\) and input bit lengths. The same limiting order \(\exp(O(V))\) holds at fixed accuracy and confidence on the stated matched scale.

Apply PE (11) at each period to the discrete estimates, then enlarge the lower and upper ratio limits by multiplying by \(e^{-L_{f,2m}d_{2m}-2 L_{f,m}d_m}\) and its reciprocal respectively, with outward rounding. This gives confidence intervals for the actual continuous-link H without a weight roundoff assumption. A discrete output field is singular relative to the continuous law. Total variation for that purpose requires a further within-cell randomization, for example independent uniform continuous labels inside the selected cells in the ideal sampling model. The ratio test requires no such randomization. No computational claim of feasibility at the physical box follows from the bit bound.
