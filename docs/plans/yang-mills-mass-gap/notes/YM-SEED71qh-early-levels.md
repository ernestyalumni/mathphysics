# YM-SEED71qh. An early restoration estimate on all six facets

## Result

Take the actual one-bit sign \(S\), cut \(\mathcal C=(B,D_{\partial,k})\), and restoration list of SEED71f on the original \(4s,8s,8s,8s\) Wilson torus. Assume \(\beta\) sufficiently large, \(s\ge\beta,\ 2\le k\le s/2\). Write
\[
    r=\lfloor\beta^{1/4}/16\rfloor,\qquad
    2\le d\le r/16,\qquad \delta=\beta^{-1/2}
\]
with d an integer. First supply the two transverse tangent directions on the six facets at the multiples of d among \(1,\ldots,k-1\). After this choose **any deterministic order** of the rest. The longitudinal j rails are already supplied by the cut.

At a remaining tangential link e use the following margins. Its j coordinate x is at least \(6r\), and each of the two in-facet transverse coordinates lies in \([-s+6r,2s-1-6r]\). Let h be the actual history just before e, V the next link, and \(A=S\). One can also take the fixed SEED71f decoder T where the local box of radius \(4r\) misses its projective-label support. Write
\[
     G_h=E\!\left[(E[A\mid h,V]-E[A\mid h])^2\mid h\right],
     \qquad I_h=I_{P(\cdot\mid h)}(A;V).
\]
For every fixed \(1\le p<\infty\), with constants independent of the deterministic order and of all sizes, I obtain
\[
        \boxed{\displaystyle 0\le G_h\le2I_h,\qquad
                    \|2I_h\|_{L^p(dP_h)}\le C_p\,d^{15}/\sqrt\beta .}     \tag{1}
\]
The inequality between the variables is almost sure. The rate is in probability norm over true histories. In particular (1) bounds the centered conditional row in SEED71f (7) at **its own history**, with no product approximation.

For \(d=\lfloor\beta^{1/40}\rfloor\) the rate is \(O_p(\beta^{-1/8})\). When \(k/r\to\infty\) the fraction of the entire list covered for S tends to one, including when \(k=\lceil5(1+6\beta)\log s\rceil\le s/2\). In particular the first such link may be read while a fraction tending to one is still hidden. The estimate pays the sum on any deterministic selection of \(o(\beta^{1/8})\) eligible rows at this d. The total over the whole strip remains open.

## Labels

**Conjectured** pending independent review. **Source-claims** for the sufficient shell, signed score estimates, closed current pairing and chart comparison. The PI checked the cutoff commutator iteration, normalization and treatment of the unresolved plane links by pinned detours. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED60-rotation SEED69-common-frame SEED71d-blanket SEED71f-restoration SEED71q-stereographic SEED71qb-dense SEED71qd-six-readings SEED71qe-closed-pairing SEED71qg-fixed-moments
do
    git show 7d7b109ff:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Actual available directions at the prefix

In the transverse box \([-s,2s-1]^3\) of SEED71d §2, including the time coordinate, choose one face normal. The facet of interest is on the first outside plane, with that normal coordinate equal to \(2s\) or \(-s-1\). Use a,b for the other two transverse axes, allowing time. Inside the stated margins the two a,b links on this plane are restoration candidates and all its j links are read. Indeed all local j coordinates stay in \([0,s-1]\), so there are no P pins and the inside anchors are in F. The links on the opposite time plane are remote even across the periodic seam. All inside and outside off-plane links in the local lift are free of h, including the first normal bonds on each side, with the following convention.

On a low facet the incoming normal anchored just outside is in the sufficient shell. Its endpoint has exactly one low coordinate, so this edge is the **sole** incident normal of the pivot group in SEED71f §4. There is no relative observation there. Work in the original raw law with the pivots unobserved. Neither the adjacent j rails nor the transverse tangent readings use this endpoint, and all quotient products with two or more normals are remote. The local pivots are therefore movable along with the other normal links. There are no corner readings in the local box. On a high facet the outgoing normal is absent from the sufficient shell. These checks use the sufficient cut, with no extra exterior pins. The Q chart, S and all P variables are outside the moves. The same holds for T under its extra support condition since it reads the initial cut and those labels alone.

Take the root at the transverse position of the tail of e and j coordinate \(x_0=d\lfloor x/d\rfloor\) on the facet. Use the signed coordinate order a,b,j,normal. The root-level a,b links in the patch are supplied. Every plane frame path uses only these links and j rails. Put \(L_l=g_y U_l g_z^{-1}\) for a positive link from y to z, and \(A'_l=\delta^{-1}\operatorname{Im}L_l\). For e, \(L_e\) is the based holonomy around a width-one rectangle of length \(x-x_0\le d\). Indeed its two rail paths start with the identity or one root-level tangent step. The chart
\[
                    X=\frac{2\operatorname{Im} L_e}
                                  {\delta(1+\operatorname{Re}L_e)}
\]
is invertible up to null sets at h. By SEED60 (1), for every fixed \(q\ge2\),
\[
         \|1-L_e\|_q\le C_q\delta\sqrt d,\qquad
         \Pr(\operatorname{Re} L_e<0)\le C e^{-c\beta/d}.           \tag{2}
\]

### 2. A column of the restricted plane operator

Let U be the set of as yet unobserved a,b links with tails within maximum distance \(r/8\) of the tail of e, including e. It is deterministic. Use the SEED71qb two-sided plane operator D with symbol
\[
    [\lambda+2(1-\alpha)](I-qq^*/\lambda),\quad
    q_i=e^{\mathrm i k_i}-1,\quad\lambda=|q|^2,\quad
    \alpha+\alpha^{-1}=2+\lambda,\quad 0<\alpha<1 .
\]
Here \(k_i\) is a plane frequency. On this finite set take the principal restriction \(D_U\). Consecutive j strings in U have length at most \(d-1\) because every multiple of d is supplied. The proof of SEED71qb (4) uses only the j Dirichlet difference on each string for its lower bound. Together with the spatial decay from SEED71qd §4 this gives
\[
      c d^{-2}I\le D_U\le14 I,\qquad
      |D_{yl}|\le C(1+\operatorname{dist}(y,l))^{-4}.              \tag{3}
\]
Distances use tails in the three-dimensional plane. Define
\[
      v=(D_U^{-1})_{ee},\quad c_y=(D_U^{-1})_{ye}/\sqrt v,\qquad
      1/14\le v\le C d^2,\quad c_e=\sqrt v .
\]
Use c for this real column in sums. Since \(\langle c,D_U c\rangle=1\), its counting second norm is at most \(C d\). We need the more localized estimates
\[
 \sum_{y\in U}|c_y|\le C d^5,\qquad
 \sum_{\operatorname{dist}(y,e)\ge R}|c_y|\le C d^7/R\quad (R\ge1).
                                                                    \tag{4}
\]

For the proof denote the counting second norm beyond R by \(C(R)\). Restrict to U a scalar cutoff \(\chi\) that is zero through \(R/2\), one from R on, and Lipschitz with constant \(C/R\). Since \(\chi D_U c=0\), applying \(D_U^{-1}\) to the commutator yields
\[
 C(R)\le C d^2\left(\frac{\log(2R)}{R}\, C(R/4)
            +R^{-5/2}\!\!\sum_{\operatorname{dist}(y,e)<R/4}|c_y|\right).
                                                                    \tag{5}
\]
In fact the absolute row and column sums of the commutator are bounded by \(C\log(2R)/R\) by (3), using the extra factor \(\min(1,C\operatorname{dist}/R)\). For columns indexed within \(R/4\) only entries at distance at least \(R/4\) can occur, giving column second norm \(C R^{-5/2}\) by the inverse-fourth decay.

Starting with \(C(R)\le C d\) and \(\log(2R)/R\le C R^{-7/8}\), the first use of (5) gives \(C(R)\le C d^3 R^{-7/8}\). The inner first mass in (5) is then at most \(C d^3 R^{5/8}\), by dyadic shells and Cauchy. The second use gives \(C(R)\le C d^5 R^{-7/4}\), hence global first mass \(C d^5\). The third gives \(C(R)\le C d^7 R^{-5/2}\). Small R in each step is covered by the global second norm. Summing the last bound over dyadic shells with the volume square roots proves (4). In particular
\[
               \sum |c_y|\,\operatorname{dist}(y,e)
                                \le C d^7\log(2r).                 \tag{6}
\]

### 3. The score, including free links beyond U

For each \(y\in U\) use the translated two-sided cochain \(a_y\) with unit plane value at y, smooth cutoff radius r and \(K=d_1^*d_1\) as in SEED71qb. Its generator only touches the single unobserved link y on the plane, and free directions elsewhere. Use the same root for every y. For clarity write \(Z_y\) for its three scaled parallel scores, and \(\lambda_{yl}=(Ka_y)(l)\) for **all** plane links l, including j. For any fixed \(q\ge2\), with \(\ell=\log(2r)\),
\[
   \left\|Z_y-\sum_{l\ {\rm plane}}\lambda_{yl} A'_l\right\|_q
       \le C_q\left[r^{-1}+\delta\big(r+(d+\operatorname{dist}(e,y))\ell\big)\right].
                                                                    \tag{7}
\]
Here is the fixed-order justification and the role of the new point estimate.

1. The off-plane restriction of \(Ka_y\) has first norm \(C/r\) and divergence supported on the plane with first norm \(C/r^2\), by SEED71qe (7). The first normal row uses only same-side differences. Close this divergence on the plane tree from §1, adding length \(O(r)\) per endpoint and zero pairing because every added edge has \(L_l=1\). Apply SEED71qg (10) at the last step with an even order at least q. Its box fits the required ordinary support because \(n_*=\lfloor\beta^{1/4}\rfloor\) here. This gives \(C_q/r\).
2. At a shell of size t about y the \(2q\)-norm of the framed chords is at most \(C_q\delta\sqrt{t+d+\operatorname{dist}(e,y)}\). Each dyadic shell has bounded first curl mass for the unit cochain, including the interface. The four-link linearization after scaling therefore costs \(C_q\delta[r+(d+\operatorname{dist}(e,y))\ell]\).
3. The incidence rotation error is a bounded number of groups \(\sum_i b_i Y_i F_a(p_i)\) as in SEED71qb §3. Here a denotes a color. The first mass of the inverse-cube coefficients is \(O(r)\), and the prefix rotation differences have \(2q\)-norm \(C_q\delta\sqrt r\). All incident faces lie within \(n_*\) of the root. Replace the face by its **unrestricted** point score from SEED71qg (1) with the original L cutoff. Its ordinary \(2q\)-norm residual is \(C_q/n_*\), so this part costs \(C_q\delta\sqrt r\). The signed score sum itself costs \(C_q\delta r\) by SEED69 (11). Indeed the inverse-cube estimates for the auxiliary potentials, weighted path derivatives and parallel Hessians there are uniform also for this smaller cutoff. The common paths have four monotone runs and stay within \(O(r)\). Use an even order above q in the single integration. The unrestricted derivatives are used only under the ordinary law.

The point improvement in step 3 reduces the residual part by a factor of order \(\sqrt r\). The four-link linearization and the other terms still have the stated rate in (7).

Put \(Z=\sum_y c_y Z_y,\ \lambda_l=\sum_y c_y\lambda_{yl}\). Since all pairs in U lie well inside the cutoff plateaus, \(\lambda_l={\bf1}_{l=e}/\sqrt v\) on U. By (4), (6), (7), \(\delta\le C r^{-2}\) and \(\ell\le C r\),
\[
               \left\|Z-\sum_l\lambda_l A'_l\right\|_q
                                 \le C_q d^7/r .                   \tag{8}
\]
It is important that unobserved plane links outside U have so far been **included** in this pairing.

Let J index those unobserved external plane links with nonzero coefficient. Then
\[
                           \sum_{l\in J}|\lambda_l|\le C d^7/r .  \tag{9}
\]
In fact \(|\lambda_{yl}|\le C(1+\operatorname{dist}(y,l))^{-4}\). Away from the shell this is the plane symbol bound or zero. At cutoff radius the commutator uses at least one cutoff difference and the inverse-cube amplitude, even allowing the interface jump. For y within \(r/16\) of e every l in J is at distance at least \(r/16\) from y. Thus this part costs at most \(C d^5/r\). For y farther away use the uniform absolute row sum and the tail in (4).

Every link l in J has a detour along j to its preceding supplied multiple of d, across that level and back. It stays in the local margins. In particular no missing link occurs in the detour. Denote its scaled framed imaginary part by \(\widetilde A_l\), using exactly the same endpoint frames. The chord discrepancy is that of a width-one strip of length at most d up to isometries. Hence
\[
                       \|A'_l-\widetilde A_l\|_q\le C_q\sqrt d
\]
by SEED60 (1). Put
\[
        B=-\sum_{l\ {\rm supplied}}\lambda_l A'_l
                              -\sum_{l\in J}\lambda_l\widetilde A_l .
\]
Here B is a common h-measurable shift, separate from the boundary label in \(\mathcal C\). Every endpoint frame in it uses the pinned root level and rails, even for the detours. Combining (8)–(9),
\[
               \|A'_e/\sqrt v-B-Z\|_q\le C_q d^{15/2}/r .          \tag{10}
\]
The deterministic choice of U is used when applying ordinary moment estimates to these weighted sums.

### 4. The actual sign and the stereographic pole

With M the chart derivative and \(\rho\) the stereographic Haar density in SEED71q §4, set
\[
         R=X/\sqrt v-B+\sqrt v\,\nabla\log\rho(X)-M^{-\mathsf T}Z .
\]
Let \(\gamma_h=N(\sqrt v B,v I_3)\). The combined scaled generator \(\sum c_y\partial_{a_y,i}\) acts on X by \(\sqrt v M(X)\) in the respective columns. All other plane entries it moves are unobserved. The paths to the active endpoints are pinned and all varied links have the divergence-free property of the signed coordinate paths. Thus this generator fixes h and A. Conditional Haar integration by parts as in SEED71q gives
\[
       \sqrt v\,\nabla\log(p_{X\mid h,A}/\gamma_h)(X)
                                    =E[R\mid X,h,A].              \tag{11}
\]
Neither the unobserved J links nor the off-plane field were supplied in the conditional law. The same Gaussian is used for both sign values.

We need \(\|E[|R|^2\mid h]\|_p\), which does not require the full chart to have moment \(2p\). The terms of (10) have that moment estimate. The Haar term costs \(C\delta d\) pointwise. The inverse distortion is bounded by \(C\min(1,\delta|X|)\), with \(4p\)-norm at most \(C_p\delta\sqrt d\) by (2) on the positive cap and the bad probability on its complement. The score Z has \(4p\)-norm \(C_p d^5\) by (4) and SEED69 (5). Their product thus has \(2p\)-norm at most \(C_p\delta d^{11/2}\). On \(\operatorname{Re}L_e\ge0\), the difference \(X-A'_e\) costs \(C_p\delta^2 d^{3/2}\) in this same norm by the cubic expansion and (2).

On \(E=\{\operatorname{Re} L_e<0\}\) use any fixed \(2<p_0<3\). The conditional peak for V given its complement is at most \(C\beta^{3/2}\) against Haar by the six staples. The frame translations at e are fixed in h and the Haar \(p_0\) moment of X is \(C_{p_0}\delta^{-p_0}\). Mixing the peak bound and applying conditional Hölder gives
\[
   E[|X|^2{\bf1}_E\mid h]\le C\beta^{C'} P(E\mid h)^{1-2/p_0}.
\]
The p-norm of this expression is exponentially small up to polynomial factors by (2) and \(E[P(E\mid h)^a]\le P(E)^{\min(1,a)}\) for \(a>0\). The bounded scaled imaginary term on E is cheaper. Using conditional Jensen for the other terms and \(v\ge1/14\) now gives
\[
                      \|E[|R|^2\mid h]\|_p
                                      \le C_p d^{15}/r^2 .         \tag{12}
\]

Apply Gaussian logarithmic Sobolev in (11) and average over the sign at each h. The average conditional relative entropy to \(\gamma_h\) includes \(I_h\) plus the nonnegative relative entropy of the mixture. Conditional Jensen and binary Pinsker give \(G_h\le2I_h\le E[|R|^2\mid h]\), proving (1). Equivalently, SEED71qc (1) applies to the standardized variable \(X/\sqrt v-B\) with R above. Its integrand uses the covariance of A and R at the **same** noisy observation and h. The proof here bounds it by the conditional second moment without claiming further cancellation from A.

### 5. Count and limits

There are \(108s^2(k-1)\) tangents in SEED71f §4 out of \((108s^2+27s-1)(k-1)\) restored coordinates. The supplied multiples, starting margin, transverse margins and other coordinates together exclude at most a fraction
\[
                        C(1/d+r/k+r/s+1/s)
\]
for S. Thus one may supply only a vanishing fraction before using (1) on almost the entire list, at the stated growing choice of d and k. These are counts of rows with a small **individual** price. At any deterministic collection of m eligible positions the expected sum of their gains is bounded by \(C m d^{15}/\sqrt\beta\), with the actual intervening observations retained. For T one needs its additional support condition at every tested row.

## Not done / not checked

**GAP:** The upper estimate diverges when multiplied by the full count on the issued physical family. Even the sparse supplied levels can carry sign information, and the tower for the unconditioned cut does not bound their cumulative gain. There is no pointwise uniformity in the observed values, no adaptive-order assertion and no full sign or physical gap estimate. Keep the cutoff at fixed issued index with \(s=\lceil L_{\rm phys}/a_{\rm lat}\rceil\) before the outer returns.

## Resume here

Test which of the remaining terms in (10) can correlate with the remote sign after projection. Any transfer from ordinary covariance has to preserve the supplied levels, j rails and other revealed readings of this very h.
