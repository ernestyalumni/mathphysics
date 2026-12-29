# YM-SEED71qvzxnx. Renewing the curl bound at a completed polynomial width

## Result

Use the ordinary periodic four-dimensional fundamental SU(2) Wilson law with unit face price \(1-\operatorname{Re}U_f\), coupling \(t\to\infty,\ L=\log t,\ \lambda=t^{-1/2}\). A logarithmic subscript permits a fixed polynomial in L. The angular tuple a, the co-closed zero-mean field v, and the periodic site array g use exactly the product chart of SEED71qvzxnw (NW). Other capitalized two-letter suffixes also refer to SEED71qvzx. All probability statements are about the original Wilson law, with the same draw used on overlapping patches.

**Conjectured**, conditional on NW, NI and their paper **Source-claims**, including the interior comparison NB, the reflected comparison NE and the pressure transfer in MA appendix. The reference exponent A and the target exponent \(\alpha\) are fixed. We show under these inputs that for
\[
       1\le A<3/2,\qquad A<\alpha<A+1/2,\qquad
       D=\lfloor t^A\rfloor,\qquad b=\lfloor t^\alpha\rfloor
\]
the following conclusions hold with failure \(O_P(t^{-P})\) for every prescribed P, with constants chosen accordingly.

* On the reference \((2D)^4\) one can use an actual chart among the sixteen signs with
\[
 U'_{x,i}=g_x e^{v_{x,i}} A_i g_{x+i}^{-1},\quad
 |A_i-1|\le C/D,\qquad
 v=d_1^*Y,\quad \|v\|_\infty+\|Y\|_\infty\le C_P\lambda L,\quad
 D^2\max_{i,j}|A_iA_j-A_jA_i|\lesssim_L\lambda.                        \tag{1}
\]
Here \(A_i=e^{a_i}\), a different use of the letter A from the exponent.
* For every target torus with integer \(b\le N_i\le2b\) the analogous representation with \(g_0=1\) satisfies
\[
 \begin{aligned}
    \max_i N_i|a_i|&\le.54\pi,\qquad
    b\,{\rm dist}(a,\mathcal C)=O(t^{-\delta}),\\
    v&=d_1^*T+w,\qquad
    \|T\|_\infty\le C_P\lambda L,\qquad
    \|w\|_\infty\lesssim_L\lambda/D .
 \end{aligned}                                                       \tag{2}
\]
Here \(\mathcal C\) is the cone of collinear tuples and \(\delta>0\). In particular this works at every fixed \(3/2\le\alpha<2\) by choosing \(A\) first in \((\alpha-1/2,3/2)\). The theorem is about placement of the field. It uses the conditional curvature bounds only at the reference and the exact Wilson law at both widths. It supplies no Hessian estimate on the target.

## Evidence

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show 782446139:"$N/YM-SEED71qvzxnw-fifth-score.md"
git show 588df774e:"$N/YM-SEED71qvzxni-schatten-jumps.md"
git show 572f054a0:"$N/YM-SEED71qvzxnd-patching-curl-potentials.md"
~~~

### 1. A small adjustment in the reference powers

Set \(\sigma_0=2A-2,\ 0<4\tau<1-\sigma_0\). In the proof of NW use
\[
 c=\sigma_0+\tau,\quad \zeta=\sigma_0+4\tau,\quad
 r=\lambda^{1+c},\quad R=\lambda^\zeta,\quad
 d=D^{-1},\quad\theta=d/\lambda,\quad e=dR,\quad\eta=e/r.
\]
At the reference width use the cutoffs of NW, including the middle maximum \(R L^{12}\) in scaled variables and the fixed absolute angular caps. The required stopping order in NW (2) is chosen **after** \(\zeta\). Its §§1–5 require the strict powers \(\lambda\ll R,\ \lambda R\ll r,\ r\ll\theta,\ \theta\ll R\), and the mixed margins \(1-\sigma_0,\ 2-\sigma_0-\zeta\). These still hold. The four ratios \(r/\theta,e/r^2,e/\theta^2,\eta/\theta\) have positive exponents \(\tau,2\tau,4\tau,3\tau\). In particular the hypotheses of NA §§6–7 used in NW §6 still hold.

In NW §6 the two terms \(dR\theta,\lambda R\theta^2\) now gain \(\lambda^\tau\) against \(r^3\). The next four terms there have margins \(5\tau,5\tau,8\tau,2-3\tau\). The seven terms in NW (11) have margins
\[
          5\tau,\quad9\tau,\quad1+\tau,\quad2-2\sigma_0-3\tau,
              \quad1+9\tau,\quad2-2\sigma_0+\tau,\quad3-3c .
\]
All are strictly positive. Hence the middle mean at fixed soft input z and angle obeys
\[
                       \|E[m\mid z,a]\|_\infty
                             \le C t^{-\delta_0}r                   \tag{3}
\]
for some \(\delta_0>0\). Here m denotes the middle field in scaled coordinates. This uses the NA (21) mean equation with the higher terms kept as in NW (11). The projected inverse loses \(O_L(r^{-2})\). The proof uses the same temporary bound on the whole segment in z before continuity closes it.
The soft margins in NW §6 still hold with the new \(\zeta\). In particular \(\lambda^3R\theta=\lambda^2 d R\ll d^2\), and the one-loop remainder \(\lambda^2 r^2\ll d^2\). Coverage of this same reference chart uses the MD width \(D_0\) in NW §7. Its middle cap still fits since \(D_0 R\) grows by a power, and its soft cap still fits since \(D\lambda r\to0\) by a power. The inverse and posterior requirements in NK §§3–4 use \(\lambda R/r\ll1\), unchanged. The pressure conclusion NW (13) therefore holds at D with the adjusted powers. It would already follow from the original parameter choice since its left side is independent of the chart.

### 2. A new full curl potential

First work on the true fixed-angle unselected reference chart. Write \(v=\lambda(z+m+y)\) with y the high field, and \(\Delta\) for the positive component Laplacian. Set
\[
                    Y=d_1\Delta^{-1}v
\]
using the mean-zero inverse. Since v is co-closed and has zero mean, \(v=d_1^*Y\). We estimate this particular potential, which is defined on the full reference torus. The residual w from the earlier patching step does not appear in this formula.

By the three conditional curvature bounds of NW, for each band in its own conditional law, linear tests of its fluctuation about the conditional mean have sub-Gaussian variance proxy bounded by \(C\Delta^{-1}\) in the scaled coordinates. Indeed along a linear tilt the same Hessian lower bound holds on the same convex domain. Applying the covariance inequality to the tilt and integrating twice gives the assertion. Thus at each entry of the contribution to \(Y/\lambda\), the proxy is at most
\[
           C(2D)^{-4}\sum_{p\ne0}\rho_p^{-4}\le C' L,\qquad
                \rho_p^2=\sum_i|1-e^{ip_i}|^2 .
\]
This follows from the multiplier norm \(C/\rho_p\) of the potential and the inverse-square covariance proxy. For \(v/\lambda\) the corresponding sum of inverse squares is bounded. No independence between entries or between bands is used.

The mean of z at each angle is zero. Indeed its law is invariant under translations and it has no constant mode. This uses the unselected chart with the pinned-column shear removed as in MJ. For the other bands, the first norm of \(d_1\Delta^{-1}\) is \(O_L(1/q)\) on fields with no frequencies below q. Insert a smooth cutoff killing frequencies below \(q/2\) and equal to one above q. On a dyadic shell of radius s the inverse-times-gradient has first norm \(O(1/s)\) by scaled differencing of the smooth symbol, as in NB §1. Summing gives the assertion. It follows from (3) and NW (4) that the conditional mean contributions to \(Y/\lambda\) are \(O_L(t^{-\delta_0})\) and \(O_L(\lambda/R)\), respectively. Both tend to zero. The same is true of the contributions to \(v/\lambda\). Taking \(C_P L\) for each centered test and using the polynomial number of entries proves
\[
   \Pr\big(\|v\|_\infty+\|Y\|_\infty>C_P\lambda L\mid a\big)
                                                         \le t^{-P} . \tag{4}
\]
The precise single log in (4) permits the unchanged cutoffs on the next torus.

### 3. Restoring the original law

For the reference torus use the NI placement argument in NW §7 with the requested polynomial failure exponent enlarged as needed. It is legitimate to enlarge this exponent since the MD pressure bound used in that argument is already fixed. Let \(n_0=\lceil128D/D_0\rceil\). At the nominal constant tuple NI §6 gives \(D\,{\rm dist}(a^0,\mathcal C)\lesssim_L\sqrt{n_0\lambda}\), which tends to zero by a power. The final change in ND (10)–(11) moves this tuple by \(O_L(\lambda/D_0)\).
Hence the placed tuple has \(D^2\chi(A)=O(t^{-\delta_1})\) for some \(\delta_1>0\), using the size \(O(1/D)\) of each angle and comparison with a collinear tuple. For each sign, integrate (4) against the actual mass in that one chart. Its mass is at most one by injectivity and the Wilson invariance under the sign. Sum over the sixteen signs and add the uncovered failure. This proves the existence, in the original field, of one and the same representation with the preliminary commutator estimate and (4). No conditional independence under a maximizing chart selection was needed.

Apply NE (3) on \((2D)^4\). Its proof uses local readings on the two reflected halves of the original torus and the two-plane conditional factorization, hence can be used at this D. It strengthens the preliminary commutator bound to (1) for every successful witness. The constant from the failure union is absorbed by increasing the initial confidence exponent.

### 4. Transfer to the larger box

As in NK §2 test local existence on each lifted closed D-cube. The representation just obtained supplies ND (1) with \(X=\lambda/D^2\) and the precise potential bound \(C_P\lambda L\). Wrapping signs are local site changes. Reversing a directed edge conjugates the reversed v by \(A_i^{-1}\), changing it by \(O_L(\lambda/D)\), paid in the residual of ND (1). This also covers the reflected placements. The tests of existence use compact projection with closed bounds.

The pressure estimate NW (13) at D supplies \(O(L)\) per box for all periods in \([2D,4D]\). Thus MA appendix (A5)–(A6) transfers the tests to the target with arbitrary polynomial confidence, uniformly over the \(n^4\) placements, \(n=\lceil128b/D\rceil\). In detail, for a pressure loss bounded by \(C_p L\) use reference failure \(O(t^{-16P'})\) with \(P'>16C_p+P+4(\alpha-A)+2\), and use a union bound.
Choose the pressure constant first. NW (13) also gives the pressure input at reference period \(2D\) for NI (6). Now
\[
        n\lambda=O(t^{\alpha-A-1/2}),\qquad
            n^2/D=O(t^{2\alpha-3A})
\]
both vanish by powers since \(A\ge1\) and the upper endpoint for \(\alpha\) is strict. Apply NI §§6–7 with rectangle parameter one. The same control on the final tuple used in §3 gives the power saving in (2). The transport, interpolation and final gauge solve there preserve the constant-times-\(\lambda L\) face bound. This proves (2).

### 5. Examples of usable cutoffs

The sharp projection bound ND (12) reads
\[
       \|P_{<s}v\|_\infty\le C\lambda L^5s+O_L(\lambda/D)
                    \qquad(b^{-1}\ll s\ll1).                         \tag{5}
\]
Also \(\|v\|_\infty\le C'\lambda L\). For example take
\[
 \alpha=1.5005,\quad A=1.1,\quad
 R_*=\lambda^{.95},\qquad Q_*=\lambda^{1.01},\qquad
 r_*=\lambda^{2.0025}.
\]
Then \(b\lambda/D\ll1,\ b\lambda r_*\ll1,\ DQ_*\gg1\). Equations (2) and (5) give simultaneously in a single chart
\[
 \begin{split}
 \|P_{<r_*}v\|_\infty&=o(1/b),\\
 \|P_{[r_*,Q_*)}v\|_\infty&=o(\lambda Q_* L^{12}),\\
 \|P_{[Q_*,R_*)}v\|_\infty&=o(\lambda R_* L^{12}),\\
 \|P_{\ge R_*}v\|_\infty&=o(R_*).
 \end{split}
\]

**GAP.** The cutoff placement concerns the original field before selection. Convexity of the successive conditional laws on the larger chart, the transferred information estimate and the renewal at the target width have to be proved separately. There is no estimate here on the absolute retained trace at physical size.
