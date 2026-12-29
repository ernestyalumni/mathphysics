# YM-SEED71qvzxmd. Weighted Wilson counts on widths up to any fixed sublinear power of the coupling

## Result

Take the ordinary isotropic SU(2) Wilson law on periodic four-dimensional integer boxes at coupling t, with face cost \(1-\operatorname{Re}U_f\) in unit quaternions and probability Haar. Let \(g(N)\) be the log integral, \(|N|=\prod_i N_i\), \(p_\infty(t)\) the limiting value of \(g/|N|\) at fixed t. On spatial periods \(B=(B_1,B_2,B_3)\), put \(V_B=\prod_i B_i\). Use the fully gauge-projected transfer \(T_B\) and write
\[
 U_B=T_B/\|T_B\|,\quad z_B(h)=\log\operatorname{Tr} U_B^h,\quad
 K(h;B)=2z_B(h)-z_B(2h).
\]
Write \(L=\log t,\ s_b=2\lceil3b/4\rceil\).

**Conditional conclusion.** For each fixed \(7/10\le\alpha<1\), let \(b=\lfloor t^\alpha\rfloor\). For sufficiently large t,
\[
 \boxed{\begin{aligned}
 0\le z_B(h)\le K(h;B)&\le C_\alpha L V_B/b^3
                                    &&(h,B_i\ge s_b),\\
 0\le g(N)/|N|-p_\infty(t)&\le C_\alpha L/b^4
                                    &&(N_i\ge s_b).
 \end{aligned}}                                                     \tag{1}
\]
There is no restriction on the larger periods, including their ratios or parity. In particular for every fixed \(\varepsilon>0\) and \(h,B_i\ge2t\) this gives \(K(h;B)/V_B=O_\varepsilon(t^{-3+\varepsilon})\). The count in (1) includes every excited state with its multiplicity.

At \(B_i=2m,\ h=m,\ \log m\asymp t\), a consequence for the deterministic matrix method SEED71qvzx is a work bound
\[
   \operatorname{poly}(\operatorname{bits}(t),m)\,
       \exp\!\left[O_\varepsilon\!\left((2m)^3t^{-3+\varepsilon}\right)\right]
                                                                    \tag{2}
\]
for rational t and target absolute error \(2^{-\lceil100t(2m)^3\rceil}\) in K. This upper bound still has an exponent growing faster than every fixed power of m below three.

## Status and evidence

**Conjectured** pending review. The following are **Source-claims**. This note combines them in a finite induction at common coupling. The antecedents are paper estimates, including the older R-series hypotheses. No numerical measurement, formal proof or small physical value of K is part of (1).

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only f3edc61b7 "$N" | grep -E '/YM-(R(326|351|358|369|373|374|375|379|380|388|397|398|404)-|SEED71qvzx(|h|i|j|k|m(a|c|j|l))-)'
~~~

* SEED71qvzxh §7, SEED71qvzxi §§1–5 and SEED71qvzxk §1 give the starting width. This part includes the smaller periodic box comparison R374.
* SEED71qvzxma §§1–7 gives curvature and conditional tails for a specified sharp chart. SEED71qvzxmj and SEED71qvzxml use the full angle columns to control its angular marginal. These steps use R326 and R358 for the flat determinant, R369 for the leading cancellation and R373–R375 for the chart.
* The SEED71qvzxma appendix §§1–5,7 transfers linear and path estimates from a reference width. SEED71qvzxmc constructs a larger chart from the resulting local events.
* SEED71qvzxma §8 uses R397 to pass from curvature and coverage to information. R388 (2) in the rectangular formulation of R398, followed by R398 §§1–2, returns the log count and pressure. The algorithmic application only uses SEED71qvzx (1) once this density bound is available.

### 1. Statements propagated at one width

For exponent \(a\in[7/10,1)\) set \(D=\lfloor t^a\rfloor\). Propagate two facts.

1. On **every** torus with periods in \([D,2D]\), for every fixed P with failure at most \(O_P(t^{-P})\), there is a chart after wrapping signs with pinned representation
   \[
        U'_{x,i}=g_x e^{v_{x,i}}e^{A_i}g_{x+i}^{-1},\quad
        d^*v=0,\quad\sum_xv_{x,i}=0,\quad
        \max_i N_i|A_i|\le.54\pi,\quad D\,{\rm dist}(A,\mathcal C)=o(1).
   \]
   Here A is an imaginary quaternion tuple, and \(\mathcal C\) is the collinear cone. For **one** sharp frequency threshold \(r=t^{-\gamma}\) with \(a-1/2<\gamma<a/2\), require \(D\|v_L\|_\infty=o(1)\) and \(r^{-1}\|v_H\|_\infty=o(1)\), with the low and high spaces of SEED71qvzxma.
2. Bound (1) holds with \(D,a\) in place of \(b,\alpha\). We use only the \(O(L)\) pressure error on tori with all periods in \([2D,4D]\) to reach the next width.

These are uniform for the geometries indicated at each fixed a. The first statement is under the original normalized law. The second uses constants independent of the auxiliary failure power chosen for future local tests.

For \(a=7/10\) use SEED71qvzxk with \(\delta=1/60\). The intermediate induction there applies at \(D\) strictly below its endpoint and supplies the second fact, with the full \(C L\) conclusion. It also gives the hypothesis of SEED71qvzxi (2) at \(\lfloor D/4\rfloor\). The latter note (3)–§5 at \(D\) gives the first fact. Its frequency threshold is \(r_0=t^{1/2-\delta/4}/D\). Use \(\gamma=a-1/2+\delta/4\), so \(t^{-\gamma}\le r_0\). The scalar cutoff of that proof is one on the required low frequencies. Taking the rectangular low projection loses at most \(O(L^4)\), absorbed by the strict size margin \(D\lambda r_0=t^{-\delta/4}\) with \(\lambda=t^{-1/2}\). The high bound follows from the full maximum \(O(L^{3/2}\lambda)\) and the low estimate. No new angular assumption is used at startup.

### 2. One increase in width

Let \(g_0=1-a\) and choose
\[
 a<a'\le a+g_0/8,\qquad \Gamma=a'-1/2+g_0/64,\qquad
           b'=\lfloor t^{a'}\rfloor,\qquad R=t^{-\Gamma}.
\]
These choices give
\[
       \Gamma>a'-1/2,\quad
       a-2\Gamma\ge 46 g_0/64,\qquad
       3a/2-a'-\Gamma\ge 15 g_0/64 .                              \tag{3}
\]
In particular \(\Gamma<a'/2\). Work on a target torus with all periods in \([b',2b']\), hence all at least \(4D\) eventually. The reference torus has all periods \(2D\). Both inputs from §1 hold at D before this step.

Apply the SEED71qvzxma appendix with B there equal to D. The chart inputs hold on the reference torus by the first fact, choosing any fixed small thresholds. Uniformity of the conditional comparison is on each unselected image, before any choice between signs. SEED71qvzxml (11) supplies the perimeter version of the angular estimate. The pressure condition (A5) is exactly supplied by the second fact, since \((4D)^4 O(L/D^4)=O(L)\). Its lower comparison follows also from positivity in every axis.

Take the local line and band tests of SEED71qvzxmc with \(M=D,\ r=R\) there. On the reference law, the ordered angular rotation in the appendix gives one local frame on each lifted D-cube under consideration. The deterministic site multiplication used for that rotation at fixed angles is allowed in (A4). By SEED71qvzxmc (5) each band row restricted to the cube with its taper has first norm at most C and second norm at most \(C s^2\). Scalar component tests suffice. Since \(R\sqrt D\) grows by a power by (3), §7 of the appendix applies to each band with cost \(O_P(\sqrt L\,\lambda(s+R))\). The same frame controls all straight runs in the cube up to length \(\lceil R^{-2}\rceil\). All the row positions, scales, orientations, cube locations and straight paths on the target form polynomial lists. The event used in transfer asks for a local frame meeting closed norm and path tests in a fixed small logarithm neighborhood. Its failure is measurable and depends only on the lifted cube.

The probability transfer in (A6) loses a fixed power of t even for these simultaneous tests. For any requested target power P, choose the moment parameter there exceeding P plus the fixed pressure loss and the polynomial union exponent, then use the corresponding larger fixed power in reference coverage and linear and angular tails. This charges the original-law failures, including any uncovered reference configurations. It does not condition on success of preceding local tests.

Thus every short rectangle with larger side \(n\le D\) has chord \(O_P(\lambda\sqrt{nL})\) by §7 of the appendix. For \(D<n\le2b'\), subdivide on the lift into at most \(4(n/D)^2\) such rectangles. Hence the chord is at most
\[
                   C_P\lambda\sqrt L\,n^2 D^{-3/2}
                                  = o(\lambda n R)
\]
by (3). The shared sides cancel after conjugating the small boundaries to a common basepoint. The bound is invariant under independent choices of the local frames because it uses only chords of closed rectangles.

We have now supplied both hypotheses of SEED71qvzxmc, on the same target field. Its conclusion (4) and sharp projection at R imply the first fact at \(a'\) with \(\gamma=\Gamma\). Here \(b'\lambda R=O(t^{-g_0/64})\), so the logarithms in the deterministic estimates are harmless. In particular no pressure at the new width was invoked to obtain coverage there.

### 3. Renewing the pressure after coverage

Apply SEED71qvzxma (21) on the new periods in \([b',2b']\). Its hypothesis (20) holds by the first fact just proved, taking P larger than 60. This gives the full-field information bound
\[
           I(I:U)\le C[L+(b'/s)^4]+ C_E(s^2/t)\bar E,
                  \qquad 1\le s\le b'
\]
in the R397 ensemble on the original links. In particular the constants at the new stage can use this one fixed failure exponent. The larger powers used in proving the first fact for an application at a still later stage do not change the second fact.

The recurrence of SEED71qvzxk §1 now applies with \(b'\) in place of its b. Indeed it uses the information estimate above on periods in \([b',2b']\), the rectangular transfer R388 (2), monotonicity and a crude last term. With \(J=\lceil8L/|\log(3/4)|\rceil\), all \(J\) backward steps are valid because \(b' t^{-1/4}\to\infty\). The terminal charge is \(O(t^{-8}t(b')^4)=o(1)\). Thus \(z_B(s_{b'})\le C L\) when \(B_i\in[b',2b']\). R398 §2 gives the second fact at \(a'\). All periods in \([2b',4b']\) required by the next reference comparison are among its conclusions.

Start with \(a=7/10\) and at each stage take \(a'=\min(\alpha,a+(1-a)/8)\) until reaching \(\alpha\). Every full step multiplies \(1-a\) by \(7/8\). There are finitely many steps at a fixed \(\alpha<1\), and the threshold on t may be increased once for all requirements in that chain. This proves (1). Only the single reference width per stage and the pressure bound on its larger geometries are needed.

### 4. Bit cost and physical scope

For SEED71qvzx (1) at \(\beta=t\), choose a fixed rational \(\alpha<1\) sufficiently close to one, \(V=(2m)^3,\ h=s_b,\ b_{\rm alg}=\lceil t^5\rceil,\ v=\lceil100t V\rceil\). All integer choices are obtainable by rational power comparisons. At \(\log m\asymp t\), \(2\le h<b_{\rm alg}<m\) eventually. In the exponent of that algorithm the contributions are
\[
       O(t^6 m^2),\qquad F=z_{(2m,2m,2m)}(h)=O_\alpha(V L t^{-3\alpha}),
       \qquad
       \frac{h(F+v+\log m)}{b_{\rm alg}-h}=O_\alpha(V t^{\alpha-4}).
\]
Since \(\alpha-4<-3\alpha\), these imply (2), choosing \(3(1-\alpha)<\varepsilon\). The exponent also bounds the log side of the selected matrix up to a fixed factor by SEED71qvzx (2). This deduction does not require evaluating the unspecified constant in (1) before running the finite algorithm.

For a direct energy statement take any reference length m and put \(E_i=-m\log\lambda_i(U_B)\) on positive eigenvalues. For every \(E\ge0\),
\[
       \log\#\{i:E_i\le E\}\le h E/m+C_\alpha L V_B/b^3
                  \quad (h,B_i\ge s_b).
\]
This uses the actual weighted count, since each such eigenvalue contributes at least \(e^{-h E/m}\) to \(\operatorname{Tr}U_B^h\).

## Checks and remaining gap

Independent paper checks covered the band rotation and gradient projection, angular cutoff change, one-width induction, exponent margins (3), and the three work terms. They do not certify the full earlier R-series chain.

**GAP.** The constants need not be uniform as \(\alpha\) approaches one. The two strict conditions \(b r^2\gg1\) and \(b\lambda r\ll1\) together require \(b/t\ll1\). The proof does not reach \(b\) comparable to t. More fundamentally, for the physical relation \(t\asymp\log m\), a density bound of any fixed inverse power of t still allows an enormous absolute count. No small value of \(K(m;B)\), one-sided integrated signed estimate at the required tolerance, native-regulator hit or continuum mass gap is inferred.
