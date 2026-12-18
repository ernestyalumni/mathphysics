# YM-W2r. Cross-family review of the strong-coupling collar and layer argument

## Verdict

**Accept with clarifications** W2 at `82ce3a00`. The new range of the
averaged split follows from the source estimates for the ordinary
fine Wilson law, at sufficiently large fitting cubes for each
fixed \(0\le\beta_W<2/9\). This is an extension of the sufficient
condition in Theorem 120 through the averaged version of Theorem
114. It does not establish the corresponding bounds for arbitrary
pushed-forward laws or a continuum trajectory.

## 1. Conditioning and geometry

Read Hexagon 2610.00341v7, main.tex lines 9110–9183 (marking and
Lemma 116), 9187–9246 (Lemma 117 and proof), 9254–9261 (Theorem
118), 9396–9489 (Theorem 120 and the proof of (D)), and 9497–9511
(SU(2) convention).

The joint density in marked variables \(V=c(U),m=M^l(U)\), under
product probability Haar on these coordinates, is exactly
\(D(\Theta^l(V,m))\). In particular the coarse density factor
\(\nu_V(D)\) from Lemma 116(i) cancels the normalizer of the
conditional fibre density \(D/\nu_V(D)\). Conditioning on
\(V_{E\setminus S}=w\) now fixes the unmarked path links to identity
and the outside marked links to \(w\). The remaining coordinates
are \(l(S)\cup E'_0\). Factors independent of these variables
cancel in the conditional density, so the conditional law is
the claimed Wilson specification. The path gauge variables retain
the independent Haar law by gauge invariance of the action.

For the two end-layer algebras the residuals are conditionally
centered functions of \(c_L\) and \(c_{L'}\) with the common
record \(w=c_{E\setminus R}\). A link in \(L\) has at least one
fine path link in the first layer and none in the smaller box.
Choose its mark there, and choose marks at the last layer for \(L'\).
These choices are simultaneous since \(L,L'\) are disjoint.
If either set is empty the norm is zero. Under the fitting
condition the shortest torus distance between these layers in
the selected coordinate is at least \(s-1\). Every partner step
changes the base coordinate by at most one, as confirmed by
the boundary counting argument in the proof of Theorem 120.
Lemma 117(ii) therefore gives the stated bound uniformly in
\(w\), and conditional Cauchy–Schwarz permits integration over
the exterior. For the collar the same torus-coordinate argument
gives \(j+1\).

The finer exterior reconstruction in E4 is correct: an unmarked
path link depends only on the path gauge variables, an outside
marked link belongs to a path outside \(T''\), and a remaining
outside link belongs to \(B=E'_0\setminus V'\).
Together with \(c_{E\setminus T''}\) these generate a larger
record than the actual fine exterior joined to the inner coarse
exterior. The independent path gauges can be dropped when
predicting \(g(c)\). Applying the same conditional specification
to \(A=l(T'')\) and \(B\) proves the collar estimate. This uses the
\(L^2\) estimate in Lemma 117(ii); it needs no conversion from a
one-link Lipschitz estimate on the tested function. The source
proof first extends the contraction to all centered \(L^2\)
functions by the self-adjoint projected operator and Lipschitz
density.

## 2. Layer sum and a direct asymptotic estimate

The four projection inequality of AXP applies to \(T\) of the
four nested boxes. The two end removals give equal summed gains
by translation, yielding
\((1-\rho_s)\sqrt{\Delta_s}\le\sqrt{\Delta_{s-1}}\).
Here \(\rho_s=\min(1,\xi^{s-1}/(1-\xi))\), with
\(\xi=9\beta_W/2\). Finite interval fitting is retained for all
smaller rectangles. With \(\Gamma_1=1\) and
\(a_s=(1-\rho_s)^2\), induction gives
\[
 \Delta_s\le\frac{\Phi_s}{\Gamma_s},\qquad
 \Gamma_s=1+a_s\Gamma_{s-1}.
\]
Indeed \(\Phi_s=\Phi_{s-1}+\Delta_s\), and
\(\Phi_{s-1}\ge\Gamma_{s-1}\Delta_{s-1}
\ge a_s\Gamma_{s-1}\Delta_s\). This remains true if any
gain or factor is zero. Successive layer removals telescope
the retained-fraction bounds, proving Theorem 2.

A new quantitative check avoids extrapolating the table. Since
\(1\le\Gamma_s\le s\), the deficit \(e_s=s-\Gamma_s\) obeys
\[
 e_s=e_{s-1}+(1-a_s)\Gamma_{s-1}
 \le e_{s-1}+2(s-1)\rho_s.
\]
For \(0<\xi<1\), sum the geometric series with its first
moment to obtain
\[
 \Gamma_s\ge s-C_\xi,\qquad C_\xi=\frac{2\xi}{(1-\xi)^3}.
\]
At \(\xi=0\) the equality \(\Gamma_s=s\) holds.
For \(n'-2j+1>C_\xi\), use
\(1-\prod(1-x_k)\le\sum x_k\) on the four directional
products to see that one may take
\[
 \delta(j)\le \frac{8j}{n'-2j+1-C_\xi}.
\]
Choosing \(j=\lceil\log n'/(2|\log\xi|)\rceil\) yields,
for fixed \(\xi\), \(\varepsilon_c(j)^2\le q^2/n'\) and
\(\delta(j)=O_\xi(\log n'/n')\). Therefore even the
triangle version of Lemma 7 proves
\(\bar\rho=O_\xi(\sqrt{\log n'/n'})\).

When using the sharper angle estimate in E6, explicitly cap
\(\varepsilon_c\) at one and use the value one whenever
\(\varepsilon_c^2+\delta>1\). The printed program's sharper
function already does this. The displayed formula in the
prose should include the branch.

## 3. Independent verification of the range claim

Inspect the source proof of Theorem 120 itself. The proof
of (D) uses Lemma 117(ii) only when the two outer boundary
sets are separated. It uses conditional Cauchy–Schwarz
otherwise, followed by the stated symmetric row-sum bound.
This establishes (D) with
\[
 R_{n'}=(2n'+3)^4+
 \frac{10(n'+2)^3\xi(8-5\xi+4\xi^2-\xi^3)}
 {(1-\xi)^5}
\]
for every \(\xi<1\), independently of the printed
\(q^2+\eta<1\) condition. Theorem 118 supplies (F) with
\(C_F=1/(1-\alpha_{n'})\) when \(\alpha_{n'}<1\).
Here \(\alpha_{n'}=\xi(18n'-3)/(18(1-\xi)n'^2)\to0\)
and \(R_{n'}/n'^4\to16\). Apply the two independently
reviewed summed estimates in Theorem 114 to
\(\bar\rho,\bar\eta=\bar\rho\sqrt{R_{n'}C_F}/n'^2\).
Both \(\bar\rho^2\) and \(\bar\eta\) tend to zero by Section 2.
Hence for each fixed \(\beta_W<2/9\) the averaged split
condition holds for all sufficiently large fitting cubes.
The geometric restrictions on \(n,n',L,bL\) of that theorem
continue to apply. This is a strong-coupling extension of
the explicit sufficient constants, with a size depending on
the coupling.

For a concrete separate arithmetic control take
\(\beta_W=1/5,\xi=9/10,n'=100000,j=60\).
Then \(C_\xi=1800\),
\[
 \delta\le480/98081<49/10000,\qquad
 \varepsilon_c\le9(9/10)^{60}<17/1000 .
\]
The last strict inequality follows from \((9/10)^{10}<7/20\).
The triangle bound gives \(\bar\rho<87/1000\).
Here \(\alpha_{n'}<9/100000\) and direct substitution
gives \(R_{n'}/((1-\alpha_{n'})n'^4)<(84/10)^2\).
Thus \(\bar\rho^2+\bar\eta <
(87/1000)^2+(87/1000)(84/10)<1\).
This proves a strict example beyond the source's one-cube
condition using only rational bounds and the cited source
lemmas. It is independent of W2's geometric-grid thresholds.

For the printed constants, \(q^2+\eta>q^2+4q\) at finite
positive coupling and fitting finite \(n'\).
The exact limiting threshold is
\[
 \beta_*=\frac29\frac{\sqrt5-2}{\sqrt5-1}.
\]
The printed criterion fails for all finite cubes at
\(\beta_W\ge\beta_*\). The rounded number \(0.0424\)
is approximate. This is a limitation of those sufficient
constants, not of the underlying theorem's optimal range.

## Scope and remaining work

The proof uses the ordinary Wilson density at the level where
Lemma 116 is applied. It does not allow replacing that density
by an arbitrary coarser marginal without an independent
argument. Near \(\xi=1\), the constants in the large-cube
bound diverge. In particular this says nothing about an
unbounded bare coupling or the physical mass gap.
No numerical run, source modification, or Lean replay was
made. The new elementary deficit bound in Section 2 is
a paper derivation for independent review.
