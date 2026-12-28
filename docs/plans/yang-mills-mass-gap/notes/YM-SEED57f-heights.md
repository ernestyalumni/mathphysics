# YM-SEED57f. Cancel the full common matrix with two heights

## Result

In the ordinary Wilson law of SEED57e let \(F(h)\) be the three-vector of the SEED51 spatial patch test, \(H_n=n\cdot F(h)\), and define
\[
  C(t)=\int_{S^2}\cos(t H_n)\,d\sigma(n),\qquad
  \alpha_R=4e^{-3c_R/8},\qquad
  f=C(1)-\alpha_R C(1/2)-E[C(1)-\alpha_R C(1/2)] .
\]
Here \(c_R=(\Pi h,h)\), with the infinite cochain of SEED51. For sufficiently large \(\beta\), \(M=\lfloor\beta^{1/12}\rfloor\), \(M^2\le d\le s\) and \(R_0\le R\le\sqrt M\),
\[
        \boxed{\displaystyle
           \operatorname{Var} f\ge c>0,\qquad
          \|E[f\mid\mathcal H_d]\|_2\le C R^4/(\beta M^2).}         \tag{1}
\]
This is a new scalar in the same patch. Its translates give a different tracked subspace from the translates of the original \(C(1)\).

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED8b, SEED51, SEED53b and SEED57c–e. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED8b-growing SEED51-prediction SEED53b-susceptibility SEED57c-grid SEED57e-signed-response
do
    git show 3d5cc51f9:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. Predictive cancellation with nonzero variance

For each n apply SEED57e (1) at the two heights with the **same** h, point potentials and exterior. The common quadratic vanishes in the combination because
\[
                      e^{-c_R/2}=\tfrac14\alpha_R e^{-c_R/8}.
\]
The uniform remainder and \(\alpha_R\le4\) give (1) after integration over n. Using only the leading orientation of SEED57e (10) would lose part of this gain.

For \(X\sim N(0,c_R I_3)\), the comparison function is
\[
                x\longmapsto
       \operatorname{sinc}(|x|)-\alpha_R\operatorname{sinc}(|x|/2),
      \qquad \operatorname{sinc}(v)=\sin(v)/v,\quad
                             \operatorname{sinc}(0)=1 .
\]
It is nonconstant for every real coefficient, since the quadratic and fourth Taylor terms would require respectively 4 and 16 for simultaneous cancellation. By SEED8b (8) the variances \(c_R\) lie in a compact subinterval of \((0,\infty)\) for \(R\ge R_0\). Full support and continuity therefore give a uniform positive Gaussian variance. By SEED51 §4 the characteristic functions of \(F(h)\) and X differ by \(O(R^8/s^6+R^4/\sqrt\beta)\) on the ball of radius two. This includes all sums and differences needed for the second moment. The error tends to zero uniformly in the stated range. This proves the variance assertion. Both the original and new scalar can be read with the same tangent links. No extra conditioning or change of measure was used.

### 2. Retain all translates of the new scalar

Use the grid geometry, separation and margins of SEED57c §3 and SEED53b §1 with \(N=m^3,\ h\in8\mathbb N\) now the spacing, \(mh\le s/2,\ D=h/8\ge C_0R\). For \(C_0R\le d<M^2\) apply SEED57c (1) to each height. Its proof applies at every final height up to one by the integrated formula of SEED57e §4, which as an identity holds for every such d. The factors \(t-u\) only shorten the integration. Thus the conditional bound in that range holds for f with a fixed larger constant. Together with (1), this gives a local innovation variance \(v\ge v_0>0\) by taking \(h/R\) sufficiently large and then \(\beta\) sufficiently large. Indeed subtract the squared conditional prediction at D from the variance in (1).

Use SEED57c's \(x,y,w_8,w_{12},u,m_*\) and replace \(z_5\) by
\[
                  z_6=R^8/(\beta^2 M^4).
\]
At grid distance k, use SEED53b's signed reconditioning identity with the new local scalars. Their supports, hence their allowed boxes and raw exterior boundary layers, are unchanged. When \(kh>8M^2\) both enlarged boxes have radius at least \(M^2\), including the diagonal case with \(k=1\) and radius D. Apply (1) then. Otherwise the unsaturated bound gives the powers of k in SEED57c (6) when the radius is below \(M^2\), and (1) still applies above that radius. The same argument works with either reflected reading. The drift Gram of the new list therefore satisfies
\[
 \begin{split}
 \|\mathcal B_f\|_{\rm op}
   &\le C[x+m_* y+w_8+w_{12}+N(u+z_6)],\\
 \operatorname{tr}\mathcal B_f^2
   &\le C[N(x^2+y^2+w_8^2+w_{12}^2)+N^2(u+z_6)^2].                 \tag{2}
 \end{split}
\]
These follow by the shell sums of SEED57c (7). At available arm distances \(M^2\le k_*\le s,\ k_*\ge D\) the squared Hilbert–Schmidt cost per true arm on the new span is at most \(T_f=CNz_6/v_0\), directly by (1). The coefficient Gram is \(vI+\mathcal B_f\) by conditional independence of the separated local boxes and \(v\ge v_0\). Thus the normalized squared prediction on the whole span is at most \(\|\mathcal B_f\|_{\rm op}/v_0\).

Let \(W_f\) project onto the new span in the true middle law. With the SEED57c (8) definitions the absolute bound now reads
\[
 \begin{split}
 p_f&=\min(T_f,\sqrt{\operatorname{tr}\mathcal B_f^2}/v_0)
               +(\eta_-+\eta_+)\sqrt{T_f}+\sqrt N\,\eta_-\eta_+,\\
 G_{\rm sign}
   &\le3\zeta+\left(
       p_f+\|\sqrt{D_\alpha}(P-W_f)\sqrt{E_\gamma}\|_{\rm HS}
                        +\rho\sqrt{d_\perp e_\perp}\right)^2
       +\alpha\operatorname{tr}E_{\rm G}+\gamma\operatorname{tr}D_\alpha .
                                                                    \tag{3}
 \end{split}
\]
This uses SEED53b (5)–(8) on the same true arms and their repairs. The filter parameter \(\alpha\) is independent of the height coefficient \(\alpha_R\).

For example take \(R\asymp M^{1/4},\ h\asymp M^{3/4},\ m\asymp M^{103/12},\ s\ge4mh,\ k_*\ge M^2\) respecting the integer and placement requirements. Then \(N\asymp M^{103/4}\), \(Nz_6\asymp M^{-1/4}\), \(u=o(z_6)\). The local terms in (2) have \(x=O(M^{-16}),\ y=O(M^{-23}),\ w_8+w_{12}=O(M^{-49/2})\). The bound on normalized squared prediction is \(O(M^{-1/4})\) and the absolute squared overlap at zero arm errors on this span is \(O(M^{-1/2})\). For the original scalar the SEED57c upper estimate contains \(Nz_5\asymp M^{1/4}\). This compares sufficient estimates on different spans.

## Not done / not checked

**GAP:** The improved estimate leaves the complementary height combination untested at the new rate. The term \(Nz_6\) can still grow on a full physical face. Equation (3) requires the remaining common modes, the conditional corner, both approximation errors and both trace tails. The issued coupling and \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\) must satisfy the hypotheses at cutoff first and then along the same outer returns. No full first-mask or continuum conclusion follows.

## Resume here

For several heights of one probe use the vector of coefficients \(t^2e^{-t^2c_R/2}\) to identify the single direction that can retain the leading term. A stronger result on that direction needs a prediction estimate for the residual square itself.
