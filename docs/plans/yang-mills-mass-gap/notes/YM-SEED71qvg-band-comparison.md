# YM-SEED71qvg. Exact center comparisons with transverse planes supplied

## Result

Use \(S,B,X_r,m_r,m_f,\Delta_r\) of SEED71qvc with its deterministic \(s/4\le r\le s/2\). For arbitrary deterministic j intervals, condition on all links outside these bands, including every transverse boundary plane. Supply one inner orbit per band as defined below. The enlarged comparison gives two sufficient tests in terms of the ordinary conditional Wilson measures in the bands. Write \(A_i\) for the one-band posterior square in (2), \(\lambda_i\) for the odd conditional operator norm in §3. Then
\[
 \begin{split}
 E m_f^2\le E m_r^2
   &\le E\prod_i A_i\le E\exp[-\textstyle\sum_i(1-A_i)],\\
 E m_f^2
   &\le \Delta_r/d+\Pr(1-\textstyle\prod_i\lambda_i^2<d),
                                               \qquad 0<d\le1 .   \tag{1}
 \end{split}
\]
Thus the first test suffices if the sum of deficits diverges in probability. The second suffices if the displayed probability tends to zero at some deterministic \(sd\to\infty\). These tests use different information from the matched comparison of SEED71qvd. They retain the inward sign or the true inward prediction in the argument. Whether the extra conditioning permits either deficit is an additional question.

## Labels

**Conjectured** pending independent review. **Source-claims** for the chart and the radial martingale. The PI supplied the adjustable band formulation and the odd-norm projection, recorded in the local review ym-seed71-radial-band-reduction.md. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71-actual-pins SEED71c-sign SEED71qvc-radial-response SEED71qve-axis-test SEED71qvf-charged-obstruction
do
    git show d23913f22:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. The common disintegration

Take a nonempty list of integer intervals \([a_i,b_i]\subset[0,s]\) of positive widths with disjoint interiors. The free coordinates of band i are

* all j links of every transverse site at steps \(a_i,\ldots,b_i-1\),
* all links in other directions at levels strictly between \(a_i\) and \(b_i\).

Let H be all remaining raw links. In particular the three-dimensional transverse planes at the two ends of each band are supplied. P is in H since its two slabs have j anchor coordinates in \([-s,-1]\) and \([s,2s-1]\). Each plaquette meeting a free band link has no other band in its support. The j plaquettes use one step and transverse links at its endpoints, and the other plaquettes lie on single levels. Thus the true law given H factors into independent band measures. The conditional measure of a band depends on H only through its two boundary planes. This uses product Haar with the touching plaquette weights, divided by their conditional integral.

Choose one step in each band. Let \(C_i\) negate **all** j links at that step. Each face uses zero or two negated links and the conditional density is preserved. On the inner chart and the two radial layers this has the action of the center gauge in SEED71qve §1, with the return seam outside these observations. The same argument applies at the endpoints of the active arc since all negative contacts have j coordinate zero and the positive contacts have coordinate s. Thus B is fixed and S reverses.

Let \(J_i\) be the orbit under \(C_i\) of the raw band links of the inner chart graph G of SEED71 §3. Each includes a link of the straight connector K on the chosen step. The orbit has two members. Write \(\epsilon_i=\pm1\) for the sign of the actual member relative to a measurable representative. At fixed H the sign is fair given \(J_i\). The joint reading \((H,J)\) determines B, since either member in each band produces the same chart without the sign. For a measurable unit sign \(\sigma\),
\[
                      S=\sigma(H,J)\prod_i\epsilon_i .
\]

### 2. One sign per band

Denote the raw coordinates of \(X_{r-1},X_r\) belonging to band i by \(U_i,V_i\), respectively. B is accounted for separately. At fixed H the tuples \((J_i,U_i,V_i,\epsilon_i)\) are independent. In particular
\[
 \begin{split}
 d_i&=E[\epsilon_i\mid H,J_i,V_i],\qquad
 A_i=E[d_i^2\mid H],\\
 E[S\mid H,J,V]&=\sigma(H,J)\prod_i d_i,\qquad
 E[E(S\mid H,J,V)^2]=E\prod_i A_i .                               \tag{2}
 \end{split}
\]
Projection to \(X_r\) proves the first line of (1). All factorizations start at H. Conditioning on the full B before separating the bands need not give such products.

For more detail, write \([V_i]\) for its two-element orbit under the same step flip, and \(\delta_i\) for its sign. There are raw j rails at the chosen step. By joint center symmetry, given \(H,J_i,[V_i]\) the two bits have law
\[
 \Pr(\epsilon_i=u,\delta_i=v\mid H,J_i,[V_i])
      =(1+uv\rho_i)/4,\qquad
             \rho_i=E[\epsilon_i\delta_i\mid H,J_i,[V_i]] .
\]
Hence \(d_i=\delta_i\rho_i\), and \(1-A_i=E[1-\rho_i^2\mid H]\) is twice the mean probability that independent draws of the hidden sign disagree at the same \(H,J_i,V_i\). The quantity \(A_i\) depends only on the two boundary planes and the prescribed geometry, even if a different measurable sign convention is used for the orbit.

For N bands with translated identical supports, widths and step choices the \(A_i\) have the same marginal law by translation. Hölder gives \(E\prod_i A_i\le E A_1^N\), needing no independence of the boundary data. Divergence of \(N(1-A_1)\) in probability would suffice in this case.

### 3. A product comparison for the original variance loss

At fixed \(H,J_i\) take the conditional operator
\[
          T_i f(V_i)=E[f(U_i)\mid H,J_i,V_i]
\]
between the actual conditional marginal \(L^2\) spaces. Let \(\lambda_i\) be its norm on the subspace odd under the chosen step flip. The operator carries odd functions to odd functions by the joint symmetry. Norms may be defined by countable dense families of continuous tests antisymmetrized at the chosen flip, taking quotients only at positive denominators.

At fixed \(H,J\) the pairs \((U_i,V_i)\) are independent, with their own band conditional laws. Put \(f=m_{r-1}\) in its original law. It is a function of \(H,J,U\), and at these pins it is odd in each \(U_i\) by the transformation law of the true posterior. Indeed for each fixed step the center action on the raw layer and the chart preserves the joint distribution and reverses S. The finite list allows simultaneous versions almost surely. Thus f belongs to the product of the odd subspaces. This follows also by applying their product of signed projections to a dense set of simple tensors. Conditional expectation into \(H,J,V\) acts there by \(\bigotimes_i T_i\), so
\[
 E[E(f\mid H,J,V)^2\mid H,J]
        \le (\prod_i\lambda_i^2) E[f^2\mid H,J].
\]
Using \(E[f\mid X_r]=m_r\), projection and SEED71qvc (3) gives
\[
 \Delta_r\ge E[(1-\prod_i\lambda_i^2)E[f^2\mid H,J]].              \tag{3}
\]
The factor here is the conditional square of the original inner predictor. We have used no pointwise comparison with a conditional square of \(m_r\). Split by \(1-\prod_i\lambda_i^2\ge d\) and use \(|f|\le1\) to get \(E m_f^2\le E f^2\le\Delta_r/d+\Pr(1-\prod_i\lambda_i^2<d)\).

## Not done / not checked

**GAP:** Neither test assumes a deficit bound. For width one, at fixed H the moving coordinates form a three-dimensional field of j links with nearest-neighbor couplings twisted by the two transverse planes. Wider bands also integrate internal transverse links. The extra observations may be extremely informative on the running family.

## Resume here

Check the direct and odd-norm deficits by comparing the two transverse planes of each band. A saturation result for a restricted width range would delimit (1) without giving a lower on the original sign.
