# YM-R145 | A local two-copy path whose endpoint overlap is the full purity

This appendix uses the same two layer positions and ordinary coupling as `notes/YM-R145-layer-angle.md`. It gives a second sufficient criterion which does not pass through the largest singular value.

## 1. Two sheets and four sets of time links at each marked step

For one copy write \(W_\gamma(X,Y)=\int e^{-\gamma H(X,g.Y)}dg\), so that \(T(X,Y)=w(X)W_\beta(X,Y)w(Y)\). Let \(D=T\otimes T\) act on the two-copy spatial space and let \(R\) exchange the two copies. It is a unitary involution commuting with \(D\). At a marked step, for \(s\in[0,1]\), use the following operator with \(X=(X_1,X_2)\), \(Y=(Y_1,Y_2)\):
\[
 B_s(X,Y)=
 \prod_{i=1}^2 w(X_i)w(Y_i)
 \prod_{i,j=1}^2 W_{\beta\omega_{ij}(s)}(X_i,Y_j),
 \qquad
 \omega_{ii}(s)=1-s,\quad \omega_{ij}(s)=s\ (i\ne j).             \tag{R1}
\]
Each factor \(W\) uses its **own** normalized time-link field, from sheet \(i\) at the source to sheet \(j\) at the target. Thus each word closes on a square using spatial links at those sheets and the two corresponding time links at the endpoints of a spatial edge. This is invariant under independent site gauges at every vertex in both sheets, with the time links transforming at their actual endpoints. Spatial weights are included only once per sheet per half-step. When a coefficient vanishes the unused fields integrate to one. A single shared time-link field for both target sheets would not give (R1).

The kernels \(B_s\) are symmetric by symmetry of \(W_\gamma\) and the symmetric coefficient matrix. In particular \(B_0=D\) and \(B_1=DR=RD\). Positive semidefiniteness of \(B_s\) is **unnecessary**, and a swap creates negative eigenvalues on nontrivial antisymmetric subspaces when they survive \(D\).

## 2. Full endpoint overlap

Use the Hilbert–Schmidt path \(Y_s=D^{a/2}B_sD^{b/2}\) and normalize it by its own norm. Then
\[
 \mathcal Y(s,t)=\langle Y_s,Y_t\rangle_2
      =\operatorname{Tr}(B_sD^a B_tD^b)>0
\]
is the positive two-layer partition integral. As in (2) of the main note, the nonnegative **ordinary** transfer \(D\) supplies both flanking powers. The two layers remain distinct at \(m=2\). At the endpoints,
\[
           Y_0=D^{m/2},\qquad Y_1=D^{m/2}R,\qquad
           \mathcal Y(0,0)=\mathcal Y(1,1)=Z_m^2 .
\]
In an eigenbasis for \(T\), pairing with \(R\) retains only the matching indices. Consequently
\[
              \mathcal Y(0,1)=\operatorname{Tr}(D^m R)
                              =\sum_i\lambda_i^{2m}=Z_{2m}.
\]
Thus the two unit endpoints have inner product \(e^{-K_m}\). The diagonal norms at intermediate parameters need not equal \(Z_m\) and must never be treated as constant.

## 3. Correlation and criterion

For each marked layer \(C\), let
\[
  J_C=\sum_{i\ne j} H_C^{ij}-\sum_i H_C^{ii},
\]
where \(H_C^{ij}\) is the sum of prices using the appropriate still-unintegrated time links in (R1). The derivative of the log weight with respect to the layer parameter is \(-\beta J_C\). Under the normalized law for \(\mathcal Y(s,t)\) let
\[
      g_2(s)=\beta^2\operatorname{Cov}_{s,s}(J_A,J_{B'}).
\]
As in (3) of the main note this equals the squared speed of \(Y_s/\|Y_s\|_2\). In particular it is nonnegative. The angle bound gives
\[
  \boxed{\quad\int_0^1\sqrt{g_2(s)}\,ds\le\arccos(e^{-q})
                       \quad\Longrightarrow\quad K_m\le q.\quad}
\]
Since \(B_{1-s}=B_s R\), the speed is symmetric around \(1/2\). The integral is twice that on \([0,1/2]\). Integrating the mixed derivative over the full square instead of bounding a path length gives the identity
\[
  2K_m=\beta^2\int_0^1\int_0^1\operatorname{Cov}_{s,t}(J_A,J_{B'})\,ds\,dt .
\]
This last equality is a reformulation of the original target. It is not an independent estimate that the signed integral is small.

For the one-copy criterion each modified layer still has the original graph and only one time-link field. The two-copy path has the full overlap as its cosine but adds four families of time links per marked layer and a difference of plaquette sums. Their different geometry prevents comparison of the two criteria just by comparing their angular thresholds.
