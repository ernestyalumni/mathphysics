# A symmetric ordinary trace that breaks the pure transverse width factor

**Conditional status of the program.** This is a proposed exact counterexample to the abstract comparison left open in YM-R120, item 16 and the final questions. It concerns permutation-invariant positive ordinary traces on integer four-tori. Its small seed holds in all four directions. It tests no Wilson action.

For a positive integer tuple \(x\) let \(p_i(x)=2\log Z(x)-\log Z(D_i x)\). The proposed comparison is \(p_i(X_\ell)\le(\ell/L)p_i(X_L)\) when only one transverse side changes from \(L\) to \(\ell\), \(L\le\ell\le2L\). Let \(t=1\), \(X_y=(2,4,y,2)\), and \(i=1\) (the side of length 2). The construction below has
\[
 \max_i p_i(1,2,2,2\text{ with the short side at }i)<1/80,\qquad
 p_1(X_3)>\tfrac32p_1(X_2),\qquad p_1(X_4)>2p_1(X_2).
\]
Thus even the plane lengths \(n,2n\), widths starting at \(n\), and the restriction that every side be at least \(2t\) can hold in the counterexample.

## The transfer matrices

Set \(a=1/128\) and define
\[
 B_s=\begin{pmatrix}1&a^s\\a^s&4(a^2/2)^s\end{pmatrix},
 \quad M_s=B_s B_s^{\mathsf T},\qquad
 W(s,y)=\operatorname{Tr}M_s^y,\qquad H(s,y)=W(s,y)W(y,s).
\]
Then \(H\) is symmetric and an ordinary trace of positive semidefinite powers in either argument. Indeed \(W(s,y)\) is a positive transfer trace in \(y\). In \(s\), expand \(\operatorname{Tr}B_s^{2y}\) as closed walks of length \(2y\) on two vertices. Every walk has an integer coefficient \(4^k\) and a strictly positive base to the power \(s\), both independent of \(s\). These are the multiplicities and eigenvalues of a finite diagonal transfer. Products of ordinary traces are traces of tensor products. The time-step matrix for \(W(s,y)\) in the \(y\)-direction is \(M_s\). Positivity of \(B_s\) as an operator is unnecessary.

Promote the pair to all four directions by setting
\[
              Z(x)=\prod_{i<j}H(x_i,x_j)^{\prod_{k\notin\{i,j\}}x_k}.
\]
Permuting the coordinates just permutes the six factors. For a fixed direction, a factor involving its length is a tensor power of an ordinary trace with integer exponent independent of that length. A factor excluding that direction is the power of a positive scalar with multiplicity one. This verifies the positive ordinary trace axiom including integer multiplicities for every positive integer box.

## The two comparisons

Let \(r_s\) be the smaller eigenvalue of \(M_s\) divided by its positive largest eigenvalue. All entries of \(M_s\) are strictly positive, so \(0\le r_s<1\). The determinant of \(B_s\) is \(a^{2s}(4/2^s-1)\). Thus \(r_2=0\) and \(0<r_4<1\). For \(p^W(s,y)=2\log W(s,y)-\log W(2s,y)\), with a constant \(h\) independent of \(y\),
\[
                       p^W(2,y)=yh-\log(1+r_4^y).
\]
For every integer \(y>2\),
\[
 p^W(2,y)-(y/2)p^W(2,2)
       =(y/2)\log(1+r_4^2)-\log(1+r_4^y)>0 .
\]
The transposed factor has directional cost \(2\log W(y,2)-\log W(y,4)\ge0\), by the ordinary trace inequality. At \(y=2\) this cost vanishes because \(M_2\) has rank one. The strict comparison therefore survives multiplication by the transposed factor. In the four-dimensional product all pairs excluding direction 1 contribute zero to \(p_1\). Each pair containing 1 but excluding the varied coordinate contributes exactly linearly in \(y\). The remaining pair contributes \(4\cdot2\) times the two-dimensional cost of \(H(2,y)\). This proves both strict inequalities.

At the seed, only the three pairs containing the short axis contribute to its cost, each with multiplicity four. Since \(W(s,y)\ge1\) (the constant closed walk),
\[
 \kappa(1)=12[2\log H(1,2)-\log H(2,2)]\le24\log H(1,2).
\]
Here \(W(1,2)\le(\mathrm{Tr}M_1)^2=(1+2a^2+4a^4)^2\) and \(W(2,1)=(1+a^4)^2\). Hence \(\kappa(1)\le96a^2+240a^4<1/80\), using \(\log(1+x)\le x\). The same proof works for arbitrarily small positive \(a\), so decreasing the seed threshold to any positive value cannot salvage the abstract factor. No exact equality at a prescribed seed value is asserted.

## Scope and exact replay

The example meets the permutation symmetry and the all-axis seed requirements simultaneously, extending the asymmetric counterexample in YM-R120, item 12. The factor with the extra cost term in YM-R114b is unaffected. Whether the pure factor holds for the specific Wilson plaquette law is a distinct question. The conditional area-law results and the unrestricted-period argument do not require this pure factor.

The independent arithmetic oracle clears all powers of two. Put \(C_s=2^{15s}B_s\) and \(G(s,y)=\mathrm{Tr}C_s^{2y}\,\mathrm{Tr}C_y^{2s}\). Then \(H(s,y)=2^{-60sy}G(s,y)\), so its common bulk denominator cancels from the cost. In the six-factor partition the denominator is exactly the bulk factor \(2^{360 V(X)}\), which also cancels. The registered control compares powers of the positive rational numbers \(G(2,y)^2/G(4,y)\) and checks the full four-dimensional partitions separately. Ordinary floating-point subtraction can conceal the strict inequalities. See the registration in the evidence directory.
