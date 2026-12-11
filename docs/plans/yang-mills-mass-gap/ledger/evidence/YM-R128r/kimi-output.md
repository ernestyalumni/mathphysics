## Verdict

**The construction is internally correct as a counterexample to the stated abstract pure transverse-width comparison.** I find no sign error or hidden fractional multiplicity. The two strict violations and the seed bound admit exact certificates. The only axiom-dependent caveat is that the construction uses a **zero transfer eigenvalue** at \(s=2\); this is legitimate for the stated nonnegative/PSD ordinary-trace framework, but would not satisfy a stronger demand that every transfer eigenvalue be strictly positive.

## 1. Spectra and ordinary traces

Since \(B_s\) is symmetric, \(M_s=B_sB_s^{\mathsf T}=B_s^2\) is positive semidefinite. Its entries are strictly positive. Hence its eigenvalue ratio \(r_s\) satisfies \(0\le r_s<1\). Moreover,
\[
\det B_s=a^{2s}\left(\frac4{2^s}-1\right),
\]
so \(B_2\) is rank one and \(r_2=0\), while \(\det B_4\ne0\), giving \(0<r_4<1\). For \(s>2\), \(B_s\) can be indefinite, but this causes no problem: only \(M_s\) needs nonnegative eigenvalues.

There are two different representations in the \(s\)-argument:

- \(W(s,y)=\operatorname{Tr}B_s^{2y}\). Closed-walk expansion gives positive integer coefficients and strictly positive bases raised to \(s\).
- \(W(y,s)=\operatorname{Tr}M_y^s\), a sum of at most two nonnegative eigenvalues raised to \(s\), with integer multiplicities.

Thus \(H(s,y)=W(s,y)W(y,s)\) is positive, symmetric, and an ordinary tensor-product trace in either argument. The rank-one occurrence at \(s=2\) is exactly where the zero eigenvalue is used.

## 2. The six-factor promotion

Fix a direction \(i\). A pair factor containing \(x_i\) is raised to an exponent independent of \(x_i\), hence is an ordinary trace tensor power. A pair factor excluding \(i\) has the form
\[
H(x_j,x_k)^{x_i x_\ell}
 =\bigl(H(x_j,x_k)^{x_\ell}\bigr)^{x_i},
\]
so it is a one-dimensional transfer trace with positive scalar base. Taking products over the six pairs preserves integer multiplicities. Coordinate permutations merely permute the factors. This checks the promotion separately in every coordinate.

The same representation gives \(Z(x)^2\ge Z(D_ix)\), so the directional costs are nonnegative.

The proposed integer normalization also replays exactly:
\[
C_s=2^{15s}B_s=
\begin{pmatrix}2^{15s}&2^{8s}\\2^{8s}&4\end{pmatrix},
\qquad
H(s,y)=2^{-60sy}G(s,y).
\]
Each of the six pair factors therefore contributes denominator \(2^{60V(x)}\), yielding
\[
Z(x)=\frac{N(x)}{2^{360V(x)}}
\]
with \(N(x)\) a positive integer. This bulk denominator cancels from every \(p_i\).

## 3. Independent signed certificate for the width violations

Put
\[
q_y=2\log H(2,y)-\log H(4,y),\qquad
t_y=2\log W(y,2)-\log W(y,4).
\]
Nonnegative eigenvalues give
\[
W(y,2)^2\ge W(y,4),
\]
so \(t_y\ge0\); rank-one \(M_2\) gives \(t_2=0\). Writing \(\rho=r_4\), the stated eigenvalue expansion yields the exact identity
\[
\boxed{\;
q_y-\frac y2q_2
=\frac y2\log(1+\rho^2)-\log(1+\rho^y)+t_y .
\;}
\]
For \(y>2\), \(0<\rho<1\) implies
\[
0<\log(1+\rho^y)<\log(1+\rho^2),
\qquad \frac y2>1,
\]
so the displayed quantity is strictly positive.

At \(a=2^{-7}\), the baseline is also nondegenerate. A direct expansion gives
\[
q_2=\log\!\frac{(1+2^{-28})^8}
 {1+2^{-54}+3\cdot2^{-112}+2^{-170}+2^{-232}}>0,
\]
since the numerator exceeds \(1+2^{-25}\), whereas the denominator is less than \(1+2^{-53}\).

Now let \(P_y=p_1(X_y)\). Collecting the three pair factors containing direction \(1\) gives
\[
P_y=2y\,q_4+8q_y+4y\,q_2,
\qquad
P_2=4q_4+16q_2>0.
\]
Consequently,
\[
\boxed{
P_3-\frac32P_2
=8\left(q_3-\frac32q_2\right)>0,
\qquad
P_4-2P_2=8(q_4-2q_2)>0 .
}
\]
These are exactly the two claimed violations at \(L=2\), \(\ell=3,4\).

Equivalently, in the integer-oracle variables, with \(R_y=G(2,y)^2/G(4,y)\), the signs are \(R_3^2>R_2^3\) and \(R_4>R_2^2\). Thus the following integer expressions are strictly positive:
\[
G(2,3)^4G(4,2)^3-G(4,3)^2G(2,2)^6>0,
\]
\[
G(2,4)^2G(4,2)^2-G(4,4)G(2,2)^4>0.
\]
Their positivity follows from the logarithmic certificate above, without floating-point subtraction.

## 4. Exact seed check

Permutation symmetry makes all four seed costs equal to
\[
\kappa=12\{2\log H(1,2)-\log H(2,2)\}\ge0.
\]
Using \(H(2,2)\ge1\), the stated eigenvalue bounds give
\[
\kappa\le24\log H(1,2)
\le96a^2+240a^4.
\]
At \(a=2^{-7}\), this is the exact rational bound
\[
0\le\kappa\le
96\cdot2^{-14}+240\cdot2^{-28}
=\frac{98319}{16777216}
<\frac1{160}<\frac1{80}.
\]
Thus the seed claim holds with some margin, and the upper bound can be made arbitrarily small by decreasing \(a\).

## Distinction from physical Yang–Mills

This refutes only the comparison as a consequence of **permutation symmetry, positive ordinary traces, integer multiplicities, and the seed hypothesis**. It supplies no Wilson plaquette law, gauge-invariant action, locality analysis, or continuum limit. Wilson Yang–Mills may satisfy additional structural inequalities that exclude this engineered rank-one/rank-two mechanism. Accordingly, the example does not test the Wilson action, does not invalidate area-law statements that avoid the pure factor, and is not a physical Yang–Mills counterexample. Any Wilson proof of the pure factor must use structure beyond the abstract axioms checked here.
