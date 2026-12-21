# N41 E1 independent exact Cartesian two-rim pair Gram

**Freeze.** Dependent on the earlier independent D0a reader at 556b32336 and
the common-frame registration 1ef9173a8. The exact common key set is
cap K=2, subset 12-13, ordered regimes haar, formal-haar, formal-formal
and ordered fixtures flat, crossed, rational, as defined in D0a. Each has
M,Z,U,V,U0,V0 in that order, giving 54 rational CSV rows, columns
K,regime,subset,fixture,moment,numerator,denominator. No primary E1 source
or output has been inspected. No execution before both freezes and PI
coordination. One niced CPU, 180 seconds and 256 MiB address space.

For the two active rims sharing vertex 1, each nonshared frame occurs
only once per replica and its central convolution supplies the factor
\(\alpha_n\) to the rim label \(n\). With \(h_i=g^{-1}x_i\),
\[
 H_g=\prod_{i=1}^2 F(h_i\cdot Y_i),\qquad
 F(t)=c_0+c_1t+c_2t^2,\quad
 (c_0,c_1,c_2)=(1-3\alpha_2^3,4\alpha_1^3,12\alpha_2^3).
\]
The dot is in four real quaternion coordinates. For \(K=1\) the
\(\alpha_2^3\) terms in the rim polynomial are removed but intermediate
frame moments are retained with no additional spin cutoff.

For one output \(Y\), set \(m_k=E Y_0^k\),
\(q_2=(1-m_2)/3,\ q_{31}=(m_1-m_3)/3,\ q_{42}=(m_2-m_4)/3,\
q_{44}=(1-2m_2+m_4)/15\).
Writing \(a=h_0,b=h'_0,A=1-a^2,B=1-b^2,C=h_{\rm vec}\cdot h'_{\rm vec}\),
central Cartesian moments of \(d=h\cdot Y,d'=h'\cdot Y\) are
\[
\begin{aligned}
 E[d]&=a m_1,& E[d^2]&=a^2m_2+Aq_2,\\
 E[dd']&=abm_2+Cq_2,&
 E[d^2d']&=a^2bm_3+(bA+2aC)q_{31},\\
 E[d^2d'^2]&=a^2b^2m_4+(a^2B+b^2A+4abC)q_{42}
                     +(AB+2C^2)q_{44}.
\end{aligned}
\]
The other moments follow by exchanging replicas. These identities follow
from central direction moments on \(S^2\) at fixed \(Y_0\). Expanding
\(E[F(d)F(d')]\) produces a quadratic \(G_0+G_1C+G_2C^2\). The code
implements its coefficients directly. For unrotated replicas
\(C=g\cdot g'-ab\), since the full quaternion dot of
\(g^{-1}x_i,g'^{-1}x_i\) equals \(g\cdot g'\).
The magnetic \(Y\) average is independent in \(Z\), so \(Z\) uses a square
of the one-output mean product instead of the pair Gram.

For the rotated pair, \(C_i=u_i\cdot Rv_i\) for one common Haar
\(R\in SO(3)\). Write \(A_i=|u_i|^2,B_i=|v_i|^2,
D_u=u_1\cdot u_2,D_v=v_1\cdot v_2\).
Odd total powers vanish by left multiplying \(R\) by a pi rotation
sending both \(u_i\) to their negatives. The second moments are
\(EC_i^2=A_iB_i/3\) and \(EC_1C_2=D_uD_v/3\).
For the fourth cross moment, condition on
\(n=Rv_1/\sqrt{B_1}\) when \(B_1>0\). Then \(n\) is uniform on \(S^2\) and
\(Rv_2=(D_v/\sqrt{B_1})n+w\) with \(w\) uniformly directed in the
orthogonal circle, norm squared \(B_2-D_v^2/B_1\).
Using \(E[(u_1\cdot n)^2(u_2\cdot n)^2]
=(A_1A_2+2D_u^2)/15\), the desired moment simplifies to
\[
 EC_1^2C_2^2
 =\frac{A_1A_2B_1B_2}{9}
 +\frac{(D_u^2-A_1A_2/3)(D_v^2-B_1B_2/3)}5 .
\]
When \(B_1=0\) both sides vanish. This gives the rotated product of the
two pair Grams without an intermediate rotation polynomial or spin
projector. Here \(D_u=x_1\cdot x_2-a_1a_2\), and likewise for the second
replica. One common rotation is essential. The mutation with independent
rotations deletes the shared cross moment and the fourth correction.

Only \(g,g'\) remain for exact integration. The central scalar and
direction moments are those of the separate D0a Cartesian formula.
In a shared-frame replica the code reuses \(g\), and leaves \(g'\)
unneeded. It integrates all degrees of the resulting polynomials. Tests
include Haar constants, exact old K1 flat and crossed shared-channel
identities, independent-rotation mutation, fourth-moment elementary
controls, common conjugation and detour interchange. The latter
additional controls do not change the 54-row primary comparison.
No physical Bessel data or lattice simulations are involved.
