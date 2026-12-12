# YM-R360 | A vanishing constant term in the one-loop quadratic form

## Result

Use the periodic four-dimensional fundamental \(SU(2)\) Wilson conventions of YM-R340, with \(b\le N_i\le 2b\), \(W=\prod_i N_i\), unit quaternions, and action \(S\) the sum of the elementary prices \(1-\operatorname{Re} U_p\). Use the ordinary linear transverse slice
\[
       \mathscr V=\{x:\ D_1^*x=0,\ \sum_z x_{z,i}=0\},\qquad
       (D_1\xi)_{z,i}=\xi_z-\xi_{z+i}
\]
of imaginary quaternion link fields. The chart is \(U_{z,i}=g_z e^{x_{z,i}}e^{a_i} g_{z+i}^{-1}\), with one pinned gauge site, counting metrics and length element \(\sqrt W\,|da|\) on the four constants. The latter gives the raw factor \(W^6\,da\). The \(W^3\) in (2) is after extracting a separate common factor, as in YM-R362 Section 3. Take
\[
          \mathcal A=\{a:\ \max_i N_i |a_i|<0.55\pi,\quad
                          b\,{\rm dist}(a,\mathcal C)<\kappa\}
\]
with the collinear cone \(\mathcal C\) and sufficiently small fixed \(\kappa\) as in YM-R326. Let \(S_a(x)\) be the action and \(J(a,x)\) the absolute chart Jacobian. Write \(C_3,S_4,J_2\) for the homogeneous Taylor terms, with factorials, of the action in degrees three and four and of \(\log J\) in degree two, at \(x=0\) and fixed \(a\). Let \(G_a\) be the inverse of \(Q_a=S_a''(0)\) on the slice, extended by zero on its orthogonal complement. Define
\[
          \beta_N(a)=W^{-1}\mathbb E_{G_a}
              [\tfrac16\langle\nabla C_3,G_a\nabla C_3\rangle-S_4+J_2]
\]
with centered Gaussian expectation, and use the same continuous zero-background Fourier coefficient \(\beta\) as in YM-R327 (24).

We propose, uniformly for \(b\) sufficiently large,
\[
 \boxed{\begin{aligned}
      \sup_{a\in\mathcal A}\|\beta_N''(a)\|&\le C,\qquad
               |\beta_N(a)-\beta_N(0)|\le C|a|^2,\\
                |\beta_N(0)-\beta|&\le C b^{-3}\log(2b).
 \end{aligned}}                                                      \tag{1}
\]
The first estimate includes noncollinear backgrounds in the indicated tube.

For \(b_0\le b\le C_0\sqrt t\), with \(b_0\) sufficiently large as in (1) and any fixed \(C_0>0\) and \(t\) large, let \(z=tS_a(0)\), \(L_a=W^{3/2}D_N^3J(a,0)/\sqrt{\det Q_a}\), with \(D_N\) the reduced ordinary scalar Laplacian determinant, and \(e_a=(W/t)(\beta_N(a)-\beta)\). Then
\[
 \begin{aligned}
      \sup_{\mathcal A}|e_a| &\le C b^2/t,\\
      W^3\int_{\mathcal A}(1+z)e^{-z}L_a
                    (|e_a|+|e^{e_a}-1|)\,da
         &\le C_{C_0} t^{-3}
                \left(\frac{b\log(2b)\log t}{t}+\frac{b^2}{t}\right).
 \end{aligned}                                                       \tag{2}
\]
Thus the first extensive coefficient by itself preserves the angular leading factor \(\log t+O(1)\) in the normalization of YM-R346 Section 2. Bounds for the rest of the nonlinear pressure and for a signed insertion require separate estimates.

## Labels

**conjectured**. Paper argument for independent review. We use the Fourier and chart formulas of YM-R325, YM-R326, YM-R327 and YM-R340. The central step identifies a particular sum of contractions with the second-order term of a flat determinant quotient. It is a zero-background calculation. We never replace a nonflat Hessian by a twisted scalar Laplacian. No measurements or formal replay.

## Evidence

### 1. Mark one covariance, retaining all terms

We specify the extensions used **before** applying the slice covariances. For \(j=3,4\) let \(S^{(j)}\) be the full \(j\)-th derivative of \(S_a(x)\) at zero on ambient link fields, without factorials. For the quadratic Jacobian take the degree-two term in \(\log|\det M(a,x)|\), where \(M(a,x)\) is the matrix of YM-R327 Section 5. At a link \((z,i)\) its output on \((\xi,w,h)\) is
\[
  \xi_z-{\rm Ad}(e^{x_{z,i}}e^{a_i})\xi_{z+i}
              +L_{x_{z,i}}w_{z,i}+{\rm Ad}(e^{x_{z,i}})L_{a_i}h_i.
                                                                         \tag{3}
\]
Here \(L_s\) is the right-trivialized exponential differential, \(\xi\) a mean-zero vertex field, \(w\in\mathscr V\), and \(h\) a constant link tuple. Keep those same column spaces when the argument \(x\) is extended away from the slice. On the slice (3) computes the pinned Jacobian up to the constant from replacing pinned gauge columns by mean-zero columns. The absorbed constant gauge acts by simultaneous infinitesimal conjugation of \(a,x\) there, preserving the linear constraints and giving a triangular shear. Off the slice (3) is only an extension of a matrix formula. No off-slice coordinate theorem is assumed.

Write \(G=G_a\). The Wick contractions in \(W\beta_N(a)\) can be written
\[
       J_2:G-\tfrac18 S^{(4)}:G^{\otimes 2}
                   +\tfrac1{12}(S^{(3)}\otimes S^{(3)}):G^{\otimes 3}.
                                                                         \tag{4}
\]
Here \(J_2\) in a contraction denotes its symmetric matrix with the Taylor factor included. The quartic has three pairings. In the cubic term **every line joins the two vertices**. The discarded pairing contracts both quadratic gradients internally. Each resulting output would be at frequency zero by translation invariance and is killed by the middle \(G\), since \(G_a(0)=0\) for all these backgrounds. The other two pairings, the two factors \(1/2\) in the gradients and the factor \(1/6\) give \(1/12\). The three lines can now be permuted freely by symmetry of the full third derivative. In particular no projected vertex is differentiated in the estimates below.

Use angles \(k_i=2\pi j_i/N_i\), \(r(k)=|z(k)|\), \(z_i(k)=1-e^{{\rm i} k_i}\), on the angle torus. Write \(\langle\cdot\rangle_k\) for uniform grid average and \(\int \cdot\,dk\) for normalized continuous Haar. As in YM-R340 (2), (4) divided by \(W\) is a sum of normalized double averages over \(k,p\). In order, the types of summands, including the two Jacobian types, are
\[
 \begin{array}{c|l}
       {\rm Tr}\,K_2                    &G(k)F(p)\\
       -\tfrac12{\rm Tr}\,K_1^2         &G(k)F(p)F'(p+k)\\
       \text{quartic}                   &G(k)G(p)\\
       \text{two cubic vertices}        &V\widetilde V\, G(k)G(p)G(-p-k).
 \end{array}                                                          \tag{5}
\]
Here \(K_j=M_j M(a,0)^{-1}\) for the homogeneous terms \(M_j\) of (3), \(F,F'\) denote the convolution symbols in these matrices, and \(V,\widetilde V\) are the collected cubic tensors. The notation suppresses fixed internal contractions, smooth bounded coefficients, signs of arguments and translation phases. The list includes the actual constant-array inverse at \(p=0\) in (3), with those symbols bounded there. Each covariance vanishes at zero. The convolution and phase conventions are the ones obtained by expanding (3) and the local action. We will use that the same polynomial expression with one external pair left uncontracted can be evaluated on constant arrays.

The marked form is the directional derivative in \(G\) of the contracted polynomial (4). Do not differentiate the uncontracted Gaussian rule with additional zero-mode covariance. Mark in turn each occurrence of \(G\) in (4). Write \(k\) for the frequency of the marked line and \(p\) for one remaining independent frequency as in (5), using the bijective linear changes of variables and sign changes of YM-R340 Section 3. Remove the marked \(G(k)\), leaving its two ambient indices open. Add the resulting matrices with the coefficients of (4), and denote their sum by \(M_a^{\rm ext}(k,p)\). Use the matrix convention in which insertion of a Hermitian multiplier \(H(k)\) contracts by \({\rm Re\,Tr}(H(k)M_a^{\rm ext}(k,p))\), abbreviated \(H:M_a^{\rm ext}\). We may take the Hermitian part and symmetrize under \((k,p)\mapsto(-k,-p)\) with complex conjugation. These operations preserve the averaged contraction because \(G(-k)=\overline{G(k)}\), also after real background differentiation. They make the \(p\)-average a real symmetric matrix at \(k=0\).

For clarity, this is the coefficient of a **single replacement** of a covariance, with one contribution from each possible line. It is not a formula for the original unmarked integral. For instance the terms in the second derivative of \(\beta_N(a)\) in which both derivatives hit the same \(G\) sum to
\[
        \left\langle \partial_a^2 G_a(k):\mathfrak M_{N,a}(k)
                                                    \right\rangle_k ,
   \qquad \mathfrak M_{N,a}(k)=\langle M_a^{\rm ext}(k,p)\rangle_p . \tag{6}
\]
There is no derivative on a remaining factor in this expression. The two real directions of the derivative can be arbitrary unit tuples.

### 2. The zero-frequency matrix and the flat determinant

At \(a=0\) take a real constant tuple \(h\) as external field, with the same values at every site, and abbreviate \(G=G_0\). Then
\[
 \begin{aligned}
   W h^T\mathfrak M_{N,0}(0) h
       &= J_2(h)
           -\tfrac14{\rm Tr}\big(G S^{(4)}[h,h]\big)
           +\tfrac14{\rm Tr}\big(G S^{(3)}[h]G S^{(3)}[h]\big).
 \end{aligned}                                                       \tag{7}
\]
The Jacobian term here uses (3) with \(a=0\). To check the normalization, insert the rank-one array covariance with value \(h_i h_j^T\) at every pair of sites. Its Fourier multiplier at zero is \(W hh^T\) and all other multipliers vanish. In (4) marking the quartic gives two choices and marking the cubic gives three, yielding (7) after the contraction. This insertion is into the displayed cross contractions only. It does not restore an internal cubic contraction at the ordinary zero mode. Such terms were identically absent in the unmarked sums for every \(a\).

Let \(Q^{+}(s)\) be the Hessian in \(x\in\mathscr V\) of the action on links \(e^{s h_i+x_{z,i}}\) at \(x=0\). In particular \(Q^{+}(0)=Q_0\), with first and second derivatives the restrictions of \(S^{(3)}[h]\) and \(S^{(4)}[h,h]\). By the trace derivative formulas the right side of (7) is exactly the coefficient of \(s^2\) in
\[
              \log|\det M(0,sh)|-\tfrac12\log\det Q^{+}(s).          \tag{8}
\]
The first argument of \(M\) here is zero. In (8) the constant is inserted **additively in the exponent**, so the \(w\)-columns at this constant use \(L_{s h_i}\). Replacing (8) by a derivative in the ordinary background without accounting for these columns would require a separate justification.

Suppose \(h_i=c_i n\) with fixed unit imaginary quaternion \(n\). All plaquettes at \(e^{s h_i}\) are identity. At nonzero momentum \(p\), in each of the three adjoint color weights, write
\[
              B_i=1-e^{{\rm i}(p_i+\omega_i)},\qquad
                        \omega=0,\quad 2s c,\quad -2s c
\]
respectively. At the flat field the full Hessian in right-trivialized link tangents on this block is \(|B|^2 I-B B^*\). Indeed the linearized face differences are \(B_j y_i-B_i y_j\) up to orientation, and only their squared norms enter at zero face error. In the additive exponential coordinates the tangent is \(y_i=L_{s h_i}x_i\), with no coordinate second-derivative term since the full action is stationary. Let \(R\) denote the projection onto \(B^\perp\) of this tangent map from the ordinary transverse space at \(p\). It is invertible for \(s\) near zero at each fixed nonzero \(p\). The absolute Jacobian block of (3) has determinant \(|B||\det R|\) by separating the gauge direction. The positive square root of the Hessian determinant is \(|B|^3|\det R|\) since the transverse dimension is three. Thus the contribution to (8) is
\[
                         -\log r(p+\omega)^2.
\]
All frequencies of the complexified real matrix are counted, with the absolute determinant in each block, as in YM-R326. At \(p=0\) there are no gauge or slice columns. The constant columns of (3) are \({\rm Ad}(e^{s h_i})\), with determinant one. The pinned factor is independent of the arguments. No ordinary zero index is shifted into the nonzero-mode product.

Taking the two opposite shifts in (8) now gives the exact identity
\[
            h^T\mathfrak M_{N,0}(0)h
                  =-4\left\langle{\bf1}_{p\ne0}
                             (c\cdot\nabla_p)^2\log r(p)^2
                                                  \right\rangle_p . \tag{9}
\]
The right side has an integrable \(O(|c|^2 r(p)^{-2})\) singularity. Its continuous integral is zero by periodic integration by parts outside a ball of radius \(\eta\) about zero. The boundary flux is \(O(|c|^2\eta^2)\). The normalized grid average in (9) is \(O(|c|^2 b^{-2})\), as verified below. Common color rotations preserve the quadratic form (7), so every direction pair has a scalar multiple of the identity as its color block. Testing all tuples \(c_i n\) therefore controls the full matrix. In particular
\[
          \|\mathfrak M_{N,0}(0)\|\le C b^{-2},\qquad
                        \int M_0^{\rm ext}(0,p)\,dp=0 .             \tag{10}
\]
The integral uses the continuous formulas off \(p=0\). For the second identity take the limit of the first. Away from zero \(M_0^{\rm ext}(0,p)\) is independent of the grid, and reindexing or conjugation in the contraction requires only equality after averaging. The grid limit equals the displayed integral, since the integrand is smooth away from zero, bounded by \(C r(p)^{-2}\) there, and the zero-mode conventions in the discrete average have bounded value at \(k=p=0\). These assertions follow directly from (5), with one covariance removed and the joint zero of the cubic tensors used as in Section 3.

### 3. The marked form is small at low momentum

Put \(\varepsilon=1/b,\ d_p=\max(\varepsilon,r(p))\). We use the following bounds of YM-R340 (3)–(5), in equivalent distances. The versions at nonzero background on the grid use \(j\le2\). For continuous angles at zero background and nonzero arguments use \(j\le3\), replacing \(d_p\) by \(r(p)\) and taking angle derivatives.
\[
        \|\partial_a^jG_a(p)\|\le C d_p^{-2-j},\qquad
              \|\partial_a^jF_a(p)\|\le C d_p^{-1-j}.
                                                                         \tag{11}
\]
The other symbols apart from these inverses are smooth and bounded with all indicated derivatives. Each **whole** cubic tensor in (5) is bounded by \(C(|a|+r(k)+r(p)+r(p+k))\). Its constant term at simultaneous zero frequency and zero background vanishes by the quartic start of the price on constant fields, equivalently by the linear curl in the cubic term. Keep its phases together in using this fact. The ordinary zero frequency of \(G_a\) and its derivatives gives zero. At zero the \(F_a\)'s and their background derivatives are bounded, with the continuous versions of pure zero-mode terms zero off that point.

For the four-dimensional grid, \(\langle d_p^{-j}\rangle_p\) is bounded for \(j<4\), at most \(C\log(2b)\) for \(j=4\), and at most \(C b\) for \(j=5\). For \(v\ge\varepsilon\),
\[
                \left\langle{\bf1}_{r(p)\le C_1 v}d_p^{-2}
                                                \right\rangle_p\le C v^2 .
\]
These follow by shell counting, using at most \(C(l+1)^3\) indices in a centered integer shell of radius \(l\) and width one. Continuous analogs with the same floor follow by radial integration, and the last bound holds there also without the floor for every \(v>0\). For (9), multiply the differentiated log symbol by a smooth cutoff zero for \(r(p)\le\varepsilon\) and one for \(r(p)\ge2\varepsilon\). The smallest nonzero grid radius is at least \(2\sin(\pi/(2b))>2/b\) for \(b\ge2\). The continuous loss is \(O(\varepsilon^2)\) and the grid expression is unchanged. The third derivatives of the cutoff product are bounded by \(C d_p^{-5}\). The centered quadrature estimate in Section 4 below therefore costs \(C\varepsilon^3 b=O(b^{-2})\). This proves the finite bound claimed in (10).

For the full marked sum at arbitrary admissible background and nonzero grid \(k\) we have
\[
                    \|\mathfrak M_{N,a}(k)\|\le C(r(k)+\varepsilon).
                                                                         \tag{12}
\]
Indeed put \(v=r(k)+\varepsilon\). In a summand of the marked form the remaining frequencies are \(p\), and possibly \(p\pm k\) up to sign. The unaveraged bound is
\[
                     C(d_p^{-2}+d_{p\pm k}^{-2})
\]
with the second term omitted when absent. For a quartic or a single inverse in the Jacobian this follows from (11), and for the Jacobian square use the arithmetic mean bound on a product of two inverse first powers. For two cubic vertices the two remaining covariances cost two inverse squares. The product of the vertex bounds pays for the larger of the two squared distances since \(r(k)\le r(p)+r(p\pm k)\) and \(|a|\le C\varepsilon\). This proves the assertion, including zero arguments with the stated conventions.

The part with \(r(p)\le C_1 v\) is \(O(v^2)\) after averaging, also for the comparison at \(a=k=0\), since \(r(p\pm k)\le(C_1+1)v\) on this set and translation by \(k\) preserves the grid. For the rest choose \(C_1\) large enough that the internal radii stay comparable to \(r(p)\). First move \(a\) to zero along the admissible segment with frequencies fixed, and then \(k\) to zero at background zero along a shortest angular segment. No external projection is present. By (11) the first derivatives in these comparisons are bounded by \(C r(p)^{-3}\), with the internal frequencies staying away from zero. A differentiated cubic coefficient can lose one factor \(r(p)\), which is allowed in this bound. The average difference on this part is at most \(C v\) by integrability of the inverse cube. Together with (10) this proves (12). The argument for the internal frequency comparison is also applicable to the related Hessian calculation of YM-R358, which uses a different polynomial away from zero external frequency.

By (11)–(12), (6) is bounded by \(C\langle d_k^{-3}\rangle_k\le C'\). To check all remaining second derivatives set \(m_0\) and \(h_0\) equal to the minimum and maximum of the floored distances in one row of (5). In a row with three arguments, at least two distances are comparable with \(h_0\) by the triangle inequality for \(r\). Every remaining second derivative is bounded by
\[
                         C m_0^{-3} h_0^{-3}.                       \tag{13}
\]
When all distances are comparable, the undifferentiated bound is \(C h_0^{-4}\) by (11) and the two vanishing cubic vertices. Two differentiations cost at most \(C h_0^{-2}\). If a unique distance is small, a small covariance costs \(C m_0^{-2}\) and the other factors together at most \(C h_0^{-2}\). Each derivative on those other factors costs at most one inverse \(h_0\), and at most one derivative may now hit the small covariance. If instead the small argument belongs to \(F\), its cost is \(C m_0^{-1}\), the other factors cost at most \(C h_0^{-3}\), and even two derivatives on that \(F\) fit (13). The two-frequency terms satisfy the same bounds when one factor is absent, using bounded radii. Finally (13) is bounded by the sum of \(C d_i^{-3}d_j^{-3}\) over pairs of distinct argument slots. Any pair of slots is independent uniform under the product grid by the determinant-one changes up to sign. This fact is used after dropping all ordering restrictions. Thus (13) has bounded normalized average. Common color conjugation forces \(\beta_N'(0)=0\). Taylor's formula along the segment to \(a\) proves the first line of (1).

### 4. A grid estimate and separation of the singular sets

We prove the second line of (1) at zero background. In either four or eight angle dimensions use the periodic cells centered at grid points, with coordinate widths at most \(C\varepsilon\). For any smooth periodic scalar or fixed-size matrix \(H\) one has
\[
      \left\|\langle H\rangle_{\rm grid}-\int H\right\|
          \le C\varepsilon^3
                   \left\langle\sup_{\rm cell}\|\nabla^3 H\|
                                                   \right\rangle_{\rm grid}.
                                                                         \tag{14}
\]
Indeed the cell average is the center value plus the diagonal second derivatives there times the squared coordinate widths divided by 24, up to the third order remainder. The continuous integral of each such second derivative is zero, so its grid average costs at most \(C\varepsilon\) times the displayed averaged supremum by the first-order bound. This is the centered rule of YM-R340 Section 4. Throughout a cell the floored radii \(d_q\) of every argument \(q=k,p,k\pm p\) are comparable to their center values by Lipschitz continuity of \(r\).

For an individual summand of (5) with arguments \(q_i\), isolate each covariance whose frequency is small compared with the others by the weight
\[
       \chi_i=\prod_{j\ne i}\psi(r(q_i)/r(q_j)),\qquad
           \psi(u)=1\ \ (u\le1/16),\qquad
           \psi(u)=0\ \ (u\ge1/8),                                  \tag{15}
\]
using a fixed smooth \(\psi\in[0,1]\). Include a weight only for an occurrence of \(G\). These weights have disjoint nonzero regions. Use zero if a denominator vanishes with positive numerator, one if the numerator vanishes and all denominators are positive. At the common zero assign all weights zero, since each original grid summand contains a vanishing \(G(0)\). For an original summand \(H\) the residual is \(H(1-\sum_{i:\,G}\chi_i)\). Use the same partition in the continuous integral away from its null singular sets. All full covariance factors at zero on the grid retain their actual values.

The residual has grid error at most \(C\varepsilon^3\log(2b)\). Here are the details. Away from singular sets, with \(m_1,h_1\) the minimum and maximum of the **unfloored** radii, its absolute derivatives of orders \(0\le j\le3\) are bounded by
\[
                            C m_1^{-1-j} h_1^{-3}.                  \tag{16}
\]
For comparable radii the ordinary estimate is \(C h_1^{-4-j}\) by (11), the cubic factors and the derivative bounds for (15). The ratio transitions are in comparable radii, since in a three-argument term the second-largest radius is comparable to the largest. With a sufficiently small isolated covariance radius the residual vanishes. With a sufficiently small isolated \(F\) radius, that factor has order at most one and the other factors have total order at most three. This proves (16). The order-zero bound holds on the grid with floored radii also at collisions, since an actual zero covariance kills the product and a zero-frequency \(F\) is bounded.

Cut off the residual near **each** zero argument with the smooth cutoff used after (11). The continuous loss is at most \(C\varepsilon^3\) by (16). Indeed for a smallest radius \(r_i\le2\varepsilon\) use the pair bound \(C{\bf1}_{r_i\le2\varepsilon}r_i^{-1}r_j^{-3}\) with a distinct largest slot, sum over possible pairs, and integrate using independence of each pair. In the comparable case any other slot serves up to a constant. A cell in \(k\pm p\) can have twice the original width, which preserves comparability of radii floored at \(\varepsilon\). The grid loss is at most the same order by the floored version and \(W^{-1}\varepsilon^{-1}=O(\varepsilon^3)\). After cutoff (16) holds with floored radii everywhere, since cutoff derivatives cost at most an additional inverse smallest floored radius each. For order three the average of cell suprema is at most \(C\log(2b)\) by the bound with pairs \(d_i^{-4}d_j^{-3}\) at the centers. Apply (14). This argument includes the pure constant-array terms in (3), which may occur only on the grid.

### 5. Integrate the other momentum before the final quadrature

For the weighted parts from (15), relabel the small covariance argument \(k\) and the independent internal frequency \(p\) as in (6). The sum of these parts in the double average is
\[
                         G_0(k):M_*(k,p)
\]
after the respective reindexings, where \(M_*\) is the same sum as \(M_0^{\rm ext}\) with the corresponding weights (15) included. This time each summand contributes only in its selected region. The disjointness and the mark multiplicities give exactly the weighted parts of the original integral. Pairing transposed or conjugate terms as before is harmless because (15) is assigned to each marked slot before reindexing. At \(k=0,\ p\ne0\) all these weights are one, hence \(\int M_*(0,p)\,dp=0\) by (10).

At \(k\ne0\), \(M_*(k,p)\) is smooth in \(p\). On its support the remaining radii are comparable with \(r(p)\) and bounded below by \(c r(k)\). Thus for \(0\le j\le3\)
\[
       \|\partial_{k,p}^j M_*(k,p)\|
                           \le C\max(r(k),r(p))^{-2-j}.             \tag{17}
\]
In the cubic term the two internal propagators have total order four and the product of collected vertices supplies two powers of the larger scale. For the other terms there is at most one internal covariance or two first-order inverse multipliers. Derivatives of the weights cost at most one inverse \(r(p)\) each in the transition. This proves (17) including regions where a potential zero internal multiplier is cut off entirely. In particular for fixed nonzero grid \(k\), the grid expression in \(p\) agrees with the smooth continuous one even at collisions.

Apply (14) first in \(p\). For each nonzero grid \(k\), the average of the order-three cell suprema is at most \(C/r(k)\) by (17) and the four-dimensional shell count, using \(r(k)\ge2\varepsilon\). The error after reinstating \(G_0(k)\) and averaging over nonzero grid \(k\) is at most
\[
                        C\varepsilon^3
                             \left\langle d_k^{-3}\right\rangle_k
                         \le C'\varepsilon^3 .
\]
There is no grid contribution at \(k=0\). We are left with the quadrature in \(k\) of \(G_0(k):\overline M(k)\) where \(\overline M(k)=\int M_*(k,p)\,dp\).

This integrated matrix tends to zero at zero by (10), (17) and dominated convergence using \(C r(p)^{-2}\). Its first through third derivatives at nonzero \(k\) satisfy
\[
 \|\nabla\overline M(k)\|\le C,\qquad
 \|\nabla^2\overline M(k)\|\le C\log(8/r(k)),\qquad
 \|\nabla^3\overline M(k)\|\le C/r(k)
\]
by integrating (17). Hence \(\|\overline M(k)\|\le C r(k)\). By (11) the contracted function has derivatives of order \(j\le3\) bounded by \(C r(k)^{-1-j}\). This gain of one power occurs **after** summing the marked terms and integrating \(p\). Cut off \(r(k)\le2\varepsilon\) as above. The integral loss is \(O(\varepsilon^3)\), the grid loss zero since the ordinary zero covariance vanishes. The third derivative costs at most \(C d_k^{-4}\) and the averaged cell supremum is \(O(\log(2b))\). Equation (14) proves the claimed error \(O(\varepsilon^3\log(2b))\). Restoring the residual of Section 4 proves the second line of (1).

### 6. The exponential in the angular integral

Use \(y_i=W^{1/4}{\rm Im}(e^{a_i})\). On the fixed angle caps the \(y\)'s lie in a bounded ball, \(W^3 da\le C\,dy,\ |a|^2\le C b^{-2}|y|^2\) and \(S_a(0)=2\sum_{i<j}|y_i\times y_j|^2\). Thus (1) gives
\[
                   |e_a|\le C\left(\frac{b\log(2b)}t+
                                                \frac{b^2}t |y|^2\right).
                                                                         \tag{18}
\]
In particular \(\sup |e_a|\le C C_0^2\) for sufficiently large \(t\) at fixed \(C_0\). The exponential comparison constant may grow like \(C e^{C C_0^2}\) and \(|e^{e_a}-1|\le C_{C_0}|e_a|\). As in YM-R340 Section 5, the determinant comparison YM-R326 (2) gives
\((1+z)e^{-z}L_a\le C e^{-z/2}\), since \(\log^2(2b)/t\) is bounded. On the containing ball the integral of the latter factor in \(y\) is \(O(t^{-3}\log t)\) and with the additional \(|y|^2\) is \(O(t^{-3})\). Indeed choose a largest vector of length \(u\), giving the radial factor \(C u^2 du\). The other three longitudinal coordinates cost at most \(C u^3\) and their six transverse coordinates contribute at most \(C\min(u^6,(t u^2)^{-3})\). Split at \(t^{-1/4}\). This proves (2).

For example let \(w_0\) be the fixed smooth handle weight used in YM-R346 (6). Conditional on the angular calculation of YM-R346 Section 2 and YM-R162, which uses the bounded support and twist estimates at the stated aspect ratios, one obtains for the two boxes there
\[
       W^3\int_{\mathcal A}e^{-z} L_a e^{e_a} w_0\,da
                  =\frac{\pi^6}{(2t)^3}
                     \left(\log t+\gamma_N+
                       O_{C_0}\left(t^{-1/4}
                             +\frac{b\log(2b)\log t}{t}
                             +\frac{b^2}{t}\right)\right).
\]
Indeed without \(e^{e_a}\) this is just the angular integral. Its determinant replacement error uses \(t^{-1/2}\log(2b)\log t=O(t^{-1/4})\), still valid here. The added error follows from (2) and boundedness of \(w_0\). At \(b\asymp\sqrt t\) this gives the leading logarithm with a bounded additive uncertainty. In the signed angular integral with extra factor \(z-3+e_a\), replacing \(e^{e_a}(z-3+e_a)\) by \(z-3\) costs at most the right side of (2) times a fixed constant. That can be of the order of the signed main term itself at the endpoint. In particular no specific signed constant at this scale is inferred.

## Not done / not checked

GAP: The marked Wick factors, the off-slice extension in (3), the constant-mode treatment in (7)–(10), and the two successive quadrature estimates require independent review. The comparison of the first extensive coefficients does not estimate higher orders, ensure chart coverage, or by itself give a pressure, physical seed, continuum limit or mass gap.

## Resume here

Check that the zero replacement in (7) is performed only in the three cross contractions of the cubic pair, then verify the determinant quotient using the additive tangent and the unchanged constant columns. In Section 5 check that each soft sector is counted before any symmetry of the marked slots is used and that the antidiagonal collisions are covered by the residual cutoff in Section 4.
