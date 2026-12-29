# YM-SEED71qvzxnc. Cancellation of the two-loop constant in the low Wilson Hessian

## Result

Use the four-dimensional periodic fundamental SU(2) Wilson action S with face price \(1-\operatorname{Re}U_f\) on unit quaternions. Let
\[
 b\le N_i\le2b,\quad W=\prod_i N_i,\quad d=b^{-1},\quad
 L_b=\log(2b),\quad
 \rho_p^2=\sum_i |1-e^{\mathrm i p_i}|^2,\quad
 \rho_\infty(p)=\max_i |1-e^{\mathrm i p_i}|.
\]
Use ordinary Fourier frequencies \(p_i=2\pi j_i/N_i\), counting metrics and unitary Fourier transforms. The ordinary link slice \(\mathscr V\) is divergence free with zero means in each direction. For \(d\le r\le r_*\) with sufficiently small absolute \(r_*\), let \(\mathscr H\subset\mathscr V\) consist of the modes \(\rho_\infty\ge r\), and \(\mathscr L\) their complement in \(\mathscr V\).

Work at zero angular tuple in the chart of SEED71qvzxma. Let \(S(u)\) be the action on \(e^{u_e}\), and let \(j(u)=\log J(0,u)\) with the specific ambient extension (3) below. Put
\[
 \begin{aligned}
  G(u)&=(S''(u)|_{\mathscr H})^{-1},\\
  W\beta_H(u)
    &=\tfrac12 j''(u):G(u)
        -\tfrac18 S^{(4)}(u):G(u)^{\otimes2}\\
    &\hspace{12mm}+\tfrac1{12}
       (S^{(3)}(u)\otimes S^{(3)}(u)):G(u)^{\otimes3} .
 \end{aligned}                                                       \tag{1}
\]
The inverse of the compression is extended by zero on its complement. In the last term every line goes between the two vertices. Derivatives of S and j are ordinary derivatives without factorials. The formula defines a germ at the origin for each fixed box. It is the Taylor coefficient needed below through the specified external marks.

For a normalized plane wave \(h_x=W^{-1/2}e^{\mathrm i kx}c\), take any unit direction-color tuple c, complex if desired, with \(\rho_\infty(k)<r\). Derivatives are complexified real derivatives. The proposed estimate is
\[
 \boxed{\quad |(W\beta_H)''(0)[h,\bar h]|\le C r L_b .\quad}         \tag{2}
\]
This includes k zero as an ambient comparison and requires no transverse projection on the two external legs. The operator bound on the actual low slice follows by translation invariance and Parseval. In the negative log potential integrated over high fields, with scaled low field \(u=\lambda z\), \(\lambda=t^{-1/2}\), this contributes **minus** \(\lambda^4 (W\beta_H)''(0)\) to the low Hessian at zero. The constant part that would have cost order \(\lambda^4\) has canceled.

## Labels and dependencies

**Conjectured** pending independent paper review. The coefficient estimate has no upper restriction on b in terms of t. It does not estimate the nonlinear remainder of a large-box expansion.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only f3edc61b7 "$N" | grep -E '/YM-(R(162|326|340|351|358|360|369|373|387)-|SEED71qvzx(m[aj])-)'
~~~

**Source-claims** are internal. Use R387 (1) on **collinear** tuples for the full finite Gaussian coefficient in product coordinates. Use R360 (4)–(13), especially its marked matrix (10), the symbol estimates in R340 §§1–3 and the product chart conventions of R351, R369, R373. The argument in §2 adapts R387 §§1–3 to an interpolation of exponential coordinates. The proof here uses no large-coupling probability conclusion from those papers. R387 (1) and the Gaussian symbol estimates are finite-grid statements without a hypothesis \(b\lesssim\sqrt t\). The small-background Hessian and chart inverse bounds used here hold for \(|a|\le c_*/b\) with a sufficiently small absolute \(c_*\), uniformly over all large b. The fixed-box calculation identifying the coefficient uses an auxiliary limit separately from its estimate as b grows.

### 1. Columns, the coefficient and its sign

Use mean-zero site tangents \(\xi\), ordinary slice columns \(w\in\mathscr V\) and all twelve constant columns f. Apart from fixed determinant factors the extension of j is the log absolute determinant of
\[
 M(u)(\xi,w,f)_e=\xi_x-\operatorname{Ad}(e^{u_e})\xi_{x+i}
               +L_{u_e}w_e+\operatorname{Ad}(e^{u_e}) f_i,\qquad
 L_v=(e^{\operatorname{ad}v}-I)/\operatorname{ad}v,\quad e=(x,i).  \tag{3}
\]
Use the analytic value on the kernel. These are the columns at angle zero in the physical chart \(g_x e^{u_e} e^{a_i}g_{x+i}^{-1}\). On the slice the mean-zero substitution differs from pinning \(g_0=1\) by a fixed determinant and a shear absorbing constant color conjugation, as in R351 §6 and R373 (4). Off the slice (3) simply specifies a function. In particular the last columns stay fixed in type when differentiating u. Projecting the Jacobian to only the high links would change the assertion.

Consider the negative log of the integral of \(\exp[-S(u+v)/\lambda^2+j(u+v)]\) over high v in a sufficiently small fixed ball. The ball may be any fixed small neighborhood with a positive quadratic lower bound for the zero-background action and no other minimum. We identify its Hessian at zero on the marked pair \(h,\bar h\). First differentiate at the origin on the fixed lattice. For the local Laplace calculation one may subtract the high linear source at nearby u. Its jets listed below vanish, so subtraction preserves the desired derivatives and the high stationary point is then exactly zero for every nearby parameter. Translation equivariance shows that every smooth high-valued function of u respecting translations has zero value, zero first derivatives in the two marked directions, and zero mixed derivative there. The output frequencies would be \(0,k,-k,0\), respectively. This applies in particular to
\[
   P_H S'(u),\qquad P_H j'(u),\qquad
   P_H\big(S^{(3)}(u):G(u)\big)
\]
with \(P_H\) the high projection. The tests may be complex by bilinear extension. There is no claim about derivatives carrying total frequency \(2k\) when that frequency lies in the high space.

Thus in this computation through the mixed derivative there is no linear source in the action or Jacobian expansion in v. Equivalently the local stationary high field has zero jets through those marks by the high inverse equation. Scale \(v=\lambda y\). Suppress additive constants independent of u. The negative log through these marks has expansion
\[
 \lambda^{-2}S(u)-j(u)
         +\tfrac12\log\det_{\mathscr H} S''(u)
         -\lambda^2 W\beta_H(u)+O_N(\lambda^4).                     \tag{4}
\]
The subscript N permits arbitrary fixed-box dependence. Indeed the first correction to the Gaussian integral uses the quadratic determinant term, the negative fourth action term and one half of the squared cubic. The cubic has Gaussian mean zero. An internal pair on a cubic would require a covariance joining two high projected traces \(P_H(S^{(3)}:G)\), absent by the same frequency argument. The three quartic pairings give \(3/24=1/8\) and the six cross pairings give \(6/(2\cdot6^2)=1/12\). This proves (1) with all signs. At fixed box, after factoring out the constant action, Taylor expansion through order three in \(\lambda\) on \(\|y\|\le\lambda^{-1/8}\) and a Gaussian bound outside prove (4). The differentiated integrands after removal of the zero source jets have only polynomial factors. Odd polynomials integrate to zero on the inner centered ball. Applying two scaled marks to (4) gives the sign and power in (2). This explanation is local at zero and uses no stationary approximation at nonzero general backgrounds.

### 2. The constant comparison uses a change of chart

Write \(\beta_{\rm add}(a)\) for (1) **per site**, with every nonconstant slice frequency included in G and with \(u_{x,i}=a_i\) independent of x. This keeps (3) at the constant u, also when differentiating the transverse entries. The full Gaussian coefficient in R387, denoted here by \(\beta_{\rm prod}(a)\), uses \(e^v e^a\) and the genuine product-chart Jacobian. We prove for collinear a with \(|a|\le c_*d\)
\[
           |\beta_{\rm add}(a)-\beta_{\rm prod}(a)|\le C/W .       \tag{5}
\]
We use only the germ of the chart around flat fields. There is no periodic transformation by an arbitrary nonperiodic site field.

Interpolate for \(0\le s\le1\) by the link function
\[
             F_s(a,v)_e=e^{v_e+s a_i} e^{(1-s)a_i}
\]
with the same site gauges, full angular variables and ordinary slice on v. Denote the absolute Jacobian by \(J_s\), the slice action Hessian at \(v=0\) by \(Q_s\), its inverse by \(G_s\), and \(D_s=J_s(a,0)/\sqrt{\det Q_s}\). Use \(\beta_s\) for its Gaussian coefficient, computed by the three contractions (1) with the corresponding action and Jacobian. At zero v, the right-trivialized differential in nonzero frequency p is
\[
           (\xi,w)\mapsto
            (I-e^{\mathrm i p_i}\operatorname{Ad}(e^{a_i}))\xi
                         +L_{sa_i}w_i .
\]
On the constant mode only the \(L_{a_i}\) angle columns occur. On the nonzero block use the norm \(\rho_p|\xi|+|w|\) on inputs. It has bounded inverse at a zero tuple by ordinary longitudinal and transverse decomposition. The perturbation has size \(O(|a|/\rho_p)\), so the inverse stays bounded for small fixed \(c_*\), with first ordinary angular derivative of size \(O(1/\rho_p)\) in these norms. The unscaled site output costs an additional inverse radius. Throughout the same ball \(Q_s(p)\) on the slice is between \(c\rho_p^2 I\) and \(C\rho_p^2 I\). Indeed its value at zero tuple is \(\rho_p^2 I\) and its first derivative is \(O(\rho_p+|a|)\) by the product rule on the square of the face chord, exactly as in R326 (4). The linearized face on a wave is \(O(\rho_p+|a|)\), the constant face deviation \(O(|a|^2)\), and the variation of that deviation \(O(|a|)\). All factors from the link stencil have bounded derivatives. Thus \(\partial_a G_s(p)=O(\rho_p^{-3})\).

For clarity, write \(\Omega_s=\partial_s F_s\,F_s^{-1}\), and \(L_s(a,v),C_s(a,v)\) for the two right-trivialized derivatives of \(F_s\) in v and a. These are local smooth rows, with \(L_s(a,0)=L_{sa_i}\) and \(C_s(a,0)=L_{a_i}\). Take the velocity preimage
\[
  \Omega_s=\xi_x-\operatorname{Ad}(F_s)\xi_{x+i}
                      +L_s(a,v)w_e+C_s(a,v)h_i .                   \tag{6}
\]
We use a mean-zero site velocity, \(w\in\mathscr V\) and an angular velocity h. Its degree-zero part vanishes. Its degree-one angular part is zero since every input v has zero means. Write \(h_2\) for the degree-two angular part and \(f_s=E_{G_s}h_2\). For collinear a the local divergence identity of R387 §2 becomes
\[
        W\partial_s\beta_s(a)
           =\operatorname{div}_a f_s+\nabla_a\log D_s\cdot f_s .     \tag{7}
\]
Here the derivative in the divergence takes **all twelve** ordinary directions, before restriction to the flat tuple.

Here are the checks for this use of the identity. Differentiate the pulled-back density at fixed coordinates for auxiliary coupling T. The derivative is the coordinate divergence of the density times the preimage of the output velocity, with positive sign by precomposition. Subtracting \(\xi_0\) for pinning adds \([\xi_0,a]\) and \([\xi_0,v]\) to the two other velocities by simultaneous conjugation. This is a shear with fixed volume factor. The pinned gauge divergence integrates to zero. The extra angular flux integrates to zero even before angular differentiation by translation equivariance of (6), the zero site mean, and invariance of the small slice ball and density. At fixed lattice that ball can be chosen uniformly small for s and neighboring angles. The v flux on its boundary is exponentially small relative to the constant action factor by positive quadratic growth. After removing the constant action factor and common Gaussian power, the integral is \(D_s(1+T^{-1}W\beta_s+O_N(T^{-2}))\), while its angular flux is \(D_s(T^{-1}f_s+O_N(T^{-2}))\). This follows by the same fixed-box Taylor argument as (4), also after one parameter derivative. The constant action is independent of s and its angular gradient is zero at collinear a. Comparing orders gives \(\partial_s D_s=0\) there and then (7).

All v derivatives of \(\Omega_s\) used in (6) are \(O(|a|)\), since \(\partial_s F_s(0,v)=0\) identically. Their angular derivatives are bounded. The linear velocities \(\xi_1,w_1\) therefore cost \(C|a|/\rho_p,C|a|\), respectively, and their first angular derivatives cost \(C/\rho_p,C\). Explicitly the degree-two constant equation is
\[
  L_{a_i}(h_2)_i
   =\overline{\Omega_{s,2}
       +(\operatorname{Ad} F_s)_1(\xi_1)_{x+i}
       -(L_s)_1(w_1)_e}.
\]
The subscripts on the right denote homogeneous v degrees and the bar denotes the site average. There is no degree-one angular velocity. The coefficient pairing opposite frequencies thus costs \(C|a|/\rho_p\) and its first angular derivative \(C/\rho_p\), using \(|a|\le C\rho_p\) on nonzero slots. Averaging against \(G_s\) gives
\[
                |f_s|\le C |a|,\qquad \|\partial_a f_s\|\le C .
\]
In fact the normalized inverse-cube sum is bounded and \(|a|\rho_p^{-4}\le C\rho_p^{-3}\). The log determinant quotient on flat tuples agrees with the product chart by (7)'s leading-order comparison. Its directional derivatives perpendicular to the common color axis vanish at a flat tuple by rotation symmetry. In the parallel directions \(|\nabla_a\log D_s|\le C b\) by R162 (6)–(7), using shifts \(2N_i a_i\) in the chosen color axis and retaining the sinc factors. At zero the entire gradient vanishes. Consequently the right side of (7) is bounded. Integration over s gives \(|\beta_1-\beta_{\rm prod}|\le C/W\).

At \(s=1\) the angular columns are \(L_{a_i+v_e}f_i\), whereas the ambient extension in (3) uses \(\operatorname{Ad}(e^{a_i+v_e})f_i\). The action, gauge and slice columns agree. This small change matters because (2) uses the latter extension. Only the quadratic log Jacobian contraction changes. In the two traces \(\operatorname{Tr}K_2-\tfrac12\operatorname{Tr}K_1^2\) of R340 §1, with \(K_j\) the degree-j differential multiplied by its constant inverse, the factors can differ only at an **ordinary zero input frequency** of an inverse. At that frequency only constant columns occur, with bounded inverses and bounded local derivatives in either convention. Fixing this frequency costs \(1/W\) in the normalized double sums. The other free momentum p is either killed by \(G_s(0)=0\) or costs at most \(C\rho_p^{-3}\), from a covariance and at most one nonconstant inverse. This proves (5).

### 3. The marked matrix and a quantitative flat second derivative

Put \(\delta_p=\max(d,\rho_p)\) and use angle brackets for the uniform grid average. We need
\[
               \|\nabla^2\beta_{\rm add}(0)\|\le C d L_b .          \tag{8}
\]
These are ordinary tuple derivatives without the normalization \(W^{-1/2}\). We first bound the third derivatives throughout \(|a|\le c_* d\). Use the full nonconstant covariance \(G_a\) at constant u in (1). With the conventions of R340 §1 and R360 §1, the per-site contractions are double averages of the following types, with local bounded coefficients, translation phases, signs and finite-dimensional contractions suppressed:
\[
 \begin{array}{ll}
    G_a(p) F_a(q), &G_a(p) F_a(q) \widetilde F_a(q+p),\\
    G_a(p) G_a(q), & V_a\widetilde V_a\,
                     G_a(p)G_a(q)G_a(-p-q).
 \end{array}                                                        \tag{9}
\]
Here F and \(\widetilde F\) denote inverse-column multipliers with smooth bounded local factors. The V's are whole cubic vertices. These rows use the inverse differential (3) at a constant u. Each local multiplication and each shifted input uses a trigonometric polynomial of bounded degree. A vertex on j normalized waves contributes \(W^{1-j/2}\) times its symbol and a momentum constraint. The trace of a multiplication followed by one inverse uses that inverse's diagonal average. For the trace with two inverses the intervening Fourier index is shifted by the momentum of the multiplying wave. Thus in (9) the common normalization is \(W^{-2}\sum_{p,q}\). The slots \(p,q,q\pm p\) with any sign reversals are pairwise independent uniform under the grid, by the unimodular changes of R340 §3.

For \(0\le j\le3\),
\[
     \|\partial_a^j G_a(p)\|\le C\delta_p^{-2-j},\qquad
     \|\partial_a^j F_a(p)\|\le C\delta_p^{-1-j}.
\]
Indeed the slice Hessian has order two, first derivative order one and all further derivatives bounded, as in §2. Use inverse differentiation. For the chart differential use §2 at \(s=1\) on the nonzero block, with its scaled input. Each positive derivative of that matrix costs at most \(C/\rho_p\) in scaled norms. Restoring the site input costs another \(1/\rho_p\). The actual constant inverse in (3) and its derivatives are bounded and the covariance there is zero. The V symbols vanish when all momenta and a vanish, by the quartic start of the action on constant fields. Thus each costs \(C h_*\), where \(h_*\) is the largest floored radius in its row. Their positive derivatives are bounded.

Mark one covariance line at a time in (1), remove it and leave both indices open as in R360 (6)–(7). The resulting matrix \(\mathfrak M_a(p)\) after averaging the remaining q includes the following three tensors, understood as translation-invariant operators on arbitrary external link arrays:
\[
     \tfrac12 j''-\tfrac14 S^{(4)}:G_a+
            \tfrac14(S^{(3)}\otimes S^{(3)}):G_a^{\otimes2}.        \tag{10}
\]
Only the open pair is left out. The multiplicities are respectively one, two and three. The contraction of the two cubic vertices still uses only cross lines. Use the Hermitian part of the matrix and symmetrize under simultaneous reversal of all frequencies and complex conjugation. Indeed the Fourier block of any real translation-invariant kernel at \(-p\) is the conjugate of its block at p. A real part of the trace against a Hermitian matrix only sees its Hermitian part. Equivalently (10) is a real symmetric translation-invariant form on the open link arrays, so its symbol already has those symmetries. This procedure preserves the full contraction and works at self-opposite frequencies. We use all grid indices with no extra factor of two.

At \(a=0\) and external momentum zero the matrix (10) is precisely R360 (7), including its fixed angular columns and its **additive** test in exponential coordinates. By R360 (9)–(10) its norm is \(O(d^2)\). This statement uses the determinant on a flat tuple. In a single color polarization the open form is a normalized sum of second momentum derivatives of \(-4\log\rho^2\) over nonzero indices. Its continuous integral vanishes by periodic integration outside a shrinking ball. The grid error is \(O(d^2)\) there. Simultaneous rotations give the matrix estimate for all colors. Omitting either the determinant or the multiplicities in (10) would not justify this cancellation.

For nonzero p the proof of R360 (12) gives
\[
                        \|\mathfrak M_a(p)\|\le C\delta_p .         \tag{11}
\]
In detail, the remaining inner expression is at most \(C(\delta_q^{-2}+\delta_{q\pm p}^{-2})\), ignoring an absent slot. In the two-cubic term the two vertices pay for the larger squared radius. The region \(\rho_q\le C_1\delta_p\) costs \(O(\delta_p^2)\) by the four-dimensional count, both here and in the zero comparison. Outside, move a to zero first, then p to zero on the continuous symbols. For sufficiently large \(C_1\) the internal radii stay comparable with \(\rho_q\). One change of argument costs at most \(C\rho_q^{-3}\) per unit, an integrable majorant. This proves (11) with the additive stencil just specified. No external transverse projection is differentiated.

The normalized grid count \(\langle {\bf1}_{\delta_p\le u}\rangle\le C u^4\) for \(u\ge d\) will be used repeatedly. In the third derivative, all terms with three marks on one G sum to a single contraction with (10). Their absolute average is bounded by
\[
      C\langle \delta_p^{-5}\delta_p\rangle\le C L_b.
\]
For the other terms let m and \(h_*\) be the smallest and largest floored radii in (9). The bound is \(Cm^{-4}h_*^{-3}\). At comparable radii the undifferentiated inverse degree after the two cubic factors is at most four. Angular derivatives add at most one each. Otherwise only one slot can be small, by the triangle inequality in a three-slot row. A small G starts with two inverse powers, the remaining factors with at most two at scale \(h_*\). It can absorb at most two marks. A small F starts with one inverse power and can absorb all three, the others starting with at most three. Each angular derivative on a cubic loses at most one factor of \(h_*\). This proves the bound in both cases. Sum over ordered pairs of distinct slots after dropping the ordering restriction. Independence and \(\langle\delta^{-3}\rangle\le C\) give the same \(C L_b\) bound on the normalized average. Thus \(\|\nabla^3\beta_{\rm add}(a)\|\le C L_b\).

For any real unit collinear c take \(u=c_*d\). R387 (1) and (5) give the common infinite-volume coefficient within \(C d^3 L_b\) at each of \(0,\pm uc\). The centered second difference divided by \(u^2\) therefore costs \(C d L_b\), and the third derivative remainder after division costs \(C u L_b\). This proves (8) on collinear tuples. At zero the color blocks of the Hessian are scalar by simultaneous rotations, so this also proves (8) as a matrix estimate. It bounds precisely the second derivative of the *extensive* full coefficient on constant waves \(c/\sqrt W,\bar c/\sqrt W\).

### 4. Restrict high contractions before changing the marks

Keep the external test constant and evaluate at zero. In (1) drop internal covariance slots below the cutoff, leaving **all** chart inverse slots. Constant differentiation at zero preserves each frequency. Thus on retained slots every marked covariance agrees with the corresponding full derivative. Write \(\mathfrak M_H\) for (10) with only the retained internal covariances. Uniformly in the open momentum p,
\[
   \|\mathfrak M_H(p)-\mathfrak M_0(p)\|\le C r^2,\qquad
   \|\mathfrak M_H(p)\|\le C\rho_p\quad(\rho_\infty(p)\ge r).          \tag{12}
\]
Indeed the removed inner sum is confined to a ball of radius \(2r\) in one of the two q arguments. The inverse-square majorant from §3 costs \(O(r^2)\) even on a translated ball. Inside a fixed enlargement of the singularity this follows from the count, and outside it follows from the volume times \(O(r^{-2})\). Use (11) for the second bound.

As in R360 (6), all terms with **both** marks on one G contract against the same open matrix. Removing the low slots costs
\[
 C\left\langle{\bf1}_{\rho_p\le 2r}\delta_p^{-4}\delta_p\right\rangle
       +C r^2\langle\delta_p^{-4}\rangle
      \le C(r+r^2 L_b).
\]
All other two-mark terms cost \(Cm^{-3}h_*^{-3}\) pointwise by the argument of §3. A covariance can then carry at most one mark and an F at most two. The deletion requires \(m\le2r\). Pair independence and \(\langle{\bf1}_{\delta_p\le 2r}\delta_p^{-3}\rangle\le Cr\) give total cost \(O(r)\). In particular
\[
 |(W\beta_H)''(0)[c/\sqrt W,\bar c/\sqrt W]|
                 \le C(d L_b+r+r^2 L_b).                           \tag{13}
\]
This treatment uses the actual sharp cutoff, without differentiating its characteristic function.

### 5. Route the two external waves

Now take \(h,\bar h\) as in (2). Write G for the high covariance at zero and \(T_h=S^{(3)}[h]\). With the compression built into G,
\[
    G_h=-G T_hG,\qquad
    G_{h,\bar h}=G T_hG T_{\bar h}G+G T_{\bar h}G T_hG
                                     -G S^{(4)}[h,\bar h] G.        \tag{14}
\]
For j use the two traces in the second log determinant derivative,
\(\operatorname{Tr}(M^{-1} M_{uv})\) and
\(-\operatorname{Tr}(M^{-1} M_u M^{-1} M_v)\), where u,v here denote test directions. Each new differentiation either adds a local test to a smooth vertex or splits one inverse into two inverses with a local marked vertex between, by the same inverse rule. Every local derivative has bounded Fourier coefficients and bounded first momentum derivatives. Undifferentiated whole cubic vertices also satisfy the first-order zero from §3. In (14) a cubic with one external leg must be kept as the whole three-leg stencil.

In each differentiated term start with the two original loop indices p and q in (9). The graphs have two independent loops meeting at a vertex, or three edges between two vertices. Treat a split inverse as subdividing its original edge. The external frequencies enter at the two marked vertices. Route k between them on one simple path, using the empty path if they coincide. This solves the momentum constraints by adding \(0,k\) or \(-k\) on each segment of the original edges in a fixed orientation. Subtracting the chosen flow recovers the ordinary zero-external-momentum constraints, hence the same two uniform loop indices with no extra sums or multiplicity. The two normalized external waves cost \(W^{-1}\) in total, canceling the W of the extensive coefficient. We retain the double average. Signs from an orientation choice do not change the radius. Reversing all momenta and conjugating the external tuple gives the conjugate contraction, since all original real-space matrices and stencils are real. The following estimates require no evenness in k for a fixed complex c.

**Both marks on one G.** Route the shift inside that G. Formula (14) is diagonal in its outside momentum p, so the other factors still sum to (12). The diagonal block is Hermitian with the usual reversal property, since mixed application of conjugate directions equals the sum of two real repeated derivatives. On retained p,
\[
    W\|G_{h,\bar h}(p)\|\le C\rho_p^{-4}.
\]
In a split term the shifted momentum \(p\pm k\) must itself be retained. If it is absent the term is zero. Otherwise the two radii are within a factor three since both are at least r and \(\rho_k\le2r\). A cubic on that split, after removing the normalized wave factor, costs \(C(\rho_p+\rho_{p\pm k}+\rho_k)\). The last term of (14) has only two unshifted inverses and a bounded local vertex after normalization. For \(\rho_p\le C_0r\), (12) now gives total \(O(r)\), including the constant test for comparison.

For \(\rho_p>C_0r\), with \(C_0\) a sufficiently large absolute constant, all the shifted arguments stay above the cutoff along the straight segment from k to zero in principal angle coordinates. Indeed \(\rho_{\theta k}\le\rho_k\) for \(0\le\theta\le1\) and \(\rho_\infty\ge\rho/2\). Interpolate the individual matrix symbols only. A momentum derivative of the ordinary transverse multiplier \(G(q)\) away from the cutoff costs \(C\rho_q^{-3}\) by the derivative of the projection onto \((1-e^{\mathrm i q_i})_i^\perp\) and of the scalar inverse. A derivative of a cubic costs a bounded constant. Thus the change from the constant test in \(W G_{h,\bar h}(p)\) costs \(C r\rho_p^{-5}\). Against (12) this costs \(O(r L_b)\) in the average.

**All other placements.** Index the original slots by i, with original momentum \(q_i\) equal up to sign to \(p,q\) or \(p\pm q\). Put
\[
     R_i=\max(r,\rho_{q_i}),\qquad
     D_i=\min_{\sigma=-1,0,1}\delta_{q_i+\sigma k}.
\]
All retained shifted G segments in a slot have radii comparable to \(R_i\), including those whose *original* frequency was below the cutoff. In fact \(\rho_{q_i}\le\rho_{q_i+\sigma k}+2r\), and a retained segment has radius at least r. Hence a G slot with zero or one inverse derivative costs \(C R_i^{-2}\) or \(C R_i^{-3}\) respectively by (14). A chart inverse slot carrying j inverse derivatives costs \(C D_i^{-1-j}\), since it has at most \(1+j\) segments. This includes an exact zero-frequency segment where the true constant inverse is merely bounded. The floor d is essential here. No cutoff of order r is imposed on a gauge inverse.

In the first three rows of (9) the total inverse degree is at most six, and each slot has degree at most three. Since \(D_i\le R_i\), their product is bounded by C times the inverse cubes of the two smallest \(D_i\)'s. Radii are absolutely bounded. In the last row use \(R_i\) initially. The two largest are comparable by the triangle inequality. Each unmarked cubic costs \(C\max_i R_i\). Each derivative on an original cubic can lose at most one such power. The total inverse degree after these gains is at most six. With a separated smallest slot, that slot carries at most degree three. Consequently this row costs at most
\(C(\min_i R_i)^{-3}(\max_i R_i)^{-3}\), again bounded by the product of the inverse cubes of the two smallest \(D_i\)'s.

If any \(\rho_{q_i}\le C_0 r\), the smallest \(D_i\) is at most \(C_0r\). The absolute near-region contribution, shifted or unshifted, is bounded by
\[
    C\sum_{i\ne j}
       \left\langle{\bf1}_{D_i\le C_0r}D_i^{-3}D_j^{-3}
                                                        \right\rangle_{p,q}
                  \le C' r .                                      \tag{15}
\]
Indeed every pair of distinct original momenta is independent uniform. A minimum over three translates costs at most the sum of their inverse powers, also with the indicated truncation by choosing the minimizing translate. Translation by k preserves the grid. In particular this covers \(p\pm q\pm k=0\), coincident singularities and changes in which retained segments are present.

On the remaining region every segment can be interpolated as above on comparable smooth radii. A first derivative of any shifted F costs \(C\rho^{-2}\) by the explicit zero-background longitudinal inverse and ordinary transverse projection in (3). The derivative on a G costs \(C\rho^{-3}\) and the derivative on a local factor costs a bounded constant. These rules include derivatives on the translation phases. A differentiated whole cubic loses at most one of its radius powers. Thus a momentum derivative of these products costs \(C m^{-4}h_*^{-3}\), with m and \(h_*\) the original minimum and maximum as in §3. This is one more inverse smallest radius than the two-mark estimate at comparable shifted radii. Its average is \(O(L_b)\). Interpolating over angle distance \(O(r)\) proves an \(O(rL_b)\) change. Equations (13)–(15) give (2).

### 6. Size and limits of the conclusion

For \(b\asymp t^\alpha\) and \(r=t^{-\eta}\), \(0<\eta<\alpha\), the bound on the scaled Hessian contribution divided by \(d^2\) is \(O(t^{2\alpha-2-\eta} L_b)\). In particular the ratio vanishes even for \(1<\alpha<1+\eta/2\). Equivalently one may use \(\lambda=t^{-1/2}\), \(d\asymp\lambda^{2.0005}\) and \(r=\lambda^{0.01}\). The ratio there is \(O(\lambda^{0.009}L_b)\) for every external \(\rho_\infty<r\), hence also for \(\rho_\infty<\lambda^{1.001}\). These are comparisons of an identified coefficient with the lowest ordinary nonzero squared radius.

**Open.** A separate bound must retain the one-loop term and handle its cutoff dependence. There is no control here of the remainder in (4) uniformly in a growing b, of general nonzero low backgrounds or of pressure outside the chart. No conclusion about the continuum mass gap follows from (2) alone.

**Checks.** Independent paper readers checked the angular divergence in (7) before collinear restriction, the change of angular columns, the three marked multiplicities in (10), and the shifted inverse denominators in (14)–(15) including exact collisions. These checks assume the stated finite-grid estimates of R360 and R387.
