# YM-R387 | The first bulk coefficient on flat and nearly flat angular tuples

## Result

Use the four-dimensional periodic fundamental \(SU(2)\) Wilson conventions of YM-R360, with \(b\le N_i\le 2b,\ W=\prod_i N_i\), unit quaternions and face price \(1-\operatorname{Re}U_p\). Let \(\mathscr V\) be the ordinary mean-zero co-closed slice of imaginary quaternion link arrays. Use the chart
\[
            U_{x,i}=g_x e^{v_{x,i}}e^{a_i}g_{x+i}^{-1},\qquad
                        g_0=1,\qquad v\in\mathscr V .
\]
Write \(S_a(v)\) for the action and \(J(a,v)\) for the absolute volume density, with counting metrics on link arrays and length element \(\sqrt W\,|da|\) on the four angular coordinates. Allow
\[
      \mathcal A=\left\{a:\ \max_i N_i|a_i|<0.55\pi,\quad
                         b\,{\rm dist}(a,\mathcal C)<\kappa\right\},
\]
where \(\mathcal C\) is the set of collinear tuples and \(\kappa>0\) is sufficiently small as in YM-R326. With \(Q_a=S_a''(0)\) on \(\mathscr V\), \(G_a=Q_a^{-1}\), and \(C_3,S_4,J_2\) the homogeneous Taylor terms of \(S_a\) in degrees three and four and of \(\log J\) in degree two, including factorials, use
\[
           \beta_N(a)=\frac1W\mathbb E_{G_a}
                               \big[\tfrac12 C_3^2-S_4+J_2\big] .
\]
This equals the contraction convention in YM-R360 (4) by translation invariance and exclusion of the constant covariance. Let \(\beta\) denote the same zero-background continuous coefficient as in that note.

We propose that uniformly on \(\mathcal A\), for \(b\) sufficiently large,
\[
 \boxed{\displaystyle
            |\beta_N(a)-\beta|
               \le C\big(b^{-3}\log(2b)+{\rm dist}(a,\mathcal C)^2\big).}
                                                                    \tag{1}
\]
In particular on a flat tuple the \(O(|a|^2)\) allowance in YM-R360 can be replaced by the grid error. In terms of \(z=t S_a(0)\), \(e_a=(W/t)(\beta_N(a)-\beta)\),
\[
             |e_a|\le C\left(\frac{b\log(2b)}{t}
                                  +\frac{b^2}{t^{3/2}}\sqrt z\right).
                                                                    \tag{2}
\]
For \(b\le C_0 t^{5/8}\) this tends to zero uniformly at bounded \(z\). The same is true in the weighted integral sense specified in Section 7, permitting the exponential \(e^{e_a}\) in that comparison.

## Labels

**conjectured**. Paper calculation conditional on the chart and Fourier identities of YM-R326, YM-R327, YM-R340 and YM-R360, including its uniform second derivative bound and the integrated marked-matrix cancellation. A local change of transverse coordinates is used at a flat tuple. The calculation never assumes that a nonflat action Hessian is a scalar twist. The pressure error beyond the first coefficient remains separate. No measurements or formal replay.

## Evidence

### 1. Deform the ordinary slice at a flat tuple

Use angles \(p_i=2\pi j_i/N_i\), \(z_i(p)=1-e^{\mathrm i p_i}\), and \(\rho_p=|z(p)|\). In this proof \(z_i(p)\) is distinct from the nonnegative scalar \(z\) of (2). Fix a flat tuple \(a_i=c_i n\) with a unit imaginary quaternion \(n\), allowing all \(c_i=0\). In the next three sections use a variable angular tuple \(a'\) in a neighborhood of \(a\), evaluated at \(a\) when estimating. For \(0\le s\le1\), on every nonzero ordinary frequency put
\[
     B_{s,i}=I-e^{\mathrm i p_i}{\rm Ad}(e^{s a'_i}),\qquad
     R_s=\left.(I-B_s(B_s^* B_s)^{-1} B_s^*)\right|_{\ker z^*}.
\]
Here \(z\) in a matrix expression is the column of \(z_i(p)\) times the color identity. The map \(R_s\) acts on the ordinary transverse coordinates, omitting \(p=0\). At \(s=0\) it is the inclusion, and at \(s=1\) its range is the covariant transverse complement on the nonzero modes. Introduce the local charts
\[
                 U_{x,i}=g_x e^{v_{x,i}} e^{a'_i} g_{x+i}^{-1},
                  \qquad v=R_s(a')y,\quad y\in\mathscr V .
\]
The angular derivative of \(R_s(a')\) is included in the full Jacobian. The family is covariant under constant conjugation. All the maps preserve real arrays by the conjugation relation between opposite frequencies.

Here are the bounds needed below. Write \(\alpha=1.1\pi/4<1\). For \(z_i\ne0\), \(2|a'_i|\le\alpha |z_i|\) in the cap. Hence \(\|B_s u\|\ge(1-s\alpha)\rho_p |u|\) on each nonzero mode. Also \(\|B_s\|\le C\rho_p\), since \(\rho_p\ge c/b\). The map \(B_s^*B_1\) is uniformly invertible after division by \(\rho_p^2\). In fact on each component with \(z_i\ne0\) the difference \(B_{1,i}-B_{s,i}\) has norm at most \((1-s)\alpha |z_i|\). Restricted to these components,
\[
   \operatorname{Re}\langle B_s u,B_1 u\rangle
                   \ge(1-s\alpha)(1-\alpha)\rho_p^2 |u|^2.
\]
The components with \(z_i=0\) add nonnegative real part. Indeed in each such component the two rotations have the same axis and relative powers \(s,1\). For an eigenangle \(\theta\) of \({\rm Ad}(e^{a_i'})\), the real part of \((1-e^{-\mathrm i s\theta})(1-e^{\mathrm i\theta})\) is \(4\sin(s\theta/2)\sin(\theta/2)\cos((1-s)\theta/2)\ge0\) for large \(b\). The same lower bound for \(B_s^*z\) follows directly on the nonzero components by pairing with \(z\). These estimates imply that \(R_s\) maps \(\ker z^*\) isomorphically to \(\ker B_s^*\) with bounded inverse. Indeed projection onto \(\ker z^*\) along the range of \(B_s\) is \(I-B_s(z^*B_s)^{-1}z^*\), of bounded norm, and is a left inverse on \(R_s(\ker z^*)\).

The map \((\xi,w)\mapsto B_1\xi+R_s w\) therefore has inverse bounds \(C/\rho_p,C\) for the two outputs. Apply \(B_s^*\) first to solve for \(\xi\), then use the left inverse for \(w\). At the flat tuple the full action Hessian on right-trivialized link variables at this mode, in a complex adjoint color of charge \(\sigma=0,\pm1\), is
\[
                         |B_1|^2 I-B_1 B_1^* ,
       \qquad B_{1,i}=1-e^{\mathrm i(p_i+2\sigma c_i)}
\]
in that color. The action is stationary and the formula is the squared linearized curl, as in YM-R360 Section 2. Thus the \(y\)-Hessian \(Q_s\) on its fixed ordinary coordinates is uniformly comparable to \(\rho_p^2 I\), because projection of \(R_s w\) onto \(\ker B_1^*\) is bounded below in norm by a constant times \(|w|\). This follows by using the preceding inverse on \(R_s w\) minus its component in \({\rm ran}\,B_1\).

For angular derivatives \(\partial\) in any unit tuple direction at \(a\) we use
\[
 \begin{aligned}
       \|\partial R_s\|&\le C/\rho_p,\qquad
       \|\dot R_s\|\le C |a|/\rho_p,\qquad
                         \|\partial\dot R_s\|\le C/\rho_p,\\
       \|G_s\|&\le C/\rho_p^2,\qquad
                         \|\partial G_s\|\le C/\rho_p^3 ,
                                \qquad G_s=Q_s^{-1}.               \tag{3}
 \end{aligned}
\]
A dot is differentiation in \(s\). The first line follows by differentiating the projection formula, since \(B_s/\rho_p\) has bounded inverse on its image, \(\partial B_s=O(1)\), \(\dot B_s=O(|a|)\), and \(|a|\le C\rho_p\). The mixed estimate also uses \(\partial\dot B_s=O(1)\). The vertex inverse \(K_s=(B_s^*B_1)^{-1}B_s^*\) has norm \(C/\rho_p\) and derivative \(C/\rho_p^2\) by the same calculation. For the second line, the full ambient action Hessian at a constant field costs \(C\rho_p^2\) and its angular derivative \(C\rho_p\) here. Indeed the linearized face is \(O(\rho_p+|a|)\) on a Fourier input, vanishes at the joint origin, and has bounded angular derivative. The constant face deviation is \(O(|a|^2)\) with derivative \(O(|a|)\). Apply the product rule to the face price, then to the two \(R_s\) columns as in YM-R326 (4). This proves \(\partial Q_s=O(\rho_p)\) and (3). In particular for each fixed box the Hessian stays positive on a common neighborhood of the flat tuple for \(s\in[0,1]\). We need no uniform lower bound on the radius of that neighborhood.

### 2. An angular divergence identity for the first coefficient

Let \(J_s(a',y)\) be the full absolute Jacobian of the moving chart, omitting common constant normalization factors, and put
\[
       D_s(a')=J_s(a',0)/\sqrt{\det Q_s(a')}.
\]
Let \(\beta_s(a')\) be its first coefficient computed by the same homogeneous terms and inverse \(G_s\) on \(y\) as in the statement. In particular \(\beta_0(a)=\beta_N(a)\). We first prove the local identity
\[
       W\dot\beta_s(a)=
          \left.\frac1{D_s}\operatorname{div}_{a'}
                   \big(D_s\,\mathbb E_{G_s} h_2\big)\right|_{a'=a}.
                                                                    \tag{4}
\]
Here \(h_2\) is the degree-two angular component of the coordinate velocity defined next. Angular divergence uses the twelve ordinary real coordinates. Their common metric factor \(W^6\) in volume is constant.

At fixed \((g,a',y)\) differentiate the output field in \(s\). After removing endpoint frames, solve for its preimage under the chart differential, using initially a mean-zero site gauge velocity \(\xi\), an ordinary slice velocity \(w\), and an angular velocity \(h\). With \(\mathcal A_i={\rm Ad}(e^{a_i'})\) and \(L_v\) the right-trivialized exponential differential, this gives on each link \(e=(x,i)\)
\[
 \begin{aligned}
        L_{v_e}(\dot R_s y)_e
          ={}&\xi_x-{\rm Ad}(e^{v_e})\mathcal A_i\xi_{x+i}
                        +L_{v_e}(R_s w)_e\\
             &+{\rm Ad}(e^{v_e}) L_{a_i'}h_i
                              +L_{v_e}((\partial_{a'}R_s)[h]y)_e .
 \end{aligned}                                                       \tag{5}
\]
The same matrix computes the Jacobian up to a fixed factor. To check the gauge convention, subtract the value \(\xi_0\) at the pinned site from the site input. Its lost action is simultaneous conjugation and is restored by adding \([\xi_0,a']\) to the angular input and \([\xi_0,y]\) to the slice input. This follows by differentiating the simultaneous equivariance of \(R_s\), including the final column of (5). The change is a triangular shear after the fixed mean-zero to pinned site isomorphism. Hence \(J_s\) on the slice is translation invariant in \(y\), as is the action, and their linear Taylor terms there vanish. By Section 1 the derivative is invertible at zero, with the constant mode given by \(L_{a_i'}\). Use a sufficiently small translation-invariant counting ball in \(y\) so that the local inverses and measures are smooth on its closure, at fixed lattice. All gauge variables can be retained in the compact pinned group.

For details of (4), consider the pulled-back density of the Wilson weight at an auxiliary large parameter \(T\), namely \(J_s e^{-T S_{a'}(R_s y)}\) times the gauge measure. Differentiation in \(s\) equals the divergence of this density times the preimage of the output velocity in **pinned** coordinates. This is a local change-of-variables identity. In ordinary coordinates for any nonsingular map \(F_s\), the first-order change is precomposition by the identity plus the displacement \(ds\,(dF_s)^{-1}\dot F_s\). Differentiating the density and determinant of this precomposition gives the divergence with a plus sign. Coordinate volume factors give the identical formula with the respective volume densities. No comparison of the global images is required.

Integrate in the pinned group and the fixed ball in \(y\). The group divergence integrates to zero and the ball boundary is exponentially negligible relative to \(e^{-T S_{a'}(0)}\), by uniform positive quadratic growth in that small ball for the fixed lattice. In the angular divergence, the pinned correction \([\xi_0,a']\) has zero integral. Indeed the solution in (5) is translation equivariant, and its site velocity has zero mean for every \(y\). Its weighted integral at any one site is therefore zero by the translation invariance of the ball and density. This also holds near \(a\) before angular differentiation. More precisely, after the fixed identification of site coordinates the shear has determinant one, and at **each** neighboring \(a'\) and each \(s\),
\[
 \int J_s e^{-T S_{a'}(R_s y)}\xi_0\,dg\,dy
    = W^{-1}\int J_s e^{-T S_{a'}(R_s y)}\sum_x \xi_x\,dg\,dy=0 .
\]
Translation acts on the slice integration variable. The site velocity in the body frame is independent of the pinned group variable. The equality holds before taking any of the indicated parameter derivatives. The domains are fixed locally and a finite number of derivatives in the boundary term only introduces a fixed polynomial in \(T\) multiplying the exponentially small bound, since at fixed lattice the boundary is compact and the action difference stays strictly positive. Hence we may use \(h\) from (5) inside the integrated angular flux.

At order zero the velocity vanishes, and at degree one the angular component is zero since the left side of (5) has no constant frequency at that degree. Let \(h_2\) be the homogeneous degree-two term. The integral and its angular flux, after removing the common factor \(e^{-T S_{a'}(0)}(2\pi/T)^{\dim\mathscr V/2}\) and fixed group and metric constants, have expansions
\[
           D_s(1+T^{-1} W\beta_s+O_N(T^{-2})),\qquad
           D_s(T^{-1}\mathbb E_{G_s} h_2+O_N(T^{-2})).
\]
They can be differentiated in \(s,a'\) at fixed lattice. To justify the coefficient rule, first subtract the constant action in the exponent, scale \(y=T^{-1/2}Y\), and use Taylor expansion on \(|Y|\le T^{1/16}\). All jets are smooth with bounded derivatives for the fixed lattice and parameter neighborhood. Expanding through order three in \(T^{-1/2}\) gives a remainder bounded by \(C_N T^{-2}\) times a fixed polynomial in \(|Y|\) times a Gaussian with slightly reduced positive precision. The same applies after one parameter derivative, since the subtracted action and its parameter derivatives start in degree two in \(y\). Outside that region quadratic growth dominates every polynomial factor from differentiation, and odd terms integrate to zero. The order-two coefficient of the density is \(\tfrac12 C_3^2-S_4+J_2\) in these moving coordinates. Finally the angular derivative of the removed exponential contributes zero at \(a'=a\), since the constant field there is flat and \(\partial S_{a'}(0)=0\). The leading comparison gives \(\dot D_s(a)=0\). The first coefficient gives (4). These expansions serve only to extract an exact identity at **each fixed box**, before any uniform estimates.

### 3. Bound the angular flux and freeze the moving columns

Denote the spatial average by an overbar. The degree-one equation of (5) is
\[
             \dot R_s y=B_1\xi_1+R_s w_1,\qquad
                             \xi_1=K_s\dot R_s y
\]
in Fourier notation. Comparing homogeneous degree two in (5) and taking the constant output gives
\[
       L_{a_i'}(h_2)_i
          =\tfrac12\overline{[v_{x,i},\,(\xi_1)_x+
                                          \mathcal A_i(\xi_1)_{x+i}]} .
                                                                    \tag{6}
\]
Indeed \(L_v=I+\tfrac12{\rm ad}(v)+O(|v|^2)\). The difference between the two terms from \(L_v\) gives one half of the bracket with \(B_1\xi_1\), and expanding the gauge column adds the bracket with \(\mathcal A_i(\xi_1)_{x+i}\). No term involving a varying angular column occurs at this order because \(h_1=0\).

Write \(L_b=\log(2b)\). At \(a'=a\) we have
\[
      |\mathbb E_{G_s} h_2|\le C|a| L_b,\qquad
             \|\partial_{a'}\mathbb E_{G_s} h_2\|\le C L_b .        \tag{7}
\]
For the first estimate (6) is a normalized sum of same-site covariance pairings, allowing one fixed shift. The multiplier from \(y\) to \(\xi_1\) costs \(C|a|\rho_p^{-2}\), the one to \(v\) is bounded, and the covariance costs \(C\rho_p^{-2}\). Use \(W^{-1}\sum_{p\ne0}\rho_p^{-4}\le C L_b\). An angular derivative on the \(\xi_1\) multiplier gives at most \(C\rho_p^{-2}\) by (3). A derivative on \(v\) or \(G_s\) costs one more inverse power of \(\rho_p\), paid by \(|a|\le C\rho_p\) in the undifferentiated multiplier. The remaining angular factors have bounded first derivatives. This proves (7).

We also need
\[
                        \|\partial_{a'}\log D_s(a)\|\le C b L_b . \tag{8}
\]
The scalar \(D_s\) is invariant under constant color rotations. At a collinear tuple, every angular derivative perpendicular to \(n\) therefore vanishes by the stabilizer. At the all-zero tuple all first derivatives vanish. In the parallel directions the restriction of \(D_s\) to flat tuples is independent of \(s\), by Section 2 or the quotient of the transverse column determinants. For \(s=0\) its log is, up to fixed constants,
\[
      \sum_i\log\det L_{a_i}
         -\sum_{p\ne0}\sum_{\sigma=0,\pm1}\log\rho_{p+2\sigma c}^2,
                   \qquad c=(c_1,\ldots,c_4).
\]
This is the ordinary constant-field identity of YM-R326 obtained by separating the gauge direction at every nonzero mode. At zero the product of the four angular column determinants remains. For a shifted nonzero ordinary grid point we have
\[
              c_1'\rho_p\le \rho_{p+2\sigma c}\le C_1'\rho_p,       \tag{9}
\]
by \(|2c_i|\le\alpha|z_i(p)|\) on nonzero components and the upper bound \(C/b\) for all shifts. In particular the derivative of the logarithm costs at most \(C/\rho_p\) at these points.

Here is a quadrature bound for the cancellation needed in (8). Write \(\varepsilon=1/b\). On the angle torus \(f=\partial_i\log\rho^2\) has integral zero, by periodic integration away from its singularity and a vanishing boundary integral. Its derivatives of orders \(j\le3\) cost \(C\rho^{-1-j}\). Cut it off smoothly to zero through radius \(C_2\varepsilon\) and one from \(2C_2\varepsilon\), using for example \(C_2=16\) to remove the shifted ordinary zero for all charges. Indeed \(|2c_i|<1.1\pi/N_i\), possibly past the half-spacing, with Euclidean displacement at most \(2.2\pi/b\). The integral loss is \(O(\varepsilon^3)\), and by (9) restoring the finitely many removed **nonzero ordinary** grid points in the normalized average costs \(O(\varepsilon^3)\). For clarity, the centered-cell estimate of YM-R360 (14) works on every translate of a rectangular grid in dimension four or eight. For a periodic \(C^3\) function \(H\) and cell widths \(\Delta_i\le C\varepsilon\), the average over a cell centered at \(x\) is \(H(x)+\sum_i\Delta_i^2\partial_{ii}H(x)/24\) up to \(C\varepsilon^3\sup_{\rm cell}|D^3H|\), by Taylor expansion and reflection of each coordinate. In the second-order term replace the center evaluation by the cell average of the derivative, with the same size of error by the mean value theorem. Summing cancels the second-order terms by periodicity. This applies to the full smooth integrand including cutoffs. For slots \(p,k,p+k\) or \(p-k\) the cell oscillation of each radius is \(O(\varepsilon)\), so the floored radii on a cell differ by bounded factors. For any independent pair among the three slots the map of the two index variables has determinant of absolute value one and preserves the counting measure on the product grid, with both translations carried along. No regularity at a deleted argument is used. Each rectangular cell has the same fixed widths as before, and the integral of each second derivative on the torus is zero. Its order-three error is at most \(C\varepsilon^3\) times the averaged cell supremum of the third derivatives, here \(O(L_b)\). This follows by the four-dimensional count with the radius floored at \(\varepsilon\). Multiplying the normalized bound by \(W\) proves (8). In particular no inverse distance to the shifted ordinary zero enters it.

Equations (4), (7), (8) now imply
\[
                        |\beta_1(a)-\beta_0(a)|\le C W^{-1} L_b^2 .
                                                                    \tag{10}
\]
We still need to freeze the dependence of the endpoint slice on the angular coordinates. Denote by \(\beta_{\rm f}(a)\) the endpoint Gaussian coefficient computed with the same action on \(v\in\ker B_1^*\) at each nonzero momentum, and with the following determinant convention. In (5) retain \(R_1\) fixed on the slice, omit only \(L_v((\partial_{a'}R_1)[h]y)\) in the angular columns, and use the **mean-zero** gauge columns. This defines a matrix at the one tuple \(a\). No pinned derivative away from it is needed for this frozen expression. One may change \(y\) linearly to orthonormal coordinates on \({\rm ran}\,R_1\). Its constant determinant cancels from the log Jacobian change and the Gaussian covariance transforms accordingly.

Only the quadratic log Jacobian term changes. Write the moving matrix as the frozen matrix plus its extra angular columns. Multiply on the left by the frozen inverse. The determinant ratio is the determinant of a twelve-dimensional identity plus the angular component of the inverse applied to those extra columns. Indeed all nonangular columns after multiplication are identity columns. For a column indexed by a unit angular test \(h'\), the extra vector is \(L_v(\partial R_1)[h']y\). Its preimage has zero angular term at degree one. At degree two its angular component is given by (6) with \(\dot R_s y\) replaced by \((\partial R_1)[h']y\) and \(s=1\), since the same first-order equation obtains and the moving column on the right of (5) was unused through degree two. Taking the trace thus gives the whole change in the quadratic log determinant. The multiplier to \(\xi_1\) now costs \(C\rho_p^{-2}\) by (3), giving \(O(L_b)\) for the expected trace by the same inverse-fourth sum. The matrix can be taken in raw angular coordinates for both the input and output, because the volume metric rescales them in the same way. Hence
\[
                      |\beta_{\rm f}(a)-\beta_1(a)|\le C W^{-1}L_b .
                                                                    \tag{11}
\]
In particular a formula with the frozen columns directly at the start would miss a term in the divergence comparison.

### 4. The frozen contractions as translated Fourier grids

Use a complex orthonormal color basis for the adjoint action about \(n\) with weights \(\sigma=0,\pm1\), choosing the two nonreal basis vectors conjugate. For an ordinary frequency \(p\) in charge \(\sigma\), write
\[
                              \widetilde p=p+2\sigma c .
\]
The ordinary label always determines whether the slot is an omitted zero. At every nonzero ordinary frequency the frozen covariance in ambient link components is
\(P(\widetilde p)/\rho_{\widetilde p}^2\)
in this color, where \(P=I-zz^*/\rho^2\) acts on the four directions. At ordinary zero the covariance is exactly zero for all charges.

The homogeneous contraction formula in YM-R360 (4) applies to the frozen coefficient. Indeed the action has no linear term, and the frozen determinant ratio is translation invariant on its mean-zero slice. The contractions internal to a single cubic in a cubic pair would force the remaining ordinary line to frequency zero and hence vanish. For clarity, with full ambient derivatives of the action and the degree-two matrix \(J_2^{\rm f}\) of the frozen log determinant, the formula before division by \(W\) is
\[
      J_2^{\rm f}:G-\tfrac18 S^{(4)}:G^{\otimes2}
                 +\tfrac1{12}(S^{(3)}\otimes S^{(3)}):G^{\otimes3},
                                                                    \tag{12}
\]
where each of the three lines in the last term crosses between the vertices. Here \(G\) is the frozen covariance. The coefficient \(1/12\) counts the six cross pairings with the cubic Taylor factors and the extra \(1/2\).

In every summand on ordinary nonzero slots, the symbols in YM-R360 (5) at zero background apply exactly at the translated arguments for the corresponding charges. We check the two sources.

* For the action, on the periodic lift multiply the site frame at \(x\) by \(H_x=\prod_i e^{x_i a_i}\). Commutativity gives \(H_{x+i}=H_x e^{a_i}\), so each link becomes \(e^{{\rm Ad}(H_x)v_{x,i}}\). This is a local identity for each lifted face. No periodic gauge transformation by \(H\) is assumed. Each charged wave picks up its shift \(2\sigma c\), including at vertices beyond a seam. In any multilinear face coefficient the sum of the incoming color charges is zero by invariance under constant rotations about \(n\). Thus the total shift at the face origin is zero, and the finite translation phases are just those of the zero-background vertex at the shifted momenta. The lifted phases are valid because the original waves are periodic.
* For the frozen determinant, the inverse at zero in charge \(\sigma\) returns the vertex \(z(\widetilde p)^*/\rho_{\widetilde p}^2\) and the link component \(P(\widetilde p)\) on an ordinary nonzero slot. In differentiating the row, the shifted vertex \(\mathcal A_i\xi_{x+i}\) carries phase \(e^{\mathrm i\widetilde p_i}\). The local derivatives of \(L_v\) and \({\rm Ad}(e^v)\) are precisely those at identity. At each multiplication the output charge is the sum of input charges, so loop frequencies shift consistently. At ordinary zero the only inverse columns are the angular \(L_{a_i}^{-1}\), and the factors \(L_{a_i}\) in the angular inputs cancel them. These constant contributions are bounded and are treated separately.

In particular, let \(k,p\) denote the two independent ordinary momenta of a contraction. Its arguments have the forms \(k,p,k\pm p\) up to reversal, with the third absent in some cases. The corresponding shifts are additive with the same signs, by charge conservation. An inadmissible charge sum contributes zero. The schematic symbol types including the coefficient tensors are the ones in YM-R360 (5),
\[
       G(k)F(p),\qquad G(k)F(p)F'(p+k),\qquad G(k)G(p),\qquad
           V\widetilde V\,G(k)G(p)G(-p-k),                          \tag{13}
\]
where the shifted arguments and charges are suppressed, \(F,F'\) are at most order-minus-one symbols and \(V,\widetilde V\) are the collected cubic vertices. The normalization after division by \(W\) is the uniform double grid average for each term. The color sum here is the decomposition of the real contraction in a unitary basis. A line with label \((p,\sigma)\) has opposite endpoint \((-p,-\sigma)\). No extra factor of two accompanies a charged pair.

We may omit all summands with **any** ordinary slot zero at cost \(O(W^{-1})\) in \(\beta_{\rm f}\). A zero covariance already kills a term. For a zero \(F\) the corresponding bounded constant-array multiplier replaces the usual singular symbol. The other factors then cost at most \(C\rho_k^{-3}\) at \(k\ne0\), by (9). Their normalized sum is bounded, and fixing one ordinary slot at zero costs \(1/W\). This includes the single-row term and the two-row trace. In particular an ordinary dependent slot \(p+k=0\) or \(p-k=0\) fixes one index given the other, with the same \(1/W\) fraction. The constant-array inverse is bounded since \(L_{a_i}\) is uniformly invertible on the angular cap. We keep this omission convention through the translated quadrature.

### 5. Quadrature away from an isolated covariance

We claim
\[
                        |\beta_{\rm f}(a)-\beta|
                                             \le C b^{-3} L_b .     \tag{14}
\]
We adapt YM-R360 Sections 4–5, spelling out the effects of translated grids, charges and missing indices. The continuous comparison for each summand uses the zero-background symbol on the angle torus in the corresponding color basis. The independent translated variables are integrated with normalized Haar. Their sum over all colors and terms is precisely \(\beta\), since the charge basis is unitary and the independent angular integrations are translation invariant. The other arguments follow the same sums and differences by Section 4.

For the continuous and translated-grid summands of (13), use the cutoff weights of YM-R360 (15), now with the actual **shifted** radii \(r_i=\rho_{q_i}\) where \(q_i\) are the translated arguments. For each covariance slot \(i\) put
\[
          \chi_i=\prod_{j\ne i}\psi(r_i/r_j),\qquad
          \psi=1\text{ through }1/16,\qquad
          \psi=0\text{ from }1/8 ,
\]
with a smooth cutoff between zero and one. The nonzero regions for distinct marked slots are disjoint. No term with an ordinary zero argument remains in the grid sum, so all displayed radii there are positive. The continuous singular sets have zero measure. The residual in each summand \(H\) is \(H(1-\sum_{i:\,G}\chi_i)\).

Write \(m,h\) for the minimum and maximum of the shifted radii within a term. The residual derivatives through order three in the two angle variables cost
\[
                               C m^{-1-j}h^{-3},\qquad 0\le j\le3.
\]
These are bounds on the ordinary zero-background symbols at their translated arguments. To see them, a covariance costs \(C r^{-2}\), an inverse vertex or order-zero multiplier at most \(C r^{-1}\), and a derivative costs one additional inverse radius. Two collected cubic tensors contribute \(O(h^2)\) before differentiation since each vanishes at simultaneous zero, and their derivatives cost at most one inverse \(h\) each time relative to this bound. If all radii are comparable this yields \(C h^{-4-j}\). With an isolated smallest radius, either a covariance is cut out of the residual or the small factor is an \(F\), of order at most one. In a three-argument term the two largest radii are comparable by the triangle inequality. This proves the bound, including the transitions.

Use smooth cutoffs on all slots through radius \(C_2\varepsilon\) as in Section 3, removing every shifted ordinary zero. The continuous loss is at most \(C\varepsilon^3\). For each choice of a smallest and a distinct largest slot, bound by \(C{\bf1}_{r_i\le 2 C_2\varepsilon}r_i^{-1}r_j^{-3}\). Any two distinct argument slots in (13) are independent uniform variables on the continuous product torus, by the unimodular changes of indices. The grid has the same pairwise independence on the respective translated grids before any omissions, since the same integer transformations are bijective on the finite grids. On retained points (9) permits flooring every radius by \(\varepsilon\) at a constant cost. Each fixed-radius-\(C\varepsilon\) ball contains a bounded number of grid points, and the normalized floored inverse-cube sums are bounded. Hence the removed part of the retained grid costs \(O(\varepsilon^3)\) as well. These estimates may drop the omissions after bounding by nonnegative floored terms. The cutoff expression itself is zero at every omitted index.

After cutoff the third derivatives are bounded by sums of \(C d_i^{-4}d_j^{-3}\) for distinct slots, where \(d_i=\max(\varepsilon,r_i)\). The floored radii are comparable on every centered cell to those at its center, even for a sum or difference of two arguments. The averaged cell supremum is \(O(L_b)\) by the same pair argument. Apply the centered-cell estimate YM-R360 (14) on the translated product grid in eight dimensions. This proves the bound \(C\varepsilon^3 L_b\) for the residual comparison.

### 6. The isolated covariances and the charged marked form

The inner cutoff in Section 5 was used only on the residual sectors. In this section keep the isolation weights but **no** auxiliary inner cutoff at radius \(C_2\varepsilon\). For the remaining terms reindex each selected covariance as the external argument \(k\), keeping one independent inner argument \(p\) and the charge labels of both. The changes of variables are the same unimodular permutations and reversals as in the unshifted comparison. In particular the translated external grid for a fixed charge \(\sigma\) is always \(k+2\sigma c\), even if another label had been chosen as independent before the permutation. Write \(\ell=k+2\sigma c\) for the actual external angle and \(q\) for the actual independent inner angle. At fixed \(\ell\ne0\), remove the external propagator \(P(\ell)/\rho_\ell^2\). Each remaining weighted inner matrix \(M_*(\ell,q)\) is smooth in \(q\) and has
\[
              |\partial_{\ell,q}^j M_*|\le
                         C\max(\rho_\ell,\rho_q)^{-2-j},
                                      \qquad 0\le j\le3 .            \tag{15}
\]
Here and in the next estimates one may use individual terms and fixed color indices. The remaining radii are comparable and at least a fixed multiple of \(\rho_\ell\) on the support. At a singular inner argument with \(\ell\ne0\) the weighted term is identically zero in a neighborhood. The bound follows from the same collected cubic factors and inverse orders as in YM-R360 (17).

Take a retained external grid index \(k\ne0\), so \(\rho_\ell\ge c\varepsilon\). In applying the centered-cell rule to the inner variable, we may restore omitted ordinary-zero inner arguments as evaluations of this smooth weighted expression. If an inner ordinary argument is zero, its shifted radius is at most \(C\varepsilon\). On the support this forces \(\rho_\ell\le C'\varepsilon\). There are only a bounded number of outer indices that small and a bounded number of such missing inner indices at each outer one. The bound (15) times the outer propagator is at most \(C\varepsilon^{-4}\) there, so their total normalized cost is at most \(C W^{-2}\varepsilon^{-4}=O(\varepsilon^4)\). This step makes no assertion about a continuous inverse at the origin.

For fixed retained \(k\), the average cell supremum of the third inner derivatives is at most \(C/\rho_\ell\) by (15), shell summation and \(\rho_\ell\ge c\varepsilon\). Thus the inner quadrature costs \(C\varepsilon^3/\rho_\ell\). Reinsert the external covariance and sum the outer grid to get \(O(\varepsilon^3)\) by (9) and the inverse-cube bound. The inner integration has now removed every inner shift and grid dependence. In particular the colors of the inner slots can be summed in the **continuous** matrices before the last quadrature.

We give the identification at the last step since cancellation of a trace summed over all external colors would be insufficient for differently shifted outer grids. At fixed outer charge \(\sigma\), let \(\overline M_\sigma(\ell)\) be the sum of all the integrated weighted matrices, with the two external color slots evaluated on the conjugate unit vectors of this charge and before taking the Hermitian part. Write \({\rm Herm}\,A=(A+A^*)/2\). For a Hermitian propagator \(P\), \({\rm Re\,Tr}(PA)={\rm Re\,Tr}(P\,{\rm Herm}\,A)\) at each index separately. The needed identity is
\[
                              {\rm Herm}\,\overline M_\sigma(0)=0
                                     \qquad(\sigma=0,\pm1).         \tag{16}
\]
Indeed at \(\ell=0\) and nonzero inner angle every selected weight is one. Each external slot is summed once for each line in (12), so the multiplicities are one on \(J_2\), two on the quartic and three on the cubic pair. After the inner angles have been integrated, the internal color restrictions are exactly the vanishing and nonvanishing components of the zero-background tensors in a complex charge basis. Summing over the internal colors restores the open external color matrix of YM-R360 (6) at zero external frequency. It is its **matrix identity** in YM-R360 (10) that gives (16), by testing on the particular conjugate color pair. More explicitly, the Hermitian part may be taken before contraction with \(P(\ell)\), using real parts of traces. Frequency reversal would also reverse the charges. For this fixed-charge statement no such change of the external grid is used. At zero, the integrated open matrix in a real color basis is real by reversal in the inner variable. Its symmetric part vanishes by that identity. Equivalently each direction pair is a scalar color block by common color rotations, and the resulting real symmetric direction matrix vanishes. This proves the same cancellation for each outer charge. We have used the marked contraction only on the isolated sectors, with their weights assigned before reindexing.

By (15) and dominated convergence, \(\overline M_\sigma\) extends continuously to (16). Its derivatives of orders one, two and three away from zero are bounded by \(C,\ C\log(8/\rho_\ell),\ C/\rho_\ell\), respectively, by integrating (15). Thus \(\|{\rm Herm}\,\overline M_\sigma(\ell)\|\le C\rho_\ell\). No estimate on a constant anti-Hermitian component is needed. The real contraction with \(P(\ell)/\rho_\ell^2\) has derivatives through order three bounded by \(C\rho_\ell^{-1-j}\). Use the same cutoff and shifted-grid rule as for (8), centered at the singular angle zero and omitting the ordinary index \(k=0\). The loss is \(O(\varepsilon^3)\) in the integral and on the retained grid, and the quadrature costs \(O(\varepsilon^3 L_b)\). The ordinary zero index is never charged an inverse power of an arbitrarily small shift. This proves (14) together with Section 5 and the \(O(W^{-1})\) omission in Section 4. Combining with (10)–(11) proves (1) for flat \(a\), since \(W^{-1} L_b^2\le C b^{-3}L_b\).

### 7. Almost flat tuples and the angular integral

For any \(a\in\mathcal A\), choose a unit eigenvector \(n\) for the largest eigenvalue of the real color matrix \(\sum_i a_i a_i^T\). The nearest collinear tuple can be taken to be \(a_i^\parallel=(a_i\cdot n)n\). Indeed the residual squared norm is minimized by maximizing the sum of squared projections. The segment from \(a^\parallel\) to \(a\) lies in \(\mathcal A\), since each length is bounded by its endpoint length and the distance to \(\mathcal C\) is bounded by distance to \(a^\parallel\). At \(a^\parallel\), common color rotation symmetry makes the directional derivative of \(\beta_N\) along \(a-a^\parallel\) zero, including at the origin. The uniform bound on \(\beta_N''\) in YM-R360 (1) gives
\[
        |\beta_N(a)-\beta_N(a^\parallel)|
                                \le C\,{\rm dist}(a,\mathcal C)^2 .
\]
This proves (1).

If the eigenvalues are \(\lambda_1\ge\lambda_2\ge\lambda_3\ge0\), then
\[
 \begin{aligned}
 {\rm dist}(a,\mathcal C)^2&=\lambda_2+\lambda_3,\\
        \sum_{i<j}|a_i\times a_j|^2
        &=\lambda_1(\lambda_2+\lambda_3)+\lambda_2\lambda_3
                            \ge\tfrac12(\lambda_2+\lambda_3)^2 .
 \end{aligned}
\]
The equality follows by expanding half the difference of the squared trace and trace of the square. On the cap the sinc factors are bounded below, so the exact constant-plaquette formula
\(S_a(0)=2 W\sum_{i<j}|\operatorname{Im}(e^{a_i})\times
                                   \operatorname{Im}(e^{a_j})|^2\)
implies \({\rm dist}(a,\mathcal C)^2\le C\sqrt{z/(t W)}\). Substitute into (1) to obtain (2).

For clarity let \(L_a=W^{3/2}D_N^3 J(a,0)/\sqrt{\det Q_a}\) with the same determinant convention as YM-R360 (2). For any fixed \(C_0\), \(b\le C_0 t^{5/8}\), set \(\delta_0=b L_b/t,\ \delta_1=b^2/t^{3/2}\). Then
\[
 \boxed{\displaystyle W^3\int_{\mathcal A}
         (1+z)e^{-z} L_a\big(|e_a|+|e^{e_a}-1|\big)\,da
                           \le C_{C_0} t^{-3}\log t\,(\delta_0+\delta_1).}
                                                                    \tag{17}
\]
Indeed \((1+z)e^{-z}L_a\le C e^{-z/2}\) by the angular determinant comparison YM-R326 (2), since \(L_b^2/t\) stays bounded. By (2),
\[
       |e_a|+|e^{e_a}-1|\le C(\delta_0+\delta_1\sqrt z)
                                    \exp(C(\delta_0+\delta_1\sqrt z)).
\]
Both \(\delta_i\) tend uniformly to zero for these widths. Absorb the exponential and the factor \(1+\sqrt z\) at the cost of reducing the decay from \(e^{-z/2}\) to \(e^{-z/4}\). In \(y_i=W^{1/4}\operatorname{Im}(e^{a_i})\) the domain is bounded, \(W^3 da\le C\,dy\) and \(z=2t\sum_{i<j}|y_i\times y_j|^2\). As in YM-R360 Section 6, choose a largest vector of length \(u\). Its radial density and the other longitudinal lengths cost \(C u^5\,du\). The transverse integrals with weight \(e^{-z/4}\) cost at most \(C\min(u^6,(t u^2)^{-3})\). Splitting at \(t^{-1/4}\) gives \(C t^{-3}\log t\), proving (17). The same bound applies to the absolute error when replacing \(e^{e_a}(z-3+e_a)\) by \(z-3\) under the measure \(W^3e^{-z}L_a\,da\), by the same absorption. All these bounds allow a multiplicative weight of absolute value at most one.

## Not done / not checked

GAP: This argument depends on the earlier marked tensor identity, the Fourier conventions and the global derivative bound in YM-R360. The new steps requiring review include the angular divergence at a fixed flat point, the finite-dimensional change from moving to frozen columns, and the per-charge cancellation at the translated outer quadrature. The local Laplace identity was used only at a fixed box to compute a coefficient. No uniform expansion of the full integral was deduced from that identity.

GAP: The result addresses the angular cost of the first extensive coefficient. A remaining real log error of order \(W/t^2\) could still be large on these widths. There is no bound here on its angular oscillation, its cancellation between periods, or its derivative. No physical-scale mass-gap implication follows.

## Resume here

Audit (5)–(7) including the pinned velocity correction before differentiation, then verify the charge bookkeeping and omitted original zero modes in (13)–(16). For larger-box pressures the next issue is controlling the common and angular parts of the subsequent extensive coefficient.
