# YM-R339 | A dyadic periodic gauge from rectangular Wilson holonomies

## Result

Use the periodic fundamental \(SU(2)\) Wilson lattice with unit quaternions, positive integer periods \(b\le N_i\le2b\) in four dimensions and \(W=\prod_i N_i\). The probability uses product Haar and price \(1-\operatorname{Re}U_p\) per elementary face at a common parameter \(t\). The following chart uses imaginary quaternion coordinates
\[
 \begin{aligned}
 U_{x,i}&=g_x e^{v_{x,i}} e^{a_i}g_{x+i}^{-1},\qquad g_0=1,\qquad
      D_1^*v=0,\qquad \sum_x v_{x,i}=0,\\
 (D_1\xi)_{x,i}&=\xi_x-\xi_{x+i},\\
 \mathcal A&=\{a:\ \max_i N_i|a_i|<0.55\pi,\quad
                          b\,{\rm dist}(a,\mathcal C)<\kappa\},\\
 \mathcal B&=\{v\text{ in the indicated slice}:\
                                  b\|v\|_\infty<\epsilon\}.
 \end{aligned}                                                       \tag{1}
\]
Here \(\mathcal C\) is the set of collinear tuples including zero, the maximum norm uses Euclidean link lengths, and \(\epsilon,\kappa>0\) are sufficiently small fixed constants as in YM-R325 and YM-R326.

We propose the following deterministic coverage criterion for all sufficiently large \(b\). Suppose the four based coordinate handles have angles at most \(0.53\pi\) from one, and all straight coordinate rectangles on the periodic lift satisfy
\[
 |U_{\partial\mathcal R}-1|\le\tau\sqrt{m_1m_2},\qquad
             b\tau\log(2b)\le c_* .                                \tag{2}
\]
Each positive integer side \(m_j\) may run up to the full period of its own direction. The constant \(c_*>0\) is sufficiently small depending only on the fixed chart constants. Then the field is in (1). The map on the chart is injective. The construction uses all the original links and includes the handles themselves in the constant coordinates.

Consequently, for every fixed \(A>0\) there are \(c_A>0,\ b_*\) and a sufficiently large threshold on \(t\) such that in the range
\[
          b_*\le b\le c_A\frac{\sqrt t}{(\log t)^{3/2}}              \tag{3}
\]
the sixteen wrapping sign translates of this chart cover Wilson probability at least \(1-t^{-A}\). This includes every fixed \(b=\lfloor t^\alpha\rfloor,\ 0<\alpha<1/2\) eventually. With the handle cutoff \(w\) of YM-R162 Section 1 the error in replacing
\(16\int w F\,d\Pr_t\)
by \(16\int_{\rm chart}w F\,d\Pr_t\) is at most \(16t^{-A}\sup|F|\) for every bounded observable \(F\). For \(F\) invariant under all wrapping sign changes the first expression equals \(\mathbb E_t F\). The chart integral is taken over its image.

The claim concerns probability of coverage and the availability of a single injective transverse parametrization. The size of a remainder in an extensive partition integral requires a separate argument.

## Labels

**conjectured**. Paper calculation using YM-R338 for the probability estimate and YM-R325 for the deterministic derivative, injectivity and local bounds. The dyadic interpolation and the circulation estimate for the continuation are given here. No numerical work, formal replay or physical gap claim.

## Evidence

### 1. Fix the constants and compare ordered paths

Let \(H_i\) be the straight handle based at zero, \(a_i^0=N_i^{-1}\log H_i\) with the principal logarithm, and \(A_i^0=e^{a_i^0}\). Two full periods enclose a rectangle with chord
\[
       |H_iH_j-H_jH_i|\le\tau\sqrt{N_iN_j}.
\]
The commutator norm for unit quaternions is twice the cross-product norm of their imaginary parts. Sinc has a positive lower bound through \(0.53\pi\), giving
\[
       |a_i^0\times a_j^0|\le C\tau/b,\qquad
                 b\,{\rm dist}(a^0,\mathcal C)\le C\sqrt{b\tau}.    \tag{4}
\]
For the second bound project onto a longest vector if its length exceeds \(\sqrt{\tau/b}\), and use the zero tuple otherwise. At \(\tau=0\) the cross products already vanish. The constant field \(A^0\) satisfies a bound of type (2) since its rectangle of sides \(m_1,m_2\) has chord at most
\[
  2m_1m_2 |a_i^0\times a_j^0|\le C\tau m_1m_2/b
                                          \le C'\tau\sqrt{m_1m_2}.
\]
This also holds for reversed runs.

Lift both fields periodically to the integer lattice. Use \(U_{v,z}\) and \(A_{v,z}\) for their respective transports from \(v\) to \(z\) by the signed straight coordinate runs in fixed increasing axis order. The letter \(A\) in this transport refers to \(A^0\). For either connection an exchange of adjacent perpendicular runs of lengths \(p,q\) within their periods changes the product in chord by at most \(C\tau\sqrt{p q}\). This follows by closing the rectangle and using invariance of chord under unit multiplications, reversal and conjugation. Merging or canceling adjacent runs in the same direction is exact. These comparisons do not discard a full winding.

### 2. A nested rectangular grid with arbitrary periods

For each integer \(k\ge0\), in axis \(i\) use the lifted grid positions
\[
                \left\lfloor j N_i/2^k\right\rfloor,
                            \qquad j\in\mathbb Z,
\]
retaining each distinct integer once. Use their product as the grid \(\mathcal G_k\), with periodic identifications. It is nested because the even labels at level \(k+1\) reproduce the preceding positions. At level zero there is one vertex modulo periods, with one full edge in each direction. At \(K=\lceil\log_2(2b)\rceil\) every lattice point occurs and all edges are unit edges.

For \(0\le k<K\) put \(R_k=2b/2^k>1\). Consecutive distinct intervals along an axis have lengths comparable to \(R_k\) by absolute constants. Indeed before repetitions the positive lengths are the floor or ceiling of \(N_i/2^k\in[R_k/2,R_k]\), and when the step is below one all distinct intervals have length one. In particular parent lengths \(m_i\) and child lengths \(h\) in a given refinement lie between \(c R_k\) and \(C R_k\), even if some directions have already stopped splitting. Each parent edge follows an original straight run. Use the periodic cell decomposition on the lift. By nestedness no child edge crosses a parent grid hyperplane in its interior unless it lies in that hyperplane. Thus any child edge lies in a closed lifted parent cell, with a choice of cell allowed on common faces. At level zero the two opposite faces at coordinates zero and \(N_i\) are related by periodicity of \(P,U,A\). The corner transports that carry nonzero face weights are translated copies on these two faces.

Assign a periodic unit quaternion frame \(P_v\) at the old vertices. Its maximum discrepancy per unit length is
\[
       d_k=\max_{(v,v')\text{ positive grid edge}}
               \frac{|P_v U_{v,v'}-A_{v,v'}P_{v'}|}{|v'-v|}.
\]
Take \(P_0=1\) on the one-vertex grid and extend periodically. Then \(d_0=0\), since each \(A_i^0\) reproduces its handle exactly.

### 3. Interpolate the frame without a fixed loss per scale

Use one parent cell with side lengths \(m_i\), and let \(v\) run over its sixteen corners as lifted points. Even when corners coincide on the torus they are kept as separate lifts. For a child vertex \(z\) in this cell define
\[
 B_v(z)=A_{v,z}^{-1}P_v U_{v,z},\qquad
                   Z(z)=\sum_v w_v(z) B_v(z).
\]
Here \(w_v(z)\) are the nonnegative multilinear interpolation weights. In each axis the upper endpoint weight is distance from the lower endpoint divided by \(m_i\), the lower weight is its complement, and the four factors are multiplied. They sum to one. On a face all contributing corners lie in that face and their paths use only its directions. Thus the definition agrees between adjacent cells, respects periodicity and retains every old frame at inherited vertices. This also explains the construction across a period cut.

Write \(R=R_k\). For two parent corners \(v^-,v^+\) paired along axis \(i\) we have
\[
                 |B_{v^-}(z)-B_{v^+}(z)|
                           \le m_i d_k+C R\tau .                   \tag{5}
\]
Indeed compare the ordered path from \(v^-\) to \(z\) with the coarse edge to \(v^+\) followed by its ordered path to \(z\). For each field, moving the initial run to its own position requires at most three swaps of lengths at most \(C R\), followed by exact cancellation or combination. This costs \(C R\tau\). Replacing \(P_{v^-} U_{v^-,v^+}\) by \(A_{v^-,v^+}P_{v^+}\) costs at most \(m_i d_k\) by definition. The unit multiplications on both sides preserve this bound.

Any two corners are connected by at most four paired steps. The unit lengths of \(B_v\) therefore give
\[
  |Z(z)|^2
      =1-\tfrac12\sum_{v,v'}w_v(z)w_{v'}(z)|B_v(z)-B_{v'}(z)|^2
                  \ge 1-C R^2(d_k+\tau)^2 .                        \tag{6}
\]
Provided the right-hand side is strictly positive, put \(P_z=Z(z)/|Z(z)|\).

Consider a child edge \(z\) to \(z'=z+h e_i\) inside this cell. For each corner
\[
        |B_v(z)U_{z,z'}-A_{z,z'}B_v(z')|\le C R\tau
                                                     \le C' h\tau .
\]
Append the child edge and move it past at most three other runs of lengths at most \(2b\) as above. The estimate \(C R\tau\le C' h\tau\) uses \(h\ge c R\), including a nonsplitting axis where \(h=m_i\). When replacing the weights \(w_v(z)\) by \(w_v(z')\), the three transverse factors are identical at both points. In each paired difference the change in the upper factor is exactly \(h/m_i\) and the change in the lower factor is its negative. The transverse weights sum to one. Thus (5) shows
\[
 \left|\sum_v(w_v(z')-w_v(z))B_v(z')\right|
           \le (h/m_i)(m_i d_k+C R\tau)
           \le h(d_k+C'\tau).
\]
It follows that \(|Z(z)U_{z,z'}-A_{z,z'} Z(z')|\le h(d_k+C''\tau)\). In particular the coefficient of \(d_k\) here is **one**.

For any nonzero Euclidean vectors \(a,b'\), the difference of their unit normalizations in norm is at most \(|a-b'|/\sqrt{|a||b'|}\), by expanding the squares. With (6), enlarging absolute constants if needed, this gives
\[
              d_{k+1}\le
              \frac{d_k+C_1\tau}{1-C_2 R_k^2(d_k+\tau)^2}           \tag{7}
\]
whenever the indicated loss in the denominator is at most \(1/2\). For sufficiently small \(b\tau\), the bound \(d_k\le C_3 k\tau\) follows by induction. In fact choose \(C_3\ge2 C_1\). The inductive denominator loss is at most \(C_4 b^2\tau^2(k+1)^2/4^k\). Since \(\sup_{k\ge0}(k+1)^3/4^k<\infty\), choose \(b\tau\) so this is at most \(1/(2(k+1))\) at every step. With \(\ell_k=C_2R_k^2(C_3k+1)^2\tau^2\), this gives \((k+1)(1-\ell_k)\ge k+1/2\ge k+C_1/C_3\). This closes (7), including the positivity needed for normalization. The case \(\tau=0\) is exact.

At the final level the resulting periodic frame satisfies
\[
       P_x U_{x,i}P_{x+i}^{-1}=e^{u_{x,i}} A_i^0,\qquad
           \|u\|_\infty\le C\tau\log(2b)=:h_0,\qquad P_0=1,          \tag{8}
\]
by taking the small principal logarithms. The construction uses a fixed list of rectangular comparisons, without selecting favorable positions after seeing the field.

### 4. Continuation and circulation on small rectangles

To impose the ordinary transverse condition prescribe the link path
\[
                \mathcal U_{x,i}(\sigma)=e^{\sigma u_{x,i}}A_i^0,
                                  \qquad 0\le\sigma\le1 .
\]
As in YM-R325 Section 3, start at \(G_x=1,\ v=0,\ a=a^0\), and use a mean-zero gauge velocity \(G_x^{-1}\dot G_x=\xi_x\). Before pinning the derivative equation for \(w=\dot v,\ h_i=\dot a_i\), with \(A_i=e^{a_i}\), is
\[
 \begin{aligned}
 Y_{x,i}&=\xi_x-{\rm Ad}(e^{v_{x,i}}A_i)\xi_{x+i}
        +L_{v_{x,i}}w_{x,i}+{\rm Ad}(e^{v_{x,i}})L_{a_i} h_i,\\
 Y_{x,i}&={\rm Ad}(G_x^{-1})u_{x,i},
 \end{aligned}
\]
where \(L_z\) is the right-trivialized exponential differential. Work until a first possible exit through the angle bound or \(b\|v\|_\infty=\epsilon\), with \(\epsilon<1/200\). The uniform invertibility and counting estimate of YM-R325 (10) give
\[
      \|D_1\xi\|_2+\sqrt W\,|h|+\|w\|_2\le C\sqrt W\,h_0.
\]
Those Fourier and perturbation estimates use only \(b\le N_i\le2b\) and the angle and link restrictions. In particular they do not require the constants at intermediate points to commute. Smooth inversion gives a local differential equation and the prescribed image follows by its initial condition and velocity. Throughout continuation,
\[
                 |a-a^0|\le C h_0,\qquad
                              \|v\|_2\le C\sqrt W h_0.              \tag{9}
\]
By (4) and (8), when \(c_*\) in (2) is sufficiently small the angles and the scaled collinear distance stay strictly inside \(\mathcal A\). It remains to bound the maximum link length without paying another full factor \(\log b\).

For a closed oriented rectangle, let \(\oint v\) be the ordinary signed sum of entries of the real vector array, with a negative step contributing the negative of the entry on its reversed edge. While the solution is in the indicated domain, for every rectangle with sides at most \(R\le b\) we have
\[
                        \left|\oint v\right|
                              \le C(\tau R+R^2/b^2).               \tag{10}
\]
To see this first take \(\mathcal U(1)\). Every link of the form \(e^{u_e}A_i^0\) differs from \(1+u_e+a_i^0\) by \(O(b^{-2})\), since (2) and (8) give \(h_0\le1/b\) after decreasing \(c_*\). The inverse has the negative linear term. For a product of at most \(4R\) factors with perturbations of order \(1/b\), the total terms of degree at least two cost at most \(C R^2/b^2\). This follows by expanding the ordered product and bounding them by the exponential series in the sum of the perturbation norms. The linear terms of the constant array cancel on the rectangle. Therefore \(|\oint u|\le C(\tau R+R^2/b^2)\) by the endpoint chord and gauge invariance. In the entire prescribed path the linear circulation scales by \(\sigma\), and the quadratic error has the same bound. Thus its rectangle chord stays bounded by \(C(\tau R+R^2/b^2)\). Finally the representative \(e^{v_e}A_i\) is gauge equivalent to the corresponding path point. It has the same chord, and the same product expansion applies because \(\|v\|_\infty\le\epsilon/b,\ |a|\le C/b\). This proves (10). No strip probability under any intermediate law is invoked.

### 5. Local heat estimate on the ordinary co-closed array

Use forward differences \(\partial_i F(x)=F(x+e_i)-F(x)\), their adjoints in counting metric and the positive scalar Laplacian \(\Delta=\sum_i\partial_i^*\partial_i\). On arrays put
\[
                (dv)_{ij}=\partial_i v_j-\partial_j v_i,\qquad i<j.
\]
The ordinary co-closed condition is \(\sum_i\partial_i^* v_i=0\). Expanding the commuting differences therefore gives \(d^*d v=\Delta v\) componentwise. A sum of \((dv)_{ij}\) over any rectangle of unit faces in its coordinate plane is precisely the corresponding circulation, by cancellation of internal edges.

We claim that for \(0\le s\le b^2/16\),
\[
              \|e^{-s\Delta} dv\|_\infty
                     \le C\big(\tau/\sqrt{1+s}+b^{-2}\big).       \tag{11}
\]
For \(s\le1\) use the unit faces in (10) and the heat contraction. For \(s\ge1\), let \(r=\lfloor\sqrt s\rfloor\). Each one-dimensional cycle heat kernel \(p_s\) is a nonnegative probability mass with
\[
              \sum_z|p_s(z+1)-p_s(z)|\le C/\sqrt s .
\]
Indeed it is the law of a difference of two independent Poisson counts of mean \(s\), reduced modulo the period, by the exponential of the two commuting shifts. Shifting one count by one changes its mass in first norm by \(\mathbb E|J/s-1|\le s^{-1/2}\) for a Poisson variable \(J\) of mean \(s\). Convolution and reduction modulo the period only decrease this norm.

Partition the consecutive sites of each of the two planar cycles into intervals of integer lengths between \(r\) and \(2r\), for instance by merging any final shorter interval with the preceding one. On an interval \(I\), the weights from a translated one-dimensional heat row can be expressed as a signed sum of indicators of its prefixes. The sum of absolute coefficients is bounded by
\[
              p_s(\max I)+{\rm TV}_I(p_s),
\]
where the variation uses internal differences in interval order and the row translation is understood. This is just summation by parts from the last point. The endpoint mass is bounded by the average on \(I\) plus the same variation. Summing these bounds over the intervals gives \(C/r\) by the total mass and the preceding first-difference estimate. The two-dimensional product of these expansions has absolute coefficient sum \(C/r^2\). Each prefix rectangle has side lengths at most \(2r\le b\), so its face sum has norm at most \(C(\tau r+r^2/b^2)\) by (10). The remaining two heat rows are probabilities. This proves (11) for every face component.

Split the heat time in half and apply one difference of a heat row using the same first-norm estimate. Since \(d^*\) is a fixed sum of backward differences,
\[
       \|d^*e^{-s\Delta}dv\|_\infty
          \le C\left(\frac{\tau}{1+s}
                          +\frac{1}{b^2\sqrt{1+s}}\right)
                                      \qquad(0\le s\le b^2/16).
\]
All constants in (10)–(12) may be taken independent of further decreases of \(c_*\). First impose a preliminary upper bound on \(c_*\) giving \(h_0\le1/b\) and the fixed bounds on the angular constants. Choose \(\rho\in(0,1/4]\) fixed and \(B=\rho b\ge1\). Integrating the ordinary heat identity gives
\[
 \begin{aligned}
 v&=e^{-B^2\Delta}v+\int_0^{B^2}d^* e^{-s\Delta}dv\,ds,\\
 \|v\|_\infty
      &\le C B^{-2}\|v\|_2+C\tau\log(2b)+ C\rho/b\\
      &\le C'\rho^{-2}\tau\log(2b)+C\rho/b .                       \tag{12}
 \end{aligned}
\]
The heat row second norm at time \(B^2\) is at most \(C B^{-2}\). Its square is a normalized Fourier sum bounded by \(C W^{-1}\sum_{k\in\mathbb Z^4}e^{-c B^2 |k|^2/b^2}\le C' B^{-4}\), using centered representatives and \(1\le B\le b\). For the last line use (8) and (9).

First take \(\rho\) small enough that \(C\rho<\epsilon/4\), then choose \(c_*\) so \(C'\rho^{-2}c_*<\epsilon/4\) in addition to the previous restrictions. Increase \(b_*\) to ensure \(B\ge1\). Now \(b\|v\|_\infty\le\epsilon/2\), excluding an exit. The bounds have a strict margin and the finite-dimensional solution remains in a compact subset of the smooth inverse domain at each lattice, so the flow continues to one. Undo the initial frame, then pin at zero by a common right multiplication of the gauge and the corresponding constant conjugation of \(v,a\). All restrictions are preserved. Injectivity and the deterministic bounds (2)–(4) of YM-R325 hold on this whole chart. Their smallness conditions concern the chart constants and the lower bound on \(b\) alone.

### 6. Probability and size of the remaining integral

There are at most \(C W b^2\) rectangles in (2) including every placement and orientation. For \(b\le\sqrt t\) this is at most \(C' t^3\). By YM-R338 (2) with \(\delta=t^{-A}\), a single event of probability at least \(1-t^{-A}\) gives (2) with \(\tau=C_A\sqrt{\log t/t}\) for all the rectangles, apart from the required deterministic smallness condition. Since \(\log(2b)\le C\log t\) in this range, (3) guarantees that condition for sufficiently small \(c_A\).

On this event one can multiply all wrapping links in selected directions by the center sign to reduce each handle angle to at most \(\pi/2\). All lifted rectangles have net winding zero, so their chords and the event are preserved. The deterministic construction then gives coverage by the translated images. When \(w>0\) the handle cap \(0.53\pi\) already holds and no translation is needed. The bound on the missing weighted integral follows from its complement probability, \(0\le w\le1\), and the factor sixteen in the sign partition of YM-R162.

To see the remaining pressure issue, write \(L=\log t\). The absolute error budget for the first bulk correction in YM-R327 (3) contains
\[
              \frac{W}{bt}+\frac{W b^2 L^2}{t^2}
                          \asymp\frac{b^3}t+\frac{b^6 L^2}{t^2} .
\]
At \(b\asymp\sqrt t/L^{3/2}\) these two terms are respectively of order \(\sqrt t/L^{9/2}\) and \(t/L^7\). Both grow. Even dividing the second by \(b^3\) would give order \(1/(\sqrt t L^{5/2})\), larger than the upper bound \(O(L^4/t)\) of YM-R333. This compares error budgets. It supplies no lower bound on the true pressure error, which could have further cancellations.

## Not done / not checked

GAP: This argument needs independent review of the simultaneous rectangle estimate, the interpolation on repeated or nonsplitting grid edges and the a priori estimate during the transverse continuation. The argument does not resolve the size of the pressure difference at these larger periods. There is no conclusion on the physical seed, continuum limit or mass gap.

## Resume here

Check (5) with lifts at a wrapping corner and the coefficient one in (7). In (10)–(12) verify the intermediate path bound, the product of the two first-norm estimates and the order of the choices of \(\rho,c_*,b_*\). For the pressure, the two separate losses are the shape dependence of the first volume coefficient and the error in the nonlinear transverse integral.
